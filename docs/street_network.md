# Street network and candidate nodes for the Arequipa TNDP

`nodes.json` and `graph.json` describe the **existing** route network: zones of stops, and
edges only where current routes run, weighted in meters. The optimizer needs a graph of
where buses **could** run, with travel times, and the existing routes as one solution on
that graph. This step builds it alongside the existing outputs, which don't change:

| Output | Contents |
|---|---|
| `zones_tndp.json` | TNDP zones (official-stop zones + rule-based candidates), each with its street location, population, blocks and mean walking distance |
| `graph_tndp.json` | Undirected candidate-link graph between zones, weighted by bus travel time in minutes |
| `routes_existing.json` | Each current route direction as a sequence of TNDP zones and as a path of links |
| `stops.html` | The map, with four new layers (see [Map](#map)) |

All figures below come from the run with the settings in `.env` (`THRESHOLD=400`,
`COVERAGE=400`, `METRO_BOX=-16.281 -71.687 -16.50 -71.45`, `BUS_SPEED_PROFILE=peak`,
`CANDIDATE_RULE=true`, `MIN_POP=200`, `DETOUR_MAX=2`, `MAX_LINK_M=3000`, `TRIM_MAX_SLOWDOWN=1.25`) and the
OpenStreetMap downloads of 2026-12-01 (drivable and pedestrian networks).

## Running it

```
python build_stops.py          # settings from .env
```

The step runs when `STREETS` is set, and needs `BLOCKS` and `METRO_BOX`. The first run
downloads the drivable and pedestrian networks (about 2 minutes each) and caches them to
`STREETS` and `WALK_STREETS`. Later runs read the caches (the full build takes about 50 s).
Changing `METRO_BOX` downloads them again. Overpass sometimes times out; just run again.

| Setting | Default | Meaning |
|---|---|---|
| `STREETS` | (off) | Cached OSM drivable network (GraphML). Empty turns the whole step off |
| `WALK_STREETS` | (off) | Cached OSM pedestrian network (GraphML) for every walking distance. Empty: walk along the drivable streets |
| `BUS_SPEED_PROFILE` | `peak` | `peak` (7.3 km/h) or `offpeak` (23.2 km/h): the PMUS commercial speed the existing routes are calibrated to |
| `CANDIDATE_RULE` | `true` | `true`: the TNDP adds rule-based candidate nodes, for blocks farther than `COVERAGE` on foot from every official stop. `false`: it adds the hand-placed stops instead (unless `IGNORE_NEW_STOPS`) |
| `MIN_POP` | `200` | A group of uncovered blocks becomes a candidate only with more than this many people |
| `DETOUR_MAX` | `2` | Drop a link if its shortest street distance is more than this times the straight line |
| `MAX_LINK_M` | `3000` | Drop a link longer than this in a straight line, in meters (`0`: no limit) |
| `TRIM_MAX_SLOWDOWN` | `1.25` | Trim a route's filling bounce only if the gap's new chain takes at most this times its fastest chain (see [section 5](#5-existing-routes-as-a-solution-on-this-graph)) |
| `ZONES_TNDP`, `GRAPH_TNDP`, `ROUTES_EXISTING` | (off) | Output paths |

`THRESHOLD`, `NO_MERGE`, `COVERAGE` and `METRO_BOX` mean the same as for the existing outputs.

`CANDIDATE_RULE` and `IGNORE_NEW_STOPS` are separate on purpose:
- `IGNORE_NEW_STOPS` still only controls the existing outputs (`nodes.json`, `graph.json`, the map's zones).
- `CANDIDATE_RULE` chooses what the TNDP adds to the official stops: either the rule-based candidates or the hand-placed stops, never both.
- The coverage comparison always reports both, whatever the flags.

## 1. Street graph

**Download** (`streets.py`). OSMnx 2.2 `graph_from_bbox(network_type="drive", simplify=True)` over the metro box plus a 0.01° (~1 km) margin, so paths near the edge of the box can use streets just outside it.
- OSMnx keeps the largest connected part of the network, and simplification keeps only intersections and dead ends as nodes.
- Result: 39,746 nodes and 60,405 undirected street segments, 5,345 km in total.
- The cache (`data/streets_drive.graphml`, 46 MB) records the box and the download date. The date is also copied into every output as `osm_downloaded`.
- The cache is not committed to git because of its size. Keep a copy with the thesis data: a new download will differ as OSM is edited.

**Free-flow speeds.**
- `ox.routing.add_edge_speeds` uses each street's `maxspeed` tag where it has one.
- Otherwise it uses the mean tagged `maxspeed` of the street's road type (`highway`). Arequipa is well tagged: most primary, secondary and trunk segments have a `maxspeed`.
- Road types with no tagged street at all (`busway`, `ladder`, together 0.4 km) get the mean of all tagged streets.
- `add_edge_travel_times` then gives each street length / speed. The free-flow average over the network is 35.6 km/h.

**Calibrating to the PMUS bus speed.** The PMUS gives the commercial speed of public transport in Arequipa: 7.3 km/h at peak and 23.2 km/h off-peak. Every street's free-flow travel time is divided by the same factor *k*, chosen so that **the existing routes** average the PMUS speed (`tndp.calibrate_speed`):

```
k = v_PMUS / (sum of route lengths / sum of route free-flow times)
```

- **Route length** is `geometry_m`: the length along the route's own line, from its first to its last stop.
- **Route time** is `time_min`: the time along its `path` on the candidate links (see [section 5](#5-existing-routes-as-a-solution-on-this-graph)).
- **Which routes.** The 235 routes with every stop inside the metro box, 3,801 km in total. The other 6 leave the box, so their line length includes parts their path skips.
- **Why the order of steps doesn't matter.** Links and paths are found at free-flow speed and every time is rescaled afterwards. Scaling all times by one factor doesn't change which path is fastest, so links and paths are the same as with the final speeds.
- **The result.** At free-flow speed the routes would average 37.9 km/h on their (trimmed) paths, so *k* = 7.3 / 37.9 = **0.1925** at peak (0.6118 off-peak). After scaling, the 235 routes average exactly 7.3 km/h (23.2 off-peak). Including the 6 routes that leave the box, the average is 7.4 km/h.
- **It depends on the zones.** Route paths run between zone points, so the factor moves a little when the zones change. It was 0.1908 with the 92 straight-line candidates and is 0.1925 with the 234 walking ones.

This replaces an earlier calibration on the whole street network, which gave *k* = 0.205. That made the existing routes about 7% faster than the PMUS (7.8 km/h at peak), because buses run on faster roads than the average street. With the routes calibrated, the network as a whole averages **6.9 km/h** at peak (21.8 off-peak). Relative speeds between road types still come from the speed limits:

| Road type | km | Bus km/h, peak | Bus km/h, off-peak |
|---|---:|---:|---:|
| residential | 4,000 | 6.6 | 20.9 |
| tertiary | 561 | 7.8 | 24.8 |
| secondary | 238 | 8.9 | 28.2 |
| unclassified | 233 | 7.6 | 24.2 |
| primary | 159 | 9.0 | 28.5 |
| living_street | 81 | 4.5 | 14.4 |
| trunk | 50 | 10.3 | 32.6 |
| motorway | 9 | 12.1 | 38.5 |

The full table is saved in `graph_tndp.json` as `speed_by_road_type`, with the factor as `speed_factor` and the network average as `network_bus_kmh`.

Assumptions behind this:
- **Route time is modelled time.** It follows the fastest street paths between zone points, not the bus's real line, and starts and ends at zone points rather than at the first and last stops. So the calibration matches the routes' *modelled* times to their real length at the PMUS speed.
- **Uniform scaling** assumes congestion slows every road type by the same proportion. In reality, arterials lose more at peak.
- **No dwell time** at stops and no time penalty at intersections. The PMUS commercial speed already includes stops on average, and the calibration spreads them over the route length.

**Undirected.** The TNDP graph ignores street direction (`ox.convert.to_undirected`). Between two nodes joined by several streets, the shortest and the fastest are kept separately. One-way edges are 5.4% of the directed street length, and they are concentrated in two places:
- **The historic centre**: 58% of directed street length within 1 km of the Plaza de Armas is one-way, and 35% within 2 km. Here a bus route often can't come back along the same street, so real times in one direction can be longer than modelled, and a route pair would need two parallel streets.
- **Divided avenues**: 46% of primary and 33% of secondary length is one-way. These are mostly dual carriageways mapped as two one-way ways. Treating them as two-way only merges the two carriageways, which is harmless.

If direction matters later (for example, for route-level times in the centre), the cached graph is directed, and `StreetGraph` could keep a directed time matrix.

### Placing points on the street network

The task asks for zones and candidates to be "snapped to a street node". Snapping to the nearest **node** of the simplified graph turned out to be wrong in practice. Nodes exist only at intersections, so along avenues they can be hundreds of meters apart:
- zone points are 0 m from a street (median, and at most 47 m), but up to **483 m** from the nearest node;
- for blocks, the median is 24 m to the nearest street against 45 m to the nearest node.

The nearest node was sometimes on another street across a ravine. That made street distances too long, so the detour rule dropped links that real routes use and cut zones off.

Instead, each point is placed at the **nearest point on the nearest street** (`StreetGraph.locate`):
- Streets are sampled every 10 m along their geometry.
- The point is inserted into the graph as an extra node on that street segment, splitting it in proportion. Several points on one segment are chained along it.
- Distances therefore start at the point's own position on the street.
- Each zone also records the nearer end of its segment as `street.node`, an OSM node id, for anyone who needs a plain node.

Shortest paths use scipy's Dijkstra on this enlarged graph. They were checked against plain node-to-node Dijkstra, and against points on one segment (where the distance must equal their separation along it); both match exactly.

### Pedestrian network

Every walking distance (coverage, block assignment, candidate selection) uses OSM's **pedestrian network**:
- It is downloaded like the drivable one: `graph_from_bbox(network_type="walk", simplify=True)`, same box and margin.
- It is cached to `WALK_STREETS` (`data/streets_walk.graphml`, 68 MB, git-ignored, downloaded 2026-12-01).
- It has 57,154 nodes, 84,567 segments and 6,288 km, against 5,345 km of drivable streets. It adds footpaths, stairs, pedestrian streets and passages, and drops motorways and other roads closed to pedestrians.
- It is used undirected and without times: `StreetGraph` with no speed profile.
- Points are placed on it the same way (nearest point on the nearest path, inserted as a node).

Bus links and bus times still use the drivable network. The candidate points are placed on drivable streets, because buses have to reach them. With `WALK_STREETS` empty, walks fall back to the drivable network, which is what the previous version did.

## 2. Candidate nodes for unserved areas

`tndp.candidate_nodes` replaces the hand-placed stops with a rule:
1. **Find uncovered blocks.** These are blocks farther than `COVERAGE` (400 m) **on foot** from every official stop: 6,567 blocks with 147,016 people. Walking is measured on the pedestrian network, as in [section 3](#3-every-block-belongs-to-a-zone).
   - Until this version, candidates were chosen by straight-line coverage: 4,251 blocks and 64,022 people uncovered.
2. **Group them.** Complete linkage, cut at `THRESHOLD` (400 m), the same method as the stop zones (`clustering.complete_linkage_labels`). No two blocks of a group are more than 400 m apart in a straight line. This gives 976 groups.
3. **Keep the large groups.** Groups with more than `MIN_POP` (200) people become candidates: **234 candidates, holding 100,033 people** (92 by straight-line coverage). The other 742 groups (46,983 people) are scattered small settlements left out.
4. **Place each candidate.** It goes at the group's **population-weighted medoid**: the block with the smallest population-weighted total distance to the group's other blocks, so it is a real block. Then it moves to the nearest point on a drivable street (median 25 m, at most 519 m, in an area with no drivable street mapped).

**Coverage compared.** Population farther than 400 m from every stop, out of the 21,931 blocks in the box (1,022,292 people). Both columns use every official stop, including those outside the box:

| Stops | Straight line: uncovered people | Blocks | Walking: uncovered people | Blocks |
|---|---:|---:|---:|---:|
| Official only | 64,022 (6.3%) | 4,251 | **147,016 (14.4%)** | 6,567 |
| Official + 234 candidates chosen by walking (now used) | 17,553 (1.7%) | 2,262 | **49,318 (4.8%)** | 3,926 |
| Official + 92 candidates chosen by straight line (before) | 22,200 (2.2%) | 2,540 | 103,746 (10.1%) | 5,048 |
| Official + 303 hand-placed stops | 20,274 (2.0%) | 1,240 | 110,785 (10.8%) | 4,280 |

Walking along the drivable streets (the previous version) left more people uncovered:

| Stops | Uncovered on foot, drivable streets | Uncovered on foot, pedestrian network |
|---|---:|---:|
| Official only | 163,960 (16.0%) | 147,016 (14.4%) |
| Official + 92 straight-line candidates | 121,479 (11.9%) | 103,746 (10.1%) |
| Official + 303 hand-placed stops | 128,568 (12.6%) | 110,785 (10.8%) |

Findings:
- **The pedestrian network helps, but walking is still much stricter than the straight line.** Footpaths and passages bring about 17,000 more people within 400 m of an official stop, but 14.4% of the population is still more than 400 m away on foot, against 6.3% in a straight line.
- **Choosing candidates by walking roughly triples their number** (234 instead of 92). It cuts the population uncovered on foot from 147,016 to 49,318, so two thirds of it is covered. It is also better in a straight line (1.7% against 2.2%), because the walking-uncovered blocks include all the straight-line-uncovered ones.
- **Rule against hand-placed.** On foot, both rules do better than the hand-placed stops (10.8% uncovered). The walking rule leaves under half as many people uncovered, but with 234 points instead of 303.
- The 46,983 people left out live in groups of 200 or fewer. `MIN_POP` controls how far the rule goes into sparse settlements.
- A candidate covers 400 m on foot around one point, while its group can be up to 400 m wide. Blocks at the far side of a large group can stay uncovered.

## 3. Every block belongs to a zone

`tndp.assign_blocks` assigns every block in the metro box (21,931, covered or not) to a zone:
- **Which zone.** The zone of the stop the block can reach on foot in the shortest distance.
- **The walk.** Straight from the block centroid to its nearest path, along the pedestrian network, then straight from the network to the stop.
- **The search.** A single multi-source Dijkstra from all 3,949 distinct stop locations in the box, plus the candidate points. This is `tndp.walk_distances`, which the coverage comparison also uses.
- **Far from any path.** 23 blocks are more than 200 m (`WALK_SNAP_MAX_M` in `tndp.py`) from every path; there were 95 on the drivable network. They use the straight-line distance to the nearest stop instead.

Each zone stores:
- `population`: the sum over its blocks;
- `block_rows`: the CSV rows of its blocks. `MANZANA_ID` isn't unique, so the 0-based data row of `centorids_blocks.csv` is the block key;
- `mean_walk_m`: the population-weighted mean walking distance from its blocks to their nearest stop in the zone. It is `null` for zones with no population. This is for access times later.

Results:
- Walk to the nearest stop: median 210 m, population-weighted mean 214 m, 90th percentile 693 m.
- **95.2% of the population is within 400 m walking** of a TNDP stop (official stops in the box + the 234 candidates).
- Walking distance / straight-line distance to the same stop: median 1.40. That is typical for a street grid, plus the leg from the block centroid to its path.
- 4,126 blocks (19%) reach a stop of a different zone on foot than the nearest stop in a straight line. This is expected near zone borders, where stops of two zones are about equally close.
- Population per zone: median 749, max 5,604. 31 zones have no population: no block is nearer on foot to their stops than to another zone's.
- Candidate zones: a candidate's zone population (median 529) differs from its group's population (median 338). Some of the group's blocks walk to an official stop sooner, and blocks from other groups, including small left-out ones, walk to the candidate.

Assumption: **a block is its centroid,** carrying all its population.

## 4. Candidate-link graph between zones

**Nodes.**
- There are 1,079 zones: 845 zones of official stops, built by the same complete linkage as `nodes.json` but only from the 9,128 official stops **inside the metro box**, plus the 234 candidates.
- Stops, zones and blocks are all clipped to the box. 173 stops on 6 routes lie outside it.
- Each zone's point is its medoid stop (or the candidate point), placed on its drivable street as above.
- The existing `nodes.json` is unchanged: it still clusters every stop, including hand-placed ones unless `IGNORE_NEW_STOPS`.

**Links** (`tndp.candidate_links`):
1. **Neighbours.** The Delaunay triangulation of the zone points (projected to flat meters) gives 3,222 neighbouring pairs.
2. **Weight.** The **fastest bus time** along the drivable streets between the two zone points, in minutes (`time_min`).
3. **Distances.** `street_m` is the **shortest street distance**, and `straight_m` is the straight line between the zone points.
4. **Length rule.** A link is dropped if `straight_m > MAX_LINK_M` (3 km). These are mostly convex-hull links: Delaunay also joins zones along the outer edge of the city, across empty land. **63 pairs** are dropped for length.
5. **Detour rule.** A link is dropped if `street_m > DETOUR_MAX x straight_m` (2x): the zones are close but separated by a river, ravine or other barrier. **634 pairs** are dropped for detour. No pair lacks a street path.
6. **Reconnection.**
   - Dropping 697 links left **6 connected groups**: one main group plus five small groups whose only street connections are more than twice the straight line. A TNDP can't serve a zone with no links.
   - So dropped links are put back, **fastest first**, only when they join two groups that are still separate (Kruskal-style).
   - This put back **5 links**, all of them detour links; none of the long links were needed.
   - Reinstated links are marked `"reinstated": true` and keep their `reason`. Remove them to get the strict rules.

Results:

| | |
|---|---|
| Links | 2,530 (2,525 within both limits + 5 reinstated) |
| Connected components | 1 (all 1,079 zones) |
| Degree | min 1, median 5, max 10 |
| Degree histogram (degree: zones) | 1: 24, 2: 72, 3: 154, 4: 204, 5: 299, 6: 203, 7: 92, 8: 23, 9: 7, 10: 1 |
| Link time, peak (min) | min 0.7, p10 2.5, p25 3.4, median 5.0, p75 7.1, p90 10.7, p99 26.0, max 39.5 (mean 6.1) |
| Link time bands (min) | <2: 85, 2–5: 1,184, 5–10: 962, 10–20: 255, 20–60: 44, >60: 0 |
| Straight-line length | median 462 m, p90 899 m, max 2,908 m |
| Street / straight line | median 1.31, p90 1.73 |

Off-peak, every time scales by exactly 7.3 / 23.2: median 1.6 min, p90 3.4 min, max 12.4 min.

The 142 extra candidate zones make links shorter on average (median 462 m, against 499 m with 92 candidates) in the areas they fill.

## 5. Existing routes as a solution on this graph

`tndp.existing_routes` maps each of the 241 route directions to the TNDP zones:
- **`zones`** is the zones the route's stops fall in, in stop order, with consecutive stops in the same zone counted once.
- Stops outside the box are skipped. 6 routes have some, and `stops_outside_box` counts them.
- **`path`** fills every pair of consecutive zones with no direct link with the shortest (fastest) chain of links between them, so every route is a valid walk on the candidate graph. The pairs are also listed in `segments_without_link`, and `expanded` is true if there was any. Bounces that only the filling makes are then trimmed (below).
- **`time_min`** is the route's time along `path`.
- **`geometry_m`** is the route's length along its own route line, from its first to its last stop in the box.
- **Trimming fields:** `trimmed` (bounces removed), `untrimmable` (filling bounces left), `trim_extra_min` (time the trimming added) and `revisited_zones` (zones that appear more than once on `path`).

Results:
- Consecutive zone pairs: 8,166. **1,383 (16.9%) have no direct link**, made of 429 distinct pairs:
  - 1,245 aren't Delaunay neighbours, because another zone lies between them. Typically the route passes near that zone without having a stop in it.
  - 138 are Delaunay neighbours whose link was dropped for the detour. The bus does make that detour, and the path follows it through the zones in between.
  - None are pairs dropped only for length: consecutive zones of a route are never 3 km apart.
- **Expansion.** **239 of the 241 routes needed it** (all but `A000` and `7B`). The filling adds 1,571 zones in total, so routes have a median of 35 zones visited and 41 on the path.
- No pair is unreachable (`unreachable_segments` is empty everywhere).
- Every path was checked: each consecutive pair is a link, and every route's own zones appear on it in stop order.

**Trimming A→B→A bounces** (`tndp._fill_route`):
- **Bounces in the route's own stop order are kept.** 65 routes have one, typically zig-zagging along a zone border. 86 routes revisit some zone in their own stop order, counting later returns.
- **The bounces the filling makes don't have an inserted B.** The expected case (own A, inserted B, own A) never happens, because the filling chains are shortest paths and never repeat a zone. In every filling bounce, **B is one of the route's own stops** and the inserted zone is an outer A. For example:
  - The route stops in A then B, and the fastest chain from B to its next stop goes back through A (own, own, inserted).
  - The chain into B passes through A, and the route's next stop is A (inserted, own, own).
- **So a bounce can't be removed by deleting a zone** without either losing a stop or breaking the walk. Instead, the gap whose chain inserted A is re-filled with the fastest chain that **avoids A**, which removes the bounce, keeps a valid walk and keeps every stop. This repeats until no filling bounce can be trimmed.
- **Re-filling has a cost limit.** These bounces are usually on genuinely the fastest way through: B is a stop on a short spur, or A is a bottleneck such as a bridge that the bus really does pass twice.
  - Without a limit, avoiding A made the new chain a median 1.7 times slower (up to 8.5 times). That added 1,922 min over all routes and up to 135 min on one, and it would also have distorted the speed calibration.
  - So a gap is only re-filled if the new chain takes at most `TRIM_MAX_SLOWDOWN` (1.25) times the gap's original fastest chain. Set it to a large value to trim every bounce that has any way around.
- **Result:** **30 bounces trimmed in 28 routes**, adding 61.4 min over all routes, at most 10.3 min on one. **175 filling bounces remain in 99 routes**, because there is no chain around them within 1.25 times the time.
- **Routes that still revisit a zone: 138 of 241.**
  - 86 of them revisit in their own stop order.
  - 52 revisit only because of the filling.
  - 131 routes still have an A→B→A bounce on the path.
- **For the optimizer,** the paths are valid walks on the graph but not always simple paths. The remaining bounces reflect the street network: the fastest way past those stops really does go back through the neighbouring zone.
- **Speed:** the 235 routes inside the box average exactly the PMUS speed by construction (on the trimmed paths), and all 241 average 7.4 km/h.

## Output formats

**`zones_tndp.json`**
- Top level: the run's settings (`max_diameter_m, coverage_m, metro_box, candidate_rule, min_pop, speed_profile, bus_speed_kmh, speed_calibration, speed_factor, network_bus_kmh, detour_max, max_link_m, trim_max_slowdown, osm_downloaded, walk_network, candidates_by`).
- `zones`: one entry per zone:
  - `id`, `kind` (`official` | `hand_placed` | `candidate`), `lat`, `lng`, `diameter_m`;
  - `street`: `{"node": OSM id of the nearer end, "edge": [OSM u, OSM v], "fraction": 0..1 from u}` and `snap_m`;
  - `population`, `mean_walk_m`, `block_rows`;
  - `stops`: stop ids, empty for candidates;
  - candidates only: `candidate: {population, blocks, diameter_m, medoid}`, describing the group of uncovered blocks that made the candidate.

**`graph_tndp.json`**
- Settings, `directed: false`, `speed_by_road_type`.
- `nodes`: `[{id, kind, lat, lng, street, population, mean_walk_m}]`.
- `edges`: `[{a, b, time_min, street_m, straight_m}]`, with `a < b`. Reinstated links also have `reinstated: true` and the `reason` they were dropped for.
- `dropped_edges`: the same fields, plus `reason` (`straight line over 3 km` or `street distance over 2x straight line`).

**`routes_existing.json`**
- Settings.
- `routes`: `[{id, short_name, long_name, agency, zones, path, expanded, trimmed, untrimmable, trim_extra_min, revisited_zones, time_min, geometry_m, stops_outside_box, segments_without_link, unreachable_segments}]`.
- Route names contain `→`, so don't print them to the Windows console.

## Map

`stops.html` (served by `serve_map.py`) has four new layers. All but the candidates start switched off.
- **TNDP candidate nodes** (gold): the tooltip shows the zone's population and mean walk, and the population of its block group.
- **TNDP zones** (dark green rings): population and mean walking distance.
- **TNDP links** (dark green lines; dashed = reinstated): the tooltip shows bus minutes, street and straight-line meters, and why a reinstated link was dropped. The lines are drawn straight, but their times follow the streets.
- **TNDP dropped links** (red dashed), with the reason.

Block tooltips also show the block's TNDP zone and its walk to that zone's nearest stop. The panel gets a "TNDP on the street network" section, with walking and straight-line coverage, the speeds, links, route expansion and trimming.

## Not done yet

- The O-D matrix.
- The coarse zoning.
- Directed travel times and stop dwell times.
- Choosing candidates by walking distance at the group level: groups are still formed by straight-line complete linkage.
