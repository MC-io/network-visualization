# Coarse zoning for the optimizer

The fine TNDP layer (`zones_tndp.json`, `graph_tndp.json`) has 1,079 zones. That is too many for NSGA-II, and too many for GNN models trained on graphs of about 20–130 nodes.

This step groups the fine zones into a coarse layer of about 100–150 zones for the optimizer. The fine layer stays as it is, for coverage and access.

| Output | Contents |
|---|---|
| `zones_coarse.json` | Coarse zones: medoid, district(s), fine zones, blocks, population, flat and Tobler access walk |
| `graph_coarse.json` | Undirected coarse graph, weighted by bus minutes between medoids |
| `routes_existing_coarse.json` | Each existing route as a sequence of coarse zones (true walks, for evaluating today's network) |
| `routes_existing_coarse_simple.json` | The same routes made simple (no coarse zone twice in a route): short detours removed, longer loops split into routes of their own |
| `routes_existing_coarse_bidir.json` | One simple route per line, from its direction with the most coarse zones, plus each line's directions and their overlap |
| `routes_existing_coarse_final.json` | **Today's network for the optimizer:** the bidirectional routes, with both directions kept for the 19 lines whose directions differ |
| `walk_links_coarse.json` | Walking between every two linked coarse zones, both ways, with slope and flat: centre to centre, and from where the people of one zone live to the other's centre |
| `fine_to_coarse.json` | Fine zone → coarse zone, and every census block → fine zone → coarse zone, with its walk times |
| `stops.html` | Four new layers (see [Map](#map)) |
| `dem.py` | Downloads the Copernicus DEM tiles and samples elevations |
| `requirements.txt` | The Python packages, including `rasterio` for the DEM |

All figures come from the run with the settings in `.env`:
- the fine layer of [street_network.md](street_network.md) (1,079 zones, peak speeds);
- `N_COARSE=125`, `N_COARSE_COMPARE=100 125 150`, `COARSE_POP_CAP=2`, `COARSE_MIN_POP=1000`, `WALK_SPEED_KMH=5`;
- `DEM=data/dem`.

## Running it

The coarse step runs at the end of `python build_stops.py` when `N_COARSE` is above 0 (it needs `STREETS`). The zoning takes about 1 s per N on top of the fine build; the Tobler times take a few seconds more.

The DEM tiles are downloaded the first time, by the build or by `python dem.py [settings.env]`.

| Setting | Default | Meaning |
|---|---|---|
| `N_COARSE` | `0` (off) | Number of coarse zones saved to the outputs and drawn on the map |
| `N_COARSE_COMPARE` | (none) | Also build and report these numbers of zones, to compare |
| `COARSE_POP_CAP` | `2` | A merge may only make a zone hold more than this × the mean population per zone when no other merge is left |
| `COARSE_MIN_POP` | `1000` | A district piece with fewer people is merged across the district boundary (see [exceptions](#district-exceptions)) |
| `WALK_SPEED_KMH` | `5` | Flat walking speed for the access times |
| `DEM` | (off) | Folder of Copernicus DEM GLO-30 tiles, git-ignored. Set it to also get Tobler walking times |
| `DIRECTION_OVERLAP_MIN` | `0.7` | Lines whose directions share less than this of their coarse zones are flagged |
| `ZONES_COARSE`, `GRAPH_COARSE`, `ROUTES_COARSE`, `ROUTES_COARSE_SIMPLE`, `ROUTES_COARSE_BIDIR`, `ROUTES_COARSE_FINAL`, `WALK_LINKS_COARSE`, `FINE_TO_COARSE` | (off) | Output paths (the walking links need `DEM`) |

## 1. Districts

A coarse zone must stay inside one district, so census and PMUS figures per district add up exactly. The only exceptions are the 6 tiny pieces [below](#district-exceptions).

**Why not district polygons.** The task asks for the INEI district polygons, but no precise copy could be downloaded by script:
- geoBoundaries has no Peru district layer.
- The public INEI-derived GeoJSON (`juaneladio/peru-geojson`, `peru_distrital_simple`, with INEI's `IDDIST` codes) is heavily simplified: 330 vertices for the 29 districts of the province.
- Tested against the census, **2,975 of the 21,931 blocks (133,316 people, 13%) fall in a different polygon than their own INEI district code**. That rules it out for exact aggregation.

**What is used instead.** Every census block in `centorids_blocks.csv` carries the INEI code of its district (`UBIGEO`; Excel dropped the leading zero, so `40104` → `040104`). These are the codes the census figures are published by, so using them makes the aggregation exact by construction. 19 districts of the province have blocks in the metro box.
- **A fine zone's district** is the one holding most of its blocks' population (then most blocks, then the lowest code).
- **Zones without blocks.** The 31 fine zones with no blocks take the district of the nearest block.
- **Blocks in another district's zone.** 124 fine zones straddle a boundary; they own 617 blocks (29,503 people) of another district. At the coarse level, each of those blocks is given instead to the fine zone **of its own district** whose stop it reaches first on foot (pedestrian network, as in the fine layer). Its extra walk is a median 212 m, at most 2,711 m.
- **The fine layer is unchanged.** `zones_tndp.json` still assigns those blocks by plain nearest stop. `fine_to_coarse.json` lists, for every block, both fine zones (TNDP and the one it counts in here).

**Checks in the code** (`coarse.build`, run for every N):
- Every block's coarse zone is in the block's own district, unless that zone absorbed an exception piece of the block's district.
- Every zone holds one district plus its exceptions' districts.
- The population of the blocks, summed by each block's own district code, equals the census total of that district.

If precise INEI district polygons become available, they could replace the majority rule for the fine zones' districts. The block codes would still decide where each block counts.

## 2. Regionalisation

**Rules.**
- **Contiguity:** only fine zones linked in `graph_tndp.json` can be merged, so every coarse zone is one connected piece of the fine graph. It never spans a river or ravine without a link: dropped links don't count, reinstated ones do.
- **Districts:** only fine zones of the same district can be merged.

The fine zones linked within each district form **26 pieces**: 12 districts are one piece each, and 7 (040107, 040112, 040116, 040123, 040124, 040126, 040128) have two pieces each.

**Method** (`coarse.regionalise`): a constrained agglomeration on bus travel time, with population as the weight.
1. **Travel time** between fine zones is the shortest bus time along the fine links (peak, minutes).
2. **Start.** Every fine zone starts as its own region. A region's **medoid** is its member fine zone with the smallest population-weighted travel time to the other members.
3. **Merge criterion.** At each step, merge the two regions that are linked, in the same district, and whose union adds the least to the total **population × travel time from each fine zone to its region's medoid** (the p-median cost). This keeps regions compact in travel time, weighting every fine zone by its people.
4. **Balance.** A merge that would make a region hold more than `COARSE_POP_CAP` (2) × the mean population per region is only taken when no other merge is left, smallest union first.
5. **Tiny pieces.** The merging stops at `N_COARSE` + the number of tiny district pieces, then merges each tiny piece across its boundary (below). The result is exactly `N_COARSE` zones.

**Deterministic.** Ties go to the pair whose medoids are closest, then the lowest ids. Coarse zones are numbered by district, then by their lowest fine zone id. Two runs in separate processes give byte-identical outputs.
- **Zones without people.** Every fine zone gets a tiny extra weight (0.001 people), so zones with no people still get a geometric medoid and are merged with their nearest neighbour first.

**Why not scikit-learn or spopt.**
- scikit-learn's `AgglomerativeClustering` with a connectivity matrix needs Euclidean features for Ward linkage, has no population weights, and isn't installed.
- spopt's SKATER and max-p work on attribute dissimilarity rather than travel time to a medoid. Max-p doesn't fix the number of regions.
- The p-median agglomeration above uses the travel times directly, with no new dependency.

**Cap value.** It was tried on a prototype at 1.5, 2 and 3:
- A cap of 1.5 balances population a little more, but stretches peripheral zones: at N=100 a fine zone ended up 88 min from its medoid.
- A cap of 3 lets central regions grow large.
- 2 is the compromise.

### District exceptions

A district piece with fewer than `COARSE_MIN_POP` (1,000) people has no same-district neighbour to grow with. Left alone it would be a coarse zone of a few dozen to a few hundred people. Each such piece is merged into the **linked coarse zone of another district whose medoid is closest in travel time**, and is listed in that zone's `exceptions`. The zone's `district` stays the host's; `districts` lists both.

| Piece (district) | Fine zones | People | Merged into coarse zone (district) |
|---|---:|---:|---|
| 040107 | 2 | 567 | 113 (040129) |
| 040126 | 3 | 163 | 40 (040104) |
| 040112 | 2 | 63 | 116 (040129) |
| 040116 | 3 | 583 | 48 (040105) |
| 040124 | 1 | 60 | 44 (040104) |
| 040123 | 1 | 250 | 89 (040117) |

These 1,686 people are the only ones in a coarse zone of another district. District figures still add up exactly when summed by block, because `fine_to_coarse.json` keeps every block's district code. The same 6 pieces are exceptions at N = 100, 125 and 150.

The 040116 piece (fine zones 615, 617 and 618) is far from its host's medoid. Zone 48 now has the largest worst-case time from a fine zone to its medoid, 51.7 min. Without the exceptions, the largest was 41.8 min.

## 3. Coarse graph

- **Node:** one per coarse zone, at its **population-weighted medoid fine zone** (its point: a real stop, or a candidate).
- **Edge:** between two coarse zones that contain linked fine zones. Its weight `time_min` is the shortest bus time between the two medoids on the fine graph, in minutes; `fine_links` counts the fine links between them.
- **Stored per coarse zone:**
  - `population`, `district` (main), `districts`, `exceptions`, `fine_zones`, `block_rows`;
  - `max_time_to_medoid_min`: the bus time from its farthest fine zone to its medoid;
  - the access walk from its blocks to their nearest stop, population-weighted: `mean_walk_m` and `mean_walk_min` (flat, 5 km/h), and `mean_walk_tobler_min` (with slope, [section 6](#6-walking-times-with-slope-tobler)).

## 4. Existing routes on the coarse graph

**`routes_existing_coarse.json`.** Each route in `routes_existing.json` becomes two sequences, with consecutive repeats collapsed:
- `zones`, from its own stops' fine zones;
- `path`, from its fine `path`. This is a valid walk on the coarse graph: every consecutive pair is a coarse edge (checked).

`non_adjacent_pairs` lists consecutive pairs of `zones` with no coarse edge, and `revisited_zones` lists the zones that appear more than once on `path`. These are the true walks, for evaluating today's network.

Each route also has `line` (its agency and short name, see [section 7](#7-directions)) and `fine_time_min`, its time on its fine path. The fine time is the closest to the route's modelled bus time.

### Simple routes

**`routes_existing_coarse_simple.json`** makes every route simple, so no route visits a coarse zone twice. Starting from the true coarse `path` (`coarse.simplify_route`):
1. **Short detours are removed.** A zone that comes back with **at most 2 zones in between** (A, B, A or A, B, C, A) is a detour: the zones in between and the repeat are dropped. Removing one can expose another (an out-and-back spur folds up one step at a time), so this repeats until none is left.
2. **Longer loops are split off, not deleted.** At the first zone X that comes back after more than 2 zones, the loop X … X becomes a route of its own, and the route carries on from X without it (its short detours removed again).
3. **Closed routes are split.** Any route that starts and ends in the same zone (a split-off loop, or a circular route such as Simon Bolivar) is split in two at its zone **farthest in travel time** from that zone (bus time between medoids on the fine graph).
4. **Single zones are dropped.** A piece left with one zone has no links, so it is dropped.

Consecutive pieces meet at a zone, so no link is lost except in the short detours.

The file has `routes`, one per simple route: `{id, route, line, short_name, long_name, kind ("main" or "loop"), path, time_min}`. The ids are the original id, or `<id>-1`, `<id>-2`, … when a route is split. `originals` has one entry per original route: `{id, line, short_name, zones_before, time_before_min, pieces, detours_removed, time_kept_min, share_kept, fine_time_min, share_of_fine_time, too_short}`.

Results at N = 125:

| | |
|---|---|
| Routes | 241 before, **245 after** |
| Changed | 162 routes; 244 short detours removed |
| Split | 3 routes, into 6 loop pieces |
| Simple route length (coarse zones) | min 3, median 12, max 23 |
| Routes shorter than 2 zones | **0** |
| Time kept vs the true coarse walk | **83.9% in total**; per route median 87.2%, min 49.0%; **98 of 241** keep ≥ 90% |
| Time kept vs the route's fine-level time | **102.3% in total**; per route median 103.0%; **176 of 241** keep ≥ 90% |

**Splits.**
- **Simon Bolivar (both directions)** start and end in coarse zone 116. Each is split into two pieces at its farthest zone: 9 and 11 zones, 110 and 117 min.
  - Both directions give the same two pieces, because they run the same loop the other way.
  - They keep 49% and 71% of their true coarse walk, but 144% and 164% of their fine-level time. Their true walks are full of short detours.
- **3 de octubre: A** keeps a main route of 14 zones and two loop pieces of 3 zones.

**The ≥ 90% target is met against the fine-level time, not against the true coarse walk.** The true coarse walks total 1.22 times the routes' fine-level time (38,874 against 31,878 min). The excess is the **347 A→B→A bounces**: on the coarse graph each one costs a return trip between two zone centres (median coarse edge 14 min), while the bus just drives along the avenue between the two zones. Removing the bounces takes that excess out. So "time kept vs the true walk" mostly measures removed zig-zags, not lost service.

Variants of the detour rule don't change this. Removing only 1-zone detours, or not repeating the removal, keeps at most 85.4% of the true walk in total and 106 routes at ≥ 90%.

The routes keeping least of their fine-level time do lose real route: P (50%), Gráficos and Gráficos: A (54%), 7A: Villa Ecológica (55%) and Tahuaycani (58%). Each removes 1 to 4 detours that cut out part of the route, such as an out-and-back spur.

## 5. Report per N_COARSE

With the tiny-piece exceptions merged:

| | N = 100 | **N = 125** | N = 150 |
|---|---:|---:|---:|
| Coarse zones | 100 | **125** | 150 |
| Population min / p10 / median / max | 1,394 / 4,917 / 9,536 / 19,977 | **1,394 / 3,813 / 7,420 / 16,238** | 1,394 / 3,439 / 6,536 / 13,517 |
| Population coefficient of variation | 0.44 | **0.44** | 0.39 |
| Zones under 1,000 people | 0 | **0** | 0 |
| District exceptions | 6 | **6** | 6 |
| Worst time fine zone → medoid, median / p90 / max (min) | 11.4 / 22.5 / 55.4 | **9.8 / 20.0 / 51.7** | 8.5 / 18.1 / 51.7 |
| Edges | 230 | **293** | 352 |
| Degree min / median / max | 1 / 5 / 9 | **1 / 5 / 10** | 1 / 5 / 9 |
| Connected components | 1 | **1** | 1 |
| Edge time median / max (min) | 15.8 / 71.2 | **14.2 / 71.2** | 13.0 / 65.8 |
| Route length in coarse zones (path): min / p10 / median / p90 / max | 4 / 7 / 13 / 19 / 32 | **5 / 8 / 14 / 20 / 29** | 6 / 9 / 15 / 22 / 30 |
| Routes under 2 coarse zones (true walks) | 0 | **0** | 0 |
| Non-adjacent consecutive pairs (own stops) | 53 in 48 routes | **48 in 44 routes** | 52 in 45 routes |
| Routes revisiting a coarse zone (true walks) | 162 | **162** | 165 |

**Coarse zones per district** (by main district; the smallest is now 040106, a whole district of 1,394 people):

| District | Population | N = 100 | N = 125 | N = 150 |
|---|---:|---:|---:|---:|
| 040101 | 55,167 | 5 | 6 | 8 |
| 040102 | 85,757 | 7 | 8 | 11 |
| 040103 | 91,187 | 8 | 9 | 12 |
| 040104 | 196,909 | 19 | 25 | 31 |
| 040105 | 12,905 | 1 | 2 | 2 |
| 040106 | 1,394 | 1 | 1 | 1 |
| 040107 | 49,454 | 5 | 6 | 7 |
| 040109 | 62,051 | 6 | 8 | 9 |
| 040110 | 60,361 | 5 | 7 | 8 |
| 040111 | 4,253 | 1 | 1 | 1 |
| 040112 | 131,073 | 12 | 13 | 17 |
| 040116 | 4,368 | 1 | 1 | 1 |
| 040117 | 23,913 | 3 | 3 | 4 |
| 040122 | 75,145 | 9 | 10 | 11 |
| 040123 | 16,065 | 1 | 2 | 2 |
| 040124 | 13,773 | 2 | 3 | 3 |
| 040126 | 25,247 | 3 | 3 | 4 |
| 040128 | 31,794 | 4 | 5 | 6 |
| 040129 | 81,476 | 7 | 12 | 12 |

### Findings

- **No more tiny zones.** The 6 district fragments of 60 to 583 people are now exceptions merged across a boundary. The smallest zone is a whole district (040106, 1,394 people).
- **The worst fine zone is in host zone 48 (51.7 min at N = 125 and 150, 55.4 min at N = 100).** It absorbed the far-off 040116 piece, which was the nearest linked option.
- **District boundaries cause most route revisits.** About two thirds of the routes revisit a coarse zone on their true path. In the earlier run without exceptions, 291 of the 380 A→B→A bounces at N = 125 crossed a district boundary. District boundaries often run along the avenues the buses use, so a route along one keeps switching between the coarse zones on either side. `routes_existing_coarse_simple.json` removes these bounces for the optimizer (see [Simple routes](#simple-routes)).
- **Non-adjacent pairs** (about 50 per N) come from the fine layer: a route's consecutive stops sit in fine zones with no link between them. The `path` sequences have none.

### Recommendation: N_COARSE = 125

- **It is inside the GNN training range** (about 20–130 nodes) with some margin. 150 is outside it.
- **It is more compact than 100.** The worst fine zone is a median 9.8 min from its medoid, against 11.4 min at 100, and zone population is median 7,420 with max 16,238 (19,977 at 100). Balance is the same (coefficient of variation 0.44).
- **Routes stay meaningful.** They have a median of 14 coarse zones (p10 8) as true walks and 12 as simple routes, and no simple route is shorter than 3 zones.
- **The graph is well connected:** 293 edges, median degree 5, one component.

## 6. Walking times with slope (Tobler)

**Elevation.** `dem.py` downloads the **Copernicus DEM GLO-30** tiles covering the metro box (plus 0.01°):
- They come from the public AWS bucket `copernicus-dem-30m`, with no key, into `DEM` (`data/dem/`, git-ignored).
- The study area needs one tile, `Copernicus_DSM_COG_10_S17_00_W072_00_DEM` (lat −17…−16, lon −72…−71, 40 MB).
- Every walk-network node gets an elevation by bilinear interpolation (read with `rasterio`). As a check, the Plaza de Armas comes out at 2,339 m.

**Speeds** (`streets.StreetGraph.set_tobler`):
- Each walk segment's slope is s = (elevation at its end − elevation at its start) / length.
- **Tobler's hiking function** gives v = 6 · exp(−3.5 · |s + 0.05|) km/h: 5.04 km/h on the flat, fastest (6 km/h) on a gentle 5% descent, 3.55 km/h up a 10% slope.
- Both directions are kept (start→end with s, end→start with −s), so the walk graph is directed.
- The straight legs between a block or stop and its path are walked at the flat Tobler speed (5.04 km/h), since no slope is known there.

**Access time.** For each block, the fastest walk **to any stop of its own coarse zone**, block to stop (uphill and downhill as they are), on the pedestrian network. This uses one reversed multi-source Dijkstra per coarse zone (`tobler_to_nearest`).
- **The flat time** is the block's walk to its nearest stop at 5 km/h. That stop is always in the block's coarse zone, so both times have the same set of stops to choose from.
- **The walk back** (the walk at the end of a trip) is the fastest walk **from any stop of the block's coarse zone to the block**, with uphill and downhill swapped. It uses the same search on the graph itself instead of the reversed one (`tobler_to_nearest(..., from_sources=True)`). It may end at a different stop than the walk to the stop. A block below its stop walks downhill to the stop and uphill back, so an optimizer should use the walk to the stop at a trip's origin and the walk back at its destination. The flat time is the same both ways.
- **Per coarse zone,** the population-weighted means are `mean_walk_min` (flat), `mean_walk_tobler_min` (to the stop) and `mean_walk_tobler_from_stop_min` (back from the stop).
- **Per block,** `fine_to_coarse.json` stores the flat and Tobler times in `blocks`, and in separate lists, in the same order, `block_population` and `block_tobler_from_stop_min`. They are separate so that the 7 `blocks` columns, which `od/build_od.py` unpacks, stay as they were.

**Results at N = 125:**
- **Mean access time:** 2.64 min flat, **2.80 min** with slope (+6%).
- **Per block,** the median change is +0.1 min, the 90th percentile +1.25 min and the 99th +5.8 min. 34% of blocks are faster with slope (downhill to their stop, or Tobler's flat 5.04 km/h against 5).
- **Per coarse zone,** median 2.4 → 2.5 min, 90th percentile 3.7 → 4.2 min.
- **Walk back from the stop:** mean **2.83 min** (to the stop: 2.80). Per block, back minus to has a median of 0.0 min, a 10th percentile of −0.5, a 90th of +0.58, a 1st of −1.44 and a 99th of +1.89 min. The walk back is more than 1 min slower for 3.4% of people and more than 1 min faster for 2.4%. Per coarse zone, the difference runs from −1.93 min (zone 111, uphill to its stop) to +1.27 min (zone 110), median +0.02.

**Flat vs Tobler access time per district** (population-weighted, minutes):

| District | People | Flat median | Flat p90 | Tobler median | Tobler p90 |
|---|---:|---:|---:|---:|---:|
| 040101 | 55,167 | 2.3 | 4.1 | 2.2 | 4.3 |
| 040102 | 85,757 | 2.0 | 3.8 | 2.1 | 4.2 |
| 040103 | 91,187 | 2.2 | 3.9 | 2.2 | 4.4 |
| 040104 | 196,909 | 2.4 | 4.3 | 2.4 | 4.5 |
| 040105 | 12,905 | 2.0 | 6.0 | 2.1 | 6.2 |
| 040106 | 1,394 | 6.4 | 9.5 | 7.2 | 11.2 |
| 040107 | 49,454 | 2.1 | 3.8 | 2.2 | 4.5 |
| 040109 | 62,051 | 2.1 | 3.8 | 2.1 | 4.5 |
| 040110 | 60,361 | 1.9 | 3.6 | 2.0 | 3.9 |
| 040111 | 4,253 | 3.6 | 14.4 | 3.7 | 15.3 |
| 040112 | 131,073 | 1.9 | 3.5 | 2.0 | 4.1 |
| 040116 | 4,368 | 2.7 | 5.4 | 3.2 | 6.9 |
| 040117 | 23,913 | 2.4 | 5.7 | 2.8 | 6.2 |
| 040122 | 75,145 | 2.2 | 3.9 | 2.3 | 4.2 |
| 040123 | 16,065 | 2.2 | 4.7 | 2.4 | 5.7 |
| 040124 | 13,773 | 2.5 | 4.8 | 2.6 | 5.8 |
| 040126 | 25,247 | 2.3 | 4.6 | 2.2 | 4.6 |
| 040128 | 31,794 | 3.2 | 16.2 | 3.3 | 18.0 |
| 040129 | 81,476 | 2.1 | 3.7 | 2.1 | 3.8 |

Slope changes medians little; it mostly lengthens the long walks (90th percentiles). The 90th percentile grows most in 040116, 040106, 040123, 040124, 040107, 040109 and 040112, and barely changes in 040101, 040126 and 040129.

**The 10 coarse zones where slope adds the most** (population-weighted mean access time, minutes):

| Coarse zone | District | People | Flat | Tobler | Added |
|---:|---|---:|---:|---:|---:|
| 111 | 040128 | 6,682 | 12.1 | 13.9 | +1.8 |
| 81 | 040112 | 6,289 | 2.8 | 3.8 | +1.0 |
| 78 | 040112 | 9,123 | 3.0 | 3.8 | +0.8 |
| 54 | 040107 | 3,043 | 8.9 | 9.7 | +0.8 |
| 53 | 040107 | 9,607 | 2.3 | 3.1 | +0.7 |
| 103 | 040124 | 5,095 | 3.5 | 4.2 | +0.7 |
| 62 | 040109 | 4,335 | 2.6 | 3.3 | +0.7 |
| 50 | 040106 | 1,394 | 6.7 | 7.4 | +0.7 |
| 61 | 040109 | 5,927 | 2.5 | 3.2 | +0.7 |
| 88 | 040117 | 7,257 | 2.2 | 2.8 | +0.6 |

**Caveats.**
- **GLO-30 is a surface model (DSM).** It includes buildings and trees, so elevations along streets mix in rooftops, and short segments get noisy slopes: the walk segments' median |slope| is 4.2%, p90 12.5%. In the historic centre (within 1 km of the Plaza de Armas), the ground changes by at most about 40 m over 1 km, yet its segments still show a median |slope| of 3.2%, partly building noise. The noise doesn't seem to bias the result: in district 040101 the Tobler and flat medians are within 0.1 min (2.2 against 2.3), because small slopes partly cancel, downhill legs are faster, and Tobler's flat speed is slightly above 5 km/h. A bare-earth model (such as FABDEM) would be cleaner.
- **The slope is end to end.** A segment's slope uses only its two end nodes, so a long simplified segment that goes up and down averages its hills away.

## 7. Directions

**Lines.** The 241 route entries are **one per direction**. Grouped by agency and short name, they form **126 lines**:
- 105 lines have 2 directions;
- 17 have only 1;
- 2 have 3 entries: San Miguel, and A (C6 - Unión Grau);
- 2 have 4 entries: S: Terminal Terrestre and Los Canarios. The extra entries are variants.
- The short name alone isn't enough: five agencies have a line called "A" and three a line called "C".

**Overlap.** For each line, the overlap of its directions is the Jaccard index of their coarse zone sets (shared zones / all zones) on the true walks. For lines with more than 2 entries, it is the smallest pairwise overlap.
- Two-direction lines: min 29%, p10 64%, **median 91%**, max 100%.

**`routes_existing_coarse_bidir.json`** has one bidirectional route per line:
- It is built from the direction with the most distinct coarse zones (then the longer path, then the first entry), simplified as in [Simple routes](#simple-routes).
- `lines` lists every line: `{line, short_name, directions, overlap, chosen}`. `routes` and `originals` are as in the simple file.
- **Results:** 126 lines give **129 routes** (2 lines split, into 4 loop pieces); none is shorter than 2 zones. Time kept vs the fine-level time of the chosen direction is 102.0% in total, and 93 of 126 keep ≥ 90%.

**19 lines have directions that overlap under 70%**, and may need both directions kept:

| Line | Entries | Overlap |
|---|---:|---:|
| B: Pachacutec | 2 | 29% |
| 9 | 2 | 30% |
| A (C6 - Unión Grau) | 3 | 33% |
| A: Pachacutec | 2 | 38% |
| D | 2 | 43% |
| C (C4 - Unión Aqp) | 2 | 46% |
| 38 | 2 | 47% |
| S: Terminal Terrestre | 4 | 50% |
| Los Canarios | 4 | 53% |
| Monterrey - Corbacho | 2 | 53% |
| P: San José | 2 | 55% |
| C (C2 - Cono Norte) | 2 | 57% |
| 02 | 2 | 59% |
| P | 2 | 63% |
| 3 de octubre: A | 2 | 65% |
| 3 de octubre: B | 2 | 67% |
| Peruarbo | 2 | 67% |
| A (C5 - EtraBus) | 2 | 67% |
| Miguel Grau | 2 | 67% |

For these, the bidirectional route serves only part of what the other direction covers, so the final routes keep both directions.

### Routes for today's network

**Today's network is evaluated with the simplified routes, not the true coarse walks.**
- The true coarse walks overstate route time by **1.22×** against the routes' fine-level time (38,874 against 31,878 min over all 241 directions).
- The excess is the 347 A→B→A bounces. On the coarse graph each one is a return trip between two zone centres, while the bus just drives along the avenue between the two zones (see [Simple routes](#simple-routes)).
- Simplified, the routes come within a few percent of their fine-level time in total.

**`routes_existing_coarse_final.json`** is the set to use:
- one simple route per line, taken from the bidirectional routes;
- except the **19 lines whose directions overlap under 70%**, which keep every direction (43 directions, including the 3- and 4-entry lines A (C6 - Unión Grau), S: Terminal Terrestre and Los Canarios), each simplified.

The file has the same `routes` and `originals` as the simple file, plus `lines_with_both_directions`.

| | |
|---|---|
| Directions used | 150 (107 lines with one route + 43 directions of the 19 lines) |
| Routes after simplifying | **153** (3 de octubre: A splits into 3, Simon Bolivar into 2) |
| Route length (coarse zones) | min 3, median 12, max 23 |
| Route time vs fine-level time, total | **102.5%** |
| Route time vs fine-level time, per direction | min 49.9%, p10 76.3%, median 103.3%, max 174.2%; **111 of 150** keep ≥ 90% |

Some routes keep more than 100% of their fine-level time. That is because coarse edge times run medoid to medoid, which overstates even a straight pass through a large zone.

**11 directions keep under 70% of their fine-level time.** Removing their short detours cuts out real route, typically an out-and-back spur folded up by the detour rule:

| Route | Id | Fine time kept | Detours removed |
|---|---|---:|---:|
| P | 21427590 | 49.9% | 4 |
| Gráficos: A | 17518939 | 54.1% | 1 |
| Gráficos | 17664646 | 54.1% | 1 |
| 7A: Villa Ecológica | 17608042 | 54.7% | 2 |
| B | 17636304 | 58.1% | 1 |
| Tahuaycani | 17688057 | 62.0% | 2 |
| Sachaca - 7 de Junio | 17658187 | 64.0% | 1 |
| Alto Selva Alegre: A | 17664775 | 64.0% | 1 |
| B: Alto Libertad | 17678105 | 64.8% | 2 |
| A: Alto Libertad | 17687970 | 65.5% | 2 |
| D | 17633924 | 66.7% | 1 |

For these, the coarse route doesn't reach the end of the spur. If their service there matters, use the true walk from `routes_existing_coarse.json`.

## 8. Walking links between coarse zones

**`walk_links_coarse.json`** has, for every pair of linked coarse zones (293 pairs, both directions: **586 links**), the walk from one centre to the other (the medoid fine zone's point, placed on the walk network):
- **`minutes_tobler`:** the fastest walk with slope (directed Tobler times, as in [section 6](#6-walking-times-with-slope-tobler)). It differs by direction.
- **`distance_m`:** the shortest walking distance.
- **`minutes_flat`:** that distance at 5 km/h.

The times are **not capped**; the optimizer decides which walking legs are allowed. The links are computed with `StreetGraph.tobler_between`.

**Distribution:**

| | min | p10 | median | p90 | max |
|---|---:|---:|---:|---:|---:|
| Tobler (min) | 5.8 | 12.0 | 21.3 | 41.3 | 154.6 |
| Flat, 5 km/h (min) | 6.0 | 11.8 | 19.9 | 39.2 | 141.5 |

- Walking distance is a median 1,660 m, at most 11,792 m. **131 of the 586 links** take 15 min or less with slope.
- Tobler / flat per link: median 1.04, p90 1.16, max 1.74.

**The 10 most asymmetric pairs** (largest difference between the two directions; the slower direction is the uphill one, and the rise is between the two centres):

| Slower direction | Slower (min) | Faster, back (min) | Rise (m) | Districts |
|---|---:|---:|---:|---|
| 104 → 44 | 132.5 | 109.3 | +284 | 040124 / 040104 |
| 104 → 89 | 154.6 | 131.5 | +295 | 040124 / 040117 |
| 104 → 100 | 145.0 | 127.2 | +226 | 040124 / 040123 |
| 15 → 14 | 53.2 | 39.4 | +229 | 040103 |
| 104 → 102 | 110.2 | 98.6 | +137 | 040124 |
| 23 → 33 | 44.4 | 34.0 | +138 | 040104 |
| 42 → 37 | 50.8 | 41.4 | +115 | 040104 |
| 42 → 25 | 75.9 | 67.1 | +110 | 040104 |
| 47 → 109 | 37.5 | 28.9 | +113 | 040104 / 040128 |
| 83 → 78 | 35.6 | 27.2 | +132 | 040112 / 040112 |

Coarse zone 104 (district 040124) is in 4 of the top 5: a large peripheral zone whose links to its neighbours are long walks of over 100 min. In the table's walks under an hour, the uphill direction takes 23–35% longer than the way back; over all links under an hour, the largest ratio is 1.41.

### From where people live

Centre to centre understates how far people actually live from the neighbouring zone's stop. So every link A → B also has, for the **blocks of A** (where A's people live), the walk to **B's centre** (its stop):
- **The walk.** Straight from the block to its nearest path, along the walk network, to B's centre. The straight leg is at Tobler's flat speed (`StreetGraph.walk_times_to`: one search per coarse zone centre, on the reversed Tobler graph and on the length graph).
- **`blocks_minutes_tobler`:** the population-weighted mean Tobler time.
- **`blocks_minutes_flat`:** the population-weighted mean walking distance at 5 km/h.
- **`blocks_share_within_10_min`, `blocks_share_within_15_min`:** the share of A's population within 10 and 15 Tobler minutes of B's centre.

These fields sit next to the centre-to-centre ones. As a check, the same computation from A's centre instead of its blocks reproduces the centre-to-centre times (largest difference 0.005 min, from rounding).

| Minutes, over the 586 links | min | p10 | median | p90 | max |
|---|---:|---:|---:|---:|---:|
| Centre to centre (Tobler) | 5.8 | 12.0 | 21.3 | 41.3 | 154.6 |
| Blocks of A to centre of B (Tobler) | 6.4 | 14.3 | 22.9 | 43.1 | 150.6 |
| Blocks of A to centre of B (flat) | 7.0 | 13.8 | 22.1 | 41.4 | 141.8 |

- **Blocks are a little farther than centres.** From where people live, the walk is a median 1.08 times the centre-to-centre time. It is shorter on 152 of the 586 links: there, A's people live on average closer to B's centre than A's own centre is.
- **188 of the 586 links have at least 25% of A's population within 15 min of B's centre;** 29 have that within 10 min. The share within 15 min is a median 7.4%, p75 32%, p90 59%, and some of A's population is within 15 min on 394 links.

## Output formats

**`zones_coarse.json`**
- Settings (fine-layer settings plus `n_coarse, coarse_pop_cap, coarse_min_pop, walk_speed_kmh, tobler, districts, method`).
- `zones: [{id, lat, lng, medoid, district, districts, exceptions, fine_zones, population, block_rows, max_time_to_medoid_min, mean_walk_m, mean_walk_min, mean_walk_tobler_min, mean_walk_tobler_from_stop_min}]`.
  - `medoid` is a fine zone id; `lat`, `lng` are its point.
  - `exceptions: [{coarse_zone, fine_zones, district, population}]` lists the tiny pieces it absorbed.

**`graph_coarse.json`**
- Settings, `directed: false`.
- `nodes: [{id, lat, lng, medoid, district, districts, population, mean_walk_min, mean_walk_tobler_min}]`.
- `edges: [{a, b, time_min, fine_links}]`, with `a < b`.

**`routes_existing_coarse.json`**
- Settings.
- `routes: [{id, line, short_name, long_name, zones, path, non_adjacent_pairs, fine_time_min, revisited_zones}]`.

**`routes_existing_coarse_simple.json`**
- Settings, `rule`.
- `routes: [{id, route, line, short_name, long_name, kind, path, time_min}]`.
- `originals: [{id, line, short_name, zones_before, time_before_min, pieces, detours_removed, time_kept_min, share_kept, fine_time_min, share_of_fine_time, too_short}]`.

**`routes_existing_coarse_bidir.json`**
- Settings, `rule`.
- `lines: [{line, short_name, directions, overlap, chosen}]`.
- `routes` and `originals` as in the simple file.

**`routes_existing_coarse_final.json`**
- Settings, `rule`, `lines_with_both_directions`.
- `routes` and `originals` as in the simple file.

**`walk_links_coarse.json`**
- Settings, `walk`.
- `links: [{from, to, minutes_tobler, minutes_flat, distance_m, blocks_minutes_tobler, blocks_minutes_flat, blocks_share_within_10_min, blocks_share_within_15_min}]`, both directions of every coarse edge. The `blocks_*` fields are from the blocks of `from` to the centre of `to`.

**`fine_to_coarse.json`**
- Settings.
- `fine_to_coarse`: the coarse zone of each fine zone, indexed by fine zone id.
- `fine_district`: the district of each fine zone.
- `blocks`: `[CSV row, district, TNDP fine zone, fine zone it counts in here, coarse zone, flat walk min, Tobler walk min]` for every block. The Tobler time is the walk to the stop.
- `block_population` and `block_tobler_from_stop_min`: per block, in the order of `blocks`, the census population and the Tobler walk back from the stop.

## Map

`stops.html` has four new layers, all off at first:
- **Coarse zones: blocks coloured by coarse zone.** Neighbouring coarse zones always get different colours (greedy colouring of the coarse graph).
- **Coarse graph edges** (black): straight lines between medoids. The tooltip shows bus minutes and the number of fine links.
- **Coarse zone medoids** (squares): district, population, number of fine zones, mean walk, and the farthest fine zone's time.
- **Access walk: minutes slope adds.** Every block, coloured by Tobler − flat minutes: blue faster than flat; grey within ±0.5; orange, red and dark red for +0.5, +1, +2 and +5 min. The tooltip shows both times.

The panel shows a "Coarse zones" line.

## Assumptions and limits

- **Districts come from the census blocks' INEI codes,** not from polygons (see [Districts](#1-districts)). 6 tiny pieces are documented exceptions.
- **Walking.** The flat walking speed is 5 km/h. The Tobler times use the GLO-30 surface model with slope from segment ends (see the caveats above).
- **Travel times are peak bus times on the fine graph.** The zoning depends on the speed profile only through relative times, so a different profile scales every time but builds the same zones.
- **Edge weights are medoid to medoid.** They understate trips between the far ends of two large peripheral zones (up to 51.7 min from a fine zone to its medoid).
- **Simple routes.** Removing short detours drops their zones from the route, which is real route lost when a detour is an out-and-back spur. Longer loops and circular routes are kept as split routes.
- **Bidirectional routes** keep one direction per line. 19 lines have directions that differ a lot (under 70% overlap).
- **Walking links** end at the other zone's centre (its medoid stop), not at its nearest stop. A walk to another stop of the neighbouring zone could be shorter.
- **Today's network** is evaluated with the simplified routes (`routes_existing_coarse_final.json`). 11 directions lose more than 30% of their fine-level time there.
