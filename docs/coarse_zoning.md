# Coarse zoning for the optimizer

The fine TNDP layer (`zones_tndp.json`, `graph_tndp.json`) has 1,079 zones. That is too many for NSGA-II, and too many for GNN models trained on graphs of about 20–130 nodes.

This step groups the fine zones into a coarse layer of about 100–150 zones for the optimizer. The fine layer stays as it is, for coverage and access.

| Output | Contents |
|---|---|
| `zones_coarse.json` | Coarse zones: medoid, district, fine zones, blocks, population, access walk |
| `graph_coarse.json` | Undirected coarse graph, weighted by bus minutes between medoids |
| `routes_existing_coarse.json` | Each existing route as a sequence of coarse zones |
| `fine_to_coarse.json` | Fine zone → coarse zone, and every census block → fine zone → coarse zone |
| `stops.html` | Three new layers (see [Map](#map)) |

All figures come from the run with the settings in `.env`: the fine layer of [street_network.md](street_network.md) (1,079 zones, peak speeds), `N_COARSE=125`, `N_COARSE_COMPARE=100 125 150`, `COARSE_POP_CAP=2` and `WALK_SPEED_KMH=5`.

## Running it

The coarse step runs at the end of `python build_stops.py` when `N_COARSE` is above 0 (it needs `STREETS`). It takes about 1 s per N on top of the fine build.

| Setting | Default | Meaning |
|---|---|---|
| `N_COARSE` | `0` (off) | Number of coarse zones saved to the outputs and drawn on the map |
| `N_COARSE_COMPARE` | (none) | Also build and report these numbers of zones, to compare |
| `COARSE_POP_CAP` | `2` | A merge may only make a zone hold more than this × the mean population per zone when no other merge is left |
| `WALK_SPEED_KMH` | `5` | Walking speed that turns access walks into minutes |
| `ZONES_COARSE`, `GRAPH_COARSE`, `ROUTES_COARSE`, `FINE_TO_COARSE` | (off) | Output paths |

## 1. Districts

A coarse zone must stay inside one district, so census and PMUS figures per district add up exactly.

**Why not district polygons.** The task asks for the INEI district polygons, but no precise copy could be downloaded by script:
- geoBoundaries has no Peru district layer.
- The public INEI-derived GeoJSON (`juaneladio/peru-geojson`, `peru_distrital_simple`, with INEI's `IDDIST` codes) is heavily simplified: 330 vertices for the 29 districts of the province.
- Tested against the census, **2,975 of the 21,931 blocks (133,316 people, 13%) fall in a different polygon than their own INEI district code**. That rules it out for exact aggregation.

**What is used instead.** Every census block in `centorids_blocks.csv` carries the INEI code of its district (`UBIGEO`; Excel dropped the leading zero, so `40104` → `040104`). These are the codes the census figures are published by, so using them makes the aggregation exact by construction. 19 districts of the province have blocks in the metro box.
- **A fine zone's district** is the one holding most of its blocks' population (then most blocks, then the lowest code).
- **Zones without blocks.** The 31 fine zones with no blocks take the district of the nearest block.
- **Blocks in another district's zone.** 124 fine zones straddle a boundary; they own 617 blocks (29,503 people) of another district. At the coarse level, each of those blocks is given instead to the fine zone **of its own district** whose stop it reaches first on foot (pedestrian network, as in the fine layer). Its extra walk is a median 212 m, at most 2,711 m.
- **The fine layer is unchanged.** `zones_tndp.json` still assigns those blocks by plain nearest stop. `fine_to_coarse.json` lists, for every block, both fine zones (TNDP and the one it counts in here).

Every block's coarse zone is checked to be in the block's own district. The coarse populations per district equal the census totals per district.

If precise INEI district polygons become available, they could replace the majority rule for the fine zones' districts. The block codes would still decide where each block counts.

## 2. Regionalisation

**Rules.**
- **Contiguity:** only fine zones linked in `graph_tndp.json` can be merged, so every coarse zone is one connected piece of the fine graph. It never spans a river or ravine without a link: dropped links don't count, reinstated ones do.
- **Districts:** only fine zones of the same district can be merged.

The fine zones linked within each district form **26 pieces**, so at least 26 coarse zones are needed. 12 districts are one piece each, and 7 (040107, 040112, 040116, 040123, 040124, 040126, 040128) have two pieces each.

**Method** (`coarse.regionalise`): a constrained agglomeration on bus travel time, with population as the weight.
1. **Travel time** between fine zones is the shortest bus time along the fine links (peak, minutes).
2. **Start.** Every fine zone starts as its own region. A region's **medoid** is its member fine zone with the smallest population-weighted travel time to the other members.
3. **Merge criterion.** At each step, merge the two regions that are linked, in the same district, and whose union adds the least to the total **population × travel time from each fine zone to its region's medoid** (the p-median cost). This keeps regions compact in travel time, weighting every fine zone by its people.
4. **Balance.** A merge that would make a region hold more than `COARSE_POP_CAP` (2) × the mean population per region is only taken when no other merge is left, smallest union first.
5. **Stop** at `N_COARSE` regions.

**Deterministic.** Ties go to the pair whose medoids are closest, then the lowest ids. Coarse zones are numbered by district, then by their lowest fine zone id. Two runs give byte-identical outputs.
- **Zones without people.** Every fine zone gets a tiny extra weight (0.001 people), so zones with no people still get a geometric medoid and are merged with their nearest neighbour first.

**Why not scikit-learn or spopt.**
- scikit-learn's `AgglomerativeClustering` with a connectivity matrix needs Euclidean features for Ward linkage, has no population weights, and isn't installed.
- spopt's SKATER and max-p work on attribute dissimilarity rather than travel time to a medoid. Max-p doesn't fix the number of regions.
- The p-median agglomeration above uses the travel times directly, with no new dependency.

**Cap value.** It was tried on a prototype at 1.5, 2 and 3:
- A cap of 1.5 balances population a little more, but stretches peripheral zones: at N=100 a fine zone ended up 88 min from its medoid.
- A cap of 3 lets central regions grow large.
- 2 is the compromise.

## 3. Coarse graph

- **Node:** one per coarse zone, at its **population-weighted medoid fine zone** (its point: a real stop, or a candidate).
- **Edge:** between two coarse zones that contain linked fine zones. Its weight `time_min` is the shortest bus time between the two medoids on the fine graph, in minutes; `fine_links` counts the fine links between them.
- **Stored per coarse zone:**
  - `population`, `district`, `fine_zones`, `block_rows`;
  - `mean_walk_m` and `mean_walk_min`: the population-weighted mean walk from its blocks to their nearest stop, at 5 km/h. This is for the access term;
  - `max_time_to_medoid_min`: the bus time from its farthest fine zone to its medoid.

The walk is the fine-level walk, or for moved blocks the walk to their own district's stop.

## 4. Existing routes on the coarse graph

Each route in `routes_existing.json` becomes two sequences, with consecutive repeats collapsed:
- `zones`, from its own stops' fine zones;
- `path`, from its fine `path`. This is a valid walk on the coarse graph: every consecutive pair is a coarse edge (checked).

`non_adjacent_pairs` lists consecutive pairs of `zones` with no coarse edge, and `revisited_zones` lists the zones that appear more than once on `path`.

## 5. Report per N_COARSE

| | N = 100 | **N = 125** | N = 150 |
|---|---:|---:|---:|
| Coarse zones | 100 | **125** | 150 |
| Population min / p10 / median / max | 60 / 3,279 / 10,355 / 20,441 | **60 / 3,414 / 7,837 / 16,238** | 60 / 2,994 / 6,804 / 13,517 |
| Population coefficient of variation | 0.51 | **0.50** | 0.45 |
| Zones under 1,000 people | 6 | **6** | 6 |
| Worst time fine zone → medoid, median / p90 / max (min) | 11.6 / 21.6 / 41.8 | **9.8 / 20.3 / 41.8** | 8.4 / 18.4 / 41.8 |
| Edges | 223 | **287** | 350 |
| Degree min / median / max | 1 / 4 / 8 | **1 / 5 / 10** | 1 / 5 / 9 |
| Connected components | 1 | **1** | 1 |
| Edge time median / max (min) | 16.4 / 65.9 | **14.5 / 65.8** | 13.4 / 65.8 |
| Route length in coarse zones (path): min / p10 / median / p90 / max | 4 / 7 / 13 / 19 / 32 | **5 / 8 / 14 / 21 / 32** | 6 / 9 / 15 / 22 / 34 |
| Routes under 2 coarse zones | 0 | **0** | 0 |
| Non-adjacent consecutive pairs (own stops) | 51 in 45 routes | **55 in 48 routes** | 60 in 51 routes |
| Routes revisiting a coarse zone (path) | 161 | **169** | 167 |

**Coarse zones per district:**

| District | Population | N = 100 | N = 125 | N = 150 |
|---|---:|---:|---:|---:|
| 040101 | 55,167 | 5 | 6 | 8 |
| 040102 | 85,757 | 7 | 8 | 11 |
| 040103 | 91,187 | 7 | 9 | 10 |
| 040104 | 196,909 | 18 | 24 | 28 |
| 040105 | 12,905 | 1 | 2 | 2 |
| 040106 | 1,394 | 1 | 1 | 1 |
| 040107 | 49,454 | 5 | 7 | 8 |
| 040109 | 62,051 | 6 | 8 | 9 |
| 040110 | 60,361 | 5 | 6 | 8 |
| 040111 | 4,253 | 1 | 1 | 1 |
| 040112 | 131,073 | 12 | 13 | 17 |
| 040116 | 4,368 | 2 | 2 | 2 |
| 040117 | 23,913 | 3 | 3 | 4 |
| 040122 | 75,145 | 8 | 10 | 11 |
| 040123 | 16,065 | 2 | 3 | 3 |
| 040124 | 13,773 | 3 | 4 | 4 |
| 040126 | 25,247 | 4 | 4 | 5 |
| 040128 | 31,794 | 4 | 5 | 6 |
| 040129 | 81,476 | 6 | 9 | 12 |

At N = 125, the mean walk per coarse zone is median 2.4 min (p90 3.8 min, max 20.6 min, in a peripheral zone).

### Findings

- **Small zones are district fragments.** All 6 zones under 1,000 people (60 to 583 people, 1 to 3 fine zones each) are pieces of a district that the link and district rules leave with nothing to merge with. There are 6 at every N.
- **The worst fine zone is in district 040124.** The 41.8 min maximum is one zone of 25 fine zones with 1,874 people, on the city edge. It is cheap to merge under the p-median cost because so few people live there.
- **District boundaries cause most route revisits.** About 70% of the routes revisit a coarse zone on their path. Of the 380 A→B→A bounces at N = 125, **291 cross a district boundary**. District boundaries often run along the avenues the buses use, so a route along one keeps switching between the coarse zones on either side. 148 routes already revisit a zone using their own stops alone, before the fine filling. This is the price of the district rule. If the optimizer needs simple routes, the coarse paths will need trimming, or the district rule relaxing along shared avenues.
- **Non-adjacent pairs** (about 50 per N) come from the fine layer: a route's consecutive stops sit in fine zones with no link between them. The `path` sequences have none.

### Recommendation: N_COARSE = 125

- **It is inside the GNN training range** (about 20–130 nodes) with some margin. 150 is outside it.
- **It is more compact than 100.** The worst fine zone is a median 9.8 min from its medoid, against 11.6 min at 100, and zone population is median 7,837 with max 16,238 (20,441 at 100). Balance is similar (coefficient of variation 0.50 against 0.51).
- **Routes stay meaningful.** They have a median of 14 coarse zones (p10 8), and none falls under 2.
- **The graph is well connected:** 287 edges, median degree 5, one component.

150 is slightly better balanced and more compact, but leaves the GNN training range. 100 is the choice if the GNN works best at its smaller sizes.

## Output formats

**`zones_coarse.json`**
- Settings (fine-layer settings plus `n_coarse, coarse_pop_cap, walk_speed_kmh, districts, method`).
- `zones: [{id, lat, lng, medoid, district, fine_zones, population, block_rows, max_time_to_medoid_min, mean_walk_m, mean_walk_min}]`. `medoid` is a fine zone id; `lat`, `lng` are its point.

**`graph_coarse.json`**
- Settings, `directed: false`.
- `nodes: [{id, lat, lng, medoid, district, population, mean_walk_min}]`.
- `edges: [{a, b, time_min, fine_links}]`, with `a < b`.

**`routes_existing_coarse.json`**
- Settings.
- `routes: [{id, short_name, long_name, zones, path, non_adjacent_pairs, revisited_zones}]`.

**`fine_to_coarse.json`**
- Settings.
- `fine_to_coarse`: the coarse zone of each fine zone, indexed by fine zone id.
- `fine_district`: the district of each fine zone.
- `blocks`: `[CSV row, district, TNDP fine zone, fine zone it counts in here, coarse zone]` for every block.

## Map

`stops.html` has three new layers, all off at first:
- **Coarse zones: blocks coloured by coarse zone.** Neighbouring coarse zones always get different colours (greedy colouring of the coarse graph).
- **Coarse graph edges** (black): straight lines between medoids. The tooltip shows bus minutes and the number of fine links.
- **Coarse zone medoids** (squares): district, population, number of fine zones, mean walk, and the farthest fine zone's time.

The panel shows a "Coarse zones" line.

## Assumptions and limits

- **Districts come from the census blocks' INEI codes,** not from polygons (see [Districts](#1-districts)).
- **Walking speed is 5 km/h** for access times.
- **Travel times are peak bus times on the fine graph.** The zoning depends on the speed profile only through relative times, so a different profile scales every time but builds the same zones.
- **Edge weights are medoid to medoid.** They understate trips between the far ends of two large peripheral zones (up to 41.8 min from a fine zone to its medoid).
