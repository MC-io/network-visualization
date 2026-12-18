# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

Thesis scripts for building the node set of a public-transport graph for Arequipa, Peru, to be used for the Transit Network Design Problem (TNDP). Stops come from an HTTP API and are grouped into zones (the graph nodes) so the TNDP stays tractable. Census blocks (manzanas) are checked for coverage (is any stop within N meters?), and their population is assigned to zones as demand. A map lets you add proposed stops by hand and see coverage update live.

There are two sets of outputs:
- `nodes.json` / `graph.json` describe the **existing** route network (edges only where routes run, in meters).
- `zones_tndp.json` / `graph_tndp.json` / `routes_existing.json` are the TNDP inputs on the OpenStreetMap street network: where buses *could* run, in bus minutes, with the existing routes as one solution. `docs/street_network.md` documents their method, assumptions and the latest figures; update it when results change.
- `zones_coarse.json` / `graph_coarse.json` / `routes_existing_coarse.json` / `fine_to_coarse.json` are the coarse layer for the optimizer (~125 zones grouped from the fine ones). `docs/coarse_zoning.md` documents them the same way.
- `od_v1_central.json` (+ `od_v1_central_demand.txt`, the n x n text matrix the optimizer's `read_matrix` loads) is the O-D demand between the coarse zones, "v1 (2017 base)", built by `od/build_od.py`; `od_v1_ensemble.json` is the manifest (seed, parameters, SHA-1) of its 44 ensemble members and its sensitivity variant, which are rebuilt rather than committed. `docs/od_matrix_plan.md` holds the data sources (INEI census commuting, PMUS, OSM POIs, ESCALE), method, calibration, the thesis validation tables, the v1 files, the enrolment rebuild, the 2025 scenario and open questions; update it when results change.

## Commands

Python 3.13, plain scripts with no package, build step, linter or test suite. Dependencies (`requirements.txt`): `requests` (download only), `folium`, `numpy`, `scipy`, `osmnx` (2.x, for the street network; it brings `networkx`, `geopandas` and `shapely`) and `rasterio` (reads the DEM tiles).

```
# 1. Download API responses once (resumable: skips ids already saved)
python download.py <ids_url> <stops_url> [--out data] [--workers 10]

# 2. Group stops into zones, compute coverage, zone demand and the graph; save nodes, graph and map;
#    with STREETS set, also the TNDP outputs (reads only from data/ and new_stops.json, never the API;
#    the first run downloads the OSM drivable and pedestrian networks into data/, ~2 min each;
#    Overpass sometimes times out, so just run again). Takes no options:
#    settings come from .env next to the script, or from another .env-style file
python build_stops.py [settings.env]

# Optional: download the Copernicus DEM tiles for DEM (build_stops.py also does it when missing)
python dem.py [settings.env]

# O-D matrix between the coarse zones (settings in od/od.env, KEY=VALUE arguments override them).
# Writes od_v1_central, the ensemble, the sensitivity variant and the manifest (~20 s). Needs the
# ESCALE Censo Educativo 2025 padron (Padron.dbf from 00_Padron.zip, docs/od_matrix_plan.md 6.1)
# in data/escale/; the weekly Padron_web file has no enrolment column and is refused.
# The 2025 scenario (od/v1_2025.env) needs od/targets/census_2025_district_population.csv
python od/build_od.py [od/od.env] [KEY=VALUE ...]

# 3. Serve the map and save hand-added stops to new_stops.json
python serve_map.py stops.html [--new-stops new_stops.json] [--port 8000]   # open http://localhost:8000
```

`build_stops.py` settings live in `.env`, which documents each key.
- The keys are `DATA, THRESHOLD, NO_MERGE, BLOCKS, COVERAGE, METRO_BOX, NEW_STOPS, IGNORE_NEW_STOPS, NODES, GRAPH, MAP`, and for the TNDP step `STREETS, WALK_STREETS, BUS_SPEED_PROFILE, CANDIDATE_RULE, MIN_POP, DETOUR_MAX, MAX_LINK_M, TRIM_MAX_SLOWDOWN, ZONES_TNDP, GRAPH_TNDP, ROUTES_EXISTING`, and for the coarse step `N_COARSE, N_COARSE_COMPARE, COARSE_POP_CAP, COARSE_MIN_POP, WALK_SPEED_KMH, DEM, DIRECTION_OVERLAP_MIN, ZONES_COARSE, GRAPH_COARSE, ROUTES_COARSE, ROUTES_COARSE_SIMPLE, ROUTES_COARSE_BIDIR, ROUTES_COARSE_FINAL, WALK_LINKS_COARSE, FINE_TO_COARSE`.
- An empty path turns that step off, and relative paths resolve against the `.env` file's folder.
- Unknown keys or bad values stop the run with an error.
- The parsing is in `build_stops.load_settings` (with the `SETTINGS` table of parsers and defaults) and `env_file.read_env`, with no python-dotenv dependency.
- The user currently works with `THRESHOLD=400`, `COVERAGE=400` and `METRO_BOX=-16.281 -71.687 -16.50 -71.45`.
- `IGNORE_NEW_STOPS` only affects the existing outputs. `CANDIDATE_RULE` picks what the TNDP adds to the official stops: rule-based candidates (`true`) or the hand-placed stops (`false`), never both.

Keep script output ASCII: the Windows console uses cp1252, and printing route names (which contain `→`) raises `UnicodeEncodeError`.

## Data shapes

- `data/ids.json` is the raw ids response `{"data": [{"id": ...}, ...]}`. Each id is one route direction (e.g. "Enace : A → B").
- `data/stops/<id>.json` is the raw stops response, and the stops are nested inside `data`: `{"data": {"shortName", "longName", "agency", "geometry": [[lat, lng], ...], "stops": [...]}}`.
  - Each stop is `{"id": "vs_<route>_<n>", "name", "lat", "lng", "sequence"}`.
  - There are 241 routes, 9,301 stops and 4,075 distinct locations.
  - Consecutive stops are about 400 m apart and sit on vertices of `geometry`, so they look generated along the route line rather than real bus stops.
  - Every stop is exactly on a `geometry` vertex, in sequence order (verified for all 9,301). This is what lets distances be measured along the route.
  - The API gives no times or distances between stops.
- `nodes.json` (output of `NODES`): `{"max_diameter_m", "coverage_m", "zones": [{"id", "lat", "lng", "diameter_m", "population", "stops": [stop ids]}]}`. New stops have ids `new_<id>`.
- `graph.json` (output of `GRAPH`): `{"max_diameter_m", "weight", "nodes": [{"id", "lat", "lng", "population"}], "edges": [{"from", "to", "distance_m", "routes": [{"route", "from_stop", "to_stop", "distance_m"}]}]}`.
  - Node ids are the zone ids of `nodes.json`.
  - Each `routes` entry is one pass of a route over the edge, with the stops its distance was measured between.
- `zones_tndp.json` (output of `ZONES_TNDP`): the run's settings plus `zones: [{"id", "kind": "official"|"hand_placed"|"candidate", "lat", "lng", "street": {"node", "edge": [u, v], "fraction"}, "snap_m", "diameter_m", "population", "mean_walk_m", "stops", "block_rows", "candidate"?}]`. `street` holds OSM node ids. Zone ids are their own id space, not those of `nodes.json`.
- `graph_tndp.json` (output of `GRAPH_TNDP`): settings, `directed: false`, `speed_by_road_type`, `nodes`, `edges: [{"a", "b", "time_min", "street_m", "straight_m", "reinstated"?, "reason"?}]` with `a < b` (reinstated links keep the reason they were dropped for), and `dropped_edges` (same, plus `reason`).
- `routes_existing.json` (output of `ROUTES_EXISTING`): settings plus `routes: [{"id", "short_name", "long_name", "agency", "zones", "path", "expanded", "trimmed", "untrimmable", "trim_extra_min", "revisited_zones", "time_min", "geometry_m", "stops_outside_box", "segments_without_link", "unreachable_segments"}]`. `zones` is the visit order, and `path` is a walk on the graph's edges (not always a simple path: see `revisited_zones`).
- `data/streets_drive.graphml` (the `STREETS` cache, 46 MB) and `data/streets_walk.graphml` (the `WALK_STREETS` cache, OSMnx `network_type="walk"`, 68 MB) are git-ignored. Each records the metro box and network type it was downloaded for, and is downloaded again if they change.
- `centorids_blocks.csv` (filename typo is real): `X` = longitude, `Y` = latitude, `T_TOTAL` = population, `MANZANA_ID` = block label.
  - `MANZANA_ID` is **not unique** (188 distinct values across ~24.6k rows), so it's only useful as a display label.
  - `LLAVE_MZS` was meant as the unique key, but Excel mangled most values into scientific notation.
  - So `blocks.load_blocks` gives each block `"row"`, its 0-based data row, which is the block key in `block_rows`.
  - `UBIGEO` is the block's INEI district code (Excel dropped the leading zero); `load_blocks` gives it as `"district"`, e.g. `"040104"`.
- `zones_coarse.json`: settings plus `zones: [{"id", "lat", "lng", "medoid" (fine zone id), "district" (main), "districts", "exceptions", "fine_zones", "population", "block_rows", "max_time_to_medoid_min", "mean_walk_m", "mean_walk_min" (flat), "mean_walk_tobler_min" (block to stop), "mean_walk_tobler_from_stop_min" (stop to block)}]`. `graph_coarse.json`: `nodes`, `edges: [{"a", "b", "time_min", "fine_links"}]`. `routes_existing_coarse.json`: `routes: [{"id", "line", "short_name", "long_name", "zones", "path", "non_adjacent_pairs", "fine_time_min", "revisited_zones"}]` (true walks). `routes_existing_coarse_simple.json`: `routes` (simple pieces: `{"id", "route", "line", ..., "kind", "path", "time_min"}`) and `originals` (per original route: pieces, detours removed, time kept vs true walk and vs `fine_time_min`). `routes_existing_coarse_bidir.json`: `lines` (`{"line", "short_name", "directions", "overlap", "chosen"}`) plus `routes`/`originals` as in the simple file. `routes_existing_coarse_final.json`: the routes to evaluate today's network with (bidirectional routes, both directions for lines overlapping under `DIRECTION_OVERLAP_MIN`; `routes`/`originals` as in the simple file, plus `lines_with_both_directions`). `walk_links_coarse.json`: `links: [{"from", "to", "minutes_tobler", "minutes_flat", "distance_m", "blocks_minutes_tobler", "blocks_minutes_flat", "blocks_share_within_10_min", "blocks_share_within_15_min"}]`, both directions of every coarse edge; `blocks_*` are from the blocks of `from` to the centre of `to`. `fine_to_coarse.json`: `fine_to_coarse`, `fine_district`, `blocks: [[row, district, TNDP fine zone, fine zone it counts in, coarse zone, flat walk min, Tobler walk min (to the stop)]]`, and, in the order of `blocks`, `block_population` and `block_tobler_from_stop_min` (kept out of `blocks` because `od/build_od.py` unpacks its 7 columns).
- `data/dem/` (the `DEM` folder, git-ignored) holds Copernicus GLO-30 tiles, e.g. `Copernicus_DSM_COG_10_S17_00_W072_00_DEM.tif`, from the public bucket `copernicus-dem-30m.s3.amazonaws.com`.
- `new_stops.json` holds the hand-added stops: `[{"id", "lat", "lng", "created"}]`.

## Architecture

**Pipeline:** `download.py` → `data/` → `build_stops.py` → `stops.html` → `serve_map.py` ↔ `new_stops.json`. With `STREETS` set, `build_stops.build_tndp` adds `streets.py` + `tndp.py` → `zones_tndp.json`, `graph_tndp.json`, `routes_existing.json`.

**Zones (`build_stops.cluster_zones`)**
- Complete-linkage hierarchical clustering on the distinct stop locations, cut at `THRESHOLD`.
  - Guarantee: no two stops of a zone are more than `THRESHOLD` apart.
  - Deterministic: locations are sorted first, so input order doesn't matter.
  - Official and new stops are clustered together.
- The clustering itself is `clustering.complete_linkage_labels` (shared with the candidate nodes), and `clustering.medoid` picks the zone point.
- To avoid an all-pairs matrix, it clusters each connected group of locations (linked by `<= threshold`) separately. This is exactly equivalent to clustering everything at once, which was verified on the real data.
- Distances use 3D points on an Earth-sized sphere (`geo.to_xyz`). The chord distance is monotonic in ground distance, so `cKDTree`, `pdist` and complete linkage work directly on it; `chord_m`/`ground_m` convert between them.
- A zone's point is its **medoid**: the member location with the smallest total distance to the others, so it is always a real stop.
- It sets `stop["zone"]` on every stop.
- `NO_MERGE=true` means a threshold of 0, which makes every distinct location its own zone.
- This replaced an earlier order-dependent leader clustering whose groups were up to 2x the threshold wide.

**Graph (`graph.py`, run when `GRAPH` is set)**
- A weighted, directed graph whose nodes are the zones. Edges come from the order in which each route direction visits zones.
  - Consecutive stops of a route in the same zone count as one visit, so there are no self-loops.
  - On each route, an edge runs from the route's **first** stop in the from-zone to its first stop in the to-zone.
  - The distance is measured along the route's `geometry` (`along_route_m`), not in a straight line.
- An edge used by several routes is weighted by the **mean** of their distances (the user's choice), and keeps every route's own distance.
- New stops are on no route, so zones made only of new stops have no edges.
- `graph_summary` prints the number of edges, zones with no edges, and the largest strongly connected group. Dead-end zones are mostly the last stop of a route.

**Street network (`streets.py`)**
- `load_streets` reads the GraphML cache (or downloads with `ox.graph_from_bbox(network_type=...)`, the metro box plus ~1 km), and builds a `StreetGraph`.
- Two networks: the drivable one (`STREETS`, with bus times) for links, bus times and placing zones/candidates; the pedestrian one (`WALK_STREETS`, `StreetGraph` with no speed profile, so `time` is None) for every walking distance. With `WALK_STREETS` empty, walks use the drivable one.
- Speeds come from `ox.routing.add_edge_speeds` (`maxspeed` or the road type's mean). `StreetGraph` starts at free-flow speed (`speed_factor` 1); `set_speed_factor` divides every time by one factor.
- The factor is calibrated on the **existing routes**, not the whole network (`tndp.calibrate_speed`, the user's choice): the routes inside the box must average the PMUS speed (`BUS_SPEEDS_KMH`), as length along their route lines / time on their link paths. So `build_tndp` finds links and route paths at free flow, calibrates, then rescales every `time_min` and prints the link and route reports. Uniform scaling doesn't change which paths are fastest.
- The graph is undirected; `length` and `time` are symmetric scipy CSR matrices (min per node pair).
- **Points are placed on the nearest street, not the nearest node** (`locate`, from samples every 10 m along each street). Routing methods (`between`, `walk_to_nearest`) insert the points as extra nodes on their street segment (`_with_points`). Nearest-node snapping was tried first and was wrong: simplified-graph nodes can be ~500 m apart along avenues, so links got dropped and zones cut off.
- Shortest paths use `scipy.sparse.csgraph.dijkstra`, not networkx. `_point_graph` builds the directed graph with inserted points from per-segment forward/backward weights; `_with_points` is its symmetric case (lengths or bus times).

**TNDP (`tndp.py`, driven by `build_stops.build_tndp`)**
- `candidate_nodes`: blocks farther than `COVERAGE` **on foot** from every official stop (an explicit uncovered mask; the straight-line choice is still computed, only for the comparison) are clustered by complete linkage at the threshold. Groups with more than `MIN_POP` people get a candidate at the population-weighted medoid, placed on its street.
- The TNDP's stops are official stops inside `METRO_BOX` (copies, so `cluster_zones` can set their own `zone`), plus the hand-placed ones if `CANDIDATE_RULE=false`. `add_candidate_zones` appends one zone per candidate.
- `assign_blocks`: every block goes to the zone of the stop it can walk to in the shortest distance (multi-source Dijkstra on the drivable streets). Blocks more than `WALK_SNAP_MAX_M` from any street use the straight line instead.
- `walk_distances` is the shared walking measure, used by `assign_blocks` and by the coverage comparison in `build_tndp` (straight line and walking, for official only, + candidates, + hand-placed).
- `candidate_links`: Delaunay neighbours, weighted by fastest bus time. A link is dropped if it is longer than `MAX_LINK_M` in a straight line, or if its shortest street distance is more than `DETOUR_MAX` × the straight line. Dropped links that join separate groups are then put back, fastest first, and marked `reinstated`.
- `existing_routes`: zone sequences per route direction. Pairs with no direct link are filled with the fastest chain of links in `path`; `routes_summary` reports expanded routes and zone revisits.
- `_fill_route` trims A-B-A bounces that only the filling makes. Chains are shortest paths, so B is always one of the route's own stops and the inserted zone is an outer A. The trim re-fills that gap avoiding A (networkx `restricted_view`), only if the new chain is at most `TRIM_MAX_SLOWDOWN` × the gap's fastest chain; most bounces have no cheap way around and stay. Bounces in the route's own stop order are never touched. Trimming happens before `calibrate_speed`, which uses the trimmed times.

**Coarse zoning (`coarse.py`, driven by `build_stops.build_coarse` at the end of `build_tndp` when `N_COARSE` > 0)**
- Districts come from the blocks' INEI `UBIGEO`, not polygons: the only scriptable INEI polygons (`juaneladio/peru-geojson`, simplified) put 13% of blocks in the wrong district. A fine zone takes its blocks' main district (`assign_districts`); blocks of another district are re-homed to the nearest-on-foot fine zone of their own district (`home_zone`, `home_walk_m`), so district totals add up exactly (asserted).
- `regionalise`: deterministic agglomeration. Only linked (`graph_tndp` edges), same-district regions merge; the pair with the least increase in population x travel time to the region medoid (p-median) goes first; merges over `COARSE_POP_CAP` x mean population wait until nothing else is left; ties by medoid time, then ids. No scikit-learn/spopt (not installed, and they don't fit travel time + population weights).
- District pieces under `COARSE_MIN_POP` people are the one exception to the district rule: `regionalise` agglomerates to `N_COARSE` + their number, then merges each into the linked coarse zone of another district with the closest medoid (zone `exceptions`, `districts`). `build` asserts that blocks sit in their own district's zone except via an exception, and that block populations summed by district equal the census totals.
- Every N in `N_COARSE_COMPARE` is built and reported; only `N_COARSE` is saved and drawn. Coarse route `path` sequences are walks on the coarse graph; most route revisits come from district boundaries along avenues. `simplify_route` makes the simple routes: `remove_bounces` drops detours where a zone comes back within `SHORT_BOUNCE_ZONES` (2) zones (cascading), `split_loops` splits longer loops off as their own routes, and closed routes are split at their zone farthest in travel time. Measure time kept against `fine_time_min` too: the true coarse walks are ~1.22x the fine-level time because each A-B-A bounce costs a medoid-to-medoid round trip.
- A line is `agency id|short name` (short names repeat across agencies). `directions` reports each line's directions and their coarse-zone Jaccard overlap, and builds one bidirectional route per line from the direction with most zones.
- `walk_links` (with `DEM`): Tobler (`StreetGraph.tobler_between`, directed) and flat walking between the centres of every two linked coarse zones, both ways, uncapped. `block_walk_links` adds, per link, the population-weighted walk from the blocks of `from` to the centre of `to` (`StreetGraph.walk_times_to`: one search per destination on the reversed Tobler graph and the length graph).
- Today's network is evaluated with `final_routes` (`routes_existing_coarse_final.json`), not the true coarse walks, which overstate route time ~1.22x.
- Tobler access (only with `DEM`, only for `N_COARSE`): `dem.Elevation` gives walk nodes an elevation; `StreetGraph.set_tobler` makes directed walk times (slope from segment end nodes, both directions); `tobler_to_nearest` runs one reversed multi-source Dijkstra per coarse zone, block to the nearest stop of its own coarse zone, and with `from_sources=True` (search on the graph itself) the walk back from the nearest stop to the block (the walk at a trip's end; uphill and downhill swap). Flat time stays `home_walk_m` at `WALK_SPEED_KMH`.

**Coverage and demand use the real stop positions, never zone points**
- Moving stops to zone points would wrongly uncover blocks, and the result would depend on the threshold.
- Demand (`assign_demand`): each block within `COVERAGE` of a stop is given to that nearest stop's zone, using official + new stops. `zone["population"]` is the sum of its blocks.

**Coverage is split between Python and JS, on purpose**
- Python sets `block["covered"]` using the **official stops only**, and that value is embedded in the map.
- `map_editor.js` adds the hand-placed stops on top of that in the browser, recolouring blocks and updating the summary panel live.
- Don't bake new stops into `block["covered"]`: deleting a new stop in the browser could then no longer uncover blocks.
- With new stops present, Python also prints an "official + new" summary.
- JS uses haversine and Python uses chord-to-arc distance, both with R = 6,371,000 m (mathematically the same distance). The live panel and the Python summary have been verified to match exactly.
- Zones are only rebuilt by `build_stops.py`. The map compares the new-stop ids it was built with (`CONFIG.zoneNewStopIds`) against the current ones and warns when the zones are out of date.

**Map rendering (`map_stops.py` + `map_editor.js`)**
- folium only creates the base map, the metro-box rectangle, **empty** `FeatureGroup`s and the `LayerControl`.
- All points are drawn by `map_editor.js`. It finds the folium objects through `window[CONFIG.map]` and `window[CONFIG.layers.*]`, using names from `get_name()`.
- `CONFIG` holds:
  - the official stop locations;
  - the blocks as `[lat, lng, population, id, officialCovered]`;
  - the zones as `[lat, lng, id, population, diameterM, memberLocations]`. `map_editor.js` draws a line from each member location to the zone point, and puts the zone id in stop tooltips;
  - with `GRAPH` set: `edges` as `[from, to, meanDistanceM, routeCount]`, plus `noEdgeZones` and `cutOffZones` (from `zone["graph"]`, set by `graph_summary`). They are drawn as straight arrows between zone points (arrowhead mid-edge, shifted right of travel so the two directions separate) and as rings around the problem zones;
  - `zoneNewStopIds`, `coverageM` and the API path;
  - with `STREETS` set, `tndp` (`zones`, `links`, `dropped` from `map_stops._tndp_config`), drawn as the TNDP layers (all but the candidates start hidden). Blocks then also carry their TNDP zone and walk distance, for their tooltips;
  - with `N_COARSE` set, `coarse` (`map_stops._coarse_config`: zones with a colour from `coarse.map_colours`, edges, each block's coarse zone, and with `DEM` each block's flat and Tobler walk), drawn as hidden layers: blocks coloured by coarse zone, coarse edges, medoid squares, and blocks coloured by the minutes slope adds;
  - `summary`, the build figures from `zone_summary` + `assign_demand` + `graph_summary` (+ `metroBox`), shown at the top of the panel.
- `CONFIG` is JSON written into the page, followed by the JS file's contents, via the `_Script` `MacroElement`, so it runs after the map objects exist.
- Because the JS is embedded at build time, edits to `map_editor.js` need a rebuild of `stops.html`.
- Canvas gotchas:
  - Blocks and official stops must share the map's single canvas (`prefer_canvas=True`). Extra panes or canvas renderers stack on top of each other and swallow clicks and tooltips on the layers below.
  - Draw order, bottom to top: blocks, coarse-coloured blocks, graph edges, TNDP links, dropped TNDP links, coarse edges, stop-to-zone lines, stops, zone rings, TNDP zone rings, candidate nodes, problem rings (coarse medoids are HTML markers, above the canvas). A recoloured block gets moved between layer groups, which re-adds it on top, so it's pushed back with `bringToBack()`.
  - Switching a layer back on in the layer list also draws it on top, so an `overlayadd` handler restores the order (`stackOrder`).
  - New stops are `L.marker` with a `divIcon` (HTML, above the canvas) and `bubblingMouseEvents: false`.
- Double-click zoom is disabled because map clicks open the "add stop" confirm dialog.
- Official stops can't be edited: they have no click handler and don't bubble clicks to the map.

**Server (`serve_map.py`)**
- Standard library only, bound to `127.0.0.1`.
- Routes:
  - `GET /` serves the map. It re-reads the file on every request, so rebuilding the map needs no restart.
  - `GET` and `POST /api/new-stops` list and add stops.
  - `DELETE /api/new-stops/<id>` deletes one.
- Every change re-reads and rewrites `new_stops.json` under a lock.
- The map must be opened through this server: OpenStreetMap tiles return 403 for pages opened via `file://`. CARTO tiles aren't an alternative, because they now require an API key.

**Shared:**
- `json_files.save_json` writes to a temp file and then `os.replace`s it. Use it for anything written to disk.
- `geo.py` has the sphere distance helpers (`to_xyz`, `chord_m`, `ground_m`).

**O-D matrix (`od/`, run separately with `python od/build_od.py`)**
- `od/od.env` has its own settings table (`build_od.SETTINGS`, same parsing rules as `.env`; paths relative to `od/`). `od/targets/` holds the INEI 2017 work/study commuting per district (input) and the PMUS 2017 AM-peak PT trips generated/attracted per district (validation only: its origins are not residence-based), with a README of sources.
- Productions = census workers + students by home district, attractions = the same by district of work/study (`build_od.read_census` derives both from the annex's balance, balance per 100 residents and retention), both scaled to `TOTAL_TRIPS` (PMUS 98,010 PT trips/h). Inside a district, productions are shared by block population among the (coarse zone, district) pairs; attractions by per-purpose proxies (`WORK_PROXIES`, `STUDY_*_PROXIES`: OSM POI categories, ESCALE enrolment from the padron file in `SCHOOLS` (a file or a folder with one; `pois.find_school_file`; v1 sets `SCHOOLS_REQUIRED=true`, so a missing padron stops the run, and its SHA-1 goes into `inputs_report.schools`); `a:1 b:2 | c:1` = first alternative with data). Points go to their nearest block's coarse zone and district (`od/pois.py`).
- Doubly constrained gravity, exp(-beta x time) on the shortest `graph_coarse.json` bus times, balanced by Furness (`od/gravity.py`). Distances follow the same coarse paths, each coarse link taking the street length of the fastest `graph_tndp.json` path between its medoids. `BETA`: `time` (PMUS 34 min, the recommended one), `distance` (PMUS 3.4 km), `median` (old placeholder) or a number; every rule plus the census within-district reference is calibrated and reported on each run, with a per-district validation against the census and the PMUS maps.
- v1: `BETA=time` gives the central matrix (`od_<OD_NAME>_central`); the ensemble is every `ENSEMBLE_BETA_FACTORS` multiplier of its beta x `ENSEMBLE_WEIGHT_DRAWS` seeded Dirichlet draws of the work-proxy weights (`od_v1_beta<m>_draw<NN>`, draw 00 = central weights); `SENSITIVITY_NHB_DISTRICT` adds the variant with the PMUS centre origins as non-home-based trips (`nhb_variant`). Before overwriting the central matrix the run prints how much it changed (`compare`), and the manifest check says how many members match their recorded hashes. `BETA=file:<od json>` freezes beta from another output (the 2025 scenario). `STATUS` is the label written into every file.
- Zone order in the matrix = `zones_coarse.json` ids. Outputs are deterministic for a given `data/osm_pois.json` (committed; its download date is recorded) and seed. Ensemble members, the variant (`od_v1_beta*`, `od_v1_sensitivity*`), `od_provisional*` and `data/escale/` are git-ignored.

`fetch_ids.py` is a legacy standalone script that nothing else imports. `new_stops.txt` is unused.
