# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

Thesis scripts for building the node set of a public-transport graph for Arequipa, Peru, to be used for the Transit Network Design Problem (TNDP). Stops come from an HTTP API and are grouped into zones (the graph nodes) so the TNDP stays tractable. Census blocks (manzanas) are checked for coverage (is any stop within N meters?), and their population is assigned to zones as demand. A map lets you add proposed stops by hand and see coverage update live.

## Commands

Python 3.13, plain scripts with no package, build step, linter or test suite. Dependencies: `requests` (download only), `folium`, `numpy` and `scipy`.

```
# 1. Download API responses once (resumable: skips ids already saved)
python download.py <ids_url> <stops_url> [--out data] [--workers 10]

# 2. Group stops into zones, compute coverage, zone demand and the graph; save nodes, graph and map
#    (reads only from data/ and new_stops.json, never the API). Takes no options:
#    settings come from .env next to the script, or from another .env-style file
python build_stops.py [settings.env]

# 3. Serve the map and save hand-added stops to new_stops.json
python serve_map.py stops.html [--new-stops new_stops.json] [--port 8000]   # open http://localhost:8000
```

`build_stops.py` settings live in `.env`, which documents each key.
- The keys are `DATA, THRESHOLD, NO_MERGE, BLOCKS, COVERAGE, METRO_BOX, NEW_STOPS, IGNORE_NEW_STOPS, NODES, GRAPH, MAP`.
- An empty path turns that step off, and relative paths resolve against the `.env` file's folder.
- Unknown keys or bad values stop the run with an error.
- The parsing is in `build_stops.load_settings` (with the `SETTINGS` table of parsers and defaults) and `env_file.read_env`, with no python-dotenv dependency.
- The user currently works with `THRESHOLD=400`, `COVERAGE=400` and `METRO_BOX=-16.281 -71.687 -16.50 -71.45`.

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
- `centorids_blocks.csv` (filename typo is real): `X` = longitude, `Y` = latitude, `T_TOTAL` = population, `MANZANA_ID` = block label.
  - `MANZANA_ID` is **not unique** (188 distinct values across ~24.6k rows), so it's only useful as a display label.
  - `LLAVE_MZS` was meant as the unique key, but Excel mangled most values into scientific notation.
- `new_stops.json` holds the hand-added stops: `[{"id", "lat", "lng", "created"}]`.

## Architecture

**Pipeline:** `download.py` → `data/` → `build_stops.py` → `stops.html` → `serve_map.py` ↔ `new_stops.json`.

**Zones (`build_stops.cluster_zones`)**
- Complete-linkage hierarchical clustering on the distinct stop locations, cut at `THRESHOLD`.
  - Guarantee: no two stops of a zone are more than `THRESHOLD` apart.
  - Deterministic: locations are sorted first, so input order doesn't matter.
  - Official and new stops are clustered together.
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
  - `summary`, the build figures from `zone_summary` + `assign_demand` + `graph_summary` (+ `metroBox`), shown at the top of the panel.
- `CONFIG` is JSON written into the page, followed by the JS file's contents, via the `_Script` `MacroElement`, so it runs after the map objects exist.
- Because the JS is embedded at build time, edits to `map_editor.js` need a rebuild of `stops.html`.
- Canvas gotchas:
  - Blocks and official stops must share the map's single canvas (`prefer_canvas=True`). Extra panes or canvas renderers stack on top of each other and swallow clicks and tooltips on the layers below.
  - Draw order, bottom to top: blocks, graph edges, stop-to-zone lines, stops, zone rings, problem rings. A recoloured block gets moved between layer groups, which re-adds it on top, so it's pushed back with `bringToBack()`.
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

`fetch_ids.py` is a legacy standalone script that nothing else imports. `new_stops.txt` is unused.
