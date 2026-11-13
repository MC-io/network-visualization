# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

Thesis scripts for building a public-transport stop graph for Arequipa, Peru. Stops come from an HTTP API, nearby stops are merged into single locations, and census blocks (manzanas) are checked for coverage: is any stop within N meters? Uncovered population is reported, and a map lets you add proposed stops by hand and see coverage update live.

## Commands

Python 3.13, plain scripts with no package, build step, linter or test suite. Dependencies: `requests` (download only) and `folium`.

```
# 1. Download API responses once (resumable: skips ids already saved)
python download.py <ids_url> <stops_url> [--out data] [--workers 10]

# 2. Merge stops, compute block coverage, build the map (reads only from data/, never the API)
python build_stops.py --blocks centorids_blocks.csv --map stops.html \
    [--threshold 20] [--no-merge] [--coverage 200] \
    [--metro-box NW_LAT NW_LNG SE_LAT SE_LNG] [--new-stops new_stops.json]

# 3. Serve the map and save hand-added stops to new_stops.json
python serve_map.py stops.html [--new-stops new_stops.json] [--port 8000]   # open http://localhost:8000
```

The configuration the user currently works with: `--coverage 400 --threshold 200 --metro-box -16.281 -71.687 -16.50 -71.45`.

`build_stops.py` prints the full coordinate list and count to stdout (large). The coverage summaries go to stderr.

## Data shapes

- `data/ids.json` is the raw ids response `{"data": [{"id": ...}, ...]}`. `data/stops/<id>.json` is the raw stops response, and the stops are nested inside `data`: `{"data": {..., "stops": [{"lat", "lng"}, ...]}}`.
- `centorids_blocks.csv` (filename typo is real): `X` = longitude, `Y` = latitude, `T_TOTAL` = population, `MANZANA_ID` = block label.
  - `MANZANA_ID` is **not unique** (188 distinct values across ~24.6k rows), so it's only useful as a display label.
  - `LLAVE_MZS` was meant as the unique key, but Excel mangled most values into scientific notation.
- `new_stops.json` holds the hand-added stops: `[{"id", "lat", "lng", "created"}]`.

## Architecture

**Pipeline:** `download.py` → `data/` → `build_stops.py` → `stops.html` → `serve_map.py` ↔ `new_stops.json`.

**Stop merging (`build_stops.cluster_stops`)**
- It is custom leader clustering: each stop joins the nearest centroid only if, after the centroid is recalculated, every member stays within `threshold` of it. Otherwise it starts a new cluster.
- A second pass then merges clusters whose centroids drifted within the threshold, under the same rule.
- It's order-dependent: stops are fed in `ids.json` order.
- It returns `[{"centroid": (lat, lng), "stops": [original stop dicts]}]`. Only the centroids are drawn and used for coverage.
- `PointGrid` is the spatial index used for both merging and coverage. Cells are about `threshold` wide, and more longitude columns are searched away from the equator.

**Coverage is split between Python and JS, on purpose**
- Python sets `block["covered"]` using the **official stops only**, and that value is embedded in the map.
- `map_editor.js` adds the hand-placed stops on top of that in the browser, recolouring blocks and updating the summary panel live.
- Don't bake new stops into `block["covered"]`: deleting a new stop in the browser could then no longer uncover blocks.
- `--new-stops` only adds a second printed summary.
- The JS and Python haversine (R = 6,371,000 m) must stay consistent; the two summaries have been verified to match exactly.

**Map rendering (`map_stops.py` + `map_editor.js`)**
- folium only creates the base map, the metro-box rectangle, **empty** `FeatureGroup`s and the `LayerControl`.
- All points are drawn by `map_editor.js`. It finds the folium objects through `window[CONFIG.map]` and `window[CONFIG.layers.*]`, using names from `get_name()`.
- `CONFIG` holds the stops, the blocks as `[lat, lng, population, id, officialCovered]`, `coverageM` and the API path. It's JSON written into the page, followed by the JS file's contents, via the `_Script` `MacroElement`, so it runs after the map objects exist.
- Because the JS is embedded at build time, edits to `map_editor.js` need a rebuild of `stops.html`.
- Canvas gotchas:
  - Blocks and official stops must share the map's single canvas (`prefer_canvas=True`). Extra panes or canvas renderers stack on top of each other and swallow clicks and tooltips on the layers below.
  - Blocks are drawn before stops. A recoloured block gets moved between layer groups, which re-adds it on top, so it's pushed back with `bringToBack()`.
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

**Shared:** `json_files.save_json` writes to a temp file and then `os.replace`s it. Use it for anything written to disk.

`fetch_ids.py` is a legacy standalone script that nothing else imports. `new_stops.txt` is unused.
