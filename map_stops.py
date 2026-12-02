import json
from pathlib import Path

import folium
from branca.element import MacroElement
from folium.template import Template

EDITOR_JS = Path(__file__).with_name("map_editor.js")


class _Script(MacroElement):
    """Inline JavaScript that runs after the map and its layers are created."""

    _template = Template("{% macro script(this, kwargs) %}{{ this.code }}{% endmacro %}")

    def __init__(self, code):
        super().__init__()
        self._name = "Script"
        self.code = code


def draw_map(coordinates, zones, path, blocks=None, coverage_m=200, metro_box=None, zone_new_stop_ids=(), summary=None, edges=None, tndp=None, coarse=None):
    """Draw the official stops (coordinates), the zones, and optionally the blocks and graph.

    zone_new_stop_ids are the ids of the new stops that were part of the zones, so the
    map can warn when stops added or deleted since then have made the zones out of date.
    summary holds the build_stops.py figures shown in the map's panel. edges come from
    graph.build_edges, after graph.graph_summary has set zone["graph"]. tndp is
    (zones, links, dropped) from build_stops.build_tndp, and blocks then carry their TNDP zone.
    coarse is the coarse.build result (with "colours") from build_stops.build_coarse.
    """
    center = (
        sum(lat for lat, _ in coordinates) / len(coordinates),
        sum(lng for _, lng in coordinates) / len(coordinates),
    )
    # OSM's tile servers block pages opened via file://, so open the map through
    # serve_map.py, which also saves the stops added on the map
    m = folium.Map(location=center, zoom_start=12, tiles="OpenStreetMap", prefer_canvas=True)

    if metro_box:
        folium.Rectangle(bounds=list(metro_box), color="black", weight=2, fill=False, tooltip="Metro area").add_to(m)

    # The layers start empty; map_editor.js fills them so it can recolor blocks as new stops are added
    layers = {}
    if blocks:
        layers["covered"] = folium.FeatureGroup(name=f"Blocks within {coverage_m:g} m of a stop (blue)").add_to(m)
        layers["uncovered"] = folium.FeatureGroup(name=f"Blocks farther than {coverage_m:g} m from every stop (orange)").add_to(m)
    layers["zoneLinks"] = folium.FeatureGroup(name="Lines from each stop to its zone (purple)").add_to(m)
    layers["stops"] = folium.FeatureGroup(name="Stops (red)").add_to(m)
    layers["zones"] = folium.FeatureGroup(name="Zones (purple)").add_to(m)
    layers["newStops"] = folium.FeatureGroup(name="New stops (green)").add_to(m)
    if edges is not None:
        layers["graphEdges"] = folium.FeatureGroup(name="Graph edges (teal arrows, thicker = more routes)").add_to(m)
        layers["graphProblems"] = folium.FeatureGroup(name="Graph problem zones (gray: no edges, black: dead end)").add_to(m)
    if tndp is not None:
        # Off at first; switch them on in the layer list
        layers["tndpLinks"] = folium.FeatureGroup(name="TNDP links (dark green, dashed = put back to join groups)", show=False).add_to(m)
        layers["tndpDropped"] = folium.FeatureGroup(name="TNDP dropped links (red dashed, detour too long)", show=False).add_to(m)
        layers["tndpZones"] = folium.FeatureGroup(name="TNDP zones (dark green rings)", show=False).add_to(m)
        layers["tndpCandidates"] = folium.FeatureGroup(name="TNDP candidate nodes for uncovered blocks (gold)").add_to(m)
    if coarse is not None:
        layers["coarseBlocks"] = folium.FeatureGroup(name="Coarse zones: blocks coloured by coarse zone", show=False).add_to(m)
        layers["coarseEdges"] = folium.FeatureGroup(name="Coarse graph edges (black)", show=False).add_to(m)
        layers["coarseZones"] = folium.FeatureGroup(name="Coarse zone medoids (squares)", show=False).add_to(m)
        if blocks and "tobler_min" in blocks[0]:
            layers["slope"] = folium.FeatureGroup(
                name="Access walk: minutes slope adds (Tobler - flat; blue faster, red slower)", show=False
            ).add_to(m)
    folium.LayerControl(collapsed=False).add_to(m)

    config = {
        "map": m.get_name(),
        "layers": {key: layer.get_name() for key, layer in layers.items()},
        "stops": [[lat, lng] for lat, lng in coordinates],
        # covered here means covered by the official stops; then the TNDP zone and walk in meters
        "blocks": [
            [b["lat"], b["lng"], b["population"], b["id"], b["covered"], b.get("tndp_zone"), round(b["walk_m"]) if "walk_m" in b else None]
            for b in blocks or []
        ],
        # The last item is the zone's distinct stop locations, official and new
        "zones": [
            [z["lat"], z["lng"], z["id"], z.get("population"), round(z["diameter_m"]), list(dict.fromkeys((s["lat"], s["lng"]) for s in z["stops"]))]
            for z in zones
        ],
        # [from zone, to zone, mean distance in meters, number of routes using it]
        "edges": [[e["from"], e["to"], round(e["distance_m"]), len({use["route"] for use in e["routes"]})] for e in edges or []],
        "noEdgeZones": [z["id"] for z in zones if z.get("graph") == "no_edges"],
        "cutOffZones": [z["id"] for z in zones if z.get("graph") == "cut_off"],
        "zoneNewStopIds": sorted(zone_new_stop_ids),
        "tndp": None if tndp is None else _tndp_config(*tndp),
        "coarse": None if coarse is None else _coarse_config(coarse, blocks),
        "summary": summary or {},
        "coverageM": coverage_m,
        "api": "/api/new-stops",
    }
    _Script(f"const CONFIG = {json.dumps(config)};\n{EDITOR_JS.read_text(encoding='utf-8')}").add_to(m)
    m.save(path)


def _tndp_config(zones, links, dropped):
    def link(l):
        return [l["a"], l["b"], round(l["time_min"], 1), round(l["street_m"]) if l["street_m"] != float("inf") else None, round(l["straight_m"])]

    return {
        # [lat, lng, id, kind, population, mean walk in meters, blocks in the candidate's group or None]
        "zones": [
            [
                z["lat"], z["lng"], z["id"], z["kind"], z["population"],
                None if z["mean_walk_m"] is None else round(z["mean_walk_m"]),
                z["candidate"]["population"] if z["kind"] == "candidate" else None,
            ]
            for z in zones
        ],
        # [zone a, zone b, minutes, street meters, straight meters, reason dropped (also on links put back) or None]
        "links": [link(l) + [l.get("reason")] for l in links],
        "dropped": [link(l) + [l["reason"]] for l in dropped],
    }


def _coarse_config(coarse, blocks):
    labels = coarse["labels"]
    return {
        # [lat, lng, id, district, population, fine zones, mean walk minutes, max minutes to the medoid, colour]
        "zones": [
            [
                z["lat"], z["lng"], z["id"], z["district"], z["population"], len(z["fine_zones"]),
                None if z["mean_walk_min"] is None else round(z["mean_walk_min"], 1),
                round(z["max_time_to_medoid_min"], 1), colour,
            ]
            for z, colour in zip(coarse["zones"], coarse["colours"])
        ],
        # [zone a, zone b, minutes between medoids, fine links between them]
        "edges": [[e["a"], e["b"], round(e["time_min"], 1), e["fine_links"]] for e in coarse["edges"]],
        # Coarse zone of each block, in the order of CONFIG.blocks
        "blockZone": [int(labels[b["home_zone"]]) for b in blocks],
        # Walk to the nearest stop of its coarse zone, minutes: [flat, Tobler] per block, if computed
        "blockWalk": [[round(b["flat_min"], 1), round(b["tobler_min"], 1)] for b in blocks] if "tobler_min" in blocks[0] else None,
    }
