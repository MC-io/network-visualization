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


def draw_map(coordinates, path, blocks=None, coverage_m=200, metro_box=None):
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
    layers["stops"] = folium.FeatureGroup(name="Stops (red)").add_to(m)
    layers["newStops"] = folium.FeatureGroup(name="New stops (green)").add_to(m)
    folium.LayerControl(collapsed=False).add_to(m)

    config = {
        "map": m.get_name(),
        "layers": {key: layer.get_name() for key, layer in layers.items()},
        "stops": [[lat, lng] for lat, lng in coordinates],
        # covered here means covered by the official stops
        "blocks": [[b["lat"], b["lng"], b["population"], b["id"], b["covered"]] for b in blocks or []],
        "coverageM": coverage_m,
        "api": "/api/new-stops",
    }
    _Script(f"const CONFIG = {json.dumps(config)};\n{EDITOR_JS.read_text(encoding='utf-8')}").add_to(m)
    m.save(path)
