import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

from env_file import read_env
from geo import chord_m, ground_m, to_xyz
from json_files import load_json, save_json


def load_all_stops(data_dir):
    """Every stop from the responses saved by download.py, tagged with its route id."""
    data_dir = Path(data_dir)
    ids = [item["id"] for item in load_json(data_dir / "ids.json")["data"]]
    return [
        {**stop, "route": route_id}
        for route_id in ids
        for stop in load_json(data_dir / "stops" / f"{route_id}.json")["data"]["stops"]
    ]


def load_new_stops(path):
    """Stops added on the map with serve_map.py, shaped like the official ones."""
    if not path or not Path(path).exists():
        return []
    return [
        {"id": f"new_{stop['id']}", "name": "New stop", "lat": stop["lat"], "lng": stop["lng"], "route": None, "sequence": None}
        for stop in load_json(path)
    ]


def cluster_zones(stops, max_diameter_m):
    """Group stops into zones with complete-linkage clustering.

    No two stops in a zone are more than max_diameter_m apart, and the result doesn't
    depend on the order of the stops. Stops at the same coordinates always share a zone.
    Clustering runs separately on each group of stops connected by chains of links
    <= max_diameter_m, since no zone can span two such groups; this gives the same
    result as clustering everything at once, without an all-pairs distance matrix.

    Sets stop["zone"] on every stop and returns a list of zones:
    {"id", "lat", "lng", "diameter_m", "stops"}, where (lat, lng) is the zone's medoid:
    the member location with the smallest total distance to the others.
    """
    locations = sorted({(stop["lat"], stop["lng"]) for stop in stops})
    xyz = to_xyz(locations)
    labels = np.arange(len(locations))  # max_diameter_m == 0: every location is its own zone

    if max_diameter_m > 0:
        n = len(locations)
        pairs = cKDTree(xyz).query_pairs(chord_m(max_diameter_m), output_type="ndarray")
        links = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
        _, group_of = connected_components(links, directed=False)
        order = np.argsort(group_of, kind="stable")
        next_label = 0
        for members in np.split(order, np.flatnonzero(np.diff(group_of[order])) + 1):
            if len(members) == 1:
                sub_labels = np.array([1])
            else:
                # Chord distance is a monotonic function of ground distance, so complete
                # linkage builds the same tree and the cut at chord_m(max) is exact
                tree = linkage(pdist(xyz[members]), method="complete")
                sub_labels = fcluster(tree, chord_m(max_diameter_m), criterion="distance")
            labels[members] = next_label + sub_labels - 1
            next_label += sub_labels.max()

    location_ids_by_label = {}
    for location_id, label in enumerate(labels):
        location_ids_by_label.setdefault(label, []).append(location_id)

    zones = []
    zone_of_location = {}
    for label in sorted(location_ids_by_label):
        location_ids = location_ids_by_label[label]
        distances = ground_m(squareform(pdist(xyz[location_ids])))
        medoid = locations[location_ids[int(distances.sum(axis=1).argmin())]]
        zone_id = len(zones)
        zones.append({"id": zone_id, "lat": medoid[0], "lng": medoid[1], "diameter_m": float(distances.max()), "stops": []})
        for location_id in location_ids:
            zone_of_location[locations[location_id]] = zone_id

    for stop in stops:
        stop["zone"] = zone_of_location[(stop["lat"], stop["lng"])]
        zones[stop["zone"]]["stops"].append(stop)
    return zones


def nearest_stops(blocks, stops):
    """For each block, the distance in meters to the nearest stop and that stop's index."""
    tree = cKDTree(to_xyz([(stop["lat"], stop["lng"]) for stop in stops]))
    chord, nearest = tree.query(to_xyz([(block["lat"], block["lng"]) for block in blocks]))
    return ground_m(chord), nearest


def print_coverage_summary(title, blocks, covered, coverage_m):
    uncovered = [block for block, is_covered in zip(blocks, covered) if not is_covered]
    total_population = sum(block["population"] for block in blocks)
    uncovered_population = sum(block["population"] for block in uncovered)
    print(f"\n{title} - blocks farther than {coverage_m:g} m from every stop:")
    print(f"  Blocks:     {len(uncovered):,} of {len(blocks):,} ({len(uncovered) / len(blocks):.1%})")
    print(f"  Population: {uncovered_population:,} of {total_population:,} ({uncovered_population / total_population:.1%})")


def zone_summary(zones, official, new, max_diameter_m):
    locations_per_zone = np.array([len({(s["lat"], s["lng"]) for s in zone["stops"]}) for zone in zones])
    diameters = np.array([zone["diameter_m"] for zone in zones])
    return {
        "officialStops": len(official),
        "officialLocations": len({(s["lat"], s["lng"]) for s in official}),
        "newStops": len(new),
        "zones": len(zones),
        "maxDiameterM": max_diameter_m,
        "medianLocationsPerZone": float(np.median(locations_per_zone)),
        "maxLocationsPerZone": int(locations_per_zone.max()),
        "medianZoneDiameterM": round(float(np.median(diameters))),
        "largestZoneDiameterM": round(float(diameters.max())),
    }


def print_zone_summary(summary):
    s = summary
    print(f"Stops: {s['officialStops']:,} official ({s['officialLocations']:,} distinct locations) + {s['newStops']:,} new")
    print(f"Zones: {s['zones']:,} (complete linkage, at most {s['maxDiameterM']:g} m between any two stops of a zone)")
    print(f"  Locations per zone: median {s['medianLocationsPerZone']:g}, max {s['maxLocationsPerZone']}")
    print(f"  Zone diameter:      median {s['medianZoneDiameterM']} m, max {s['largestZoneDiameterM']} m")


def assign_demand(blocks, stops, zones, coverage_m):
    """Give each block within coverage_m of a stop to that nearest stop's zone, and sum zone populations."""
    distances, nearest = nearest_stops(blocks, stops)
    for zone in zones:
        zone["population"] = 0
    for block, distance, stop_index in zip(blocks, distances, nearest):
        block["zone"] = stops[stop_index]["zone"] if distance <= coverage_m else None
        if block["zone"] is not None:
            zones[block["zone"]]["population"] += block["population"]

    demand = np.array([zone["population"] for zone in zones])
    total_population = sum(block["population"] for block in blocks)
    summary = {
        "assignedPopulation": int(demand.sum()),
        "totalPopulation": total_population,
        "medianZonePopulation": round(float(np.median(demand))),
        "maxZonePopulation": int(demand.max()),
        "zonesWithoutPopulation": int((demand == 0).sum()),
    }
    print(f"\nDemand - covered blocks assigned to the zone of their nearest stop (official + new):")
    print(f"  Assigned population: {demand.sum():,} of {total_population:,} ({demand.sum() / total_population:.1%})")
    print(
        f"  Per zone: median {summary['medianZonePopulation']:,}, max {summary['maxZonePopulation']:,}; "
        f"zones with no population: {summary['zonesWithoutPopulation']:,}"
    )
    return summary


def save_nodes(path, zones, max_diameter_m, coverage_m):
    save_json(
        {
            "max_diameter_m": max_diameter_m,
            "coverage_m": coverage_m,
            "zones": [
                {
                    "id": zone["id"],
                    "lat": zone["lat"],
                    "lng": zone["lng"],
                    "diameter_m": round(zone["diameter_m"], 1),
                    "population": zone.get("population"),
                    "stops": [stop["id"] for stop in zone["stops"]],
                }
                for zone in zones
            ],
        },
        path,
    )


def load_settings(path):
    """The run's settings from a .env file; see .env for what each one means.

    Missing keys take the defaults below, and an empty path turns that step off. Relative
    paths are relative to the .env file's folder.
    """
    raw = read_env(path)
    unknown = set(raw) - set(SETTINGS)
    if unknown:
        raise ValueError(f"{path}: unknown setting(s) {', '.join(sorted(unknown))}; expected {', '.join(SETTINGS)}")
    folder = Path(path).parent

    def value(key):
        text = raw.get(key, SETTINGS[key][1])
        try:
            return SETTINGS[key][0](text, folder)
        except ValueError:
            raise ValueError(f"{path}: invalid {key}={text!r}") from None

    return SimpleNamespace(**{key.lower(): value(key) for key in SETTINGS})


def _number(text, _):
    return float(text)


def _flag(text, _):
    if text.lower() not in ("true", "false"):
        raise ValueError
    return text.lower() == "true"


def _path(text, folder):
    return str(folder / text) if text else None


def _box(text, _):
    if not text:
        return None
    corners = [float(n) for n in text.split()]
    if len(corners) != 4:
        raise ValueError
    return corners


# KEY: (parser, default)
SETTINGS = {
    "DATA": (_path, "data"),
    "THRESHOLD": (_number, "20"),
    "NO_MERGE": (_flag, "false"),
    "BLOCKS": (_path, ""),
    "COVERAGE": (_number, "200"),
    "METRO_BOX": (_box, ""),
    "NEW_STOPS": (_path, "new_stops.json"),
    "IGNORE_NEW_STOPS": (_flag, "false"),
    "NODES": (_path, ""),
    "GRAPH": (_path, ""),
    "MAP": (_path, ""),
}


if __name__ == "__main__":
    # Settings come from .env next to this script, or from the .env-style file given as the only argument
    env_path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name(".env")
    if not Path(env_path).is_file():
        sys.exit(f"Settings file {env_path} not found")
    try:
        args = load_settings(env_path)
    except ValueError as error:
        sys.exit(str(error))
    print(f"Settings from {env_path}")

    official = load_all_stops(args.data)
    new = [] if args.ignore_new_stops else load_new_stops(args.new_stops)
    stops = official + new
    max_diameter = 0 if args.no_merge else args.threshold
    zones = cluster_zones(stops, max_diameter)
    summary = zone_summary(zones, official, new, max_diameter)
    print_zone_summary(summary)

    blocks = None
    metro_box = (tuple(args.metro_box[:2]), tuple(args.metro_box[2:])) if args.metro_box else None
    if args.blocks:
        from blocks import blocks_in_box, load_blocks

        blocks = load_blocks(args.blocks)
        if metro_box:
            all_count = len(blocks)
            blocks = blocks_in_box(blocks, *metro_box)
            print(f"\nMetro box: kept {len(blocks):,} of {all_count:,} blocks")

        # Coverage uses the real stop positions, not the zone points. The map gets coverage
        # by official stops only and adds the new stops itself, live
        distances, _ = nearest_stops(blocks, official)
        for block, distance in zip(blocks, distances):
            block["covered"] = bool(distance <= args.coverage)
        print_coverage_summary("Official stops", blocks, [block["covered"] for block in blocks], args.coverage)
        if new:
            distances, _ = nearest_stops(blocks, stops)
            print_coverage_summary(f"Official + {len(new)} new stops", blocks, distances <= args.coverage, args.coverage)
        summary |= assign_demand(blocks, stops, zones, args.coverage)

    edges = None
    if args.graph:
        from graph import build_edges, graph_summary, save_graph

        edges = build_edges(stops, args.data)
        summary |= graph_summary(zones, edges)
        save_graph(args.graph, zones, edges, max_diameter)
        print(f"\nGraph saved to {args.graph}")

    if args.nodes:
        save_nodes(args.nodes, zones, max_diameter, args.coverage)
        print(f"\nZones saved to {args.nodes}")

    if args.map:
        from map_stops import draw_map

        official_locations = list(dict.fromkeys((stop["lat"], stop["lng"]) for stop in official))
        new_stop_ids = [stop["id"].removeprefix("new_") for stop in new]
        summary["metroBox"] = metro_box
        draw_map(official_locations, zones, args.map, blocks, args.coverage, metro_box, new_stop_ids, summary, edges)
        print(f"Map saved to {args.map}")
