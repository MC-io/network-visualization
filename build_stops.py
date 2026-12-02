import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

from clustering import complete_linkage_labels, medoid
from env_file import read_env
from geo import ground_m, to_xyz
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

    Sets stop["zone"] on every stop and returns a list of zones:
    {"id", "lat", "lng", "diameter_m", "stops"}, where (lat, lng) is the zone's medoid:
    the member location with the smallest total distance to the others.
    """
    locations = sorted({(stop["lat"], stop["lng"]) for stop in stops})
    xyz = to_xyz(locations)
    labels = complete_linkage_labels(xyz, max_diameter_m)

    location_ids_by_label = {}
    for location_id, label in enumerate(labels):
        location_ids_by_label.setdefault(label, []).append(location_id)

    zones = []
    zone_of_location = {}
    for label in sorted(location_ids_by_label):
        location_ids = location_ids_by_label[label]
        center, diameter = medoid(xyz[location_ids])
        lat, lng = locations[location_ids[center]]
        zone_id = len(zones)
        zones.append({"id": zone_id, "lat": lat, "lng": lng, "diameter_m": diameter, "stops": []})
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
    return {"blocks": len(uncovered), "population": uncovered_population}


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


def build_tndp(args, official, new, blocks, metro_box, max_diameter_m):
    """Street network, candidate nodes, zones owning every block, candidate links and existing routes.

    Prints the reports and saves the TNDP outputs that are set; with N_COARSE set, also builds
    the coarse zoning (build_coarse). Returns (summary, (zones, links, dropped), coarse result or None).
    """
    import tndp
    from blocks import blocks_in_box
    from streets import load_streets

    streets = load_streets(args.streets, metro_box, args.bus_speed_profile)
    streets.print_summary()
    summary = streets.summary()
    # Walking distances use the pedestrian network, or the drivable one if WALK_STREETS is empty
    if args.walk_streets:
        walk = load_streets(args.walk_streets, metro_box, network_type="walk")
        print(f"\nWalking network - OpenStreetMap pedestrian network, simplified and undirected:")
        print(f"  Nodes: {len(walk):,}; segments: {walk.edge_count:,}; {walk.street_km:,.0f} km")
    else:
        walk = streets
        print(f"\nWalking network: WALK_STREETS is empty, so walks use the drivable streets")
    summary |= {"walkNetwork": "walk" if args.walk_streets else "drive", "walkNodes": len(walk), "walkKm": round(walk.street_km)}

    # Candidates for the blocks farther than COVERAGE on foot from every official stop; the
    # straight-line choice is kept for the comparison only
    _, walk_official, *_ = tndp.walk_distances(blocks, official, walk)
    candidates, candidate_summary = tndp.candidate_nodes(
        blocks, walk_official > args.coverage, streets, max_diameter_m, args.min_pop, "walking"
    )
    summary |= candidate_summary
    straight_candidates, _ = tndp.candidate_nodes(
        blocks, [not block["covered"] for block in blocks], streets, max_diameter_m, args.min_pop, "straight line", quiet=True
    )

    # The rule-based candidates against the stops added by hand (even if IGNORE_NEW_STOPS is set)
    hand_placed = load_new_stops(args.new_stops)
    compared = {
        "Official": [],
        "Rule": tndp.candidate_stops(candidates),
        "RuleStraight": tndp.candidate_stops(straight_candidates),
        "HandPlaced": hand_placed,
    }
    labels = {
        "Official": "official stops only",
        "Rule": f"official + {len(candidates)} candidates (by walking)",
        "RuleStraight": f"official + {len(straight_candidates)} candidates (by straight line)",
        "HandPlaced": f"official + {len(hand_placed)} hand-placed stops",
    }
    population = np.array([block["population"] for block in blocks])
    total_population = int(population.sum())
    print(f"\nCoverage compared - population farther than {args.coverage:g} m from every stop:")
    print(f"  {'':48} {'straight line':>24}   {'walking':>24}")
    for key, extra in compared.items():
        distances, _ = nearest_stops(blocks, official + extra)
        _, walk_m, *_ = tndp.walk_distances(blocks, official + extra, walk)
        straight = int(population[distances > args.coverage].sum())
        walking = int(population[walk_m > args.coverage].sum())
        summary[f"uncovered{key}"] = straight
        summary[f"uncoveredWalk{key}"] = walking
        summary[f"stops{key}"] = len(extra)
        print(
            f"  {labels[key] + ':':48} {straight:>9,} ({straight / total_population:5.1%}) "
            f"{(distances > args.coverage).sum():>5,} blk   {walking:>9,} ({walking / total_population:5.1%}) "
            f"{(walk_m > args.coverage).sum():>5,} blk"
        )

    # TNDP nodes: official stops in the box plus either the rule-based candidates or the hand-placed stops
    extra = [] if args.candidate_rule else new
    in_box = blocks_in_box(official + extra, *metro_box)
    tndp_stops = [dict(stop) for stop in in_box]
    official_in_box = sum(stop["route"] is not None for stop in tndp_stops)
    print(
        f"\nTNDP nodes: {official_in_box:,} of {len(official):,} official stops in the metro box + "
        + (f"{len(candidates):,} rule-based candidates" if args.candidate_rule else f"{len(tndp_stops) - official_in_box:,} hand-placed stops")
    )
    zones = cluster_zones(tndp_stops, max_diameter_m)
    tndp_stops += tndp.add_candidate_zones(zones, candidates if args.candidate_rule else [], streets)
    summary["tndpOfficialStops"] = official_in_box
    summary |= tndp.assign_blocks(blocks, tndp_stops, zones, walk, args.coverage)

    # Links and route paths are found at free-flow speed; the calibration then rescales every
    # time uniformly, which doesn't change which paths are fastest
    links, dropped, components_before = tndp.candidate_links(zones, streets, args.detour_max, args.max_link_m)
    routes, route_stats = tndp.existing_routes(official, tndp_stops, args.data, zones, links, dropped, args.trim_max_slowdown)
    summary |= tndp.calibrate_speed(routes, streets, links, dropped)
    summary |= tndp.links_summary(zones, links, dropped, components_before)
    summary |= tndp.routes_summary(routes, route_stats)

    settings = {
        "max_diameter_m": max_diameter_m,
        "coverage_m": args.coverage,
        "metro_box": [list(corner) for corner in metro_box],
        "candidate_rule": args.candidate_rule,
        "min_pop": args.min_pop,
        "speed_profile": args.bus_speed_profile,
        "bus_speed_kmh": streets.target_kmh,
        "speed_calibration": "existing routes average bus_speed_kmh (length along their route lines / time on their paths)",
        "speed_factor": round(streets.speed_factor, 4),
        "network_bus_kmh": round(streets.network_kmh, 2),
        "detour_max": args.detour_max,
        "max_link_m": args.max_link_m,
        "trim_max_slowdown": args.trim_max_slowdown,
        "osm_downloaded": streets.downloaded,
        "walk_network": "walk" if args.walk_streets else "drive",
        "candidates_by": "walking",
    }
    for path, save, *data in [
        (args.zones_tndp, tndp.save_zones, zones),
        (args.graph_tndp, tndp.save_graph, zones, links, dropped, streets),
        (args.routes_existing, tndp.save_routes, routes),
    ]:
        if path:
            save(path, *data, settings)
            print(f"Saved {path}")

    coarse_result = None
    if args.n_coarse:
        coarse_summary, coarse_result = build_coarse(args, zones, links, routes, blocks, tndp_stops, walk, settings)
        summary |= coarse_summary
    return summary, (zones, links, dropped), coarse_result


def build_coarse(args, zones, links, routes, blocks, stops, walk, settings):
    """Coarse zones for the optimizer: reports every N in N_COARSE_COMPARE and saves N_COARSE.

    For N_COARSE it also reports the district exceptions, the simple routes, the lines and
    their directions with one bidirectional route each, and, with DEM set, the Tobler
    access times and the walking links between linked coarse zones. Returns (summary for N_COARSE,
    coarse.build result with map colours).
    """
    import coarse

    summary = coarse.assign_districts(zones, blocks, stops, walk)
    pieces = coarse.district_pieces(zones, links)
    summary["districtPieces"] = int(pieces)
    print(f"  Fine zones linked within each district form {pieces} pieces: the fewest coarse zones possible")
    total_population = sum(block["population"] for block in blocks)

    results = {}
    for n in dict.fromkeys(list(args.n_coarse_compare) + [args.n_coarse]):
        results[n] = coarse.build(zones, links, routes, blocks, n, args.coarse_pop_cap, args.walk_speed_kmh, args.coarse_min_pop)
        figures = coarse.report(results[n], n, total_population)
        if n == args.n_coarse:
            summary |= figures | {"nCoarse": n}
    result = results[args.n_coarse]
    summary |= coarse.exceptions_summary(result)
    summary |= coarse.simple_routes_summary(result["simple_routes"])
    result["lines"], result["bidir"] = coarse.directions(
        result["routes"], lambda routes_: coarse.simple_routes(routes_, result["edges"], result["medoids"], result["times"])
    )
    summary |= coarse.directions_summary(result["lines"], args.direction_overlap_min)
    summary |= {f"bidir{k[0].upper()}{k[1:]}": v for k, v in coarse.simple_routes_summary(result["bidir"], "Bidirectional routes").items()}
    result["final"] = coarse.final_routes(result, args.direction_overlap_min)
    summary |= coarse.final_routes_summary(result["final"], args.direction_overlap_min)

    if args.dem:
        import dem
        from streets import tobler_kmh

        elevation = dem.Elevation(dem.download(args.dem, args.metro_box_corners))
        walk.set_tobler(elevation(np.column_stack((walk.lat, walk.lng))))
        coarse.tobler_access(result, blocks, stops, walk, args.walk_speed_kmh, float(tobler_kmh(0)))
        summary |= coarse.tobler_summary(result, blocks, walk)
        result["walk_links"] = coarse.walk_links(result, walk, args.walk_speed_kmh)
        centres = elevation([(z["lat"], z["lng"]) for z in result["zones"]])
        summary |= coarse.walk_links_summary(result["walk_links"], result["zones"], centres)
        coarse.block_walk_links(result, blocks, walk, args.walk_speed_kmh, float(tobler_kmh(0)))
        summary |= coarse.block_walk_links_summary(result["walk_links"])

    coarse_settings = settings | {
        "n_coarse": args.n_coarse,
        "coarse_pop_cap": args.coarse_pop_cap,
        "walk_speed_kmh": args.walk_speed_kmh,
        "coarse_min_pop": args.coarse_min_pop,
        "tobler": "v = 6 exp(-3.5 |s + 0.05|) km/h on each walk segment, s = rise / length from Copernicus GLO-30" if args.dem else None,
        "districts": "INEI district code (UBIGEO) of each census block; a fine zone takes its blocks' main district",
        "method": "constrained agglomeration: linked, same-district regions merged by least p-median travel-time cost, population cap",
    }
    paths = (
        args.zones_coarse,
        args.graph_coarse,
        args.routes_coarse,
        args.routes_coarse_simple,
        args.routes_coarse_bidir,
        args.routes_coarse_final,
        args.walk_links_coarse,
        args.fine_to_coarse,
    )
    coarse.save(paths, result, zones, blocks, coarse_settings)
    for path in paths:
        if path:
            print(f"Saved {path}")
    result["colours"] = coarse.map_colours(len(result["zones"]), result["edges"])
    return summary, result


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

    args = SimpleNamespace(**{key.lower(): value(key) for key in SETTINGS})
    args.metro_box_corners = (tuple(args.metro_box[:2]), tuple(args.metro_box[2:])) if args.metro_box else None
    return args


def _number(text, _):
    return float(text)


def _flag(text, _):
    if text.lower() not in ("true", "false"):
        raise ValueError
    return text.lower() == "true"


def _path(text, folder):
    return str(folder / text) if text else None


def _profile(text, _):
    from streets import BUS_SPEEDS_KMH

    if text not in BUS_SPEEDS_KMH:
        raise ValueError
    return text


def _int(text, _):
    value = int(text)
    if value < 0:
        raise ValueError
    return value


def _int_list(text, _):
    return [_int(item, _) for item in text.split()]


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
    "STREETS": (_path, ""),
    "WALK_STREETS": (_path, ""),
    "BUS_SPEED_PROFILE": (_profile, "peak"),
    "CANDIDATE_RULE": (_flag, "true"),
    "MIN_POP": (_number, "200"),
    "DETOUR_MAX": (_number, "2"),
    "MAX_LINK_M": (_number, "3000"),
    "TRIM_MAX_SLOWDOWN": (_number, "1.25"),
    "N_COARSE": (_int, "0"),
    "N_COARSE_COMPARE": (_int_list, ""),
    "COARSE_POP_CAP": (_number, "2"),
    "COARSE_MIN_POP": (_number, "1000"),
    "DEM": (_path, ""),
    "WALK_SPEED_KMH": (_number, "5"),
    "ZONES_COARSE": (_path, ""),
    "GRAPH_COARSE": (_path, ""),
    "ROUTES_COARSE": (_path, ""),
    "ROUTES_COARSE_SIMPLE": (_path, ""),
    "ROUTES_COARSE_BIDIR": (_path, ""),
    "ROUTES_COARSE_FINAL": (_path, ""),
    "DIRECTION_OVERLAP_MIN": (_number, "0.7"),
    "WALK_LINKS_COARSE": (_path, ""),
    "FINE_TO_COARSE": (_path, ""),
    "ZONES_TNDP": (_path, ""),
    "GRAPH_TNDP": (_path, ""),
    "ROUTES_EXISTING": (_path, ""),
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

    tndp_result = coarse_result = None
    if args.streets:
        if blocks is None or metro_box is None:
            sys.exit("STREETS needs BLOCKS and METRO_BOX")
        tndp_summary, tndp_result, coarse_result = build_tndp(args, official, new, blocks, metro_box, max_diameter)
        summary |= tndp_summary

    if args.nodes:
        save_nodes(args.nodes, zones, max_diameter, args.coverage)
        print(f"\nZones saved to {args.nodes}")

    if args.map:
        from map_stops import draw_map

        official_locations = list(dict.fromkeys((stop["lat"], stop["lng"]) for stop in official))
        new_stop_ids = [stop["id"].removeprefix("new_") for stop in new]
        summary["metroBox"] = metro_box
        draw_map(official_locations, zones, args.map, blocks, args.coverage, metro_box, new_stop_ids, summary, edges, tndp_result, coarse_result)
        print(f"Map saved to {args.map}")
