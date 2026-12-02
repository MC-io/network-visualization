"""Inputs for the TNDP on the street network: candidate nodes for unserved areas, zones that
own every block, candidate links between neighbouring zones, and the existing routes as a
solution on those links. See docs/street_network.md for the method and assumptions.
"""

from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import Delaunay, cKDTree

from clustering import complete_linkage_labels, medoid
from geo import EARTH_RADIUS_M, ground_m, to_xyz
from graph import along_route_m
from json_files import load_json, save_json

# A block more than this far (straight line) from every street node is assigned by
# straight-line distance instead of walking distance along the streets
WALK_SNAP_MAX_M = 200

NO_PATH = "no street path"
NOT_NEIGHBOURS = "not Delaunay neighbours (other zones lie between them)"


def _percentiles(values, digits=1):
    values = np.asarray(values, dtype=float)
    return {f"p{p}": round(float(np.percentile(values, p)), digits) for p in (0, 10, 25, 50, 75, 90, 100)}


def candidate_nodes(blocks, uncovered, streets, max_diameter_m, min_population, basis, quiet=False):
    """Candidate nodes for the blocks that no official stop covers.

    uncovered holds one bool per block; basis says how coverage was measured ("walking"
    or "straight line"), for the report. The uncovered blocks are grouped by complete linkage at max_diameter_m. Every group with
    more than min_population people gets a candidate at its population-weighted medoid (the
    block with the smallest population-weighted distance to the others), moved to the
    nearest point on a street. Returns (candidates, summary).
    """
    uncovered = [block for block, out in zip(blocks, uncovered) if out]
    xyz = to_xyz([(block["lat"], block["lng"]) for block in uncovered])
    labels = complete_linkage_labels(xyz, max_diameter_m)
    members_by_label = {}
    for index, label in enumerate(labels):
        members_by_label.setdefault(label, []).append(index)

    candidates, small_groups, small_population = [], 0, 0
    for label in sorted(members_by_label):
        members = members_by_label[label]
        population = sum(uncovered[i]["population"] for i in members)
        if population <= min_population:
            small_groups += 1
            small_population += population
            continue
        weights = [uncovered[i]["population"] for i in members]
        center, diameter = medoid(xyz[members], weights if population > 0 else None)
        center_block = uncovered[members[center]]
        candidates.append(
            {
                "population": population,
                "blocks": len(members),
                "diameter_m": diameter,
                "medoid": (center_block["lat"], center_block["lng"]),
            }
        )

    if candidates:
        on_street = streets.locate([c["medoid"] for c in candidates])
        for candidate, lat, lng, distance in zip(candidates, on_street.lat, on_street.lng, on_street.distance_m):
            candidate |= {"lat": float(lat), "lng": float(lng), "snap_m": float(distance)}

    uncovered_population = sum(block["population"] for block in uncovered)
    summary = {
        "uncoveredGroups": len(members_by_label),
        "candidates": len(candidates),
        "candidatePopulation": sum(c["population"] for c in candidates),
        "smallGroups": small_groups,
        "smallGroupPopulation": small_population,
        "uncoveredPopulation": uncovered_population,
        "candidateSnapMedianM": round(float(np.median([c["snap_m"] for c in candidates]))) if candidates else None,
        "candidateSnapMaxM": round(float(max(c["snap_m"] for c in candidates))) if candidates else None,
    }
    s = summary
    if quiet:
        return candidates, summary
    print(
        f"\nCandidate nodes - blocks uncovered by {basis}, grouped by complete linkage ({max_diameter_m:g} m), "
        f"groups above {min_population:g} people:"
    )
    print(f"  Groups of uncovered blocks: {s['uncoveredGroups']:,}; candidates: {s['candidates']:,}")
    print(f"  Population in candidate groups: {s['candidatePopulation']:,} of {uncovered_population:,} uncovered")
    print(f"  Left out: {small_groups:,} groups of at most {min_population:g} people ({small_population:,} people)")
    if candidates:
        print(f"  Medoid to nearest street: median {s['candidateSnapMedianM']} m, max {s['candidateSnapMaxM']} m")
    return candidates, summary


def candidate_stops(candidates):
    """The candidates as stops (no route), each on its street."""
    return [
        {"id": f"candidate_{i}", "name": "Candidate", "lat": c["lat"], "lng": c["lng"], "route": None, "sequence": None}
        for i, c in enumerate(candidates)
    ]


def add_candidate_zones(zones, candidates, streets):
    """Add one zone per candidate after the stop zones, and place every zone on its nearest street.

    zones come from build_stops.cluster_zones on the TNDP stops (official and maybe
    hand-placed). Every candidate is more than the coverage distance from every official
    stop, so it gets its own zone instead of being clustered with them. Sets zone["kind"]:
    "official" (has an official stop), "hand_placed" (only stops added on the map) or
    "candidate"; zone["street"] (StreetGraph.locate's edge and fraction, as indices) and
    zone["snap_m"]. Returns the candidates as stops, with stop["zone"] set.
    """
    for zone in zones:
        zone["kind"] = "official" if any(stop["route"] is not None for stop in zone["stops"]) else "hand_placed"
    stops = candidate_stops(candidates)
    for candidate, stop in zip(candidates, stops):
        stop["zone"] = len(zones)
        zones.append(
            {
                "id": len(zones),
                "lat": stop["lat"],
                "lng": stop["lng"],
                "diameter_m": 0.0,
                "stops": [stop],
                "kind": "candidate",
                "candidate": candidate,
            }
        )
    on_street = streets.locate([(zone["lat"], zone["lng"]) for zone in zones])
    for i, zone in enumerate(zones):
        edge = on_street.edge[i]
        zone["street"] = {
            "node": int(streets.osmid[on_street.node[i]]),
            "edge": [int(streets.osmid[streets.edge_u[edge]]), int(streets.osmid[streets.edge_v[edge]])],
            "fraction": round(float(on_street.fraction[i]), 4),
        }
        zone["snap_m"] = float(on_street.distance_m[i])
    return stops


def walk_distances(blocks, stops, streets):
    """Walking distance in meters from each block to its nearest stop location.

    A walk goes straight to the block's nearest street, along the streets, then straight
    from the street to the stop. Blocks farther than WALK_SNAP_MAX_M from every street use
    the straight-line distance to the nearest stop instead. Returns (distinct stop
    locations, walk_m, index of the location walked to, by_street, index of the nearest
    location in a straight line).
    """
    locations = sorted({(stop["lat"], stop["lng"]) for stop in stops})
    block_points = [(block["lat"], block["lng"]) for block in blocks]
    walk_m, source, block_snap_m = streets.walk_to_nearest(locations, block_points)
    straight_m, straight_source = cKDTree(to_xyz(locations)).query(to_xyz(block_points))
    by_street = (block_snap_m <= WALK_SNAP_MAX_M) & np.isfinite(walk_m)
    walk_m = np.where(by_street, walk_m, ground_m(straight_m))
    source = np.where(by_street, source, straight_source)
    return locations, walk_m, source, by_street, straight_source


def assign_blocks(blocks, stops, zones, streets, coverage_m):
    """Give every block to the zone of its nearest stop by walking distance along the streets.

    The walk is measured as in walk_distances. Sets on each block
    "tndp_zone", "walk_m" and "walk" ("street" or "straight"); on each zone "population",
    "block_rows" and "mean_walk_m" (population-weighted, None without population).
    """
    zone_of_location = {(stop["lat"], stop["lng"]): stop["zone"] for stop in stops}
    locations, walk_m, source, by_street, straight_source = walk_distances(blocks, stops, streets)
    block_points = [(block["lat"], block["lng"]) for block in blocks]

    for zone in zones:
        zone["population"] = 0
        zone["block_rows"] = []
    walk_sum = np.zeros(len(zones))
    for block, distance, location, street in zip(blocks, walk_m, source, by_street):
        zone = zones[zone_of_location[locations[location]]]
        block["tndp_zone"] = zone["id"]
        block["walk_m"] = float(distance)
        block["walk"] = "street" if street else "straight"
        zone["population"] += block["population"]
        zone["block_rows"].append(block["row"])
        walk_sum[zone["id"]] += block["population"] * distance
    for zone in zones:
        zone["mean_walk_m"] = float(walk_sum[zone["id"]] / zone["population"]) if zone["population"] else None

    # Straight line to the stop each block walks to, to measure the walking detour
    to_chosen_m = ground_m(np.linalg.norm(to_xyz(block_points) - to_xyz(np.array(locations)[source]), axis=1))
    population = np.array([block["population"] for block in blocks])
    total = int(population.sum())
    other_zone = sum(
        zone_of_location[locations[a]] != zone_of_location[locations[b]] for a, b in zip(source, straight_source)
    )
    zone_population = np.array([zone["population"] for zone in zones])
    within = int(population[walk_m <= coverage_m].sum())
    summary = {
        "tndpBlocks": len(blocks),
        "tndpBlocksByStraightLine": int((~by_street).sum()),
        "tndpBlocksOtherZoneThanStraight": int(other_zone),
        "tndpPopulation": total,
        "tndpPopulationWithinWalk": within,
        "tndpWalkMedianM": round(float(np.median(walk_m))),
        "tndpWalkMeanM": round(float((population * walk_m).sum() / total)),
        "tndpWalkP90M": round(float(np.percentile(walk_m, 90))),
        "tndpDetourMedian": round(float(np.median(walk_m[by_street] / np.maximum(to_chosen_m[by_street], 1))), 2),
        "tndpZonesWithoutPopulation": int((zone_population == 0).sum()),
        "tndpMedianZonePopulation": round(float(np.median(zone_population))),
        "tndpMaxZonePopulation": int(zone_population.max()),
    }
    s = summary
    print(f"\nTNDP zones own every block - nearest stop by walking distance along the streets:")
    print(f"  Blocks: {len(blocks):,} ({s['tndpBlocksByStraightLine']:,} farther than {WALK_SNAP_MAX_M} m from any street, by straight line)")
    print(f"  Blocks whose nearest stop by walking is in another zone than by straight line: {other_zone:,}")
    print(f"  Walk to the zone's nearest stop: median {s['tndpWalkMedianM']} m, population-weighted mean {s['tndpWalkMeanM']} m, 90th percentile {s['tndpWalkP90M']} m")
    print(f"  Median walking / straight-line distance to the same stop: {s['tndpDetourMedian']}")
    print(f"  Population within {coverage_m:g} m walking of a stop: {within:,} of {total:,} ({within / total:.1%})")
    print(
        f"  Per zone: median {s['tndpMedianZonePopulation']:,}, max {s['tndpMaxZonePopulation']:,}; "
        f"zones with no population: {s['tndpZonesWithoutPopulation']:,}"
    )
    return summary


def _project(lat_lng):
    """Flat x, y in meters around the points' mean latitude (enough for a city)."""
    lat, lng = np.radians(np.asarray(lat_lng, dtype=float)).T
    return np.column_stack((EARTH_RADIUS_M * np.cos(lat.mean()) * lng, EARTH_RADIUS_M * lat))


def _components(n, links):
    """Number of connected components and the component of each zone."""
    a = np.array([link["a"] for link in links], dtype=int)
    b = np.array([link["b"] for link in links], dtype=int)
    return connected_components(coo_matrix((np.ones(len(links)), (a, b)), shape=(n, n)), directed=False)


def candidate_links(zones, streets, detour_max, max_link_m):
    """Undirected links between neighbouring zones, weighted by bus travel time along the streets.

    Neighbours are the pairs joined in the Delaunay triangulation of the zone points. A
    link's time is the fastest street path between the two zones' points on their streets.
    A link is dropped if there is no street path, if its straight-line length is over
    max_link_m (0: no limit), or if its shortest street path is more than detour_max times
    the straight line (rivers, ravines). Dropped links that would leave zones cut off are
    then put back, fastest first, until no more groups can be joined; they keep their
    "reason" and get "reinstated": True.
    Returns (links, dropped, components before reinstating), each link
    {"a", "b", "time_min", "street_m", "straight_m"} with a < b, plus "reason" on dropped ones.
    """
    points = [(zone["lat"], zone["lng"]) for zone in zones]
    triangulation = Delaunay(_project(points))
    if len(triangulation.coplanar):
        print(f"  Warning: {len(triangulation.coplanar)} zone points left out of the triangulation (duplicates)")
    pairs = set()
    for simplex in triangulation.simplices:
        for i in range(3):
            pairs.add(tuple(sorted((int(simplex[i]), int(simplex[(i + 1) % 3])))))
    pairs = sorted(pairs)

    xyz = to_xyz(points)
    street_m = streets.between(points, pairs, "length")
    seconds = streets.between(points, pairs, "time")
    links, dropped = [], []
    for (a, b), distance, time in zip(pairs, street_m, seconds):
        link = {"a": a, "b": b, "time_min": time / 60, "street_m": distance, "straight_m": float(ground_m(np.linalg.norm(xyz[a] - xyz[b])))}
        if not np.isfinite(distance):
            dropped.append(link | {"reason": NO_PATH})
        elif max_link_m and link["straight_m"] > max_link_m:
            dropped.append(link | {"reason": f"straight line over {max_link_m / 1000:g} km"})
        elif distance > detour_max * link["straight_m"]:
            dropped.append(link | {"reason": f"street distance over {detour_max:g}x straight line"})
        else:
            links.append(link)

    # Put back the fastest dropped link between any two groups the kept links don't join
    components_before, _ = _components(len(zones), links)

    def find(i):
        while group[i] != i:
            group[i] = group[group[i]]
            i = group[i]
        return i

    group = list(range(len(zones)))
    for link in links:
        group[find(link["a"])] = find(link["b"])
    still_dropped = []
    for link in sorted(dropped, key=lambda link: link["time_min"]):
        a, b = find(link["a"]), find(link["b"])
        if a != b and np.isfinite(link["street_m"]):
            group[a] = b
            links.append(link | {"reinstated": True})
        else:
            still_dropped.append(link)
    links.sort(key=lambda link: (link["a"], link["b"]))
    still_dropped.sort(key=lambda link: (link["a"], link["b"]))
    return links, still_dropped, components_before


def links_summary(zones, links, dropped, components_before):
    """Print and return the connectivity, degrees and travel times of the candidate links."""
    n = len(zones)
    components, component = _components(n, links)
    sizes = np.sort(np.bincount(component))[::-1]
    a = np.array([link["a"] for link in links], dtype=int)
    b = np.array([link["b"] for link in links], dtype=int)
    degree = np.bincount(np.concatenate((a, b)), minlength=n)
    times = np.array([link["time_min"] for link in links])
    straight = np.array([link["straight_m"] for link in links])
    detours = np.array([link["street_m"] / link["straight_m"] for link in links])
    largest = np.argmax(np.bincount(component))
    for zone in zones:
        zone["link_component"] = "main" if component[zone["id"]] == largest else "cut_off"

    reinstated = [link for link in links if link.get("reinstated")]
    reasons = sorted({link["reason"] for link in dropped + reinstated})
    summary = {
        "tndpZones": n,
        "tndpCandidateZones": sum(zone["kind"] == "candidate" for zone in zones),
        "tndpLinks": len(links),
        "tndpDelaunayPairs": len(links) + len(dropped),
        "tndpDropped": len(dropped) + len(reinstated),
        "tndpDroppedByReason": {reason: sum(link["reason"] == reason for link in dropped + reinstated) for reason in reasons},
        "tndpReinstated": len(reinstated),
        "tndpReinstatedByReason": {reason: sum(link["reason"] == reason for link in reinstated) for reason in reasons},
        "tndpComponentsBeforeReinstating": int(components_before),
        "tndpComponents": int(components),
        "tndpComponentSizes": [int(size) for size in sizes[:10]],
        "tndpDegree": _percentiles(degree, 0) | {"histogram": {str(d): int((degree == d).sum()) for d in range(int(degree.max()) + 1)}},
        "tndpLinkTimeMin": _percentiles(times, 2),
        "tndpLinkStreetM": _percentiles([link["street_m"] for link in links], 0),
        "tndpLinkStraightM": _percentiles(straight, 0),
        "tndpLinkDetour": _percentiles(detours, 2),
        "tndpLinksOver3Km": int((straight > 3000).sum()),
    }
    s = summary
    t = s["tndpLinkTimeMin"]
    print(f"\nTNDP candidate links - Delaunay neighbours, weighted by bus travel time along the streets:")
    print(f"  Zones: {n:,} ({s['tndpCandidateZones']:,} candidates); Delaunay pairs: {s['tndpDelaunayPairs']:,}")
    print(f"  Dropped: {s['tndpDropped']:,}, leaving {components_before:,} connected groups")
    for reason in reasons:
        print(f"    {reason}: {s['tndpDroppedByReason'][reason]:,} ({s['tndpReinstatedByReason'][reason]:,} put back)")
    print(f"  Put back to join the groups: {len(reinstated):,} (fastest first); links: {len(links):,}")
    print(f"  Connected components: {components:,} (sizes {', '.join(str(x) for x in s['tndpComponentSizes'])})")
    print(f"  Degree: min {degree.min()}, median {np.median(degree):g}, max {degree.max()}")
    print(f"  Link time (min): min {t['p0']}, p10 {t['p10']}, median {t['p50']}, p90 {t['p90']}, max {t['p100']}")
    st = s["tndpLinkStraightM"]
    print(f"  Link straight-line length (m): median {st['p50']:g}, p90 {st['p90']:g}, max {st['p100']:g}; over 3 km: {s['tndpLinksOver3Km']}")
    print(f"  Street / straight-line distance: median {s['tndpLinkDetour']['p50']}, p90 {s['tndpLinkDetour']['p90']}")
    return summary


def existing_routes(official, tndp_stops, data_dir, zones, links, dropped, max_slowdown):
    """Each current route direction as the sequence of TNDP zones it visits, and as a path of links.

    official is every official stop (in and out of the metro box); tndp_stops are the stops
    the TNDP zones were built from, with stop["zone"] set. Stops outside the box are
    skipped. Consecutive stops in the same zone count as one visit. Every pair of
    consecutive zones with no direct link is filled with the fastest chain of links between
    them, so "path" is a walk on the links. Bounces that only the filling creates are then
    trimmed where that costs at most max_slowdown (see _fill_route). Sets on each route "expanded" (some pair needed filling),
    "trimmed" (bounces removed), "trim_extra_min" (time the trimming added) and
    "revisited_zones" (zones that appear more than once on its path).
    Returns (routes, stats for routes_summary).
    """
    zone_of_stop = {stop["id"]: stop["zone"] for stop in tndp_stops}
    n = len(zones)
    time_of_link = {}
    for link in links:
        time_of_link[(link["a"], link["b"])] = time_of_link[(link["b"], link["a"])] = link["time_min"]

    stops_by_route = {}
    for stop in official:
        stops_by_route.setdefault(stop["route"], []).append(stop)

    routes = []
    for route_id, route_stops in stops_by_route.items():
        route_stops = sorted(route_stops, key=lambda stop: stop["sequence"])
        data = load_json(Path(data_dir) / "stops" / f"{route_id}.json")["data"]
        along = along_route_m(data["geometry"], route_stops)
        inside = [i for i, stop in enumerate(route_stops) if stop["id"] in zone_of_stop]
        visits = []
        for i in inside:
            zone = zone_of_stop[route_stops[i]["id"]]
            if not visits or visits[-1] != zone:
                visits.append(zone)
        routes.append(
            {
                "id": route_id,
                "short_name": data.get("shortName"),
                "long_name": data.get("longName"),
                "agency": data.get("agency"),
                "zones": visits,
                "stops_outside_box": len(route_stops) - len(inside),
                # Along the route's own line, from its first to its last stop in the box
                "geometry_m": along[inside[-1]] - along[inside[0]] if inside else 0.0,
            }
        )

    # Fastest chains of links for the consecutive zone pairs with no direct link
    missing = sorted({pair for route in routes for pair in zip(route["zones"], route["zones"][1:]) if pair not in time_of_link})
    a = [pair[0] for pair in time_of_link]
    b = [pair[1] for pair in time_of_link]
    weights = np.maximum([time_of_link[pair] for pair in time_of_link], 1e-9)
    zone_graph = coo_matrix((weights, (a, b)), shape=(n, n)).tocsr()
    chain = {}
    sources = sorted({pair[0] for pair in missing})
    if sources:
        distance, predecessor = dijkstra(zone_graph, directed=True, indices=sources, return_predecessors=True)
        row_of = {source: i for i, source in enumerate(sources)}
        for source, target in missing:
            row = row_of[source]
            if not np.isfinite(distance[row, target]):
                chain[(source, target)] = None
                continue
            steps = [target]
            while steps[-1] != source:
                steps.append(int(predecessor[row, steps[-1]]))
            chain[(source, target)] = steps[::-1]

    reason_of_pair = {}
    for link in dropped + [link for link in links if link.get("reinstated")]:
        reason_of_pair[(link["a"], link["b"])] = reason_of_pair[(link["b"], link["a"])] = link["reason"]
    stats = {"segments": 0, "without_link": 0, "unreachable": 0, "missing_pairs": len(missing), "by_reason": {}, "max_slowdown": max_slowdown}
    link_graph = nx.Graph()
    link_graph.add_nodes_from(range(n))
    link_graph.add_weighted_edges_from((link["a"], link["b"], link["time_min"]) for link in links)
    for route in routes:
        route["segments_without_link"] = []
        route["unreachable_segments"] = []
        chains = []  # one per pair of consecutive zones, from the first zone to the second
        for pair in zip(route["zones"], route["zones"][1:]):
            stats["segments"] += 1
            if pair in time_of_link:
                chains.append(list(pair))
                continue
            stats["without_link"] += 1
            reason = reason_of_pair.get(pair, NOT_NEIGHBOURS)
            stats["by_reason"][reason] = stats["by_reason"].get(reason, 0) + 1
            route["segments_without_link"].append(list(pair))
            if chain[pair] is None:
                stats["unreachable"] += 1
                route["unreachable_segments"].append(list(pair))
                chains.append(list(pair))  # kept so the path still visits every zone
            else:
                chains.append(chain[pair])
        untrimmed = sum(time_of_link.get(pair, 0.0) for c in chains for pair in zip(c, c[1:]))
        path, route["trimmed"], route["untrimmable"] = _fill_route(chains, link_graph, max_slowdown)
        route["path"] = path
        route["expanded"] = bool(route["segments_without_link"])
        route["revisited_zones"] = sorted(zone for zone in set(path) if path.count(zone) > 1)
        route["time_min"] = sum(time_of_link.get(pair, 0.0) for pair in zip(path, path[1:]))
        route["trim_extra_min"] = route["time_min"] - untrimmed
    return routes, stats


def _assemble(chains):
    """The route's path from its chains: [(zone, gap)] where gap is None for the route's own
    visits and the index of the chain a zone was inserted by otherwise."""
    path = [(chains[0][0], None)] if chains else []
    for gap, chain in enumerate(chains):
        path.extend((zone, gap) for zone in chain[1:-1])
        path.append((chain[-1], None))
    return path


def _fill_route(chains, link_graph, max_slowdown):
    """Trim the X, Y, X bounces on a route's path that only the gap filling creates.

    chains are the fastest chain of links filling each pair of the route's consecutive own
    visits (just the pair when they are linked). Bounces made only
    of own visits are the route's own and are kept. In a filling bounce the middle zone Y
    is always an own visit (a chain is a shortest path, so it never repeats a zone), and an
    outer X was inserted by the chain into or out of Y. That chain is re-filled with the
    fastest chain that avoids X (and every zone avoided before for it), which removes the
    bounce while keeping a valid walk and every own visit. The bounce stays if there is no
    such chain, or if it takes more than max_slowdown times the gap's original fastest chain.
    Repeats until no filling bounce can be trimmed. Returns (path, bounces trimmed,
    bounces left that couldn't be).
    """
    avoid = [set() for _ in chains]
    # Only filled gaps (chains of 3+ zones) are ever re-filled, and those are all reachable
    fastest = [nx.path_weight(link_graph, chain, "weight") if len(chain) > 2 else 0.0 for chain in chains]
    stuck = set()
    trimmed = 0
    while True:
        path = _assemble(chains)
        bounce = next(
            (
                i
                for i in range(len(path) - 2)
                if path[i][0] == path[i + 2][0]
                and any(gap is not None for _, gap in path[i : i + 3])
                and (tuple(path[i : i + 3]) not in stuck)
            ),
            None,
        )
        if bounce is None:
            break
        (x, left_gap), _, (_, right_gap) = path[bounce : bounce + 3]
        changed = False
        for gap in (left_gap, right_gap):
            if gap is None or x in avoid[gap]:
                continue
            start, end = chains[gap][0], chains[gap][-1]
            try:
                view = nx.restricted_view(link_graph, (avoid[gap] | {x}) - {start, end}, [])
                rerouted = nx.dijkstra_path(view, start, end, weight="weight")
            except nx.NetworkXNoPath:
                continue
            if nx.path_weight(link_graph, rerouted, "weight") <= max_slowdown * fastest[gap]:
                avoid[gap].add(x)
                chains[gap] = rerouted
                changed = True
                break
        if changed:
            trimmed += 1
        else:
            stuck.add(tuple(path[bounce : bounce + 3]))
    filling_bounces = sum(
        1 for i in range(len(path) - 2) if path[i][0] == path[i + 2][0] and any(gap is not None for _, gap in path[i : i + 3])
    )
    return [zone for zone, _ in path], trimmed, filling_bounces


def _has_bounce(zones):
    return any(a == c for a, c in zip(zones, zones[2:]))


def calibrate_speed(routes, streets, links, dropped):
    """Set the speed factor so the existing routes average the PMUS speed, and rescale every time.

    The average is the routes' total length along their own route lines over their total
    time on their paths of links. Routes with stops outside the metro box (whose line
    leaves the box) or with no complete path are left out. Uniform scaling doesn't change
    which paths are fastest, so the links and paths stay the same.
    """
    used = [r for r in routes if r["stops_outside_box"] == 0 and r["time_min"] > 0 and not r["unreachable_segments"]]
    km = sum(r["geometry_m"] for r in used) / 1000
    kmh = km / (sum(r["time_min"] for r in used) / 60)
    free_flow_kmh = kmh / streets.speed_factor
    factor = streets.target_kmh / free_flow_kmh
    ratio = streets.speed_factor / factor
    streets.set_speed_factor(factor)
    for item in links + dropped + routes:
        item["time_min"] *= ratio
    for route in routes:
        route["trim_extra_min"] *= ratio

    summary = {
        "calibrationRoutes": len(used),
        "calibrationKm": round(km),
        "routesFreeFlowKmh": round(free_flow_kmh, 1),
        "speedFactor": round(factor, 4),
        "networkBusKmh": round(streets.network_kmh, 1),
    }
    speeds = [kmh for _, kmh in streets.speed_by_type.values()]
    print(f"\nBus speed - calibrated on the existing routes ({streets.profile}):")
    print(f"  Routes used: {len(used):,} of {len(routes):,} (all stops in the metro box), {km:,.0f} km along their route lines")
    print(f"  At free-flow speed they would average {free_flow_kmh:.1f} km/h; factor {streets.target_kmh:g} / {free_flow_kmh:.1f} = {factor:.4f}")
    print(
        f"  Bus speed: existing routes {streets.target_kmh:g} km/h (PMUS), whole network {streets.network_kmh:.1f} km/h "
        f"(road types {min(speeds):.1f} to {max(speeds):.1f} km/h)"
    )
    return summary


def routes_summary(routes, stats):
    """Print and return how the existing routes map onto the links."""
    expanded = [r for r in routes if r["expanded"]]
    trimmed = [r for r in routes if r["trimmed"]]
    revisit_visits = [r for r in routes if len(set(r["zones"])) < len(r["zones"])]
    revisit_path = [r for r in routes if r["revisited_zones"]]
    by_expansion = [r for r in revisit_path if len(set(r["zones"])) == len(r["zones"])]
    bounce_own = [r for r in routes if _has_bounce(r["zones"])]
    bounce_path = [r for r in routes if _has_bounce(r["path"])]
    timed = [r for r in routes if r["time_min"] > 0 and not r["unreachable_segments"]]
    km = sum(r["geometry_m"] for r in timed) / 1000
    hours = sum(r["time_min"] for r in timed) / 60
    s = stats
    summary = {
        "routeDirections": len(routes),
        "routeSegments": s["segments"],
        "routeSegmentsWithoutLink": s["without_link"],
        "routeUniquePairsWithoutLink": s["missing_pairs"],
        "routeSegmentsByReason": s["by_reason"],
        "routeUnreachableSegments": s["unreachable"],
        "routesWithStopsOutsideBox": sum(r["stops_outside_box"] > 0 for r in routes),
        "routesExpanded": len(expanded),
        "routesTrimmed": len(trimmed),
        "bouncesTrimmed": sum(r["trimmed"] for r in routes),
        "bouncesUntrimmable": sum(r["untrimmable"] for r in routes),
        "trimMaxSlowdown": stats["max_slowdown"],
        "routesUntrimmable": sum(r["untrimmable"] > 0 for r in routes),
        "trimExtraMin": round(sum(r["trim_extra_min"] for r in routes), 1),
        "trimExtraMaxMin": round(max(r["trim_extra_min"] for r in routes), 1),
        "routesBouncingInVisits": len(bounce_own),
        "routesBouncingOnPath": len(bounce_path),
        "routesRevisitingInVisits": len(revisit_visits),
        "routesRevisitingOnPath": len(revisit_path),
        "routesRevisitingOnlyByExpansion": len(by_expansion),
        "routeMedianZones": round(float(np.median([len(r["zones"]) for r in routes]))),
        "routeMedianPathZones": round(float(np.median([len(r["path"]) for r in routes]))),
        "routeAllKmh": round(km / hours, 1) if hours else None,
    }
    print(f"\nExisting routes on the TNDP links - zones each route direction visits, in order:")
    print(f"  Route directions: {len(routes):,} ({summary['routesWithStopsOutsideBox']:,} with stops outside the metro box, skipped)")
    print(
        f"  Consecutive zone pairs: {s['segments']:,}; with no direct link: {s['without_link']:,} "
        f"({s['without_link'] / s['segments']:.1%}), {s['missing_pairs']:,} distinct pairs"
    )
    for reason, count in sorted(s["by_reason"].items(), key=lambda item: -item[1]):
        print(f"    {reason}: {count:,}")
    print(f"  Routes expanded with the fastest chain of links: {len(expanded):,} of {len(routes):,}")
    if s["unreachable"]:
        print(f"  Pairs with no chain of links at all: {s['unreachable']:,}")
    print(
        f"  A-B-A bounces made only by the filling, trimmed: {summary['bouncesTrimmed']:,} in {len(trimmed):,} routes; "
        f"left (no chain around them within {summary['trimMaxSlowdown']:g}x): {summary['bouncesUntrimmable']:,} in {summary['routesUntrimmable']:,} routes"
    )
    print(
        f"    Time the trimming added: {summary['trimExtraMin']:,} min over all routes, at most {summary['trimExtraMaxMin']} min on one"
    )
    print(f"  Routes with an A-B-A bounce: {len(bounce_own):,} in their own stop order; {len(bounce_path):,} on the trimmed path")
    print(
        f"  Routes still visiting a zone more than once: {len(revisit_path):,} on the trimmed path "
        f"({len(revisit_visits):,} revisit in their own stop order, {len(by_expansion):,} only because of the filling)"
    )
    print(f"  Zones per route: median {summary['routeMedianZones']} visited, {summary['routeMedianPathZones']} on the path of links")
    print(f"  All routes, length along the route lines / time on the links: {summary['routeAllKmh']} km/h")
    return summary


def save_zones(path, zones, settings):
    save_json(
        settings
        | {
            "zones": [
                {
                    "id": zone["id"],
                    "kind": zone["kind"],
                    "lat": zone["lat"],
                    "lng": zone["lng"],
                    "street": zone["street"],
                    "snap_m": round(zone["snap_m"], 1),
                    "diameter_m": round(zone["diameter_m"], 1),
                    "population": zone["population"],
                    "mean_walk_m": None if zone["mean_walk_m"] is None else round(zone["mean_walk_m"], 1),
                    "stops": [stop["id"] for stop in zone["stops"] if zone["kind"] != "candidate"],
                    "block_rows": zone["block_rows"],
                    **(
                        {
                            "candidate": {
                                "population": zone["candidate"]["population"],
                                "blocks": zone["candidate"]["blocks"],
                                "diameter_m": round(zone["candidate"]["diameter_m"], 1),
                                "medoid": list(zone["candidate"]["medoid"]),
                            }
                        }
                        if zone["kind"] == "candidate"
                        else {}
                    ),
                }
                for zone in zones
            ],
        },
        path,
    )


def save_graph(path, zones, links, dropped, streets, settings):
    def rounded(link):
        return link | {
            "time_min": round(link["time_min"], 3),
            "street_m": round(link["street_m"], 1) if np.isfinite(link["street_m"]) else None,
            "straight_m": round(link["straight_m"], 1),
        }

    save_json(
        settings
        | {
            "directed": False,
            "weight": "time_min: fastest bus time in minutes along the streets between the two zones' street nodes",
            "street_m": "shortest street distance in meters between the same street nodes",
            "speed_by_road_type": {
                hwy: {"km": round(km, 1), "bus_kmh": round(kmh, 2)} for hwy, (km, kmh) in streets.speed_by_type.items()
            },
            "nodes": [
                {
                    "id": zone["id"],
                    "kind": zone["kind"],
                    "lat": zone["lat"],
                    "lng": zone["lng"],
                    "street": zone["street"],
                    "population": zone["population"],
                    "mean_walk_m": None if zone["mean_walk_m"] is None else round(zone["mean_walk_m"], 1),
                }
                for zone in zones
            ],
            "edges": [rounded(link) for link in links],
            "dropped_edges": [rounded(link) for link in dropped],
        },
        path,
    )


def save_routes(path, routes, settings):
    save_json(
        settings
        | {
            "routes": [
                route
                | {
                    "geometry_m": round(route["geometry_m"], 1),
                    "time_min": round(route["time_min"], 2),
                    "trim_extra_min": round(route["trim_extra_min"], 2),
                }
                for route in routes
            ]
        },
        path,
    )
