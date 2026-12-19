"""Coarse zoning for the optimizer: fine TNDP zones grouped into about 100-150 coarse zones.

Coarse zones are connected through the fine links and never cross a district boundary
(INEI district codes of the census blocks), so census figures add up exactly per district.
See docs/coarse_zoning.md for the method and assumptions.
"""

import collections
import heapq

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree

from geo import to_xyz
from json_files import save_json

# Added to every fine zone's population when picking medoids, so zones with no people
# still get a geometric medoid (the member with the smallest total travel time)
TIE_WEIGHT = 1e-3

# A zone that comes back with at most this many zones in between is a short detour, and is
# removed from the simple routes; longer loops are split off as routes of their own
SHORT_BOUNCE_ZONES = 2

# Colours for the map's coarse zones; neighbouring zones always get different ones
PALETTE = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#7f7f7f"]


def travel_times(n, links):
    """Shortest bus time in minutes between every two fine zones, along the fine links."""
    a = [link["a"] for link in links]
    b = [link["b"] for link in links]
    t = [max(link["time_min"], 1e-9) for link in links]
    return dijkstra(coo_matrix((t + t, (a + b, b + a)), shape=(n, n)).tocsr(), directed=False)


def assign_districts(zones, blocks, stops, walk):
    """Give every fine zone a district, and every block a fine zone in its own district.

    A fine zone's district is the one holding most of its blocks' population (then most
    blocks, then the lowest code); a zone with no blocks takes the district of the block
    nearest to it. A block whose fine zone is in another district is given instead to the
    fine zone of its own district whose stop it reaches first on foot (tndp.walk_distances
    on the walk network). Sets zone["district"], block["home_zone"] and block["home_walk_m"]
    (the walk to that zone's nearest stop). Returns a summary.
    """
    import tndp

    blocks_of_zone = collections.defaultdict(list)
    for block in blocks:
        blocks_of_zone[block["tndp_zone"]].append(block)
    for zone in zones:
        population, count = collections.Counter(), collections.Counter()
        for block in blocks_of_zone[zone["id"]]:
            population[block["district"]] += block["population"]
            count[block["district"]] += 1
        zone["district"] = max(count, key=lambda d: (population[d], count[d], -int(d))) if count else None
    empty = [zone for zone in zones if zone["district"] is None]
    if empty:
        _, nearest = cKDTree(to_xyz([(b["lat"], b["lng"]) for b in blocks])).query(to_xyz([(z["lat"], z["lng"]) for z in empty]))
        for zone, index in zip(empty, nearest):
            zone["district"] = blocks[index]["district"]

    moved = collections.defaultdict(list)
    for block in blocks:
        if block["district"] == zones[block["tndp_zone"]]["district"]:
            block["home_zone"], block["home_walk_m"] = block["tndp_zone"], block["walk_m"]
        else:
            moved[block["district"]].append(block)
    for district, district_blocks in sorted(moved.items()):
        district_stops = [stop for stop in stops if zones[stop["zone"]]["district"] == district]
        zone_of_location = {(stop["lat"], stop["lng"]): stop["zone"] for stop in district_stops}
        locations, walk_m, source, _, _ = tndp.walk_distances(district_blocks, district_stops, walk)
        for block, distance, location in zip(district_blocks, walk_m, source):
            block["home_zone"], block["home_walk_m"] = zone_of_location[locations[location]], float(distance)

    moved_blocks = [block for blocks_ in moved.values() for block in blocks_]
    extra = np.array([b["home_walk_m"] - b["walk_m"] for b in moved_blocks]) if moved_blocks else np.zeros(1)
    summary = {
        "fineZonesStraddling": sum(len({b["district"] for b in blocks_of_zone[zone["id"]]}) > 1 for zone in zones),
        "fineZonesWithoutBlocks": len(empty),
        "blocksMoved": len(moved_blocks),
        "populationMoved": sum(b["population"] for b in moved_blocks),
        "movedExtraWalkMedianM": round(float(np.median(extra))),
        "movedExtraWalkMaxM": round(float(extra.max())),
    }
    s = summary
    print(f"\nDistricts - from the INEI district code (UBIGEO) of each census block:")
    print(f"  Districts: {len({z['district'] for z in zones})}; fine zones with blocks of 2+ districts: {s['fineZonesStraddling']:,}")
    print(
        f"  Blocks given to a fine zone of their own district: {s['blocksMoved']:,} ({s['populationMoved']:,} people); "
        f"extra walk median {s['movedExtraWalkMedianM']} m, max {s['movedExtraWalkMaxM']} m"
    )
    return summary


def district_pieces(zones, links):
    """Connected pieces of fine zones within each district, through the fine links: the fewest coarse zones possible."""
    n = len(zones)
    same = [(l["a"], l["b"]) for l in links if zones[l["a"]]["district"] == zones[l["b"]]["district"]]
    graph = coo_matrix((np.ones(len(same)), ([a for a, _ in same], [b for _, b in same])), shape=(n, n))
    return connected_components(graph, directed=False)[0]


def regionalise(zones, links, times, weights, n_coarse, cap_factor, min_population):
    """Group fine zones into n_coarse regions by constrained agglomeration.

    Every fine zone starts as its own region. At each step the two regions merged are
    linked (some fine link joins them), in the same district, and their union adds the
    least to the total population-weighted travel time from every fine zone to its
    region's medoid (the p-median cost). The medoid is the member fine zone with the
    smallest population-weighted travel time to the others. Merges that would make a
    region hold more than cap_factor x the mean population per region are only taken
    when no other merge is left, smallest union first. Ties go to the pair with the
    closest medoids, then the lowest ids, so the result is deterministic.

    A district piece (fine zones linked within one district) with fewer than
    min_population people can't reach that size inside its district, so it is the one
    exception to the district rule: the agglomeration first stops at n_coarse + the number
    of such pieces, then each is merged into the linked region of another district whose
    medoid is closest in travel time.

    Returns (label per fine zone, medoid fine zone per label, exceptions); labels are
    numbered by district, then by lowest fine zone id. Each exception is {"coarse_zone",
    "fine_zones", "district", "population"} for a piece merged across a boundary. Stops
    early, with a warning, if the district pieces can't be merged down to n_coarse.
    """
    n = len(zones)
    w = np.asarray(weights, dtype=float) + TIE_WEIGHT
    cap = cap_factor * w.sum() / n_coarse
    same = [(l["a"], l["b"]) for l in links if zones[l["a"]]["district"] == zones[l["b"]]["district"]]
    _, piece = connected_components(
        coo_matrix((np.ones(len(same)), ([a for a, _ in same], [b for _, b in same])), shape=(n, n)), directed=False
    )
    tiny_pieces = int((np.bincount(piece, weights=np.asarray(weights, dtype=float)) < min_population).sum())
    target = n_coarse + tiny_pieces
    neighbours = collections.defaultdict(set)
    for link in links:
        a, b = link["a"], link["b"]
        if zones[a]["district"] == zones[b]["district"]:
            neighbours[a].add(b)
            neighbours[b].add(a)
    members = {i: [i] for i in range(n)}
    cost = dict.fromkeys(range(n), 0.0)
    medoid = {i: i for i in range(n)}
    population = {i: w[i] for i in range(n)}
    version = dict.fromkeys(range(n), 0)

    def candidate(r, s):
        m = np.array(members[r] + members[s])
        totals = times[np.ix_(m, m)] @ w[m]
        best = int(np.argmin(totals))
        union = population[r] + population[s]
        over = union > cap
        key = (over, union if over else totals[best] - cost[r] - cost[s], times[medoid[r], medoid[s]], min(r, s), max(r, s))
        return key, r, s, version[r], version[s], float(totals[best]), int(m[best])

    heap = [candidate(r, s) for r in range(n) for s in neighbours[r] if r < s]
    heapq.heapify(heap)
    while len(members) > target and heap:
        _, r, s, version_r, version_s, union_cost, union_medoid = heapq.heappop(heap)
        if r not in members or s not in members or version[r] != version_r or version[s] != version_s:
            continue
        members[r] += members.pop(s)
        population[r] += population.pop(s)
        cost[r], medoid[r] = union_cost, union_medoid
        version[r] += 1
        neighbours[r] = (neighbours[r] | neighbours.pop(s)) - {r, s}
        for q in neighbours[r]:
            neighbours[q] = (neighbours[q] - {s}) | {r}
            heapq.heappush(heap, candidate(r, q))
    # Tiny pieces: whole districts pieces left with no same-district neighbour
    linked = collections.defaultdict(set)
    for link in links:
        linked[link["a"]].add(link["b"])
        linked[link["b"]].add(link["a"])
    exceptions = []
    for r in sorted(r for r in members if not neighbours[r] and sum(weights[i] for i in members[r]) < min_population):
        region_of = {i: key for key, ms in members.items() for i in ms}
        hosts = {region_of[j] for i in members[r] for j in linked[i]} - {r}
        if not hosts:
            continue
        host = min(hosts, key=lambda q: (times[medoid[r], medoid[q]], q))
        exceptions.append(
            {
                "host": host,
                "fine_zones": sorted(members[r]),
                "district": zones[members[r][0]]["district"],
                "population": int(round(sum(weights[i] for i in members[r]))),
            }
        )
        members[host] += members.pop(r)
        population[host] += population.pop(r)
        m = np.array(members[host])
        medoid[host] = int(m[int(np.argmin(times[np.ix_(m, m)] @ w[m]))])
    if len(members) > n_coarse:
        print(f"  Warning: only {len(members)} coarse zones possible (district pieces), not {n_coarse}")

    order = sorted(members, key=lambda r: (zones[members[r][0]]["district"], min(members[r])))
    labels = np.empty(n, dtype=int)
    medoids = []
    for label, r in enumerate(order):
        labels[members[r]] = label
        medoids.append(medoid[r])
    for exception in exceptions:
        del exception["host"]
        exception["coarse_zone"] = int(labels[exception["fine_zones"][0]])
    return labels, medoids, exceptions


def coarse_edges(labels, links, times, medoids):
    """Coarse zones joined by at least one fine link, weighted by the bus time between their medoids."""
    count = collections.Counter()
    for link in links:
        a, b = labels[link["a"]], labels[link["b"]]
        if a != b:
            count[(min(a, b), max(a, b))] += 1
    return [
        {"a": int(a), "b": int(b), "time_min": float(times[medoids[a], medoids[b]]), "fine_links": k}
        for (a, b), k in sorted(count.items())
    ]


def _collapse(sequence):
    out = []
    for item in sequence:
        if not out or out[-1] != item:
            out.append(int(item))
    return out


def coarse_routes(routes, labels, edges):
    """Each route's own visits and fine path as sequences of coarse zones (consecutive repeats collapsed)."""
    adjacent = {(e["a"], e["b"]) for e in edges} | {(e["b"], e["a"]) for e in edges}
    out = []
    for route in routes:
        visits = _collapse(labels[z] for z in route["zones"])
        path = _collapse(labels[z] for z in route["path"])
        out.append(
            {
                "id": route["id"],
                # A line is an agency's short name; its directions are separate route entries
                "line": f"{(route.get('agency') or {}).get('id')}|{route['short_name']}",
                "short_name": route["short_name"],
                "long_name": route["long_name"],
                "zones": visits,
                "path": path,
                "non_adjacent_pairs": [[a, b] for a, b in zip(visits, visits[1:]) if (a, b) not in adjacent],
                # The route's time on its fine path, the closest to its modelled bus time
                "fine_time_min": route["time_min"],
                "revisited_zones": sorted(z for z in set(path) if path.count(z) > 1),
            }
        )
    return out


def build(zones, links, routes, blocks, n_coarse, cap_factor, walk_speed_kmh, min_population):
    """Coarse zones, coarse edges and coarse routes for one n_coarse, plus the report figures.

    blocks need "home_zone" and "home_walk_m" (assign_districts). Checks that every coarse
    zone is in one district except the documented exceptions, and that the population of
    the blocks, summed by their own district, equals the census total of each district.
    """
    n = len(zones)
    times = travel_times(n, links)
    weights = np.zeros(n)
    for block in blocks:
        weights[block["home_zone"]] += block["population"]
    labels, medoids, exceptions = regionalise(zones, links, times, weights, n_coarse, cap_factor, min_population)
    meters_per_min = walk_speed_kmh * 1000 / 60

    coarse = []
    for label, medoid in enumerate(medoids):
        fine = [int(i) for i in np.flatnonzero(labels == label)]
        coarse.append(
            {
                "id": label,
                "lat": zones[medoid]["lat"],
                "lng": zones[medoid]["lng"],
                "medoid": int(medoid),
                "district": zones[medoid]["district"],
                "fine_zones": fine,
                "districts": sorted({zones[i]["district"] for i in fine}),
                "exceptions": [e for e in exceptions if e["coarse_zone"] == label],
                "population": 0,
                "block_rows": [],
                "max_time_to_medoid_min": float(times[fine, medoid].max()),
                "_walk_sum": 0.0,
            }
        )
    for block in blocks:
        zone = coarse[labels[block["home_zone"]]]
        zone["population"] += block["population"]
        zone["block_rows"].append(block["row"])
        zone["_walk_sum"] += block["population"] * block["home_walk_m"]
        # Only a zone that absorbed a tiny piece of another district may hold its blocks
        assert block["district"] == zone["district"] or any(block["district"] == e["district"] for e in zone["exceptions"])
    census, by_zone = collections.Counter(), collections.Counter()
    for block in blocks:
        census[block["district"]] += block["population"]
    for zone in coarse:
        assert len(zone["districts"]) == 1 + len({e["district"] for e in zone["exceptions"]})
    block_of_row = {block["row"]: block for block in blocks}
    for zone in coarse:
        for row in zone["block_rows"]:
            by_zone[block_of_row[row]["district"]] += block_of_row[row]["population"]
    assert by_zone == census, "district totals by block differ from the census"
    for zone in coarse:
        walk_sum = zone.pop("_walk_sum")
        zone["mean_walk_m"] = walk_sum / zone["population"] if zone["population"] else None
        zone["mean_walk_min"] = zone["mean_walk_m"] / meters_per_min if zone["population"] else None

    edges = coarse_edges(labels, links, times, medoids)
    croutes = coarse_routes(routes, labels, edges)
    return {
        "labels": labels,
        "medoids": medoids,
        "zones": coarse,
        "edges": edges,
        "routes": croutes,
        "simple_routes": simple_routes(croutes, edges, medoids, times),
        "exceptions": exceptions,
        "times": times,
    }


def remove_bounces(path, max_between=SHORT_BOUNCE_ZONES):
    """Remove every short detour: a zone that comes back with at most max_between zones in between.

    The detour (the zones in between and the repeat) is dropped, so A, B, A becomes A and
    A, B, C, A becomes A. Removing one can make another (an out-and-back spur folds up one
    step at a time), so it repeats until none is left. The result is still a walk on the
    same graph. Returns (path, detours removed).
    """
    path, removed = list(path), 0
    while True:
        cut = next(
            ((i, j) for j in range(len(path)) for i in range(max(0, j - max_between - 1), j - 1) if path[i] == path[j]),
            None,
        )
        if cut is None:
            return path, removed
        i, j = cut
        del path[i + 1 : j + 1]
        removed += 1


def split_loops(path, farthest):
    """Split a path with no short detours into pieces that each visit every zone once.

    At the first zone X that comes back, the loop X ... X becomes its own piece and the
    route goes on from X without it (its short detours removed again). A closed piece,
    one that starts and ends in the same zone, is split at its zone farthest from that
    zone (farthest(start, zones) gives the index). No link is lost: consecutive pieces
    meet at a zone. Pieces of a single zone (no links) are left out. Returns a list of
    (kind, path), kind "main" or "loop", and the number of short detours removed on the way.
    """
    first = {}
    for j, zone in enumerate(path):
        if zone in first:
            i = first[zone]
            main, removed = remove_bounces(path[: i + 1] + path[j + 1 :])
            pieces, more = split_loops(main, farthest)
            return pieces + [("loop", piece) for piece in _split_closed(path[i : j + 1], farthest)], removed + more
        first[zone] = j
    return ([("main", path)] if len(path) > 1 else []), 0


def _split_closed(path, farthest):
    """A closed path (same first and last zone) as two pieces, split at its zone farthest from the start."""
    k = 1 + farthest(path[0], path[1:-1])
    return [path[: k + 1], path[k:]]


def simplify_route(path, time_of, farthest):
    """A route's coarse path as simple pieces: short detours removed, then loops split off.

    Returns ([{"kind", "path", "time_min"}], detours removed).
    """
    path, removed = remove_bounces(path)
    pieces, more = split_loops(path, farthest)
    return [
        {"kind": kind, "path": piece, "time_min": round(sum(time_of[pair] for pair in zip(piece, piece[1:])), 2)}
        for kind, piece in pieces
    ], removed + more


def simple_routes(croutes, edges, medoids, times):
    """Every route's true coarse walk as simple routes (no coarse zone twice in a route).

    Returns {"routes": one entry per original route with its pieces and the time kept,
    "pieces": the flat list of simple routes}.
    """
    time_of = {}
    for e in edges:
        time_of[(e["a"], e["b"])] = time_of[(e["b"], e["a"])] = e["time_min"]

    def farthest(start, zones):
        return int(np.argmax([times[medoids[start], medoids[z]] for z in zones]))

    originals, flat = [], []
    for route in croutes:
        before = sum(time_of[pair] for pair in zip(route["path"], route["path"][1:]))
        pieces, removed = simplify_route(route["path"], time_of, farthest)
        kept = sum(piece["time_min"] for piece in pieces)
        for k, piece in enumerate(pieces):
            flat.append(
                {
                    "id": route["id"] if len(pieces) == 1 else f"{route['id']}-{k + 1}",
                    "route": route["id"],
                    "line": route["line"],
                    "short_name": route["short_name"],
                    "long_name": route["long_name"],
                }
                | piece
            )
        originals.append(
            {
                "id": route["id"],
                "line": route["line"],
                "short_name": route["short_name"],
                "zones_before": len(route["path"]),
                "time_before_min": round(before, 2),
                "pieces": len(pieces),
                "detours_removed": removed,
                "time_kept_min": round(kept, 2),
                "share_kept": round(kept / before, 4) if before else None,
                "fine_time_min": round(route["fine_time_min"], 2),
                "share_of_fine_time": round(kept / route["fine_time_min"], 4) if route["fine_time_min"] else None,
                "too_short": not pieces,
            }
        )
    return {"routes": originals, "pieces": flat}


def simple_routes_summary(simple, label="Simple routes"):
    """Print and return how the simplification changes the routes."""
    originals, pieces = simple["routes"], simple["pieces"]
    share = np.array([r["share_kept"] for r in originals if r["share_kept"] is not None])
    fine_share = np.array([r["share_of_fine_time"] for r in originals if r["share_of_fine_time"] is not None])
    fine = sum(r["fine_time_min"] for r in originals)
    before = sum(r["time_before_min"] for r in originals)
    kept = sum(r["time_kept_min"] for r in originals)
    changed = [r for r in originals if r["pieces"] != 1 or r["detours_removed"]]
    short = [r for r in originals if r["too_short"]]
    summary = {
        "simpleRoutesBefore": len(originals),
        "simpleRoutesAfter": len(pieces),
        "simpleRoutesChanged": len(changed),
        "simpleRoutesSplit": sum(r["pieces"] > 1 for r in originals),
        "simpleLoopPieces": sum(p["kind"] == "loop" for p in pieces),
        "simpleDetoursRemoved": sum(r["detours_removed"] for r in originals),
        "simpleTimeKeptShare": round(kept / before, 4),
        "simpleShareKeptMedian": round(float(np.median(share)), 4),
        "simpleShareKeptMin": round(float(share.min()), 4),
        "simpleRoutesKeeping90": int((share >= 0.9).sum()),
        "simpleTrueWalkVsFine": round(before / fine, 3),
        "simpleShareOfFineTotal": round(kept / fine, 4),
        "simpleShareOfFineMedian": round(float(np.median(fine_share)), 4),
        "simpleRoutesKeeping90OfFine": int((fine_share >= 0.9).sum()),
        "simpleRoutesTooShort": [r["short_name"] for r in short],
        "simplePieceLength": {p: int(np.percentile([len(x["path"]) for x in pieces], q)) for p, q in (("min", 0), ("median", 50), ("max", 100))},
    }
    s = summary
    print(f"\n{label} - short detours (a zone back within {SHORT_BOUNCE_ZONES} zones) removed, longer loops split off:")
    print(
        f"  Routes: {len(originals)} before, {len(pieces)} after ({s['simpleRoutesSplit']} split, {s['simpleLoopPieces']} loop pieces); "
        f"changed: {len(changed)}; short detours removed: {s['simpleDetoursRemoved']}"
    )
    print(
        f"  Route time kept vs the true walks: {s['simpleTimeKeptShare']:.1%} in total; per route median {s['simpleShareKeptMedian']:.1%}, "
        f"min {s['simpleShareKeptMin']:.1%}; routes keeping >= 90%: {s['simpleRoutesKeeping90']} of {len(share)}"
    )
    print(
        f"  The coarse true walks are {s['simpleTrueWalkVsFine']:.2f}x the routes' fine-level time (A-B-A bounces between zone "
        f"centres); against that time the simple routes keep {s['simpleShareOfFineTotal']:.1%} in total, per route median "
        f"{s['simpleShareOfFineMedian']:.1%}; routes keeping >= 90%: {s['simpleRoutesKeeping90OfFine']} of {len(fine_share)}"
    )
    pl = s["simplePieceLength"]
    print(f"  Simple route length in coarse zones: min {pl['min']}, median {pl['median']}, max {pl['max']}")
    names = ", ".join(str(name).encode("ascii", "replace").decode() for name in s["simpleRoutesTooShort"])
    print(f"  Routes left with fewer than 2 coarse zones: {len(short)}" + (f" ({names})" if short else ""))
    return summary


def directions(croutes, simple_of):
    """Lines (agency + short name) with their directions, the overlap of their coarse zones, and one bidirectional route each.

    The overlap of two directions is the Jaccard index of their coarse zone sets (shared /
    all). The bidirectional route of a line is its direction with the most distinct coarse
    zones (then the longest time, then the lowest id), simplified like the others by
    simple_of. Returns (lines, bidirectional simple routes).
    """
    by_line = collections.defaultdict(list)
    for route in croutes:
        by_line[route["line"]].append(route)
    lines, bidir_routes = [], []
    for line in sorted(by_line):
        entries = by_line[line]
        sets = [set(route["path"]) for route in entries]
        overlaps = [len(a & b) / len(a | b) for i, a in enumerate(sets) for b in sets[i + 1 :]]
        chosen = max(entries, key=lambda r: (len(set(r["path"])), len(r["path"]), -entries.index(r)))
        lines.append(
            {
                "line": line,
                "short_name": entries[0]["short_name"],
                "directions": [route["id"] for route in entries],
                "overlap": round(min(overlaps), 3) if overlaps else None,
                "chosen": chosen["id"],
            }
        )
        bidir_routes.append(chosen)
    return lines, simple_of(bidir_routes)


def directions_summary(lines, threshold):
    counts = collections.Counter(len(line["directions"]) for line in lines)
    two = [line["overlap"] for line in lines if len(line["directions"]) == 2]
    low = [line for line in lines if line["overlap"] is not None and line["overlap"] < threshold]
    summary = {
        "lines": len(lines),
        "linesByDirections": {str(k): v for k, v in sorted(counts.items())},
        "directionOverlap": {p: round(float(np.percentile(two, q)), 3) for p, q in (("min", 0), ("p10", 10), ("median", 50), ("max", 100))},
        "linesLowOverlap": [line["short_name"] for line in low],
    }
    s = summary
    print(f"\nDirections - lines (agency + short name) and their route entries:")
    print(f"  Lines: {len(lines)} for {sum(len(l['directions']) for l in lines)} route entries; directions per line: {s['linesByDirections']}")
    o = s["directionOverlap"]
    print(f"  Two-direction lines, overlap of coarse zones (Jaccard): min {o['min']:.0%}, p10 {o['p10']:.0%}, median {o['median']:.0%}, max {o['max']:.0%}")
    print(f"  Lines whose directions overlap under {threshold:.0%} (may need both kept): {len(low)}")
    return summary


def walk_links(result, walk, flat_kmh):
    """Walking time between the centres of every two linked coarse zones, both ways.

    Each centre (the medoid fine zone's point) is placed on the walk network. minutes_tobler
    is the fastest walk with slope (walk.set_tobler) from one centre to the other;
    distance_m is the shortest walking distance and minutes_flat that distance at flat_kmh.
    Returns a list of {"from", "to", "minutes_tobler", "minutes_flat", "distance_m"}.
    """
    zones = result["zones"]
    points = [(z["lat"], z["lng"]) for z in zones]
    pairs = [(e["a"], e["b"]) for e in result["edges"]] + [(e["b"], e["a"]) for e in result["edges"]]
    seconds = walk.tobler_between(points, pairs)
    meters = walk.between(points, pairs, "length")
    out = [
        {
            "from": a,
            "to": b,
            "minutes_tobler": round(t / 60, 2),
            "minutes_flat": round(m / (flat_kmh * 1000 / 60), 2),
            "distance_m": round(m, 1),
        }
        for (a, b), t, m in zip(pairs, seconds, meters)
    ]
    return sorted(out, key=lambda link: (link["from"], link["to"]))


def walk_links_summary(links, zones, elevation_of):
    tobler = np.array([l["minutes_tobler"] for l in links])
    flat = np.array([l["minutes_flat"] for l in links])
    time_of = {(l["from"], l["to"]): l["minutes_tobler"] for l in links}
    pairs = sorted({(min(l["from"], l["to"]), max(l["from"], l["to"])) for l in links})
    asymmetric = sorted(pairs, key=lambda p: -abs(time_of[p] - time_of[p[::-1]]))[:10]
    summary = {
        "walkLinks": len(links),
        "walkLinkToblerMin": {p: round(float(np.percentile(tobler, q)), 1) for p, q in (("min", 0), ("p10", 10), ("median", 50), ("p90", 90), ("max", 100))},
        "walkLinkFlatMin": {p: round(float(np.percentile(flat, q)), 1) for p, q in (("min", 0), ("p10", 10), ("median", 50), ("p90", 90), ("max", 100))},
        "walkLinksUnder15Min": int((tobler <= 15).sum()),
        "walkLinksMostAsymmetric": [],
    }
    for a, b in asymmetric:
        slow, fast = ((a, b), (b, a)) if time_of[(a, b)] > time_of[(b, a)] else ((b, a), (a, b))
        summary["walkLinksMostAsymmetric"].append(
            {
                "slow": list(slow),
                "slow_min": time_of[slow],
                "fast_min": time_of[fast],
                # Elevation of the slow direction's end minus its start (centre to centre)
                "rise_m": round(float(elevation_of[slow[1]] - elevation_of[slow[0]])),
                "districts": [zones[slow[0]]["district"], zones[slow[1]]["district"]],
            }
        )
    s = summary
    t, f = s["walkLinkToblerMin"], s["walkLinkFlatMin"]
    print(f"\nWalking links between linked coarse zones - centre to centre on the walk network, both directions:")
    print(f"  Links: {len(links)} ({len(pairs)} pairs); within 15 min with slope: {s['walkLinksUnder15Min']}")
    print(f"  Tobler minutes: min {t['min']}, p10 {t['p10']}, median {t['median']}, p90 {t['p90']}, max {t['max']}")
    print(f"  Flat (5 km/h) minutes: min {f['min']}, p10 {f['p10']}, median {f['median']}, p90 {f['p90']}, max {f['max']}")
    print(f"  Most asymmetric pairs (slower vs faster direction, min):")
    for x in s["walkLinksMostAsymmetric"]:
        print(
            f"    {x['slow'][0]:>3} -> {x['slow'][1]:<3} {x['slow_min']:>6} vs {x['fast_min']:>6} back "
            f"(rise {x['rise_m']:+.0f} m, {'/'.join(x['districts'])})"
        )
    return summary


def final_routes(result, threshold):
    """Routes for evaluating today's network: one simple route per line, or all its directions if they differ.

    A line whose directions overlap less than threshold (see directions) keeps every
    direction, each simplified; any other line keeps its bidirectional route.
    """
    keep_all = {line["line"] for line in result["lines"] if line["overlap"] is not None and line["overlap"] < threshold}
    chosen = {line["chosen"] for line in result["lines"]}
    selected = [r for r in result["routes"] if (r["line"] in keep_all) or (r["id"] in chosen)]
    final = simple_routes(selected, result["edges"], result["medoids"], result["times"])
    final["lines_with_both_directions"] = sorted(keep_all)
    return final


def final_routes_summary(final, threshold):
    originals, pieces = final["routes"], final["pieces"]
    lengths = np.array([len(p["path"]) for p in pieces])
    fine = sum(r["fine_time_min"] for r in originals)
    kept = sum(r["time_kept_min"] for r in originals)
    share = np.array([r["share_of_fine_time"] for r in originals])
    low = sorted((r for r in originals if r["share_of_fine_time"] < 0.7), key=lambda r: r["share_of_fine_time"])
    summary = {
        "finalLinesBothDirections": len(final["lines_with_both_directions"]),
        "finalDirections": len(originals),
        "finalRoutes": len(pieces),
        "finalRouteLength": {"min": int(lengths.min()), "median": float(np.median(lengths)), "max": int(lengths.max())},
        "finalShareOfFineTotal": round(kept / fine, 4),
        "finalShareOfFine": {p: round(float(np.percentile(share, q)), 4) for p, q in (("min", 0), ("p10", 10), ("median", 50), ("max", 100))},
        "finalRoutesKeeping90OfFine": int((share >= 0.9).sum()),
        "finalRoutesUnder70OfFine": [{"id": r["id"], "short_name": r["short_name"], "share": r["share_of_fine_time"]} for r in low],
    }
    s = summary
    print(f"\nFinal routes for today's network - one simple route per line; both directions where they overlap under {threshold:.0%}:")
    print(
        f"  Lines keeping both directions: {s['finalLinesBothDirections']}; directions used: {len(originals)}; "
        f"routes after simplifying: {len(pieces)}"
    )
    print(f"  Route length in coarse zones: min {lengths.min()}, median {np.median(lengths):g}, max {lengths.max()}")
    f = s["finalShareOfFine"]
    print(
        f"  Route time vs the fine-level time: {s['finalShareOfFineTotal']:.1%} in total; per direction min {f['min']:.1%}, "
        f"p10 {f['p10']:.1%}, median {f['median']:.1%}, max {f['max']:.1%}; keeping >= 90%: {s['finalRoutesKeeping90OfFine']} of {len(share)}"
    )
    print(f"  Keeping under 70% of their fine-level time: {len(low)}")
    for r in low:
        name = str(r["short_name"]).encode("ascii", "replace").decode()  # the console is cp1252
        print(f"    {name} ({r['id']}): {r['share_of_fine_time']:.1%}")
    return summary


def block_walk_links(result, blocks, walk, flat_kmh, off_street_kmh):
    """Add to every walk link (A -> B) the walk from where A's people live to B's centre.

    For each block of A: the Tobler walking time and the walking distance to B's centre
    on the walk network (walk.walk_times_to). Per link, population-weighted: the mean
    Tobler minutes, the mean flat minutes (distance at flat_kmh), and the share of A's
    population within 10 and 15 Tobler minutes of B's centre.
    """
    labels = result["labels"]
    zones = result["zones"]
    blocks_of = collections.defaultdict(list)
    for index, block in enumerate(blocks):
        blocks_of[int(labels[block["home_zone"]])].append(index)
    origins_of = collections.defaultdict(list)
    for link in result["walk_links"]:
        origins_of[link["to"]].extend(blocks_of[link["from"]])
    origins_of = {d: sorted(set(o)) for d, o in origins_of.items()}
    seconds, meters = walk.walk_times_to(
        [(z["lat"], z["lng"]) for z in zones], [(b["lat"], b["lng"]) for b in blocks], origins_of, off_street_kmh
    )
    position = {d: {o: i for i, o in enumerate(origins)} for d, origins in origins_of.items()}
    meters_per_min = flat_kmh * 1000 / 60
    for link in result["walk_links"]:
        a, b = link["from"], link["to"]
        rows = [position[b][o] for o in blocks_of[a]]
        population = np.array([blocks[o]["population"] for o in blocks_of[a]], dtype=float)
        tobler = seconds[b][rows] / 60
        flat = meters[b][rows] / meters_per_min
        total = population.sum()
        link |= {
            "blocks_minutes_tobler": round(float((population * tobler).sum() / total), 2),
            "blocks_minutes_flat": round(float((population * flat).sum() / total), 2),
            "blocks_share_within_10_min": round(float(population[tobler <= 10].sum() / total), 4),
            "blocks_share_within_15_min": round(float(population[tobler <= 15].sum() / total), 4),
        }


def block_walk_links_summary(links):
    centre = np.array([l["minutes_tobler"] for l in links])
    blocks_ = np.array([l["blocks_minutes_tobler"] for l in links])
    flat = np.array([l["blocks_minutes_flat"] for l in links])
    within15 = np.array([l["blocks_share_within_15_min"] for l in links])
    within10 = np.array([l["blocks_share_within_10_min"] for l in links])

    def pct(values):
        return {p: round(float(np.percentile(values, q)), 1) for p, q in (("min", 0), ("p10", 10), ("median", 50), ("p90", 90), ("max", 100))}

    summary = {
        "blockWalkCentreMin": pct(centre),
        "blockWalkToblerMin": pct(blocks_),
        "blockWalkFlatMin": pct(flat),
        "blockWalkRatioMedian": round(float(np.median(blocks_ / centre)), 3),
        "blockWalkShorterThanCentre": int((blocks_ < centre).sum()),
        "blockWalkLinks25Within15": int((within15 >= 0.25).sum()),
        "blockWalkLinks25Within10": int((within10 >= 0.25).sum()),
        "blockWalkShareWithin15Median": round(float(np.median(within15)), 3),
    }
    s = summary
    print(f"\nWalking from where people live - blocks of A to the centre of B, population-weighted, every link A -> B:")
    for name, key in (("Centre to centre (Tobler)", "blockWalkCentreMin"), ("Blocks to centre (Tobler)", "blockWalkToblerMin"), ("Blocks to centre (flat)", "blockWalkFlatMin")):
        v = s[key]
        print(f"  {name:26} min {v['min']}, p10 {v['p10']}, median {v['median']}, p90 {v['p90']}, max {v['max']}")
    print(f"  Blocks / centre-to-centre time: median {s['blockWalkRatioMedian']}; shorter than centre to centre: {s['blockWalkShorterThanCentre']} of {len(links)} links")
    print(
        f"  Links with >= 25% of A's population within 15 min of B's centre: {s['blockWalkLinks25Within15']} of {len(links)} "
        f"(within 10 min: {s['blockWalkLinks25Within10']}); median share within 15 min: {s['blockWalkShareWithin15Median']:.1%}"
    )
    return summary


def exceptions_summary(result):
    print(f"\nDistrict exceptions - district pieces under the minimum population, merged across a boundary:")
    zones = result["zones"]
    for e in result["exceptions"]:
        host = zones[e["coarse_zone"]]
        print(
            f"  {len(e['fine_zones'])} fine zone(s) of district {e['district']} ({e['population']:,} people) "
            f"-> coarse zone {host['id']} (district {host['district']})"
        )
    return {"coarseExceptions": result["exceptions"]}


def tobler_access(result, blocks, stops, walk, flat_kmh, off_street_kmh):
    """Tobler walking time from each block to the nearest stop of its coarse zone, next to the flat time.

    Needs walk.set_tobler. A block's flat time is its walk to its nearest stop (home_walk_m)
    at flat_kmh; that stop is always in the block's coarse zone. Its Tobler time is the
    fastest walk to any stop of the same coarse zone, uphill and downhill as they are
    (the walk at the start of a trip). Its return time is the fastest walk from any stop
    of the same coarse zone back to the block (the walk at the end of a trip, where uphill
    and downhill swap). Sets block["flat_min"], block["tobler_min"] and
    block["tobler_from_stop_min"], and on each coarse zone "mean_walk_tobler_min" and
    "mean_walk_tobler_from_stop_min" (population-weighted).
    """
    labels = result["labels"]
    args = (
        [(stop["lat"], stop["lng"]) for stop in stops],
        [labels[stop["zone"]] for stop in stops],
        [(block["lat"], block["lng"]) for block in blocks],
        [labels[block["home_zone"]] for block in blocks],
        off_street_kmh,
    )
    seconds, _ = walk.tobler_to_nearest(*args)
    seconds_back, _ = walk.tobler_to_nearest(*args, from_sources=True)
    for block, time, back in zip(blocks, seconds, seconds_back):
        block["flat_min"] = block["home_walk_m"] / (flat_kmh * 1000 / 60)
        block["tobler_min"] = float(time) / 60
        block["tobler_from_stop_min"] = float(back) / 60
    for key, field in (("tobler_min", "mean_walk_tobler_min"), ("tobler_from_stop_min", "mean_walk_tobler_from_stop_min")):
        sums = collections.defaultdict(float)
        for block in blocks:
            sums[labels[block["home_zone"]]] += block["population"] * block[key]
        for zone in result["zones"]:
            zone[field] = sums[zone["id"]] / zone["population"] if zone["population"] else None
    return seconds


def _weighted_percentile(values, weights, q):
    order = np.argsort(values)
    values, weights = np.asarray(values)[order], np.asarray(weights, dtype=float)[order]
    cumulative = np.cumsum(weights) - 0.5 * weights
    return float(np.interp(q / 100 * weights.sum(), cumulative, values))


def tobler_summary(result, blocks, walk):
    """Print and return flat vs Tobler access times per district and the zones where slope adds most."""
    rows = []
    for district in sorted({b["district"] for b in blocks}):
        members = [b for b in blocks if b["district"] == district]
        weights = [b["population"] for b in members]
        flat = [b["flat_min"] for b in members]
        tobler = [b["tobler_min"] for b in members]
        rows.append(
            {
                "district": district,
                "population": int(sum(weights)),
                "flatMedian": round(_weighted_percentile(flat, weights, 50), 1),
                "flatP90": round(_weighted_percentile(flat, weights, 90), 1),
                "toblerMedian": round(_weighted_percentile(tobler, weights, 50), 1),
                "toblerP90": round(_weighted_percentile(tobler, weights, 90), 1),
            }
        )
    zones = [z for z in result["zones"] if z["population"]]
    top = sorted(zones, key=lambda z: -(z["mean_walk_tobler_min"] - z["mean_walk_min"]))[:10]
    population = np.array([b["population"] for b in blocks])
    flat = np.array([b["flat_min"] for b in blocks])
    tobler = np.array([b["tobler_min"] for b in blocks])
    back = np.array([b["tobler_from_stop_min"] for b in blocks])
    summary = {
        "toblerByDistrict": rows,
        "toblerTopZones": [
            {
                "id": z["id"],
                "district": z["district"],
                "population": z["population"],
                "flatMin": round(z["mean_walk_min"], 1),
                "toblerMin": round(z["mean_walk_tobler_min"], 1),
                "extraMin": round(z["mean_walk_tobler_min"] - z["mean_walk_min"], 1),
            }
            for z in top
        ],
        "toblerMeanFlatMin": round(float((population * flat).sum() / population.sum()), 2),
        "toblerMeanMin": round(float((population * tobler).sum() / population.sum()), 2),
        "toblerFromStopMeanMin": round(float((population * back).sum() / population.sum()), 2),
        "toblerFromStopMinusToMin": {
            p: round(float(_weighted_percentile(back - tobler, population, q)), 2) for p, q in (("p10", 10), ("median", 50), ("p90", 90))
        },
        "walkSlopeMedian": round(float(np.median(np.abs(walk.edge_slope))), 3),
        "walkSlopeP90": round(float(np.percentile(np.abs(walk.edge_slope), 90)), 3),
    }
    s = summary
    print(f"\nAccess walk with slope (Tobler) - block to the nearest stop of its coarse zone, population-weighted:")
    print(f"  Walk-network segments |slope|: median {s['walkSlopeMedian']:.1%}, p90 {s['walkSlopeP90']:.1%}")
    print(f"  Mean access time: flat {s['toblerMeanFlatMin']} min, Tobler {s['toblerMeanMin']} min, Tobler back from the stop {s['toblerFromStopMeanMin']} min")
    d = s["toblerFromStopMinusToMin"]
    print(f"  Back from the stop minus to the stop, per block: p10 {d['p10']}, median {d['median']}, p90 {d['p90']} min")
    print(f"  {'district':8} {'people':>8}   flat median / p90   Tobler median / p90 (min)")
    for r in rows:
        print(f"  {r['district']:8} {r['population']:>8,}   {r['flatMedian']:>6} / {r['flatP90']:<6}     {r['toblerMedian']:>6} / {r['toblerP90']}")
    print(f"  Coarse zones where slope adds the most (population-weighted mean, min):")
    for z in s["toblerTopZones"]:
        print(f"    zone {z['id']:>3} ({z['district']}, {z['population']:,} people): flat {z['flatMin']}, Tobler {z['toblerMin']} (+{z['extraMin']})")
    return summary


def report(result, n_coarse, total_population, quiet=False):
    """Print and return the figures for one n_coarse."""
    zones, edges, routes = result["zones"], result["edges"], result["routes"]
    k = len(zones)
    population = np.array([z["population"] for z in zones])
    degree = np.bincount([e["a"] for e in edges] + [e["b"] for e in edges], minlength=k)
    graph = coo_matrix((np.ones(len(edges)), ([e["a"] for e in edges], [e["b"] for e in edges])), shape=(k, k))
    components = connected_components(graph, directed=False)[0]
    far = np.array([z["max_time_to_medoid_min"] for z in zones])
    lengths = np.array([len(r["path"]) for r in routes])
    visit_lengths = np.array([len(r["zones"]) for r in routes])
    per_district = collections.Counter(z["district"] for z in zones)
    times = np.array([e["time_min"] for e in edges])
    walk = np.array([z["mean_walk_min"] for z in zones if z["mean_walk_min"] is not None])
    s = {
        "coarseZones": k,
        "coarsePopulation": {"min": int(population.min()), "p10": round(float(np.percentile(population, 10))), "median": round(float(np.median(population))), "max": int(population.max())},
        "coarseZonesUnder1000": int((population < 1000).sum()),
        "coarseExceptionCount": len(result["exceptions"]),
        "coarsePopulationCv": round(float(population.std() / population.mean()), 2),
        "coarsePerDistrict": dict(sorted(per_district.items())),
        "coarseMaxToMedoidMin": {"median": round(float(np.median(far)), 1), "p90": round(float(np.percentile(far, 90)), 1), "max": round(float(far.max()), 1)},
        "coarseEdges": len(edges),
        "coarseDegree": {"min": int(degree.min()), "median": float(np.median(degree)), "max": int(degree.max())},
        "coarseComponents": int(components),
        "coarseEdgeTimeMin": {"median": round(float(np.median(times)), 1), "max": round(float(times.max()), 1)},
        "coarseMeanWalkMin": {"median": round(float(np.median(walk)), 1), "max": round(float(walk.max()), 1)},
        "coarseRouteLength": {p: int(np.percentile(lengths, q)) for p, q in (("min", 0), ("p10", 10), ("median", 50), ("p90", 90), ("max", 100))},
        "coarseRoutesUnder2": int((lengths < 2).sum()),
        "coarseRoutesUnder2Visits": int((visit_lengths < 2).sum()),
        "coarseNonAdjacentPairs": sum(len(r["non_adjacent_pairs"]) for r in routes),
        "coarseRoutesNonAdjacent": sum(bool(r["non_adjacent_pairs"]) for r in routes),
        "coarseRoutesRevisiting": sum(bool(r["revisited_zones"]) for r in routes),
    }
    assert sum(population) == total_population
    if quiet:
        return s
    p, f, rl = s["coarsePopulation"], s["coarseMaxToMedoidMin"], s["coarseRouteLength"]
    print(f"\nCoarse zoning, N_COARSE={n_coarse}:")
    print(f"  Zones: {k}; population min {p['min']:,}, p10 {p['p10']:,}, median {p['median']:,}, max {p['max']:,} (cv {s['coarsePopulationCv']}); under 1,000: {s['coarseZonesUnder1000']}")
    print(f"  Per district: {', '.join(f'{d}: {c}' for d, c in s['coarsePerDistrict'].items())}")
    print(f"  Travel time from a fine zone to its coarse medoid (worst per zone): median {f['median']} min, p90 {f['p90']} min, max {f['max']} min")
    print(f"  Edges: {len(edges)}; degree min {s['coarseDegree']['min']}, median {s['coarseDegree']['median']:g}, max {s['coarseDegree']['max']}; components: {components}")
    print(f"  Edge time: median {s['coarseEdgeTimeMin']['median']} min, max {s['coarseEdgeTimeMin']['max']} min; mean walk per zone: median {s['coarseMeanWalkMin']['median']} min")
    print(f"  Route length in coarse zones (path): min {rl['min']}, p10 {rl['p10']}, median {rl['median']}, p90 {rl['p90']}, max {rl['max']}")
    print(
        f"  Routes under 2 coarse zones: {s['coarseRoutesUnder2']} (by own stops: {s['coarseRoutesUnder2Visits']}); "
        f"non-adjacent consecutive pairs (own stops): {s['coarseNonAdjacentPairs']} in {s['coarseRoutesNonAdjacent']} routes; "
        f"routes revisiting a coarse zone: {s['coarseRoutesRevisiting']}"
    )
    return s


def map_colours(n, edges):
    """A palette index per coarse zone, different from every neighbour's (greedy, in id order)."""
    neighbours = collections.defaultdict(set)
    for e in edges:
        neighbours[e["a"]].add(e["b"])
        neighbours[e["b"]].add(e["a"])
    colour = {}
    for zone in range(n):
        used = {colour[q] for q in neighbours[zone] if q in colour}
        colour[zone] = next(c for c in range(len(PALETTE) + n) if c not in used)
    return [PALETTE[colour[zone] % len(PALETTE)] for zone in range(n)]


SIMPLE_RULE = (
    "short detours (a zone back within 2 zones) removed; at the first zone that comes back after longer, the loop is split off "
    "as its own route and the route goes on from that zone; a route that starts and ends in the same zone is split at its "
    "zone farthest in travel time from that zone"
)


def save(paths, result, fine_zones, blocks, settings):
    zones_path, graph_path, routes_path, simple_path, bidir_path, final_path, walk_path, mapping_path = paths
    zones = result["zones"]
    if zones_path:
        save_json(
            settings
            | {
                "zones": [
                    z
                    | {
                        "max_time_to_medoid_min": round(z["max_time_to_medoid_min"], 2),
                        "mean_walk_m": None if z["mean_walk_m"] is None else round(z["mean_walk_m"], 1),
                        "mean_walk_min": None if z["mean_walk_min"] is None else round(z["mean_walk_min"], 2),
                        "mean_walk_tobler_min": None if z.get("mean_walk_tobler_min") is None else round(z["mean_walk_tobler_min"], 2),
                        "mean_walk_tobler_from_stop_min": None
                        if z.get("mean_walk_tobler_from_stop_min") is None
                        else round(z["mean_walk_tobler_from_stop_min"], 2),
                    }
                    for z in zones
                ]
            },
            zones_path,
        )
    if graph_path:
        save_json(
            settings
            | {
                "directed": False,
                "weight": "time_min: shortest bus time in minutes between the two coarse medoids on the fine graph",
                "nodes": [
                    {k: z.get(k) for k in ("id", "lat", "lng", "medoid", "district", "districts", "population", "mean_walk_min", "mean_walk_tobler_min")}
                    for z in zones
                ],
                "edges": [e | {"time_min": round(e["time_min"], 3)} for e in result["edges"]],
            },
            graph_path,
        )
    if routes_path:
        save_json(settings | {"routes": result["routes"]}, routes_path)
    if simple_path:
        simple = result["simple_routes"]
        save_json(settings | {"rule": SIMPLE_RULE, "routes": simple["pieces"], "originals": simple["routes"]}, simple_path)
    if bidir_path and "bidir" in result:
        save_json(
            settings
            | {
                "rule": "one route per line: its direction with the most distinct coarse zones, simplified as in the simple routes",
                "lines": result["lines"],
                "routes": result["bidir"]["pieces"],
                "originals": result["bidir"]["routes"],
            },
            bidir_path,
        )
    if final_path and "final" in result:
        save_json(
            settings
            | {
                "rule": "one route per line from the bidirectional routes; lines whose directions overlap under "
                "direction_overlap_min keep every direction; all simplified as in the simple routes",
                "lines_with_both_directions": result["final"]["lines_with_both_directions"],
                "routes": result["final"]["pieces"],
                "originals": result["final"]["routes"],
            },
            final_path,
        )
    if walk_path and "walk_links" in result:
        save_json(
            settings
            | {
                "walk": "centre to centre of linked coarse zones on the OSM walk network; minutes_tobler with slope (Copernicus GLO-30), "
                "minutes_flat = distance_m at walk_speed_kmh; not capped. blocks_*: from the blocks of 'from' to the centre of 'to', "
                "population-weighted means (Tobler, and flat at walk_speed_kmh) and the share of the population within 10 and 15 "
                "Tobler minutes",
                "links": result["walk_links"],
            },
            walk_path,
        )
    if mapping_path:
        labels = result["labels"]
        save_json(
            settings
            | {
                "fine_to_coarse": [int(label) for label in labels],
                "fine_district": [zone["district"] for zone in fine_zones],
                # Every block: [CSV row, district, fine zone (TNDP), fine zone it counts in here, coarse zone,
                # walk minutes at the flat speed, walk minutes by Tobler]
                "blocks": [
                    [
                        b["row"], b["district"], b["tndp_zone"], b["home_zone"], int(labels[b["home_zone"]]),
                        round(b["flat_min"], 2) if "flat_min" in b else None,
                        round(b["tobler_min"], 2) if "tobler_min" in b else None,
                    ]
                    for b in blocks
                ],
                # Per block, in the order of "blocks": census population, and the Tobler walk back from
                # the nearest stop of its coarse zone (the walk at the end of a trip; the last "blocks"
                # column is the walk to the stop). Separate lists so the 7 "blocks" columns stay as they were.
                "block_population": [int(b["population"]) for b in blocks],
                "block_tobler_from_stop_min": [
                    round(b["tobler_from_stop_min"], 2) if "tobler_from_stop_min" in b else None for b in blocks
                ],
            },
            mapping_path,
        )
