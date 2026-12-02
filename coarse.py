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
                "short_name": route["short_name"],
                "long_name": route["long_name"],
                "zones": visits,
                "path": path,
                "non_adjacent_pairs": [[a, b] for a, b in zip(visits, visits[1:]) if (a, b) not in adjacent],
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
        "simple_routes": simple_routes(croutes, edges),
        "exceptions": exceptions,
        "times": times,
    }


def erase_loops(path):
    """The path with every loop cut out: when a zone comes back, drop everything since its first visit.

    The result visits each zone once and is still a walk on the same graph: the zone
    after the cut follows the reappearing zone, as it did in the original path.
    """
    out, position = [], {}
    for zone in path:
        if zone in position:
            for dropped in out[position[zone] + 1 :]:
                del position[dropped]
            del out[position[zone] + 1 :]
        else:
            position[zone] = len(out)
            out.append(zone)
    return out


def simple_routes(croutes, edges):
    """Each coarse route path with its loops erased, and its time on the coarse graph before and after."""
    time_of = {}
    for e in edges:
        time_of[(e["a"], e["b"])] = time_of[(e["b"], e["a"])] = e["time_min"]
    out = []
    for route in croutes:
        simple = erase_loops(route["path"])
        before = sum(time_of[pair] for pair in zip(route["path"], route["path"][1:]))
        after = sum(time_of[pair] for pair in zip(simple, simple[1:]))
        out.append(
            {
                "id": route["id"],
                "short_name": route["short_name"],
                "long_name": route["long_name"],
                "path": simple,
                "zones_before": len(route["path"]),
                "zones_after": len(simple),
                "time_before_min": round(before, 2),
                "time_after_min": round(after, 2),
                "too_short": len(simple) < 2,
            }
        )
    return out


def simple_routes_summary(result):
    """Print and return how much erasing loops changes the routes."""
    routes = result["simple_routes"]
    changed = [r for r in routes if r["zones_after"] < r["zones_before"]]
    change = np.array([r["time_after_min"] - r["time_before_min"] for r in changed])
    share = np.array([(r["time_after_min"] - r["time_before_min"]) / r["time_before_min"] for r in changed if r["time_before_min"]])
    removed = np.array([r["zones_before"] - r["zones_after"] for r in changed])
    short = [r for r in routes if r["too_short"]]
    summary = {
        "simpleRoutesChanged": len(changed),
        "simpleZonesRemovedMedian": float(np.median(removed)) if len(changed) else 0,
        "simpleZonesRemovedMax": int(removed.max()) if len(changed) else 0,
        "simpleTimeChangeMedianMin": round(float(np.median(change)), 1) if len(changed) else 0,
        "simpleTimeChangeMaxMin": round(float(change.min()), 1) if len(changed) else 0,
        "simpleTimeChangeMedianShare": round(float(np.median(share)), 3) if len(share) else 0,
        "simpleTimeChangeMaxShare": round(float(share.min()), 3) if len(share) else 0,
        "simpleRoutesTooShort": [r["short_name"] for r in short],
    }
    s = summary
    print(f"\nSimple routes - coarse paths with every loop cut out (no coarse zone twice):")
    print(
        f"  Routes changed: {len(changed)} of {len(routes)}; zones removed per changed route: median {s['simpleZonesRemovedMedian']:g}, "
        f"max {s['simpleZonesRemovedMax']}"
    )
    print(
        f"  Route time change on the coarse graph: median {s['simpleTimeChangeMedianMin']} min "
        f"({s['simpleTimeChangeMedianShare']:.1%}), largest {s['simpleTimeChangeMaxMin']} min ({s['simpleTimeChangeMaxShare']:.1%})"
    )
    print(f"  Routes left with fewer than 2 coarse zones: {len(short)}" + (f" ({', '.join(map(str, s['simpleRoutesTooShort']))})" if short else ""))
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
    fastest walk to any stop of the same coarse zone, uphill and downhill as they are.
    Sets block["flat_min"] and block["tobler_min"], and on each coarse zone
    "mean_walk_tobler_min" (population-weighted).
    """
    labels = result["labels"]
    seconds, _ = walk.tobler_to_nearest(
        [(stop["lat"], stop["lng"]) for stop in stops],
        [labels[stop["zone"]] for stop in stops],
        [(block["lat"], block["lng"]) for block in blocks],
        [labels[block["home_zone"]] for block in blocks],
        off_street_kmh,
    )
    for block, time in zip(blocks, seconds):
        block["flat_min"] = block["home_walk_m"] / (flat_kmh * 1000 / 60)
        block["tobler_min"] = float(time) / 60
    sums = collections.defaultdict(float)
    for block in blocks:
        sums[labels[block["home_zone"]]] += block["population"] * block["tobler_min"]
    for zone in result["zones"]:
        zone["mean_walk_tobler_min"] = sums[zone["id"]] / zone["population"] if zone["population"] else None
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
        "walkSlopeMedian": round(float(np.median(np.abs(walk.edge_slope))), 3),
        "walkSlopeP90": round(float(np.percentile(np.abs(walk.edge_slope), 90)), 3),
    }
    s = summary
    print(f"\nAccess walk with slope (Tobler) - block to the nearest stop of its coarse zone, population-weighted:")
    print(f"  Walk-network segments |slope|: median {s['walkSlopeMedian']:.1%}, p90 {s['walkSlopeP90']:.1%}")
    print(f"  Mean access time: flat {s['toblerMeanFlatMin']} min, Tobler {s['toblerMeanMin']} min")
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


def save(paths, result, fine_zones, blocks, settings):
    zones_path, graph_path, routes_path, simple_path, mapping_path = paths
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
        save_json(settings | {"loops": "erased: when a coarse zone comes back, everything since its first visit is cut", "routes": result["simple_routes"]}, simple_path)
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
            },
            mapping_path,
        )
