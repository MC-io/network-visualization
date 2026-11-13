from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from geo import ground_m, to_xyz
from json_files import load_json, save_json


def along_route_m(geometry, stops):
    """Distance in meters along the route's geometry from its start to each stop.

    The stops must be in sequence order. Every stop sits exactly on a vertex of its
    route's geometry; each one is searched for from the previous stop's vertex onwards,
    since a route can pass the same point twice.
    """
    segments = ground_m(np.linalg.norm(np.diff(to_xyz(geometry), axis=0), axis=1))
    cumulative = np.concatenate(([0.0], np.cumsum(segments)))
    vertices = [tuple(point) for point in geometry]
    distances, vertex = [], 0
    for stop in stops:
        try:
            vertex = vertices.index((stop["lat"], stop["lng"]), vertex)
        except ValueError:
            raise ValueError(f"Stop {stop['id']} is not on its route's geometry after the previous stop") from None
        distances.append(float(cumulative[vertex]))
    return distances


def build_edges(stops, data_dir):
    """Directed edges between zones, from the order in which each route visits them.

    Consecutive stops of a route in the same zone count as one visit, so there are no
    self-loops. On each route, an edge runs from the route's first stop in the from-zone
    to its first stop in the to-zone, measured along the route's geometry. An edge used
    by several routes (or several times by one route) is weighted by the mean of those
    distances. New stops are on no route, so they add no edges.

    Needs stop["zone"] (set by cluster_zones). Returns a list sorted by (from, to) of
    {"from", "to", "distance_m", "routes": [{"route", "from_stop", "to_stop", "distance_m"}]}.
    """
    stops_by_route = {}
    for stop in stops:
        if stop["route"] is not None:
            stops_by_route.setdefault(stop["route"], []).append(stop)

    uses_by_edge = {}
    for route_id, route_stops in stops_by_route.items():
        route_stops = sorted(route_stops, key=lambda stop: stop["sequence"])
        geometry = load_json(Path(data_dir) / "stops" / f"{route_id}.json")["data"]["geometry"]
        along = along_route_m(geometry, route_stops)
        entry_stop, entry_m = route_stops[0], along[0]
        for stop, at_m in zip(route_stops[1:], along[1:]):
            if stop["zone"] != entry_stop["zone"]:
                uses_by_edge.setdefault((entry_stop["zone"], stop["zone"]), []).append(
                    {"route": route_id, "from_stop": entry_stop["id"], "to_stop": stop["id"], "distance_m": at_m - entry_m}
                )
                entry_stop, entry_m = stop, at_m

    return [
        {"from": source, "to": target, "distance_m": float(np.mean([use["distance_m"] for use in uses])), "routes": uses}
        for (source, target), uses in sorted(uses_by_edge.items())
    ]


def graph_summary(zones, edges):
    """Print and return the size and connectivity of the zone graph.

    Sets zone["graph"] on every zone: "connected" if it is in the largest strongly
    connected group, "no_edges" if no route links it, or "cut_off" otherwise.
    """
    sources = np.array([edge["from"] for edge in edges], dtype=int)
    targets = np.array([edge["to"] for edge in edges], dtype=int)
    has_edges = np.zeros(len(zones), dtype=bool)
    has_edges[sources] = True
    has_edges[targets] = True
    links = coo_matrix((np.ones(len(edges)), (sources, targets)), shape=(len(zones), len(zones)))
    _, component = connected_components(links, directed=True, connection="strong")
    distances = np.array([edge["distance_m"] for edge in edges])
    largest = np.bincount(component).argmax()
    for zone in zones:
        if not has_edges[zone["id"]]:
            zone["graph"] = "no_edges"
        else:
            zone["graph"] = "connected" if component[zone["id"]] == largest else "cut_off"

    summary = {
        "graphEdges": len(edges),
        "sharedEdges": sum(len({use["route"] for use in edge["routes"]}) > 1 for edge in edges),
        "medianEdgeM": round(float(np.median(distances))),
        "longestEdgeM": round(float(distances.max())),
        "zonesWithoutEdges": int((~has_edges).sum()),
        "newOnlyZonesWithoutEdges": sum(
            not has_edges[zone["id"]] and all(stop["route"] is None for stop in zone["stops"]) for zone in zones
        ),
        "largestStronglyConnected": int(np.bincount(component).max()),
    }
    s = summary
    print("\nGraph - directed edges between zones, weighted by mean distance along the routes:")
    print(f"  Nodes: {len(zones):,}; edges: {s['graphEdges']:,} ({s['sharedEdges']:,} used by 2+ routes)")
    print(f"  Edge distance: median {s['medianEdgeM']:,} m, longest {s['longestEdgeM']:,} m")
    print(f"  Zones with no edges: {s['zonesWithoutEdges']:,} ({s['newOnlyZonesWithoutEdges']:,} of them only new stops, which are on no route)")
    print(f"  Largest strongly connected group (all reach each other): {s['largestStronglyConnected']:,} of {len(zones):,} zones")
    return summary


def save_graph(path, zones, edges, max_diameter_m):
    save_json(
        {
            "max_diameter_m": max_diameter_m,
            "weight": "distance_m: mean distance in meters along the routes that use the edge",
            "nodes": [{"id": zone["id"], "lat": zone["lat"], "lng": zone["lng"], "population": zone.get("population")} for zone in zones],
            "edges": [
                {
                    "from": edge["from"],
                    "to": edge["to"],
                    "distance_m": round(edge["distance_m"], 1),
                    "routes": [{**use, "distance_m": round(use["distance_m"], 1)} for use in edge["routes"]],
                }
                for edge in edges
            ],
        },
        path,
    )
