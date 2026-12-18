"""Street networks from OpenStreetMap for the TNDP: drivable streets with bus travel times,
and the pedestrian network for walking distances.

Each network is downloaded once with OSMnx for the metro box (plus a margin) and cached as
GraphML. Travel times are recomputed on every load, so changing BUS_SPEED_PROFILE needs no
new download. Times start at free-flow speed; set_speed_factor turns them into bus times
(tndp.calibrate_speed picks the factor). See docs/street_network.md for the method and
assumptions.
"""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

from geo import EARTH_RADIUS_M, ground_m, to_xyz

# Commercial speed of public transport in Arequipa from the PMUS (Plan de Movilidad
# Urbana Sostenible), km/h. Bus times are scaled so the existing routes average this
BUS_SPEEDS_KMH = {"peak": 7.3, "offpeak": 23.2}

# Extra margin around the metro box, in degrees (about 1 km), so shortest paths between
# points near the edge of the box can use streets just outside it
DOWNLOAD_MARGIN_DEG = 0.01

# Points along every street are sampled at most this far apart to find the nearest street
SAMPLE_STEP_M = 10

def tobler_kmh(slope):
    """Tobler's hiking function: walking speed in km/h on a slope (rise / run, signed)."""
    return 6 * np.exp(-3.5 * np.abs(np.asarray(slope) + 0.05))


# Weights must be positive: scipy's shortest-path routines skip explicit zero entries
MIN_WEIGHT = 1e-6


def _download(path, metro_box, network_type):
    import osmnx as ox

    (north, west), (south, east) = metro_box
    margin = DOWNLOAD_MARGIN_DEG
    print(f"Downloading the {network_type!r} street network from OpenStreetMap (takes a few minutes)...")
    ox.settings.use_cache = False
    graph = ox.graph_from_bbox(
        bbox=(west - margin, south - margin, east + margin, north + margin), network_type=network_type, simplify=True
    )
    graph.graph["metro_box"] = " ".join(str(c) for c in (north, west, south, east))
    graph.graph["network_type"] = network_type
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(path).with_name(Path(path).name + ".tmp")
    ox.save_graphml(graph, tmp)
    tmp.replace(path)
    return graph


def load_streets(path, metro_box, speed_profile=None, network_type="drive"):
    """An OSMnx network_type ("drive" or "walk") as a StreetGraph, downloading it to path the first time.

    A cached network downloaded for a different metro box or network type is downloaded
    again. speed_profile (a BUS_SPEEDS_KMH key) gives the graph travel times; without it
    (walking) it only has lengths.
    """
    import osmnx as ox

    box_text = " ".join(str(c) for c in (*metro_box[0], *metro_box[1]))
    graph = None
    if Path(path).exists():
        graph = ox.load_graphml(path)
        if graph.graph.get("metro_box") != box_text or graph.graph.get("network_type", "drive") != network_type:
            print(f"{path} was downloaded for another metro box or network type")
            graph = None
    if graph is None:
        graph = _download(path, metro_box, network_type)
    return StreetGraph(graph, speed_profile)


class StreetGraph:
    """An undirected street graph as arrays, with lengths in meters and bus times in seconds.

    Nodes are numbered 0..n-1 (osmid holds their OpenStreetMap ids). length and time are
    symmetric scipy CSR matrices; between two nodes joined by several streets, each keeps
    its own minimum. Without a speed profile (the walking network) there are no times:
    time is None.

    Points (stops, blocks, zones) are placed on their nearest street: locate() finds the
    street segment and how far along it the point is, and the routing methods insert the
    points there as extra nodes. Distances are then measured from the point on the street,
    not from the nearest intersection, which can be hundreds of meters away along an avenue.
    """

    def __init__(self, directed, speed_profile=None):
        import osmnx as ox

        self.profile = speed_profile
        self.downloaded = directed.graph.get("created_date")
        timed = speed_profile is not None
        self.target_kmh = BUS_SPEEDS_KMH[speed_profile] if timed else None

        # One-way streets, measured before the direction is dropped
        lengths = np.array([d["length"] for _, _, d in directed.edges(data=True)])
        oneway = np.array([bool(d.get("oneway")) for _, _, d in directed.edges(data=True)])
        self.oneway_share = float(lengths[oneway].sum() / lengths.sum())

        # Free-flow speeds: maxspeed where tagged, else the mean maxspeed of the road type
        if timed:
            ox.routing.add_edge_speeds(directed)
            ox.routing.add_edge_travel_times(directed)
        undirected = ox.convert.to_undirected(directed)

        self.osmid = np.array(list(undirected.nodes))
        index = {osmid: i for i, osmid in enumerate(self.osmid)}
        self.lat = np.array([undirected.nodes[n]["y"] for n in self.osmid])
        self.lng = np.array([undirected.nodes[n]["x"] for n in self.osmid])

        u, v, length, seconds, highway, shapes = [], [], [], [], [], []
        for a, b, d in undirected.edges(data=True):
            u.append(index[a])
            v.append(index[b])
            length.append(d["length"])
            seconds.append(d["travel_time"] if timed else np.nan)
            highway.append(d["highway"] if isinstance(d["highway"], str) else d["highway"][0])
            shapes.append(np.array(d["geometry"].coords)[:, ::-1] if "geometry" in d else None)
        u, v, length, seconds, highway = np.array(u), np.array(v), np.array(length), np.array(seconds), np.array(highway)

        # Free-flow speeds; bus speeds are these times speed_factor (see set_speed_factor)
        self.speed_factor = 1.0
        if timed:
            self.free_flow_kmh = float(length.sum() / seconds.sum() * 3.6)
            speeds_kmh = length / seconds * 3.6
            self._free_flow_by_type = {
                hwy: (float(length[highway == hwy].sum() / 1000), float(length[highway == hwy].sum() / seconds[highway == hwy].sum() * 3.6))
                for hwy in sorted(set(highway))
            }
            self._free_flow_min_kmh = float(speeds_kmh.min())
            self._free_flow_max_kmh = float(speeds_kmh.max())
        self.street_km = float(length.sum() / 1000)
        self.edge_count = len(length)

        self.edge_u, self.edge_v, self.edge_length, self.edge_time = u, v, length, seconds
        loop = u == v
        self.length = self._symmetric(u[~loop], v[~loop], length[~loop])
        self.time = self._symmetric(u[~loop], v[~loop], seconds[~loop]) if timed else None
        self._sample_streets(shapes)

    def _symmetric(self, u, v, weights):
        """Symmetric CSR matrix keeping the smallest weight between each pair of nodes."""
        n = len(self.osmid)
        a, b = np.minimum(u, v), np.maximum(u, v)
        order = np.lexsort((weights, b, a))
        a, b, weights = a[order], b[order], np.maximum(weights[order], MIN_WEIGHT)
        first = np.concatenate(([True], (np.diff(a) != 0) | (np.diff(b) != 0)))
        a, b, weights = a[first], b[first], weights[first]
        return coo_matrix((np.concatenate((weights, weights)), (np.concatenate((a, b)), np.concatenate((b, a)))), shape=(n, n)).tocsr()

    def _sample_streets(self, shapes):
        """Points at most SAMPLE_STEP_M apart along every street, with their street and fraction along it."""
        points, edges, fractions = [], [], []
        for edge, shape in enumerate(shapes):
            start = (self.lat[self.edge_u[edge]], self.lng[self.edge_u[edge]])
            end = (self.lat[self.edge_v[edge]], self.lng[self.edge_v[edge]])
            if shape is None:
                shape = np.array([start, end])
            elif np.abs(shape[0] - end).sum() < np.abs(shape[0] - start).sum():
                shape = shape[::-1]  # make it run from edge_u to edge_v
            xyz = to_xyz(shape)
            steps = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
            along = np.concatenate(([0.0], np.cumsum(steps)))
            total = max(along[-1], MIN_WEIGHT)
            for i, step in enumerate(steps):
                count = max(1, int(np.ceil(step / SAMPLE_STEP_M)))
                parts = np.arange(count) / count
                points.append(xyz[i] + parts[:, None] * (xyz[i + 1] - xyz[i]))
                fractions.append((along[i] + parts * step) / total)
                edges.append(np.full(count, edge))
            points.append(xyz[-1:])
            fractions.append([1.0])
            edges.append([edge])
        self._sample_xyz = np.vstack(points)
        self._samples = cKDTree(self._sample_xyz)
        self._sample_edge = np.concatenate(edges)
        self._sample_fraction = np.concatenate(fractions)

    def __len__(self):
        return len(self.osmid)

    def set_speed_factor(self, factor):
        """Make every street's bus speed its free-flow speed times factor (times divide by it)."""
        ratio = self.speed_factor / factor
        self.time = self.time * ratio
        self.edge_time = self.edge_time * ratio
        self.speed_factor = factor

    @property
    def network_kmh(self):
        """Length-weighted average bus speed over the whole network (total length / total time)."""
        return self.free_flow_kmh * self.speed_factor

    @property
    def speed_by_type(self):
        """{road type: (km, bus km/h)} at the current speed factor."""
        return {hwy: (km, kmh * self.speed_factor) for hwy, (km, kmh) in self._free_flow_by_type.items()}

    def locate(self, lat_lng):
        """The nearest point on a street to each (lat, lng) point.

        Returns arrays: edge (street segment), fraction (0 at edge_u, 1 at edge_v),
        distance_m (straight line from the point to the street), lat and lng of the point
        on the street, and node (the nearer end of the segment, along it).
        """
        chord, sample = self._samples.query(to_xyz(lat_lng))
        xyz = self._sample_xyz[sample]
        edge = self._sample_edge[sample]
        fraction = self._sample_fraction[sample]
        return SimpleNamespace(
            edge=edge,
            fraction=fraction,
            distance_m=ground_m(chord),
            lat=np.degrees(np.arcsin(np.clip(xyz[:, 2] / EARTH_RADIUS_M, -1, 1))),
            lng=np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0])),
            node=np.where(fraction <= 0.5, self.edge_u[edge], self.edge_v[edge]),
        )

    def _with_points(self, weight, located, pendant):
        """The street graph with each located point inserted on its street as node n + i.

        With pendant, each point also gets a node n + k + i linked to n + i by the point's
        distance to the street, so routes start and end at the point itself.
        """
        full = self.edge_length if weight == "length" else self.edge_time
        return self._point_graph(
            full, full, self.length if weight == "length" else self.time, located, located.distance_m if pendant else None
        )

    def _point_graph(self, forward, backward, streets, located, pendant):
        """Directed CSR of the street graph with each located point inserted on its street as node n + i.

        forward and backward are each street segment's weight from edge_u to edge_v and
        back; streets is the matching n x n matrix (streets[i, j]: weight from i to j). A
        point at fraction f of its segment splits it: u -> point weighs f x forward, point
        -> u f x backward, and so on. pendant, if given, holds a weight per point for an
        extra node n + k + i linked both ways to n + i, so routes start and end at the
        point itself.
        """
        n, k = len(self), len(located.edge)
        edge, f = located.edge, located.fraction
        fwd, bwd = forward[edge], backward[edge]
        u, v = self.edge_u[edge], self.edge_v[edge]
        point = n + np.arange(k)
        loop = u == v
        # On a loop both ends are the same node: keep the shorter way round
        rows = [u, point, point[~loop], v[~loop]]
        cols = [point, u, v[~loop], point[~loop]]
        weights = [
            np.where(loop, np.minimum(f * fwd, (1 - f) * bwd), f * fwd),
            np.where(loop, np.minimum(f * bwd, (1 - f) * fwd), f * bwd),
            ((1 - f) * fwd)[~loop],
            ((1 - f) * bwd)[~loop],
        ]
        # Points on the same street segment are also linked to their neighbours along it
        order = np.lexsort((f, edge))
        same = edge[order][1:] == edge[order][:-1]
        first, second = point[order][:-1][same], point[order][1:][same]
        step = np.diff(f[order])[same]
        rows += [first, second]
        cols += [second, first]
        weights += [step * fwd[order][1:][same], step * bwd[order][1:][same]]
        if pendant is not None:
            rows += [n + k + np.arange(k), point]
            cols += [point, n + k + np.arange(k)]
            weights += [pendant, pendant]
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        weights = np.maximum(np.concatenate(weights), MIN_WEIGHT)
        size = n + k * (2 if pendant is not None else 1)
        streets = streets.tocoo()
        return coo_matrix(
            (np.concatenate((streets.data, weights)), (np.concatenate((streets.row, rows)), np.concatenate((streets.col, cols)))),
            shape=(size, size),
        ).tocsr()

    def set_tobler(self, node_elevation_m):
        """Walking times in seconds by Tobler's hiking function, per direction of each segment.

        A segment's slope is s = (elevation at edge_v - elevation at edge_u) / length, and
        walking speed v = 6 exp(-3.5 |s + 0.05|) km/h, so uphill and downhill differ.
        Sets walk_forward and walk_backward (seconds, edge_u to edge_v and back), and
        walk_time, the directed n x n matrix keeping the fastest segment per ordered pair.
        """
        self.elevation = np.asarray(node_elevation_m, dtype=float)
        slope = (self.elevation[self.edge_v] - self.elevation[self.edge_u]) / np.maximum(self.edge_length, MIN_WEIGHT)
        slope = np.where(self.edge_u == self.edge_v, 0.0, slope)
        self.edge_slope = slope
        self.walk_forward = self.edge_length / (tobler_kmh(slope) / 3.6)
        self.walk_backward = self.edge_length / (tobler_kmh(-slope) / 3.6)
        loop = self.edge_u == self.edge_v
        u, v = self.edge_u[~loop], self.edge_v[~loop]
        rows, cols = np.concatenate((u, v)), np.concatenate((v, u))
        weights = np.maximum(np.concatenate((self.walk_forward[~loop], self.walk_backward[~loop])), MIN_WEIGHT)
        order = np.lexsort((weights, cols, rows))
        rows, cols, weights = rows[order], cols[order], weights[order]
        first = np.concatenate(([True], (np.diff(rows) != 0) | (np.diff(cols) != 0)))
        n = len(self)
        self.walk_time = coo_matrix((weights[first], (rows[first], cols[first])), shape=(n, n)).tocsr()

    def tobler_between(self, points, pairs, chunk=128):
        """Tobler walking time in seconds from point i to point j for each pair (i, j). Needs set_tobler.

        Each point is placed on its nearest path; the distance from the point to the path
        isn't counted. Returns a list in the order of pairs.
        """
        n = len(self)
        graph = self._point_graph(self.walk_forward, self.walk_backward, self.walk_time, self.locate(points), None)
        targets = {}
        for a, b in pairs:
            targets.setdefault(a, set()).add(b)
        sources = sorted(targets)
        result = {}
        for start in range(0, len(sources), chunk):
            part = sources[start : start + chunk]
            for a, row in zip(part, dijkstra(graph, directed=True, indices=n + np.array(part))):
                for b in targets[a]:
                    result[(a, b)] = float(row[n + b])
        return [result[pair] for pair in pairs]

    def walk_times_to(self, destinations, origins, origins_of, off_street_kmh, chunk=16):
        """Walking time with slope and walking distance from origin points to each destination point.

        Needs set_tobler. origins_of[d] lists the indices of the origins wanted for
        destination d. Both measures include the straight legs between each point and its
        path; on those legs Tobler time uses off_street_kmh. Returns (seconds, meters), each
        a dict d -> array in the order of origins_of[d].
        """
        n, dn = len(self), len(destinations)
        located = self.locate(list(destinations) + list(origins))
        k = len(located.edge)
        # Reversed, so one search from a destination gives every origin's time to it
        tobler = self._point_graph(
            self.walk_forward, self.walk_backward, self.walk_time, located, located.distance_m / (off_street_kmh / 3.6)
        ).T.tocsr()
        length = self._with_points("length", located, pendant=True)
        seconds, meters = {}, {}
        wanted = [d for d in range(dn) if len(origins_of.get(d, ()))]
        for start in range(0, len(wanted), chunk):
            part = wanted[start : start + chunk]
            indices = n + k + np.array(part)
            times = dijkstra(tobler, directed=True, indices=indices)
            distances = dijkstra(length, directed=False, indices=indices)
            for row, d in enumerate(part):
                ends = n + k + dn + np.asarray(origins_of[d])
                seconds[d], meters[d] = times[row, ends], distances[row, ends]
        return seconds, meters

    def tobler_to_nearest(self, sources, source_group, targets, target_group, off_street_kmh, from_sources=False):
        """Tobler walking time in seconds from each target point to the nearest source point of its group.

        Needs set_tobler. The straight legs between a point and its street are walked at
        off_street_kmh (no slope is known there). One search per group, from its sources,
        on the reversed graph, so times run from target to source. With from_sources the
        search runs on the graph itself, so times run the other way: from the nearest
        source to each target (uphill and downhill swap). Returns (seconds per target,
        index into sources per target).
        """
        n, s = len(self), len(sources)
        located = self.locate(list(sources) + list(targets))
        k = len(located.edge)
        graph = self._point_graph(
            self.walk_forward, self.walk_backward, self.walk_time, located, located.distance_m / (off_street_kmh / 3.6)
        )
        reverse = graph if from_sources else graph.T.tocsr()
        source_group, target_group = np.asarray(source_group), np.asarray(target_group)
        seconds = np.full(k - s, np.inf)
        nearest = np.full(k - s, -1)
        for group in np.unique(target_group):
            group_sources = np.flatnonzero(source_group == group)
            group_targets = np.flatnonzero(target_group == group)
            if not len(group_sources):
                continue
            time, _, source = dijkstra(
                reverse, directed=True, indices=n + k + group_sources, min_only=True, return_predecessors=True
            )
            ends = n + k + s + group_targets
            seconds[group_targets] = time[ends]
            nearest[group_targets] = np.where(source[ends] >= 0, source[ends] - n - k, -1)
        return seconds, nearest

    def walk_to_nearest(self, sources, targets):
        """Walking distance in meters from each target point to the nearest source point.

        A walk goes straight from the point to its nearest street, along the streets, and
        straight from the street to the source. Returns (distance, index into sources,
        each target's distance to its street); unreachable targets get inf and -1.
        """
        n, s = len(self), len(sources)
        located = self.locate(list(sources) + list(targets))
        k = len(located.edge)
        graph = self._with_points("length", located, pendant=True)
        distance, _, source = dijkstra(graph, directed=False, indices=n + k + np.arange(s), min_only=True, return_predecessors=True)
        ends = n + k + s + np.arange(k - s)
        source = source[ends]
        return distance[ends], np.where(source >= 0, source - n - k, -1), located.distance_m[s:]

    def between(self, points, pairs, weight, chunk=128):
        """Shortest street distance (weight="length", meters) or bus time ("time", seconds) for pairs of points.

        Each point is placed on its nearest street; the distance from the point to the street
        isn't counted. pairs are (i, j) indices into points. Returns a list in the order of pairs.
        """
        n = len(self)
        graph = self._with_points(weight, self.locate(points), pendant=False)
        targets = {}
        for a, b in pairs:
            targets.setdefault(a, set()).add(b)
        sources = sorted(targets)
        result = {}
        for start in range(0, len(sources), chunk):
            part = sources[start : start + chunk]
            for a, row in zip(part, dijkstra(graph, directed=False, indices=n + np.array(part))):
                for b in targets[a]:
                    result[(a, b)] = float(row[n + b])
        return [result[pair] for pair in pairs]

    def summary(self):
        return {
            "streetNodes": len(self),
            "streetEdges": self.edge_count,
            "streetKm": round(self.street_km),
            "onewayShare": round(self.oneway_share, 3),
            "speedProfile": self.profile,
            "busSpeedKmh": self.target_kmh,
            "freeFlowKmh": round(self.free_flow_kmh, 1),
            "speedFactor": round(self.speed_factor, 3),
            "networkBusKmh": round(self.network_kmh, 1),
        }

    def print_summary(self):
        print(f"\nStreet network - OpenStreetMap drivable streets, simplified and undirected:")
        print(f"  Nodes: {len(self):,}; street segments: {self.edge_count:,}; {self.street_km:,.0f} km")
        print(f"  One-way streets: {self.oneway_share:.1%} of street length (treated as two-way)")
        print(
            f"  Free-flow speed: network average {self.free_flow_kmh:.1f} km/h "
            f"(per street: {self._free_flow_min_kmh:.0f} to {self._free_flow_max_kmh:.0f} km/h)"
        )
