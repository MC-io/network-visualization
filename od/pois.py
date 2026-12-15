"""Trip-attraction proxies for the coarse zones: OpenStreetMap points of interest and,
when available, school enrolment from the MINEDU ESCALE padron.

The POIs are downloaded once with OSMnx for the metro box and cached as JSON (only the
tags the categories need). Categories are decided when the cache is read, so changing
CATEGORY_RULES needs no new download. Each POI goes to the coarse zone of its nearest
census block, so it also lands in the block's own district (see docs/od_matrix_plan.md).
"""

import datetime
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from geo import ground_m, to_xyz
from json_files import load_json, save_json

# What is downloaded: OSMnx tags (True = any value)
OSM_TAGS = {
    "amenity": [
        "school", "kindergarten", "university", "college",
        "hospital", "clinic", "doctors", "dentist",
        "marketplace", "bank", "townhall", "courthouse", "public_building",
        "restaurant", "fast_food", "cafe",
    ],
    "shop": True,
    "office": True,
    "landuse": ["industrial", "commercial", "retail"],
}
KEPT_TAGS = ("amenity", "shop", "office", "landuse")

# category: (test on the tags, measure). The first matching rule wins. "count" adds 1 per
# feature; "hectares" adds the feature's area (polygons only), for land-use areas where a
# count would mean nothing
CATEGORY_RULES = [
    ("education", lambda t: t.get("amenity") in ("school", "kindergarten"), "count"),
    ("higher_education", lambda t: t.get("amenity") in ("university", "college"), "count"),
    ("health", lambda t: t.get("amenity") in ("hospital", "clinic", "doctors", "dentist"), "count"),
    ("markets", lambda t: t.get("amenity") == "marketplace" or t.get("shop") in ("mall", "supermarket", "department_store"), "count"),
    ("offices", lambda t: "office" in t or t.get("amenity") in ("bank", "townhall", "courthouse", "public_building"), "count"),
    ("shops", lambda t: "shop" in t, "count"),
    ("food", lambda t: t.get("amenity") in ("restaurant", "fast_food", "cafe"), "count"),
    ("industrial_ha", lambda t: t.get("landuse") == "industrial", "hectares"),
    ("commercial_ha", lambda t: t.get("landuse") in ("commercial", "retail"), "hectares"),
]
CATEGORIES = [name for name, _, _ in CATEGORY_RULES]

# Projected CRS for areas and centroids (UTM zone 19S covers Arequipa)
UTM_CRS = "EPSG:32719"


def download(path, metro_box):
    import osmnx as ox

    (north, west), (south, east) = metro_box
    print("Downloading OpenStreetMap points of interest (takes a minute or two)...")
    ox.settings.use_cache = False
    gdf = ox.features_from_bbox(bbox=(west, south, east, north), tags=OSM_TAGS)
    projected = gdf.to_crs(UTM_CRS)
    centroids = projected.geometry.centroid.to_crs("EPSG:4326")
    areas = projected.geometry.area
    features = []
    for (element, osm_id), point, area, (_, row) in zip(gdf.index, centroids, areas, gdf.iterrows()):
        tags = {key: str(row[key]) for key in KEPT_TAGS if key in row and isinstance(row[key], str)}
        features.append([element, int(osm_id), round(point.y, 7), round(point.x, 7), round(float(area), 1), tags])
    features.sort(key=lambda f: (f[0], f[1]))
    data = {
        "downloaded": datetime.date.today().isoformat(),
        "metro_box": [north, west, south, east],
        "tags": OSM_TAGS,
        "columns": ["element", "osm_id", "lat", "lng", "area_m2", "tags"],
        "features": features,
    }
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    save_json(data, path)
    return data


def load_pois(path, metro_box):
    """The cached POIs, downloading them to path the first time (or if the box or tags changed)."""
    (north, west), (south, east) = metro_box
    if Path(path).exists():
        data = load_json(path)
        if data["metro_box"] == [north, west, south, east] and data["tags"] == OSM_TAGS:
            return data
        print(f"{path} was downloaded for another metro box or tag list")
    return download(path, metro_box)


def classify(tags):
    for name, test, measure in CATEGORY_RULES:
        if test(tags):
            return name, measure
    return None, None


def poi_points(pois):
    """The cached OSM features as (lat, lng, category, amount) points, plus the unclassified count."""
    points, unclassified = [], 0
    for _, _, lat, lng, area, tags in pois["features"]:
        name, measure = classify(tags)
        if name is None:
            unclassified += 1
        elif measure == "count":
            points.append((lat, lng, name, 1.0))
        elif area > 0:  # a land-use point has no area
            points.append((lat, lng, name, area / 10_000))
    return points, unclassified


# ESCALE padron (MINEDU): NIV_MOD codes per census study age group. Universities are not in
# the padron (they come from SUNEDU); OSM higher_education stands in for them
ENROLMENT_GROUPS = {
    "enrol_3_12": ("A1", "A2", "A3", "A5", "B0", "E0", "E1", "E2"),  # inicial, primaria, especial
    "enrol_13_18": ("F0",),  # secundaria
    "enrol_19plus": ("K0", "P0", "T0", "S0", "M0", "L0", "D1", "D2"),  # superior no universitaria, CETPRO, CEBA
}
ENROLMENT_CATEGORIES = list(ENROLMENT_GROUPS)


SCHOOL_FIELDS = ["NIV_MOD", "TALUM", "NLAT_IE", "NLONG_IE", "ESTADO"]


def find_school_file(path):
    """The padron file: path itself, or the only .dbf/.csv in the folder path (None if there is none)."""
    path = Path(path)
    if path.is_file():
        return str(path)
    if not path.is_dir():
        return None
    files = sorted(f for f in path.iterdir() if f.suffix.lower() in (".dbf", ".csv"))
    if len(files) > 1:
        raise ValueError(f"{path} holds several padron files ({', '.join(f.name for f in files)}); keep one")
    return str(files[0]) if files else None


def school_points(path):
    """ESCALE padron rows as (lat, lng, enrolment group, students) points.

    Reads the padron of the Censo Educativo (Padron.dbf in 00_Padron.zip, which has TALUM;
    the weekly Padron_web.dbf does not) or a CSV with the same fields: NIV_MOD, TALUM,
    NLAT_IE, NLONG_IE and, when present, ESTADO ("1" = active). Rows without coordinates or
    students, or of another level, are skipped and counted.
    """
    if str(path).lower().endswith(".dbf"):
        import pyogrio

        fields = list(pyogrio.read_info(path)["fields"])
        if "TALUM" not in fields:
            raise ValueError(f"{path} has no TALUM (enrolment) field: use the Censo Educativo padron (00_Padron.zip)")
        frame = pyogrio.read_dataframe(path, columns=[f for f in SCHOOL_FIELDS if f in fields], read_geometry=False)
        rows = frame.to_dict("records")
    else:
        import csv

        with open(path, encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
    group_of = {code: group for group, codes in ENROLMENT_GROUPS.items() for code in codes}
    points, skipped = [], 0
    for row in rows:
        group = group_of.get(str(row.get("NIV_MOD", "")).strip())
        try:
            lat, lng, students = float(row["NLAT_IE"]), float(row["NLONG_IE"]), float(row["TALUM"])
        except (KeyError, TypeError, ValueError):
            group = None
        if group is None or str(row.get("ESTADO", "1")).strip() != "1" or students <= 0 or not lat or not lng:
            skipped += 1
            continue
        points.append((lat, lng, group, students))
    return points, skipped


def aggregate(points, blocks, block_coarse, categories, max_block_m):
    """Per category, the amount in each (coarse zone, district) pair.

    points are (lat, lng, category, amount); blocks are those of fine_to_coarse.json (with
    "lat", "lng", "district"), block_coarse their coarse zones. A point goes to its nearest
    block, unless that is farther than max_block_m. Returns ({category: {(zone, district):
    amount}}, report).
    """
    amounts = {name: {} for name in categories}
    report = {name: {"features": 0, "far_from_blocks": 0, "amount": 0.0} for name in categories}
    if points:
        tree = cKDTree(to_xyz([(b["lat"], b["lng"]) for b in blocks]))
        distances, nearest = tree.query(to_xyz([(lat, lng) for lat, lng, _, _ in points]))
        for (_, _, name, amount), distance, index in zip(points, ground_m(distances), nearest):
            if distance > max_block_m:
                report[name]["far_from_blocks"] += 1
                continue
            key = (int(block_coarse[index]), blocks[index]["district"])
            amounts[name][key] = amounts[name].get(key, 0.0) + amount
            report[name]["features"] += 1
            report[name]["amount"] += amount
    for name in categories:
        report[name]["zones_with_any"] = len({zone for zone, _ in amounts[name]})
        report[name]["amount"] = round(report[name]["amount"], 2)
    return amounts, report
