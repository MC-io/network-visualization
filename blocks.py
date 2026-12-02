import csv


def load_blocks(path):
    # X is longitude, Y is latitude, T_TOTAL is the block's population, UBIGEO the INEI code
    # of its district (leading zero lost to Excel). MANZANA_ID isn't unique, so "row" (the
    # 0-based data row in the CSV) is the block's key
    with open(path, encoding="utf-8-sig", newline="") as f:
        return [
            {
                "id": row["MANZANA_ID"],
                "row": i,
                "lat": float(row["Y"]),
                "lng": float(row["X"]),
                "population": int(row["T_TOTAL"]),
                "district": row["UBIGEO"].zfill(6),
            }
            for i, row in enumerate(csv.DictReader(f))
        ]


def blocks_in_box(blocks, nw, se):
    """Keep only blocks (or anything else with "lat" and "lng") inside the box with corners nw=(lat, lng) and se=(lat, lng)."""
    (north, west), (south, east) = nw, se
    if north <= south or west >= east:
        raise ValueError(f"Northwest corner {nw} must be north and west of southeast corner {se}")
    return [b for b in blocks if south <= b["lat"] <= north and west <= b["lng"] <= east]
