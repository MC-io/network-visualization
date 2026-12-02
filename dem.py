"""Copernicus DEM GLO-30 elevations for the study area.

The tiles (1 x 1 degree, 1 arc-second, about 30 m) come from the public AWS bucket, no key
needed, and are cached in the DEM folder. build_stops.py downloads missing tiles itself;
this script can also be run alone to download them:

    python dem.py [settings.env]

GLO-30 is a surface model (DSM): it includes buildings and trees, not only the ground.
"""

import math
import sys
from pathlib import Path

import numpy as np

BUCKET = "https://copernicus-dem-30m.s3.amazonaws.com"

# Same margin as the street networks (streets.DOWNLOAD_MARGIN_DEG), so every node has a tile
MARGIN_DEG = 0.01


def tile_name(lat_floor, lng_floor):
    """The GLO-30 name of the tile whose south-west corner is (lat_floor, lng_floor), e.g. S17 W072."""
    ns = "N" if lat_floor >= 0 else "S"
    ew = "E" if lng_floor >= 0 else "W"
    return f"Copernicus_DSM_COG_10_{ns}{abs(lat_floor):02d}_00_{ew}{abs(lng_floor):03d}_00_DEM"


def tiles_for_box(metro_box):
    (north, west), (south, east) = metro_box
    lats = range(math.floor(south - MARGIN_DEG), math.floor(north + MARGIN_DEG) + 1)
    lngs = range(math.floor(west - MARGIN_DEG), math.floor(east + MARGIN_DEG) + 1)
    return [tile_name(lat, lng) for lat in lats for lng in lngs]


def download(folder, metro_box):
    """Download the tiles covering the metro box that aren't in folder yet. Returns their paths."""
    import requests

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    paths = []
    for name in tiles_for_box(metro_box):
        path = folder / f"{name}.tif"
        if not path.exists():
            print(f"Downloading DEM tile {name} from {BUCKET} ...")
            tmp = path.with_name(path.name + ".tmp")
            with requests.get(f"{BUCKET}/{name}/{name}.tif", stream=True, timeout=120) as response:
                response.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in response.iter_content(chunk_size=1 << 20):
                        f.write(chunk)
            tmp.replace(path)
        paths.append(path)
    return paths


class Elevation:
    """Elevation in meters at any point of the downloaded tiles, by bilinear interpolation."""

    def __init__(self, paths):
        import rasterio

        self.tiles = []
        for path in paths:
            with rasterio.open(path) as tile:
                # Pixel centres: column c, row r is at transform * (c + 0.5, r + 0.5)
                self.tiles.append((tile.bounds, ~tile.transform, tile.read(1).astype(float)))

    def __call__(self, lat_lng):
        lat_lng = np.asarray(lat_lng, dtype=float)
        out = np.full(len(lat_lng), np.nan)
        for bounds, inverse, grid in self.tiles:
            lat, lng = lat_lng[:, 0], lat_lng[:, 1]
            inside = (lng >= bounds.left) & (lng < bounds.right) & (lat > bounds.bottom) & (lat <= bounds.top)
            col, row = inverse * (lng[inside], lat[inside])
            x, y = np.asarray(col) - 0.5, np.asarray(row) - 0.5
            x0 = np.clip(np.floor(x).astype(int), 0, grid.shape[1] - 2)
            y0 = np.clip(np.floor(y).astype(int), 0, grid.shape[0] - 2)
            fx, fy = np.clip(x - x0, 0, 1), np.clip(y - y0, 0, 1)
            out[inside] = (
                grid[y0, x0] * (1 - fx) * (1 - fy)
                + grid[y0, x0 + 1] * fx * (1 - fy)
                + grid[y0 + 1, x0] * (1 - fx) * fy
                + grid[y0 + 1, x0 + 1] * fx * fy
            )
        if np.isnan(out).any():
            raise ValueError(f"{int(np.isnan(out).sum())} points are outside the downloaded DEM tiles")
        return out


if __name__ == "__main__":
    from build_stops import load_settings

    env_path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name(".env")
    args = load_settings(env_path)
    if not args.dem or not args.metro_box:
        sys.exit("Set DEM (tile folder) and METRO_BOX in the settings")
    box = (tuple(args.metro_box[:2]), tuple(args.metro_box[2:]))
    for path in download(args.dem, box):
        print(f"{path} ({path.stat().st_size / 1e6:.0f} MB)")
