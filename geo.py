import numpy as np

EARTH_RADIUS_M = 6_371_000


def to_xyz(lat_lng):
    """Points on a sphere the size of the Earth, in meters.

    The straight-line (chord) distance between two points always grows with their
    ground distance, so KD-trees and distance thresholds can work on these directly.
    """
    lat, lng = np.radians(np.asarray(lat_lng, dtype=float)).T
    return EARTH_RADIUS_M * np.column_stack((np.cos(lat) * np.cos(lng), np.cos(lat) * np.sin(lng), np.sin(lat)))


def chord_m(ground_m):
    return 2 * EARTH_RADIUS_M * np.sin(np.asarray(ground_m) / (2 * EARTH_RADIUS_M))


def ground_m(chord):
    return 2 * EARTH_RADIUS_M * np.arcsin(np.minimum(np.asarray(chord) / (2 * EARTH_RADIUS_M), 1))
