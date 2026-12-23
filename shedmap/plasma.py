"""Simulate the cell-free RNA found in one plasma sample."""

import numpy as np

from .genes import blood_profile


def check_death(death):
    """Return the three cell death values as an array, or raise ValueError."""
    death = np.asarray(death, dtype=float)
    if death.shape != (3,) or not np.isfinite(death).all() or (death < 0).any():
        raise ValueError("death needs three non-negative numbers: central, mid, portal")
    return death


def simulate_plasma(tissue, death, liver_share, depth, distortion, rng):
    """Return one simulated count per gene.

    death        cell death in the central, mid and portal zone (any scale)
    liver_share  fraction of plasma RNA that comes from the liver (0-1)
    depth        total number of RNA molecules counted
    distortion   strength of the random gene-to-gene bias (0 = none)
    rng          a numpy random generator
    """
    death = check_death(death)
    if not 0 <= liver_share <= 1:
        raise ValueError("liver_share must be between 0 and 1")
    if depth < 1 or distortion < 0:
        raise ValueError("depth must be at least 1 and distortion cannot be negative")

    expected = blood_profile()
    if death.sum() > 0:
        shed = death[tissue.zone] @ tissue.expression
        expected = (1 - liver_share) * expected + liver_share * shed / shed.sum()

    expected = expected * np.exp(rng.normal(0, distortion, size=len(expected)))
    return rng.multinomial(int(depth), expected / expected.sum())
