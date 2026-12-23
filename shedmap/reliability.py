"""Repeat the simulation many times to see how far the estimate can be trusted."""

import numpy as np

from .estimate import estimate_shares
from .plasma import check_death, simulate_plasma

LIVER_SHARES = (0.01, 0.02, 0.05, 0.10, 0.20, 0.50)


def average_error(true_share, estimated_share):
    """Average difference per zone, in percentage points (0 is perfect)."""
    difference = np.asarray(estimated_share) - np.asarray(true_share)
    return 100 * np.abs(difference).mean(axis=-1)


def error_by_liver_share(tissue, death, depth, distortion, rng,
                         liver_shares=LIVER_SHARES, repeats=100):
    """Average error of many simulated samples for each liver share.

    Returns a (liver shares x 3) table: the 10th, 50th and 90th percentile.
    """
    death = check_death(death)
    if death.sum() == 0:
        raise ValueError("no cells are dying, so there is nothing to estimate")
    true_share = death / death.sum()
    rows = []
    for liver_share in liver_shares:
        samples = np.array([
            simulate_plasma(tissue, death, liver_share, depth, distortion, rng)
            for _ in range(repeats)
        ])
        errors = average_error(true_share, estimate_shares(tissue, samples))
        errors = errors[np.isfinite(errors)]  # samples without liver RNA have no estimate
        if len(errors) == 0:
            raise ValueError("too little liver RNA in every sample")
        rows.append(np.quantile(errors, [0.1, 0.5, 0.9]))
    return np.array(rows)
