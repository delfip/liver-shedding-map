"""Work out from plasma counts alone where liver cells were dying."""

from dataclasses import dataclass

import numpy as np

from .genes import blood_profile


@dataclass
class Estimate:
    zone_share: np.ndarray  # relative cell death: central, mid, portal; sums to 1
    liver_share: float      # fraction of plasma RNA that comes from the liver


def _mixture(counts, profiles, max_steps=5000, tolerance=1e-7):
    """Maximum likelihood proportions of known profiles, using EM.

    counts is (samples x genes); the result is (samples x profiles).
    """
    observed = counts / counts.sum(axis=1, keepdims=True)
    weights = np.full((len(counts), len(profiles)), 1 / len(profiles))
    for _ in range(max_steps):
        predicted = np.maximum(weights @ profiles, 1e-300)
        updated = weights * ((observed / predicted) @ profiles.T)
        updated /= updated.sum(axis=1, keepdims=True)
        change = np.abs(updated - weights).max()
        weights = updated
        if change < tolerance:
            break
    return weights


def _to_shares(tissue, weights):
    """Convert RNA proportions to relative cell death per spot."""
    per_spot = weights[:, :3] / tissue.zone_sizes
    total = per_spot.sum(axis=1, keepdims=True)
    return np.divide(per_spot, total, out=np.full_like(per_spot, np.nan), where=total > 0)


def _fit(tissue, counts):
    profiles = np.vstack([tissue.zone_profiles(), blood_profile()])
    return _mixture(counts, profiles)


def estimate_shares(tissue, samples):
    """Zone shares of many samples (samples x genes) at once.

    Samples without any liver RNA cannot be estimated and get NaN.
    """
    samples = np.asarray(samples, dtype=float)
    shares = np.full((len(samples), 3), np.nan)
    has_liver = samples[:, blood_profile() == 0].sum(axis=1) > 0
    if has_liver.any():
        shares[has_liver] = _to_shares(tissue, _fit(tissue, samples[has_liver]))
    return shares


def estimate(tissue, counts):
    """Estimate the zone pattern of one sample."""
    counts = np.asarray(counts, dtype=float)
    n_genes = tissue.expression.shape[1]
    if counts.shape != (n_genes,) or (counts < 0).any() or counts.sum() == 0:
        raise ValueError(f"counts needs {n_genes} non-negative numbers, not all zero")
    if counts[blood_profile() == 0].sum() == 0:
        raise ValueError("no liver RNA was found in this sample")
    weights = _fit(tissue, counts[None, :])
    return Estimate(_to_shares(tissue, weights)[0], float(weights[0, :3].sum()))


def bootstrap_interval(tissue, counts, rng, repeats=200, level=0.90):
    """Interval of the zone shares caused by counting noise. Returns (low, high)."""
    counts = np.asarray(counts)
    samples = rng.multinomial(int(counts.sum()), counts / counts.sum(), size=repeats)
    shares = estimate_shares(tissue, samples)
    shares = shares[np.isfinite(shares).all(axis=1)]
    if len(shares) == 0:
        raise ValueError("too little liver RNA to calculate an interval")
    tail = (1 - level) / 2
    return np.quantile(shares, [tail, 1 - tail], axis=0)
