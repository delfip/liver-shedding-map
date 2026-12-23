"""Made-up gene activity profiles. The numbers are NOT measurements."""

import numpy as np

# Position 0 is the central vein, position 1 is the portal corner.
# Each liver gene: (peak position, width of the peak, height, constant baseline)
_LIVER = {
    "CYP2E1": (0.0, 0.30, 90, 8),
    "CYP1A2": (0.0, 0.25, 40, 1),
    "GLUL": (0.0, 0.12, 60, 1),
    "OAT": (0.0, 0.20, 25, 2),
    "HAMP": (0.5, 0.16, 60, 4),
    "IGFBP2": (0.5, 0.18, 35, 4),
    "HAL": (1.0, 0.25, 40, 1),
    "SDS": (1.0, 0.20, 50, 1),
    "PCK1": (1.0, 0.28, 45, 3),
    "ASS1": (1.0, 0.40, 60, 8),
    "ALB": (1.0, 0.80, 60, 120),
    "APOA1": (0.5, 1.00, 0, 80),
}

# Blood genes: relative amount in the background
_BLOOD = {"HBB": 400, "HBA1": 250, "PPBP": 120, "PF4": 80, "S100A8": 90, "LYZ": 60}

GENES = list(_LIVER) + list(_BLOOD)
LIVER_GENES = list(_LIVER)


def liver_profiles(position):
    """Return a (positions x genes) table in which every row sums to 1."""
    position = np.atleast_1d(np.asarray(position, dtype=float))
    table = np.zeros((len(position), len(GENES)))
    for column, (peak, width, height, baseline) in enumerate(_LIVER.values()):
        bump = np.exp(-((position - peak) ** 2) / (2 * width**2))
        table[:, column] = baseline + height * bump
    return table / table.sum(axis=1, keepdims=True)


def blood_profile():
    """Return the blood background, one value per gene, summing to 1."""
    values = np.array([0] * len(_LIVER) + list(_BLOOD.values()), dtype=float)
    return values / values.sum()
