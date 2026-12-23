"""A piece of simulated liver tissue made of hexagonal lobules."""

import numpy as np

from .genes import liver_profiles

ZONES = ["Central", "Mid", "Portal"]


def _nearest(points, targets):
    """Distance from every point to its closest target."""
    differences = points[:, None, :] - targets[None, :, :]
    return np.sqrt((differences**2).sum(axis=2)).min(axis=1)


class Tissue:
    """Spots with x/y coordinates, a lobule position (0-1) and a zone (0, 1, 2)."""

    def __init__(self, width=4.0, height=3.0, spacing=0.05):
        if min(width, height, spacing) <= 0:
            raise ValueError("width, height and spacing must be positive")
        self.width, self.height, self.spacing = width, height, spacing

        # Central veins sit on a triangular grid, one unit apart. Extra veins
        # around the edge make sure border spots find their true neighbours.
        row_step = np.sqrt(3) / 2
        veins = np.array([
            (column + 0.5 * (row % 2), row * row_step)
            for row in range(-2, int(height / row_step) + 4)
            for column in range(-2, int(width) + 4)
        ])
        # The corners of each hexagon are the portal sides.
        angles = np.deg2rad(np.arange(30, 390, 60))
        offsets = np.column_stack([np.cos(angles), np.sin(angles)]) / np.sqrt(3)
        corners = (veins[:, None, :] + offsets[None, :, :]).reshape(-1, 2)

        x, y = np.meshgrid(np.arange(spacing / 2, width, spacing),
                           np.arange(spacing / 2, height, spacing))
        self.shape = x.shape
        self.xy = np.column_stack([x.ravel(), y.ravel()])
        inside = ((veins >= 0) & (veins <= [width, height])).all(axis=1)
        self.veins = veins[inside]

        to_vein = _nearest(self.xy, veins)
        to_corner = _nearest(self.xy, corners)
        self.position = to_vein / (to_vein + to_corner)
        self.zone = np.minimum((self.position * 3).astype(int), 2)
        self.zone_sizes = np.bincount(self.zone, minlength=3)
        self.expression = liver_profiles(self.position)

    def zone_profiles(self):
        """Average gene profile of each zone (3 x genes)."""
        return np.array([self.expression[self.zone == z].mean(axis=0) for z in range(3)])

    def paint(self, zone_values):
        """Turn three zone values into an image of the tissue."""
        return np.asarray(zone_values, dtype=float)[self.zone].reshape(self.shape)
