"""All figures of the app. Every function returns a matplotlib Figure."""

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from .genes import GENES, LIVER_GENES
from .tissue import ZONES

INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
BLUE, ORANGE = "#257de0", "#f47230"
BLUES = LinearSegmentedColormap.from_list("blues", ["#eef6ff", "#84b9f3", "#257de0", "#0e3d7e"])


def _clean(axis):
    axis.spines[["top", "right", "left"]].set_visible(False)
    axis.spines["bottom"].set_color("#c2c2c2")
    axis.tick_params(colors=MUTED, length=0)
    axis.set_axisbelow(True)


def tissue_map(tissue, image, label, top=None):
    """Draw one value per spot. Central veins are white circles."""
    figure = Figure(figsize=(5, 4), layout="constrained")
    axis = figure.subplots()
    drawn = axis.imshow(image, origin="lower", cmap=BLUES, vmin=0, vmax=top,
                        extent=(0, tissue.width, 0, tissue.height))
    axis.scatter(*tissue.veins.T, s=45, color="white", edgecolor=INK, linewidth=1)
    axis.set_axis_off()
    bar = figure.colorbar(drawn, ax=axis, orientation="horizontal", shrink=0.7, aspect=30)
    bar.set_label(label, color=MUTED)
    bar.ax.tick_params(colors=MUTED, length=0)
    bar.outline.set_visible(False)
    return figure


def share_bars(true, estimated, interval):
    """True and estimated share of cell death for each zone, in percent."""
    figure = Figure(figsize=(8, 3.4), layout="constrained")
    axis = figure.subplots()
    x, width = np.arange(3), 0.34
    low, high = np.asarray(interval) * 100
    true, estimated = true * 100, estimated * 100
    axis.bar(x - 0.18, true, width, color=BLUE, label="True")
    axis.bar(x + 0.18, estimated, width, color=ORANGE, label="Estimated from plasma")
    axis.vlines(x + 0.18, low, high, color=INK, linewidth=1.5)
    for i in range(3):
        axis.text(i - 0.18, true[i] + 2, f"{true[i]:.0f}%", ha="center", color=INK)
        axis.text(i + 0.18, max(estimated[i], high[i]) + 2, f"{estimated[i]:.0f}%",
                  ha="center", color=INK)
    axis.set_xticks(x, ZONES)
    axis.set_ylim(0, 112)
    axis.set_yticks(range(0, 101, 25))
    axis.set_ylabel("Share of cell death (%)", color=MUTED)
    axis.grid(axis="y", color=GRID)
    axis.legend(frameon=False, ncols=2, loc="lower center", bbox_to_anchor=(0.5, 1),
                labelcolor=MUTED)
    _clean(axis)
    return figure


def plasma_dots(counts):
    """Counts per gene on a log scale that also has room for zero."""
    figure = Figure(figsize=(8, 5), layout="constrained")
    axis = figure.subplots()
    rows, n_liver = np.arange(len(GENES)), len(LIVER_GENES)
    for part, color, name in [(slice(0, n_liver), BLUE, "Liver genes"),
                              (slice(n_liver, None), ORANGE, "Blood genes")]:
        axis.scatter(counts[part], rows[part], s=60, color=color, label=name, clip_on=False)
    axis.set_xscale("symlog", linthresh=1)
    axis.set_xlim(0, max(10, counts.max() * 2))
    axis.set_yticks(rows, GENES)
    axis.invert_yaxis()
    axis.set_xlabel("Simulated RNA count (log scale)", color=MUTED)
    axis.grid(color=GRID)
    axis.legend(frameon=False, ncols=2, loc="lower center", bbox_to_anchor=(0.5, 1),
                labelcolor=MUTED)
    _clean(axis)
    return figure


def reliability_curve(liver_shares, errors, current=None):
    """Median error and 10-90% range for each liver share (log scale)."""
    figure = Figure(figsize=(8, 3.8), layout="constrained")
    axis = figure.subplots()
    percent = 100 * np.asarray(liver_shares)
    low, middle, high = np.asarray(errors).T
    axis.fill_between(percent, low, high, color=BLUE, alpha=0.18, linewidth=0,
                      label="8 out of 10 samples")
    axis.plot(percent, middle, color=BLUE, linewidth=2, marker="o", markersize=8,
              label="Typical sample (median)")
    for x, y in zip(percent, middle):
        axis.annotate(f"{y:.1f}", (x, y), xytext=(0, 9), textcoords="offset points",
                      ha="center", color=INK,
                      bbox={"facecolor": "white", "alpha": 0.8, "linewidth": 0, "pad": 1})
    if current is not None:
        axis.axvline(100 * current, color=MUTED, linewidth=1, linestyle="--", zorder=1,
                     label="Your setting")
    axis.set_xscale("log")
    axis.set_xticks(percent, [f"{p:g}%" for p in percent])
    axis.minorticks_off()
    axis.set_ylim(0, max(10, 1.15 * high.max()))
    axis.set_xlabel("Liver share of plasma RNA (log scale)", color=MUTED)
    axis.set_ylabel("Average error (points)", color=MUTED)
    axis.grid(axis="y", color=GRID)
    axis.legend(frameon=False, ncols=3, loc="lower center", bbox_to_anchor=(0.5, 1),
                labelcolor=MUTED)
    _clean(axis)
    return figure
