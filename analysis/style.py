"""Colors and text sizes shared by all figures."""

import matplotlib.pyplot as plt

NB = "#877CB4"
GMC = "#76B9D9"
NEURON = "#B3E4D9"
PROGENY = "#E8E8E8"  # experimental cells that are not neuroblasts
CELL_EDGE = "#606060"
EXPERIMENT = "#C0392B"  # experimental medians and labels
EXPERIMENT_FILL = "#F5B8B8"
GRID = "#D0D0D0"
DARK_FILL = "#5F5F5F"

TITLE = 20
LABEL = 16
SMALL = 13


def use_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
        "font.size": LABEL,
        "axes.titlesize": TITLE,
        "axes.labelsize": LABEL,
        "xtick.labelsize": LABEL,
        "ytick.labelsize": LABEL,
        "legend.fontsize": LABEL,
        "axes.linewidth": 0.8,
        "svg.fonttype": "none",  # keep text editable
        "mathtext.fontset": "custom",  # italic gene names in the same font as the rest
        "mathtext.rm": "sans",
        "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold",
        "mathtext.bfit": "sans:italic:bold",
        "svg.hashsalt": "neuroblast",  # the same file every time
        "savefig.dpi": 300,
    })


def clean_axis(ax: plt.Axes) -> None:
    """Remove the box around a plot and add light horizontal lines."""
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=0.6, alpha=0.5)
    ax.tick_params(axis="x", length=0)


def hide_axis(ax: plt.Axes) -> None:
    """Remove ticks and the box but keep axis labels."""
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
