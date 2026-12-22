"""Figure 6: growth regulation and division threshold in mud mutant lineages."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from analysis import data, drawing, simulations, style

MUD = "mudmut_divMean0Stdev37_rotMean0Stdev30"
WINDOW = 200  # voxels (60 µm) shown in panel C; unregulated lineages extend beyond it
REGULATION = ("noreg", "nb_abm", "vol_abm")
THRESHOLD_FILLS = ("#D9D9D9", style.DARK_FILL)  # fixed threshold (VCV=0), threshold set by birth size (VCV=1)
REGULATION_NAMES = ("none", "NB", "Vol")


# --- panel A, a schematic made from a simple growth model

GROWTH_RATE = 1.1
WT_SHARE, MUD_SHARE = 0.65, 0.50  # fraction of the volume an NB keeps when it divides
MINIMUM = 0.33  # lowest division volume
GRAY, DARK_GRAY = "#888888", "#555555"
DASH_DOT = (0, (3, 2, 1, 2))


def _cycles(share: float, count: int, threshold) -> list[tuple[np.ndarray, np.ndarray]]:
    """Volume over time in each cell cycle. `threshold` gives the division volume for a birth volume."""
    cycles, start, birth = [], 0.0, share
    for _ in range(count):
        division = threshold(birth)
        times = np.linspace(0, np.log(division / birth) / GROWTH_RATE, 80)
        cycles.append((times + start, birth * np.exp(GROWTH_RATE * times)))
        start, birth = cycles[-1][0][-1], division * share
    return cycles


def _draw_cycles(ax: plt.Axes, cycles: list, name: str, linewidth: float, linestyle) -> None:
    line = {"color": "#1F1F1F", "linewidth": linewidth, "linestyle": linestyle, "zorder": 4}
    for number, (times, volumes) in enumerate(cycles):
        ax.plot(times, volumes, label=name if number == 0 else None, **line)
    for (times, volumes), (_, following) in zip(cycles, cycles[1:]):
        ax.plot([times[-1]] * 2, [volumes[-1], following[0]], **line)
        ax.plot(times[-1], volumes[-1], "o", color="#1F1F1F", markersize=6, zorder=5)


def threshold_schematic() -> Figure:
    """Panel A: NB volume with a fixed division threshold and with one set by birth size. Not simulation data."""
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), sharey=True)
    thresholds = (lambda birth: 1.0, lambda birth: max(birth / WT_SHARE, MINIMUM))
    titles = ("VCV = 0    fixed threshold", "VCV = 1    threshold scales with birth size")
    lineages = []
    for ax, threshold, mud_cycles, title in zip(axes, thresholds, (4, 6), titles):
        wt, mud = _cycles(WT_SHARE, 7, threshold), _cycles(MUD_SHARE, mud_cycles, threshold)
        lineages.append((wt, mud))
        _draw_cycles(ax, wt, "WT NB  (asymm.)", 2.6, "-")
        _draw_cycles(ax, mud, "mutant NB  (symm.)", 2.2, (0, (5, 3)))
        ax.set_title(title, pad=10)
        ax.set_xlabel("time")
        ax.set_xticks([])
        ax.spines[["top", "right"]].set_visible(False)

    ax, mud = axes[0], lineages[0][1]
    ax.axhline(1, color=GRAY, linewidth=1.4, linestyle=DASH_DOT, alpha=0.95, zorder=2)
    ax.text(0.04, 1.04, "shared threshold V*", va="bottom", color=DARK_GRAY)
    ax.text(mud[-1][0][[0, -1]].mean() + 0.10, 1.02, "mutant threshold\nstays constant", va="bottom", ha="center",
            color=DARK_GRAY, zorder=6)
    ax.set_ylabel("NB volume")
    ax.set_yticks([0, MUD_SHARE, WT_SHARE, 1], ["0", "½ V*", "⅔ V*", "V*"])
    ax.set_ylim(0, 1.18)
    ax.set_xlim(left=-0.05)
    division = Line2D([0], [0], marker="o", color="black", markersize=6, linestyle="None", label="division event")
    ax.legend(handles=[*ax.get_legend_handles_labels()[0], division], loc="lower left", frameon=False)

    ax, (wt, mud) = axes[1], lineages[1]
    for times, volumes in mud:
        ax.plot(times[[0, -1]], [volumes[-1]] * 2, color=GRAY, linewidth=1.4, linestyle=DASH_DOT, alpha=0.95, zorder=2)
    wt_end, mud_end = wt[-1][0][-1], mud[-1][0][-1]
    ax.plot([0, wt_end], [1, 1], color=GRAY, linewidth=1.4, linestyle=":", alpha=0.95, zorder=2)
    ax.plot([0, mud_end], [MINIMUM] * 2, color=DARK_GRAY, linewidth=1.6, linestyle=(0, (6, 3)), alpha=0.9, zorder=1)
    ax.text(wt_end, 1.02, "WT threshold (stable)", va="bottom", ha="right", color=DARK_GRAY)
    ax.text(mud[1][0][-1] + 0.04, mud[1][1][-1] + 0.02, "mutant threshold falls\neach symmetric division",
            va="top", ha="left", color=DARK_GRAY)
    ax.text(mud[-1][0][0] + 0.05, MINIMUM + 0.02, "min. mutant\ndivision\nthreshold", va="bottom", ha="left",
            color=DARK_GRAY)
    ax.set_xlim(left=-0.05)
    fig.tight_layout(w_pad=1.0)
    return fig


# --- panel B, also used for Figure S2

def metrics_grid(condition: str, genotype: str, name: str, title_size: float, label_size: float,
                 legend_y: float) -> tuple[Figure, dict]:
    """Calibration measurements under each growth rule and threshold, with the experimental range behind."""
    width = 18.4 * 3.2 / 5.2
    measured = data.experimental(genotype)
    centers = np.arange(1, len(REGULATION) + 1)
    fig, axes = plt.subplots(1, len(data.CALIBRATION_METRICS), figsize=(width, 4.7))
    for ax, (metric, title, unit) in zip(axes, data.CALIBRATION_METRICS):
        for vcv, shift in ((0, -0.20), (1, 0.20)):
            numbers = [data.values(data.simulated(condition, f"vcv{vcv}_{rule}"), metric) for rule in REGULATION]
            drawing.box_plot(ax, numbers, centers + shift, 0.36, [THRESHOLD_FILLS[vcv]] * len(REGULATION))
        drawing.experimental_band(ax, data.values(measured, metric))
        ax.set_xticks(centers, REGULATION_NAMES)
        ax.set_xlim(0.4, len(REGULATION) + 0.6)
        ax.set_title(title, fontsize=title_size, pad=8)
        ax.set_ylabel(unit, fontsize=label_size)
        ax.tick_params(axis="x", pad=2, labelsize=label_size)
        ax.tick_params(axis="y", labelsize=label_size)
        plt.setp(ax.get_xticklabels(), rotation=35, ha="right")
        style.clean_axis(ax)
    fig.legend(
        handles=[Patch(facecolor=THRESHOLD_FILLS[0], edgecolor="black", label="VCV=0  (fixed threshold)"),
                 Patch(facecolor=THRESHOLD_FILLS[1], edgecolor="black", label="VCV=1  (birth-size memory)"),
                 Patch(facecolor=style.EXPERIMENT, alpha=0.13, label=f"experimental {name} IQR")],
        loc="upper center", ncol=3, frameon=False, fontsize=label_size, bbox_to_anchor=(0.5, legend_y))
    fig.subplots_adjust(left=0.05, right=0.995, wspace=0.34 * 18.4 / width)
    return fig, dict(zip([metric for metric, _, _ in data.CALIBRATION_METRICS], axes))


def mud_metrics() -> Figure:
    fig, axes = metrics_grid(MUD, "mudmut", "$\\mathit{mud}$", style.TITLE, style.LABEL, legend_y=1.02)
    for ax in axes.values():
        ax.set_yscale("log")
    fig.subplots_adjust(top=0.84, bottom=0.24)
    return fig


# --- panel C

def examples() -> Figure:
    """Panel C: the lineage closest to the median area under each rule."""
    fig, axes = plt.subplots(2, 3, figsize=(10.44, 7.5))
    picked = []
    for vcv in (0, 1):
        for regulation in REGULATION:
            rule = f"vcv{vcv}_{regulation}"
            row = drawing.pick_percentiles(data.simulated(MUD, rule), "lineage_area", (0.5,), "seed").iloc[0]
            picked.append((row, simulations.load_snapshot(MUD, rule, int(row["seed"]), size=WINDOW)))
    window = drawing.shared_window([channels for _, (channels, _) in picked])
    for ax, (row, snapshot) in zip(axes.flat, picked):
        drawing.draw_simulation(ax, *(drawing.crop_centered(grid, window) for grid in snapshot))
        area = row["lineage_area"] * data.UM2_PER_VOXEL
        ax.set_xlabel(f"run {int(row['seed']):04d}\narea = {area:.0f} µm²")
        ax.xaxis.set_label_coords(0.5, -0.03)
    for ax, name in zip(axes[0], ("unregulated", "NB contact", "volume")):
        ax.set_title(name, pad=8)
    # 16.6 rather than style.TITLE: panel C is scaled up about 1.2x more than panel A in the assembled figure,
    # so this matches the size of "VCV = 0" and "VCV = 1" in panel A.
    for vcv, ax in enumerate(axes[:, 0]):
        box = ax.get_position()
        fig.text(box.x0 - 0.02, (box.y0 + box.y1) / 2, f"VCV={vcv}", ha="right", va="center", fontsize=16.6)
    fig.subplots_adjust(left=0.14, right=0.995, top=0.93, bottom=0.08, wspace=0.04, hspace=0.20)
    return fig


def make() -> dict[str, Figure]:
    return {"fig6A_threshold_schematic": threshold_schematic(), "fig6B_metrics": mud_metrics(),
            "fig6C_examples": examples()}


def describe_rules(condition: str, genotype: str, name: str) -> list[str]:
    """Measurements of the experiment and of every growth rule. Also used for Figure S2."""
    lines = data.describe(f"{name} experiment", data.experimental(genotype))
    for vcv in (0, 1):
        for regulation, rule in zip(REGULATION, ("unregulated", "NB contact", "volume")):
            lines += data.describe(f"{name} VCV={vcv} {rule}", data.simulated(condition, f"vcv{vcv}_{regulation}"))
    return lines


def statistics() -> list[str]:
    return describe_rules(MUD, "mudmut", "mud")
