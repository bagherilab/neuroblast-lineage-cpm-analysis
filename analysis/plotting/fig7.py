"""Figure 7: adhesion between NBs and apical axis reorientation in mud mutant lineages."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from scipy.ndimage import label
from scipy.stats import fisher_exact

from analysis import data, drawing, simulations, stats, style

RULE = "vcv1_vol_abm"
ADHESION = {60: "(weaker)", 50: "(baseline)", 40: "(stronger)"}  # contact energy J: lower is stickier
REORIENTATION = (0, 30, 60)
INK = "#333333"

# Whether the NBs are all connected in the example shown. Other conditions are not restricted.
EXAMPLES_CONNECTED = {(60, 30): False, (60, 60): False, (50, 30): False, (50, 60): False, (40, 30): True,
                      (40, 60): True}


def condition(adhesion: int, reorientation: int) -> str:
    return f"mudmut_adh{adhesion}_divMean0Stdev37_reorientStdev{reorientation}"


# --- panel A

def _without_specks(channels: np.ndarray, labels: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Remove pieces smaller than 10 voxels that are detached from the lineage."""
    pieces, count = label(labels > 0)
    sizes = np.bincount(pieces.ravel(), minlength=count + 1)
    keep = sizes[pieces] >= 10
    return channels * keep[..., None], labels * keep


def example_seed(adhesion: int, reorientation: int) -> int:
    """The run closest to the median NB exposure, among runs with the outcome in EXAMPLES_CONNECTED."""
    runs = data.simulated(condition(adhesion, reorientation), RULE)
    connected = EXAMPLES_CONNECTED.get((adhesion, reorientation))
    if connected is not None:
        runs = runs[runs["nbs_connected"] == connected]
    exposure = runs["nb_exposed_fraction"]
    return int(runs.loc[(exposure - exposure.median()).abs().idxmin(), "seed"])


def examples() -> Figure:
    """Panel A: example lineages."""
    snapshots = [_without_specks(*simulations.load_snapshot(condition(j, sd), RULE, example_seed(j, sd), size=200))
                 for j in ADHESION for sd in REORIENTATION]
    window = drawing.shared_window([channels for channels, _ in snapshots], pad=3)
    snapshots = [[drawing.crop_centered(grid, window) for grid in snapshot] for snapshot in snapshots]
    rows, columns = np.where(np.any([labels > 0 for _, labels in snapshots], axis=0))
    top, bottom = max(0, rows.min() - 1), min(window - 1, rows.max() + 1)
    left, right = columns.min() - 1.5, columns.max() + 1.5

    column_inches, left_margin, right_margin, top_margin, bottom_margin = 1.5, 0.24, 0.99, 0.97, 0.01
    width = column_inches * len(REORIENTATION) / (right_margin - left_margin)
    row_inches = column_inches * (bottom - top + 1) / (right - left + 1)
    height = row_inches * len(ADHESION) / (top_margin - bottom_margin)
    fig, axes = plt.subplots(len(ADHESION), len(REORIENTATION), figsize=(width, height), gridspec_kw={
        "hspace": 0, "wspace": 0, "left": left_margin, "right": right_margin, "top": top_margin,
        "bottom": bottom_margin})
    for ax, snapshot in zip(axes.flat, snapshots):
        drawing.draw_simulation(ax, *snapshot)
        ax.set_xlim(left - 0.5, right + 0.5)
        ax.set_ylim(bottom + 0.5, top - 0.5)
        ax.axis("off")

    def points(size: float) -> float:
        return size / 72 / height

    text = {"fontweight": "bold", "ha": "center", "va": "bottom"}
    boxes = [ax.get_position() for ax in axes[0]]
    for box, sd in zip(boxes, REORIENTATION):
        fig.text((box.x0 + box.x1) / 2, box.y1 + points(27), f"{sd}°", fontsize=24, **text)
    fig.text((boxes[0].x0 + boxes[0].x1) / 2, boxes[0].y1 + points(5), "(baseline)", fontsize=18, **text)
    fig.text((boxes[0].x0 + boxes[-1].x1) / 2, boxes[0].y1 + points(27 + 32), "apical-axis reorientation stdev",
             fontsize=24, **text)
    text = {"fontweight": "bold", "ha": "right", "va": "center"}
    for ax, (j, name) in zip(axes[:, 0], ADHESION.items()):
        box = ax.get_position()
        middle = (box.y0 + box.y1) / 2
        fig.text(box.x0 - 0.02, middle + points(0.5 * 22 * 1.2), f"J={j}", fontsize=22, **text)
        fig.text(box.x0 - 0.02, middle - points(0.5 * 22 * 1.2), name, fontsize=18, **text)
    return fig


# --- panel B

def connected_lineages(table: pd.DataFrame) -> tuple[int, int]:
    """Count lineages whose NBs are all connected, among lineages with more than one NB."""
    several = table[table["n_nb"] > 1]
    return int(several["nbs_connected"].sum()), len(several)


def connectivity() -> Figure:
    """Panel B: lineages with all NBs connected, with exact 95% confidence intervals."""
    fig, ax = plt.subplots(figsize=(8.64, 363 / 72))
    fig.subplots_adjust(left=0.14, right=0.99, top=0.965, bottom=0.30)
    count, total = connected_lineages(data.experimental("mudmut"))
    low, high = stats.clopper_pearson(count, total)
    ax.axhspan(100 * low, 100 * high, color=style.EXPERIMENT_FILL, alpha=0.45, linewidth=0, zorder=0)
    ax.axhline(100 * count / total, color=style.EXPERIMENT, linestyle="--", linewidth=1.4, zorder=1)
    ticks = []
    for group, (j, name) in enumerate(ADHESION.items()):
        for position, sd in enumerate(REORIENTATION):
            count, total = connected_lineages(data.simulated(condition(j, sd), RULE))
            low, high = stats.clopper_pearson(count, total)
            share, x = count / total, group * 3.6 + position
            ax.errorbar([x], [100 * share], yerr=[[100 * (share - low)], [100 * (high - share)]], fmt="o",
                        markersize=9, capsize=4, elinewidth=1.4, color=INK, zorder=3)
            ticks.append(x)
        ax.text(group * 3.6 + 1, -0.105, f"J={j}\n{name}", transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=21, color=INK, linespacing=1.05)
    ax.plot([6.0, 6.7], [36, 36], color=style.EXPERIMENT, linestyle="--", linewidth=1.4, clip_on=False)
    ax.text(6.85, 36, "experimental mud", ha="left", va="center", fontsize=17, color=style.EXPERIMENT)
    ax.set_xticks(ticks, [f"{sd}°" for sd in REORIENTATION] * len(ADHESION))
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, 9.75)
    ax.set_ylim(30, 100)
    ax.set_yticks(range(30, 101, 10))
    ax.set_ylabel("lineages with all\nNBs connected (%)", fontsize=21, linespacing=1.05)
    ax.set_xlabel("apical-axis reorientation SD, by NB–NB adhesion", fontsize=21, labelpad=60)
    ax.spines[["top", "right"]].set_visible(False)
    return fig


def make() -> dict[str, Figure]:
    return {"fig7A_examples": examples(), "fig7B_connectivity": connectivity()}


# --- statistics

def _was_run(adhesion: int) -> bool:
    """Whether the conditions that are not plotted are there; run_simulations.sh leaves them out by default."""
    return all(data.was_run(condition(adhesion, sd), RULE) for sd in REORIENTATION)


def _share(counts: tuple[int, int]) -> str:
    low, high = stats.clopper_pearson(*counts)
    return f"{counts[0]}/{counts[1]} = {counts[0] / counts[1]:.1%} (95% CI {low:.1%}-{high:.1%})"


def _compare(first: tuple[int, int], second: tuple[int, int]) -> str:
    table = [[first[0], first[1] - first[0]], [second[0], second[1] - second[0]]]
    return f"Fisher's exact {stats.format_p(fisher_exact(table).pvalue)}"


def _total(counts) -> tuple[int, int]:
    return tuple(int(number) for number in np.sum(list(counts), axis=0))


def statistics() -> list[str]:
    measured = connected_lineages(data.experimental("mudmut"))
    adhesions = [j for j in (60, 50, 45, 40, 30) if j in ADHESION or _was_run(j)]
    counts = {(j, sd): connected_lineages(data.simulated(condition(j, sd), RULE))
              for j in adhesions for sd in REORIENTATION}
    lines = ["Lineages with more than one NB whose NBs are all connected.", f"mud experiment: {_share(measured)}"]
    for (j, sd), count in counts.items():
        shown = "" if j in ADHESION else " (not shown in the figure)"
        lines.append(f"J={j}, reorientation {sd}°{shown}: {_share(count)}; vs experiment, {_compare(count, measured)}")
    still = _total(counts[j, 0] for j in ADHESION)
    moving = _total(counts[j, sd] for j in ADHESION for sd in REORIENTATION if sd)
    lines.append(f"J=60, 50, 40, no reorientation {_share(still)} vs any {_share(moving)}: {_compare(still, moving)}")
    pooled = {j: _total([counts[j, 30], counts[j, 60]]) for j in adhesions}
    for j, count in pooled.items():
        lines.append(f"Reorientation 30° and 60° pooled, J={j} vs experiment: {_compare(count, measured)}")
    for first, second in ((60, 50), (50, 40), (60, 40), (50, 45), (45, 40), (40, 30)):
        if first not in pooled or second not in pooled:
            continue
        lines.append(f"Reorientation 30° and 60° pooled, J={first} {_share(pooled[first])} vs J={second} "
                     f"{_share(pooled[second])}: {_compare(pooled[first], pooled[second])}")
    trends = [(f"{sd}°", [counts[j, sd] for j in ADHESION]) for sd in REORIENTATION]
    for name, groups in [*trends, ("30° and 60° pooled", [pooled[j] for j in ADHESION])]:
        z, p = stats.cochran_armitage(*zip(*groups))
        lines.append(f"Trend across J=60, 50, 40, reorientation {name}: Cochran-Armitage z = {z:.2f}, "
                     f"{stats.format_p(p)}")
    return lines
