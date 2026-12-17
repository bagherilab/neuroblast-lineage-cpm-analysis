"""Figure 4: NB exposure under every rule in Figures 2 and 3."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import mannwhitneyu

from analysis import data, stats, style
from analysis.plotting import rules
from analysis.plotting.rules import BASELINE, SAVE_OPTIONS, TEXT, TICK  # noqa: F401

# Title, axis label, relative width, then the condition, tick label and color of each box.
GROUPS = [
    ("Apical axis\nreorientation", "Reorientation σ (°)", 4.6, [
        (BASELINE, "Base", "#F2F2F2"), (f"{BASELINE}_reorientMean0Stdev15", "15", "#D9D9D9"),
        (f"{BASELINE}_reorientMean0Stdev30", "30", "#9E9E9E"), (f"{BASELINE}_reorientMean0Stdev45", "45", "#595959")]),
    ("Persistent apical\naxis rotation", "Rotation (°/division)", 4.6, [
        (BASELINE, "Base", "#F2F2F2"), (f"{BASELINE}_reorientMean5Stdev0", "5", "#D9D9D9"),
        (f"{BASELINE}_reorientMean10Stdev0", "10", "#9E9E9E"), (f"{BASELINE}_reorientMean15Stdev0", "15", "#595959")]),
    ("Division orientation\nrange", "Division orientation σ (°)", 5.4, [
        (BASELINE, "Base", "#F2F2F2"), ("wt_divMean0Stdev24", "24", "#E3E3E3"), ("wt_divMean0Stdev41", "41", "#CCCCCC"),
        ("wt_divMean0Stdev57", "57", "#A8A8A8"), ("wt_divMean0Stdev74", "74", "#7A7A7A"),
        ("wt_divMean0Stdev90", "90", "#4D4D4D")]),
    ("Differentiation\nrule (50% offset)", "NB identity", 4.9, [
        (f"{BASELINE}_yoffset50", "apical", "#B5B5B5"), (f"{BASELINE}_yoffset50_apicalgmc", "basal", "#797979"),
        (f"{BASELINE}_yoffset50_randomnb", "random", "#3E3E3E")]),
    ("Offset shift", "Division offset", 4.6, [
        (BASELINE, "Base", "#F2F2F2"), (f"{BASELINE}_yoffset50", "50%", "#B5B5B5"),
        (f"{BASELINE}_yoffset22", "22%", "#797979"), (f"{BASELINE}_yoffset7", "7%", "#3E3E3E")]),
]


def _draw_group(ax: plt.Axes, boxes: list[tuple[str, str, str]], measured: np.ndarray) -> None:
    low, median, high = np.percentile(measured, [25, 50, 75])
    ax.axhspan(low, high, color=style.EXPERIMENT_FILL, alpha=0.5, lw=0, zorder=0)
    ax.axhline(median, color=style.EXPERIMENT, lw=1.0, ls="--", zorder=1)
    drawn = ax.boxplot([rules.exposure(condition) for condition, _, _ in boxes], widths=0.62, patch_artist=True,
                       showfliers=False, medianprops={"color": "black", "linewidth": 1.1},
                       boxprops={"edgecolor": "black", "linewidth": 0.7}, whiskerprops={"linewidth": 0.7},
                       capprops={"linewidth": 0.7}, zorder=3)
    for box, (_, _, color) in zip(drawn["boxes"], boxes):
        box.set_facecolor(color)
    ax.set_xticks(range(1, len(boxes) + 1), [name for _, name, _ in boxes])
    ax.tick_params(axis="x", length=0, labelsize=TICK - 0.5, pad=2)
    ax.tick_params(axis="y", labelsize=TICK + 0.5)
    ax.grid(axis="y", color=style.GRID, lw=0.5, alpha=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(-0.03, 0.8)


def make() -> dict[str, Figure]:
    measured = data.experimental("wt")["nb_exposed_fraction"].dropna().to_numpy()
    height = 2.95
    with plt.rc_context(rules.RC):
        fig = plt.figure(figsize=(rules.WIDTH, height))
        space = fig.add_gridspec(1, 1, left=0.1, right=0.985, top=1 - 0.42 / height, bottom=0.78 / height)[0]
        grid = space.subgridspec(1, len(GROUPS), width_ratios=[width for _, _, width, _ in GROUPS], wspace=0.12)
        first = None
        for cell, (title, label, _, boxes) in zip(grid, GROUPS):
            ax = fig.add_subplot(cell, sharey=first)
            _draw_group(ax, boxes, measured)
            ax.set_title(title, fontsize=TEXT + 0.5, pad=4, linespacing=1.05)
            ax.set_xlabel(label, fontsize=TEXT, labelpad=2)
            if first is None:
                first = ax
                ax.set_ylabel("NB perimeter fraction\nexposed to extracellular space", fontsize=TEXT)
            else:
                plt.setp(ax.get_yticklabels(), visible=False)
        fig.legend(handles=[Patch(facecolor=style.EXPERIMENT_FILL, alpha=0.5, label="exp. WT IQR"),
                            Line2D([0], [0], color=style.EXPERIMENT, lw=1.0, ls="--", label="exp. WT median")],
                   loc="lower center", bbox_to_anchor=(0.55, 0.0), ncol=2, fontsize=TEXT, frameon=False,
                   handlelength=1.6, handletextpad=0.5, columnspacing=1.6)
    return {"fig4": fig}


def statistics() -> list[str]:
    measured = data.experimental("wt")["nb_exposed_fraction"].dropna()
    lines = [f"Experimental WT, exposed fraction of the NB perimeter: median {measured.median():.3f}, "
             f"IQR {measured.quantile(0.25):.3f}-{measured.quantile(0.75):.3f}, n = {len(measured)}"]
    for title, _, _, boxes in GROUPS:
        for condition, name, _ in boxes:
            values = rules.exposure(condition)
            lines.append(f"{title.replace(chr(10), ' ')}, {name}: median {values.median():.3f}, "
                         f"IQR {values.quantile(0.25):.3f}-{values.quantile(0.75):.3f}, n = {len(values)}")
    apical, basal = (rules.exposure(BASELINE + offset) for offset in ("_yoffset50", "_yoffset50_apicalgmc"))
    lines.append(f"NB identity, apical vs basal: Mann-Whitney {stats.format_p(mannwhitneyu(apical, basal).pvalue)}")
    for condition, name, _ in GROUPS[-1][3]:
        progeny = data.simulated(condition, rules.RULE)["n_progeny"]
        lines.append(f"Offset shift, {name}: median {progeny.median():.0f} progeny")
    return lines
