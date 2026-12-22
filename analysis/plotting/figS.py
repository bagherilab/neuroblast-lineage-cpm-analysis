"""Supplemental figures S1 to S3, and counts of symmetric divisions quoted in the text."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from analysis import data, paths, stats, style
from analysis.plotting import fig5, fig6
from analysis.metrics import count_nb_divisions
from analysis.simulations import FINAL_TICK

def endpoint_means() -> Figure:
    """S1: the measurements of Figure 5D as mean and SD."""
    fig, axes = plt.subplots(1, len(data.CALIBRATION_METRICS), figsize=(11.0, 3.8), layout="constrained")
    for ax, (metric, title, unit) in zip(axes, data.CALIBRATION_METRICS):
        for position, (_, color, table) in enumerate(fig5.groups(), start=1):
            numbers = data.values(table, metric)
            edge = style.EXPERIMENT if color == style.EXPERIMENT_FILL else "black"
            ax.errorbar(position, numbers.mean(), yerr=numbers.std(ddof=1), fmt="o", color=color, ecolor="black",
                        elinewidth=1.0, capsize=4, capthick=1.0, markeredgecolor=edge, markeredgewidth=1.4,
                        markersize=8, zorder=3)
        fig5.label_groups(ax, title, unit)
        ax.set_yscale("log")
    fig.suptitle("Endpoint metrics: mean ± SD across all simulation runs and experimental lineages",
                 fontsize=style.TITLE, fontweight="bold")
    return fig


def wt_growth_rules() -> Figure:
    """S2: the rules of Figure 6B in WT lineages."""
    fig, axes = fig6.metrics_grid("wt_divMean0Stdev8", "wt", "WT", 28, 22, legend_y=1.06)
    axes["n_nb"].set(ylim=(0, 2), yticks=[0, 1, 2])
    fig.suptitle("WT simulation endpoint metrics across regulatory dynamics", fontsize=28, fontweight="bold", y=1.14)
    fig.set_size_inches(18.4, 4.7)
    fig.subplots_adjust(top=0.80, bottom=0.26, wspace=0.34)
    return fig


def experimental_connectivity() -> Figure:
    """S3: experimental mud lineages whose NBs are all connected, by number of NBs."""
    mud = data.experimental("mudmut")
    mean = mud["nbs_connected"].mean()
    groups = mud.groupby("n_nb")["nbs_connected"].agg(["mean", "count"])
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar(range(len(groups)), groups["mean"], color="#A8A8A8", edgecolor="black", linewidth=0.8, zorder=3)
    for x, (share, count) in enumerate(groups.itertuples(index=False)):
        y = share + 0.02
        if share < mean and y > mean - 0.08:  # keep clear of the line
            y = mean + 0.03
        ax.text(x, y, f"n={count:.0f}", ha="center", va="bottom")
    ax.axhline(mean, color=style.EXPERIMENT, linestyle=":", linewidth=1.4, zorder=4)
    x = list(groups.index).index(4)
    ax.text(x, mean + 0.02, "mean", ha="center", va="bottom", color=style.EXPERIMENT)
    ax.text(x, mean - 0.02, f"{mean:.1%}", ha="center", va="top", color=style.EXPERIMENT)
    ax.set_xticks(range(len(groups)), groups.index)
    ax.set(xlabel="number of neuroblasts", ylabel="fraction NB-connected", ylim=(0, 1.15))
    ax.set_title("$\\mathbfit{mud}$ mutant experimental NB connectivity", fontweight="bold")
    style.clean_axis(ax)
    fig.tight_layout()
    return fig


def make() -> dict[str, Figure]:
    return {"figS1_endpoint_means": endpoint_means(),
            "figS2_wt_growth_rules": wt_growth_rules(),
            "figS3_experimental_connectivity": experimental_connectivity()}


def simulated_symmetric_divisions(condition: str, rule: str) -> tuple[int, int]:
    """Count symmetric and all NB divisions over every seed of a condition."""
    files = sorted((paths.SIMULATIONS / condition / rule).glob(f"*_{FINAL_TICK:06d}.CELLS.json"))
    if not files:
        raise FileNotFoundError(f"No simulations in {paths.SIMULATIONS / condition / rule}")
    counts = [count_nb_divisions(json.loads(file.read_text())) for file in files]
    return tuple(int(total) for total in np.sum(counts, axis=0))


def statistics() -> list[str]:
    lines = [f"S2, {line}" for line in fig6.describe_rules("wt_divMean0Stdev8", "wt", "WT")]
    mud = data.experimental("mudmut")
    lines.append(f"S3, mud experiment: {mud['nbs_connected'].sum()}/{len(mud)} lineages have all NBs connected, "
                 "counting lineages with one NB as connected")
    conditions = [(f"mud, {rule}", fig6.MUD, rule)
                  for rule in (f"vcv{vcv}_{regulation}" for vcv in (0, 1) for regulation in fig6.REGULATION)]
    conditions.append(("WT with the mud size rule, vcv1_noreg", "wt_sizerule_divMean0Stdev8", "vcv1_noreg"))
    for name, condition, rule in conditions:
        count, total = simulated_symmetric_divisions(condition, rule)
        low, high = stats.clopper_pearson(count, total)
        lines.append(f"Symmetric NB divisions, simulated {name}: {count}/{total} = "
                     f"{count / total:.2%} (95% CI {low:.2%}-{high:.2%})")
    return lines
