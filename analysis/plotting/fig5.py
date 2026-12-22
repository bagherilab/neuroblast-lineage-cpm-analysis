"""Figure 5: mud mutant lineages. Panels A and B are drawings and are not made here."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from analysis import data, drawing, simulations, style

WT = ("wt_divMean0Stdev8", "vcv1_noreg")
MUD = ("mudmut_divMean0Stdev37_rotMean0Stdev30", "vcv0_noreg")
PERCENTILES = (0.10, 0.50, 0.90)
WINDOW = 200  # voxels (60 µm); the largest unregulated lineages extend beyond it


def _crop_top_right(grid: np.ndarray, size: int, pad: int = 6) -> np.ndarray:
    """Cut a square with the lineage in its top right corner, starting no further left than the grid."""
    rows, columns = np.where(grid.any(axis=-1) if grid.ndim == 3 else grid > 0)
    row, column = rows.min() - pad + size, max(columns.max() + pad, size)
    padded = np.pad(grid, [(size, size), (size, size)] + [(0, 0)] * (grid.ndim - 2))
    return padded[row:row + size, column:column + size]


def examples() -> Figure:
    """Panel C: mud lineages at the 10th, 50th and 90th percentiles of lineage area."""
    measured = drawing.pick_percentiles(data.experimental("mudmut"), "lineage_area", PERCENTILES, "lineage_id")
    lineages = []
    for _, row in measured.iterrows():
        grid, lineage = data.load_lineage(row)
        lineages.append((grid, drawing.experimental_cells(grid, lineage)))
    runs = drawing.pick_percentiles(data.simulated(*MUD), "lineage_area", PERCENTILES, "seed")
    snapshots = [simulations.load_snapshot(*MUD, seed, size=WINDOW) for seed in runs["seed"]]

    window = drawing.shared_window([grid for grid, _ in lineages + snapshots])
    # The two larger simulated lineages are aligned at the top right to make room for their labels.
    heights = [np.ptp(np.where(labels > 0)[0]) for _, labels in snapshots[1:]]
    aligned_window = max(window, *(height + 19 for height in heights))

    fig, axes = plt.subplots(2, 3, figsize=(11.0, 7.8))
    for ax, percentile, (grid, labels), (_, row) in zip(axes[0], PERCENTILES, lineages, measured.iterrows()):
        drawing.draw_experiment(ax, drawing.crop_centered(grid, window), drawing.crop_centered(labels, window))
        drawing.scale_bar(ax, 10)
        ax.text(0.5, 0.97, f"{percentile * 100:.0f}th percentile", transform=ax.transAxes, ha="center", va="top",
                fontsize=style.TITLE, fontweight="bold")
        ax.text(0.5, 0.89, "lineage area", transform=ax.transAxes, ha="center", va="top")
        area = row["lineage_area"] * data.UM2_PER_VOXEL
        ax.text(0.5, 0.05, f"lineage {row['lineage_id']}\narea = {area:.0f} µm²", transform=ax.transAxes,
                ha="center", va="bottom")
    for column, (ax, snapshot, (_, row)) in enumerate(zip(axes[1], snapshots, runs.iterrows())):
        if column == 0:
            channels, labels = (drawing.crop_centered(grid, window) for grid in snapshot)
        else:
            channels, labels = (_crop_top_right(grid, aligned_window) for grid in snapshot)
        drawing.draw_simulation(ax, channels, labels)
        drawing.scale_bar(ax, 10)
        area = row["lineage_area"] * data.UM2_PER_VOXEL
        ax.set_xlabel(f"run {int(row['seed']):04d}\narea = {area:.0f} µm²")
        ax.xaxis.set_label_coords(0.5, 0.03)

    fig.subplots_adjust(left=0.07, right=0.99, top=0.98, bottom=0.18, hspace=0.10)
    names = ("experimental\n$\\mathit{mud}$ mutant", "simulated\n$\\mathit{mud}$ mutant\nunregulated")
    for row, name in zip(axes, names):
        box = row[0].get_position()
        fig.text(0.028, (box.y0 + box.y1) / 2, name, rotation=90, ha="center", va="center", fontsize=style.TITLE)
    return fig


# Tick label, color and data for each group in panel D and Figure S1.
def groups() -> list[tuple[str, str, object]]:
    return [("wt exp", style.EXPERIMENT_FILL, data.experimental("wt")),
            ("wt sim", "white", data.simulated(*WT)),
            ("mud exp", style.EXPERIMENT_FILL, data.experimental("mudmut")),
            ("mud sim", style.DARK_FILL, data.simulated(*MUD))]


def label_groups(ax: plt.Axes, title: str, unit: str, **title_style) -> None:
    """Axis labels shared by panel D and Figure S1, with experiments in red."""
    names = [name for name, _, _ in groups()]
    ax.set_xticks(range(1, len(names) + 1), [name.replace("mud", "$\\mathit{mud}$") for name in names])
    ax.set_title(title, pad=10, **title_style)
    ax.set_ylabel(unit)
    style.clean_axis(ax)
    ax.tick_params(axis="x", pad=2)
    for label, name in zip(ax.get_xticklabels(), names):
        label.set(rotation=35, ha="right")
        if name.endswith("exp"):
            label.set_color(style.EXPERIMENT)


def endpoint_metrics() -> Figure:
    """Panel D: WT and mud lineages in experiments and simulations."""
    fig, axes = plt.subplots(1, len(data.CALIBRATION_METRICS), figsize=(11.0, 3.8), layout="constrained")
    for ax, (metric, title, unit) in zip(axes, data.CALIBRATION_METRICS):
        numbers = [data.values(table, metric) for _, _, table in groups()]
        drawing.box_plot(ax, numbers, [1, 2, 3, 4], 0.62, [color for _, color, _ in groups()])
        label_groups(ax, title, unit, fontsize=style.TITLE - 2, fontweight="bold")
    return fig


def make() -> dict[str, Figure]:
    return {"fig5C_examples": examples(), "fig5D_endpoint_metrics": endpoint_metrics()}


def statistics() -> list[str]:
    return [line for name, _, table in groups() for line in data.describe(name, table)]
