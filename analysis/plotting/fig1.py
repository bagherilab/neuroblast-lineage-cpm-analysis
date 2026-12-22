"""Figure 1: calibrated WT lineages. Panels A and B are drawings and are not made here."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from scipy.ndimage import rotate

from analysis import data, drawing, simulations, style

WT = ("wt_divMean0Stdev8", "vcv1_noreg")
PERCENTILES = {0.10: "10th", 0.50: "50th", 0.90: "90th"}

# Degrees each lineage is turned so that its neuroblast is at the top.
ROTATIONS = {108: 125, 66: 94, 73: 90}


def _turn(grid: np.ndarray, lineage: dict[str, np.ndarray], degrees: float) -> tuple[np.ndarray, dict]:
    """Rotate an experimental lineage in the plane."""
    if degrees == 0:
        return grid, lineage
    turned_grid = np.stack([rotate(layer, -degrees, reshape=False, order=0) for layer in np.moveaxis(grid, -1, 0)],
                           axis=-1)
    angle = np.radians(degrees)
    matrix = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    middle = (np.array(grid.shape[1::-1]) - 1) / 2  # the point scipy rotates about
    turned = {key: (lineage[key].astype(float) - middle) @ matrix.T + middle
              for key in ("outline_px", "dpn_centers_px", "pros_centers_px")}
    return turned_grid, lineage | turned


def examples() -> Figure:
    """Panel C: lineages at the 10th, 50th and 90th percentiles of lineage area."""
    measured = drawing.pick_percentiles(data.experimental("wt"), "lineage_area", tuple(PERCENTILES), "lineage_id")
    lineages = [_turn(*data.load_lineage(row), ROTATIONS.get(row["lineage_id"], 0)) for _, row in measured.iterrows()]

    runs = drawing.pick_percentiles(data.simulated(*WT), "lineage_area", tuple(PERCENTILES), "seed")
    snapshots = [simulations.load_snapshot(*WT, seed, size=200) for seed in runs["seed"]]

    widest = max(np.ptp(lineage["outline_px"].astype(float), axis=0).max() + 16 for _, lineage in lineages)
    window = int(np.ceil(max(widest, drawing.shared_window([channels for channels, _ in snapshots])))) + 4

    fig, axes = plt.subplots(2, 3, figsize=(11.0, 7.8))
    for ax, name, (grid, lineage), (_, row) in zip(axes[0], PERCENTILES.values(), lineages, measured.iterrows()):
        drawing.draw_experiment(ax, grid, drawing.experimental_cells(grid, lineage))
        outline = lineage["outline_px"].astype(float)
        x, y = (outline.min(axis=0) + outline.max(axis=0)) / 2
        ax.set_xlim(x - window / 2, x + window / 2)
        ax.set_ylim(y + window / 2, y - window / 2)
        ax.text(0.5, 1.16, f"{name} percentile", transform=ax.transAxes, ha="center", va="bottom",
                fontsize=style.TITLE, fontweight="bold")
        ax.text(0.5, 1.07, "lineage area", transform=ax.transAxes, ha="center", va="bottom")
        area = row["lineage_area"] * data.UM2_PER_VOXEL
        ax.text(0.5, -0.05, f"lineage {row['lineage_id']}\nlineage area = {area:.1f} µm²",
                transform=ax.transAxes, ha="center", va="top")

    for ax, (channels, labels), (_, row) in zip(axes[1], snapshots, runs.iterrows()):
        drawing.draw_simulation(ax, _center(channels, window), _center(labels, window))
        area = row["lineage_area"] * data.UM2_PER_VOXEL
        ax.set_xlabel(f"run {int(row['seed']):04d}\nlineage area = {area:.1f} µm²")
        ax.xaxis.set_label_coords(0.5, 0.03)

    fig.subplots_adjust(left=0.10, right=0.99, top=0.88, bottom=0.18, hspace=0.30)
    for row, name in zip(axes, ("experiment", "simulation")):
        box = row[0].get_position()
        fig.text(0.028, box.y0 + box.height / 2, name, rotation=90, va="center", ha="center", fontsize=style.TITLE)
    return fig


def _center(grid: np.ndarray, window: int) -> np.ndarray:
    """Place a lineage in the middle of an empty square."""
    occupied = np.argwhere(grid.any(axis=-1) if grid.ndim == 3 else grid > 0)
    (top, left), (bottom, right) = occupied.min(axis=0) - 6, occupied.max(axis=0) + 7
    cut = grid[top:bottom, left:right]
    square = np.zeros((window, window, *grid.shape[2:]), dtype=grid.dtype)
    row, column = (window - cut.shape[0]) // 2, (window - cut.shape[1]) // 2
    square[row:row + cut.shape[0], column:column + cut.shape[1]] = cut
    return square


def calibration() -> Figure:
    """Panel D: the five calibration measurements in experiments and simulations."""
    measured, runs = data.experimental("wt"), data.simulated(*WT)
    highest = {"nb_area": 200, "mean_nb_area": 200}
    fig, axes = plt.subplots(1, len(data.CALIBRATION_METRICS), figsize=(11.0, 3.8))
    for ax, (metric, title, unit) in zip(axes, data.CALIBRATION_METRICS):
        groups = [data.values(measured, metric), data.values(runs, metric)]
        drawing.box_plot(ax, groups, [1, 2], 0.48, [style.EXPERIMENT_FILL, "white"], median_width=1.3)
        low, high = np.concatenate(groups).min(), np.concatenate(groups).max()
        spread = high - low if not np.isclose(low, high) else max(1.0, abs(high))
        pad = 0.18 if not np.isclose(low, high) else 0.3
        top = highest[metric] + 0.10 * spread if metric in highest else high + 0.28 * spread
        ax.set(xlim=(0.45, 2.55), ylim=(low - pad * spread, top), ylabel=unit)
        ax.set_title(title, fontsize=style.TITLE - 2, fontweight="bold")
        ax.set_xticks([1, 2], ["Exp", "Sim"])
        style.clean_axis(ax)
        ax.spines["bottom"].set_visible(False)
    fig.tight_layout()
    return fig


def make() -> dict[str, Figure]:
    return {"fig1C_examples": examples(), "fig1D_calibration": calibration()}


def statistics() -> list[str]:
    return [*data.describe("WT experiment", data.experimental("wt")),
            *data.describe("WT simulation", data.simulated(*WT))]
