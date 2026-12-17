"""Draw lineages and the plots that several figures share."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

from analysis import style
from analysis.simulations import UM_PER_VOXEL


# --- choosing examples

def pick_percentiles(table: pd.DataFrame, metric: str, percentiles: tuple[float, ...], key: str) -> pd.DataFrame:
    """Pick the row closest to each percentile of `metric`, never the same row twice."""
    picked = []
    for percentile in percentiles:
        distance = (table[metric] - table[metric].quantile(percentile)).abs()
        ranked = table.assign(distance=distance).sort_values(["distance", metric, key], kind="stable")
        picked.append(next(row for _, row in ranked.iterrows() if row[key] not in [done[key] for done in picked]))
    return pd.DataFrame(picked).drop(columns="distance").reset_index(drop=True)


# --- cropping

def _extent(grid: np.ndarray) -> tuple[int, int, int, int]:
    """First and last occupied row and column."""
    rows, columns = np.where(grid.any(axis=-1) if grid.ndim == 3 else grid > 0)
    return int(rows.min()), int(rows.max()), int(columns.min()), int(columns.max())


def shared_window(grids: list[np.ndarray], pad: int = 6) -> int:
    """Size of the square that fits the largest lineage, so all can be drawn at the same scale."""
    largest = 0
    for grid in grids:
        top, bottom, left, right = _extent(grid)
        height = min(bottom + pad + 1, grid.shape[0]) - max(top - pad, 0)
        width = min(right + pad + 1, grid.shape[1]) - max(left - pad, 0)
        largest = max(largest, height, width)
    return largest


def crop_centered(grid: np.ndarray, size: int) -> np.ndarray:
    """Cut a `size` x `size` square centered on the lineage, staying inside the grid."""
    top, bottom, left, right = _extent(grid)
    row = max(0, min((top + bottom) // 2 - size // 2, grid.shape[0] - size))
    column = max(0, min((left + right) // 2 - size // 2, grid.shape[1] - size))
    return grid[row:row + size, column:column + size]


# --- lineages

def cell_edges(labels: np.ndarray) -> np.ndarray:
    """Mark the pixels that border another cell or empty space.

    Where two cells touch, only one side is marked, so the line is one pixel wide.
    """
    edges = np.zeros(labels.shape, dtype=bool)
    edges[:-1] |= labels[:-1] > labels[1:]
    edges[1:] |= labels[1:] > labels[:-1]
    edges[:, :-1] |= labels[:, :-1] > labels[:, 1:]
    edges[:, 1:] |= labels[:, 1:] > labels[:, :-1]
    return edges


def _show(ax: plt.Axes, layers: np.ndarray, labels: np.ndarray, colors: list[str]) -> None:
    image = np.ones((*labels.shape, 3))
    for layer, color in zip(np.moveaxis(layers, -1, 0)[::-1], colors[::-1]):
        image[layer > 0] = to_rgb(color)
    image[cell_edges(labels)] = to_rgb(style.CELL_EDGE)
    ax.imshow(image, origin="upper", interpolation="nearest")
    style.hide_axis(ax)


def draw_simulation(ax: plt.Axes, channels: np.ndarray, labels: np.ndarray) -> None:
    """Draw a simulated lineage, colored by cell type."""
    _show(ax, channels, labels, [style.NB, style.GMC, style.NEURON])


def draw_experiment(ax: plt.Axes, grid: np.ndarray, labels: np.ndarray) -> None:
    """Draw an experimental lineage: neuroblasts in color, other cells in gray."""
    _show(ax, grid, labels, [style.NB, style.PROGENY])


def experimental_cells(grid: np.ndarray, lineage: dict[str, np.ndarray]) -> np.ndarray:
    """Divide each layer of an experimental grid among its cells.

    Cells are treated as spheres with their measured volumes; each pixel goes to the cell whose
    edge is nearest. Returns a grid of cell numbers, 0 where empty.
    """
    y, x = np.indices(grid.shape[:2], dtype=float)
    labels = np.zeros(grid.shape[:2], dtype=int)
    used = 0
    for layer, name in enumerate(("dpn", "pros")):
        centers = lineage[f"{name}_centers_px"].astype(float)
        radii = (3 * lineage[f"{name}_volumes_um3"].astype(float) / (4 * np.pi)) ** (1 / 3) / UM_PER_VOXEL
        if len(centers):
            distance = np.stack([np.sqrt((x - cx) ** 2 + (y - cy) ** 2) - radius
                                 for (cx, cy), radius in zip(centers, radii)])
            inside = grid[..., layer] > 0
            labels[inside] = distance.argmin(axis=0)[inside] + 1 + used
        used += len(centers)
    return labels


def scale_bar(ax: plt.Axes, length_um: float, color: str = "#333333", linewidth: float = 1.5,
              fontsize: float = style.LABEL - 4) -> None:
    """Add a scale bar to the bottom right corner of a lineage."""
    right, (bottom, top) = ax.get_xlim()[1], ax.get_ylim()
    margin = (bottom - top) * 0.05
    ends = [right - margin - length_um / UM_PER_VOXEL, right - margin]
    ax.plot(ends, [bottom - margin] * 2, color=color, linewidth=linewidth, solid_capstyle="butt")
    ax.text(sum(ends) / 2, bottom - margin * 0.4, f"{length_um:g} µm", ha="center", va="top",
            color=color, fontsize=fontsize)


# --- plots

def box_plot(ax: plt.Axes, groups: list[np.ndarray], positions: np.ndarray, width: float, fills: list[str],
             median_width: float = 1.4) -> None:
    """Box plots in the style of the paper. Whiskers reach the last value within 1.5 IQR.

    Groups filled with `style.EXPERIMENT_FILL` get a dashed red median line.
    """
    boxes = ax.boxplot(
        groups, positions=positions, widths=width, patch_artist=True, showfliers=False, manage_ticks=False, zorder=3,
        medianprops={"color": "black", "linewidth": median_width},
        boxprops={"edgecolor": "black", "linewidth": 1.0},
        whiskerprops={"color": "black", "linewidth": 0.9},
        capprops={"color": "black", "linewidth": 0.9},
    )
    for box, median, fill in zip(boxes["boxes"], boxes["medians"], fills):
        box.set_facecolor(fill)
        if fill == style.EXPERIMENT_FILL:
            median.set(color=style.EXPERIMENT, linewidth=1.8, linestyle="--")


def experimental_band(ax: plt.Axes, measured: np.ndarray) -> None:
    """Show the experimental median and interquartile range behind a plot."""
    low, median, high = np.percentile(measured, [25, 50, 75])
    ax.axhspan(low, high, color=style.EXPERIMENT, alpha=0.13, zorder=1)
    ax.axhline(median, color=style.EXPERIMENT, linewidth=1.4, linestyle="--", zorder=2)
