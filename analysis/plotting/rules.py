"""Drawing code shared by Figures 2, 3 and 4, which compare WT division rules."""

import matplotlib.pyplot as plt
import matplotlib.transforms as transforms
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.gridspec import SubplotSpec
from matplotlib.legend_handler import HandlerPatch
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, Patch, PathPatch
from matplotlib.path import Path

from analysis import data, simulations, style
from analysis.simulations import UM_PER_VOXEL

RULE = "vcv1_noreg"
BASELINE = "wt_divMean0Stdev8"

TICK, TEXT, HEADING, LETTER = 8.5, 9, 10, 12
GRAY = "#444444"
RC = {"font.size": TEXT, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
      "xtick.major.size": 2.5, "ytick.major.size": 2.5}
SAVE_OPTIONS = {"dpi": 600}

NB_LIGHT = tuple(0.22 * np.array(to_rgb(style.NB)) + 0.78)
DIVISION_AXIS = "#957512"
DIVISION_PLANE = {"color": "#1F1F1F", "ls": (0, (0.1, 2.0)), "dash_capstyle": "round"}
ARROW = {"arrowstyle": "-|>", "mutation_scale": 8.5, "lw": 1.2}
EDGE_WIDTH = 0.4
WIDTH = 7.2  # inches
GLYPH_INCHES = 0.36  # size of one schematic unit, the same in every figure


# --- data

def exposure(condition: str) -> pd.Series:
    """Exposed fraction of the NB perimeter in each simulation, indexed by seed."""
    return data.simulated(condition, RULE).set_index("seed")["nb_exposed_fraction"]


def typical_seed(condition: str) -> int:
    """The simulation whose NB exposure is closest to the median of its condition."""
    values = exposure(condition)
    return int(values.index[(values - values.median()).abs().argsort().iloc[0]])


def load_example(condition: str) -> tuple[np.ndarray, np.ndarray]:
    """Load the typical simulation of a condition, cropped to the lineage."""
    channels, labels = simulations.load_snapshot(condition, RULE, typical_seed(condition))
    rows, columns = np.where(labels > 0)
    crop = np.s_[rows.min():rows.max() + 1, columns.min():columns.max() + 1]
    return channels[crop], labels[crop]


# --- lineages, drawn as shapes so they stay sharp at any size

def _runs(values: np.ndarray) -> list[tuple[int, int]]:
    """Start and end of each stretch of True."""
    changes = np.flatnonzero(np.diff(np.concatenate([[0], values.astype(int), [0]])))
    return list(zip(changes[::2], changes[1::2]))


def _cell_outlines(labels: np.ndarray) -> list[list[tuple[float, float]]]:
    padded = np.pad(labels, 1)
    lines = []
    across = padded[:, :-1] != padded[:, 1:]
    for column in np.flatnonzero(across.any(axis=0)):
        lines += [[(column, start - 1), (column, end - 1)] for start, end in _runs(across[:, column])]
    down = padded[:-1] != padded[1:]
    for row in np.flatnonzero(down.any(axis=1)):
        lines += [[(start - 1, row), (end - 1, row)] for start, end in _runs(down[row])]
    return [[(x * UM_PER_VOXEL, y * UM_PER_VOXEL) for x, y in line] for line in lines]


def draw_lineage(ax: plt.Axes, channels: np.ndarray, labels: np.ndarray, half_width: float, half_height: float) -> None:
    """Draw a lineage in µm, centered in a window of the given size."""
    for layer, color in zip(np.moveaxis(channels, -1, 0), (style.NB, style.GMC, style.NEURON)):
        points = []
        for row in range(labels.shape[0]):
            for start, end in _runs(layer[row] > 0):
                corners = [(start, row), (end, row), (end, row + 1), (start, row + 1), (start, row)]
                points += [(x * UM_PER_VOXEL, y * UM_PER_VOXEL) for x, y in corners]
        if points:
            codes = [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY] * (len(points) // 5)
            ax.add_patch(PathPatch(Path(points, codes), facecolor=color, edgecolor="none", lw=0))
    ax.add_collection(LineCollection(_cell_outlines(labels), colors=style.CELL_EDGE, linewidths=EDGE_WIDTH,
                                     capstyle="projecting"))
    y, x = np.array(labels.shape) * UM_PER_VOXEL / 2
    ax.set_xlim(x - half_width, x + half_width)
    ax.set_ylim(y + half_height, y - half_height)
    ax.set_aspect("equal")
    ax.axis("off")


def scale_bar(ax: plt.Axes, length_um: float) -> None:
    (left, right), (bottom, top) = ax.get_xlim(), ax.get_ylim()
    end = right - 0.04 * (right - left)
    y = bottom - 0.02 * (bottom - top)
    ax.plot([end - length_um, end], [y, y], color="black", lw=1.4, solid_capstyle="butt", clip_on=False)
    ax.text(end - length_um / 2, y + 0.025 * (bottom - top), f"{length_um:g} µm", ha="center", va="top",
            fontsize=TICK, clip_on=False)


def half_size(examples: list[tuple[np.ndarray, np.ndarray]]) -> tuple[float, float]:
    """Half the width and height, in µm, of a window that fits all the lineages."""
    height, width = np.max([labels.shape for _, labels in examples], axis=0)
    return width * UM_PER_VOXEL / 2, height * UM_PER_VOXEL / 2


# --- schematics of a dividing NB

NB_RADIUS = 0.47


def draw_division(ax: plt.Axes, x: float, axis_angle: float = 0, plane_angle: float = 0, reference: bool = True,
                  offset: float = 0.86) -> None:
    """Draw an NB with its apical axis (black), division axis (gold) and division plane (dotted).

    `axis_angle` turns the apical axis and `plane_angle` turns the division axis away from it, in
    degrees. `offset` is the position of the division plane, from 0 (apical) to 1 (basal).
    """
    r = NB_RADIUS
    center = np.array([x, 0])
    apical_angle, plane = np.deg2rad(axis_angle), np.deg2rad(axis_angle + plane_angle)
    apical = np.array([np.sin(apical_angle), np.cos(apical_angle)])
    along_plane = np.array([np.cos(plane), -np.sin(plane)])
    basal = -np.array([np.sin(plane), np.cos(plane)])
    ax.add_patch(Ellipse(center, 2 * r * 0.92, 2 * r, angle=-axis_angle, facecolor=NB_LIGHT, edgecolor=style.NB,
                         lw=0.9, zorder=2))
    if reference:
        ax.plot([x, x], [-r * 1.25, r * 1.25], color="#999999", lw=0.5, ls=(0, (2, 1.5)), zorder=1)
    # Arrows that would lie on top of each other are drawn side by side.
    gap = along_plane * r * 0.13 if abs(plane_angle) < 10 else np.zeros(2)
    a, d = center - gap, center + gap
    ax.add_patch(FancyArrowPatch(a - apical * r * 1.15, a + apical * r * 1.25, **ARROW, color="black", zorder=5))
    ax.add_patch(FancyArrowPatch(d - basal * r * 1.05, d + basal * r * 1.35, **ARROW, color=DIVISION_AXIS, zorder=4))
    middle = d + np.dot(center + apical * r * (1 - 2 * offset) - d, basal) * basal
    ends = np.array([middle - along_plane * r * 0.95, middle + along_plane * r * 0.95])
    ax.plot(*ends.T, lw=1.4, zorder=3, **DIVISION_PLANE)


def finish_schematic(ax: plt.Axes, right: float) -> None:
    ax.set_xlim(-0.55, right)
    ax.set_ylim(-1.02, 0.66)
    ax.set_aspect("equal")
    ax.axis("off")


def set_schematic_scale(fig: Figure, ax: plt.Axes) -> None:
    """Draw a schematic at the shared scale, centered and aligned to the top of its space."""
    box = ax.get_position(original=True)
    width = box.width * fig.get_figwidth() / GLYPH_INCHES
    height = box.height * fig.get_figheight() / GLYPH_INCHES
    middle, top = sum(ax.get_xlim()) / 2, ax.get_ylim()[1]
    ax.set_xlim(middle - width / 2, middle + width / 2)
    ax.set_ylim(top - height, top)


# --- layout shared by Figures 2 and 3: schematics on the left, lineages on the right

class RuleFigure:
    """A figure with one row per rule."""

    def __init__(self, row_heights: list[float], gap: float):
        bottom = 0.12
        self.height = sum(row_heights) + gap + 0.33 + bottom
        self.fig = plt.figure(figsize=(WIDTH, self.height))
        self.grid = self.fig.add_gridspec(
            len(row_heights) + 1, 1, height_ratios=[*row_heights, gap], hspace=0.26,
            left=0.09, right=0.985, top=1 - 0.2 / self.height, bottom=bottom / self.height)
        self.schematics = []

    def add_row(self, number: int, letter: str, title: str, left_heights: list[float]) -> tuple[plt.Axes, plt.Axes, SubplotSpec]:
        """Start a row. Returns the axes for the schematic and for the plot below it, and the space on the right."""
        left, right = self.columns(number)
        parts = left.subgridspec(3, 1, height_ratios=left_heights, hspace=0.12)
        heading = self.fig.add_subplot(parts[0])
        heading.axis("off")
        heading.text(-0.1, 1.0, letter, fontsize=LETTER, fontweight="bold", va="top", transform=heading.transAxes)
        heading.text(0, 1.0, title, fontsize=HEADING, fontweight="bold", va="top", transform=heading.transAxes)
        schematic = self.fig.add_subplot(parts[1])
        self.schematics.append(schematic)
        return schematic, self.fig.add_subplot(parts[2]), right

    def columns(self, number: int):
        row = self.grid[number].subgridspec(1, 2, width_ratios=[1.25, 2.3], wspace=0.2)
        return row[0], row[1]

    def shape(self, ax: plt.Axes) -> float:
        """Height of an axes divided by its width."""
        box = ax.get_position()
        return (box.height * self.height) / (box.width * WIDTH)

    def finish(self, key_shift: float = 0.0) -> Figure:
        """Scale the schematics and add the keys below the last row."""
        for ax in self.schematics:
            set_schematic_scale(self.fig, ax)
        y = self.grid[-1].get_position(self.fig).y1 - (0.16 - key_shift) / self.height
        lineages = self.columns(0)[1].get_position(self.fig)
        self._key(_schematic_key(), "center left", (0.01, y), columnspacing=0.9, handlelength=1.5, handletextpad=0.35)
        cells = [Patch(facecolor=color, edgecolor=style.CELL_EDGE, linewidth=EDGE_WIDTH, label=name)
                 for name, color in (("NB", style.NB), ("GMC", style.GMC), ("neuron", style.NEURON))]
        self._key(cells, "center", ((lineages.x0 + lineages.x1) / 2, y),
                  columnspacing=1.3, handlelength=1.7, handletextpad=0.5)
        return self.fig

    def _key(self, handles: list, loc: str, position: tuple[float, float], **spacing) -> None:
        self.fig.legend(handles=handles, loc=loc, bbox_to_anchor=position, ncol=3, fontsize=TEXT + 0.5, frameon=False,
                        handleheight=1.0, labelspacing=0.35, borderaxespad=0, borderpad=0,
                        handler_map={FancyArrowPatch: _ArrowKey()}, **spacing)


class _ArrowKey(HandlerPatch):
    """Draw arrows in the key the same way as in the schematics."""

    def create_artists(self, legend, handle, x, y, width, height, fontsize, transform):
        middle = y + height / 2
        return [FancyArrowPatch((x, middle), (x + width, middle), **ARROW, color=handle.get_edgecolor(),
                                transform=transform)]


def _schematic_key() -> list:
    return [FancyArrowPatch((0, 0), (1, 0), color="black", label="apical axis"),
            FancyArrowPatch((0, 0), (1, 0), color=DIVISION_AXIS, label="division axis"),
            Line2D([0], [0], lw=1.6, label="division plane", **DIVISION_PLANE)]


def label_first_line_on_zero(ax: plt.Axes, x: float, text: str) -> None:
    shift = transforms.ScaledTranslation(0, 4.5 / 72, ax.figure.dpi_scale_trans)
    ax.text(x, 0, text, color="black", fontsize=TICK, va="top", linespacing=1.0, transform=ax.transData + shift)
