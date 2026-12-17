"""Figure 3: a peripheral NB needs consistent NB identity, but not a particular division offset."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.patches import Ellipse, Rectangle

from analysis import style
from analysis.plotting import rules
from analysis.plotting.rules import BASELINE, NB_RADIUS, SAVE_OPTIONS, TEXT, TICK  # noqa: F401
from analysis.simulations import UM_PER_VOXEL

IDENTITY = [(f"{BASELINE}_yoffset50", "Apical NB\n(WT rule)"),
            (f"{BASELINE}_yoffset50_apicalgmc", "Basal NB\n(inverted)"),
            (f"{BASELINE}_yoffset50_randomnb", "Random")]
OFFSETS = [(BASELINE, "Baseline (93%)"), (f"{BASELINE}_yoffset50", "50%"), (f"{BASELINE}_yoffset22", "22%"),
           (f"{BASELINE}_yoffset7", "7%")]


def _draw_identity_rule(ax: plt.Axes) -> None:
    """Dividing NBs with each half in the color of the cell it becomes."""
    r = NB_RADIUS
    positions = (0, 1.4, 2.85, 4.1)
    for x, apical_nb in zip(positions, (True, False, True, False)):
        rules.draw_division(ax, x, reference=False, offset=0.5)
        outline = Ellipse((x, 0), 2 * r * 0.92, 2 * r, facecolor="none", edgecolor="none", transform=ax.transData)
        ax.add_patch(outline)
        colors = (style.NB, style.GMC) if apical_nb else (style.GMC, style.NB)
        for y, color in zip((0, -r), colors):
            tint = tuple(0.55 * np.array(to_rgb(color)) + 0.45)
            half = Rectangle((x - r, y), 2 * r, r, facecolor=tint, edgecolor="none", zorder=2.5)
            ax.add_patch(half)
            half.set_clip_path(outline)
        ax.add_patch(Ellipse((x, 0), 2 * r * 0.92, 2 * r, facecolor="none", edgecolor=style.NB, lw=0.9, zorder=2.6))
    text = {"ha": "center", "fontsize": TICK, "color": rules.GRAY}
    middle = (positions[2] + positions[3]) / 2
    ax.text(positions[0], -0.72, "WT rule", va="top", **text)
    ax.text(positions[1], -0.72, "inverted", va="top", **text)
    ax.text(middle, 0, "or", va="center", **text)
    ax.plot([positions[2] - 0.3, positions[3] + 0.3], [-0.66, -0.66], color=rules.GRAY, lw=0.7)
    ax.text(middle, -0.72, "random:\n50% / 50%", va="top", linespacing=1.0, **text)
    rules.finish_schematic(ax, positions[3] + 0.55)


def _draw_offset_rule(ax: plt.Axes) -> None:
    for x, offset in enumerate((0.93, 0.50, 0.22, 0.07)):
        rules.draw_division(ax, x, reference=False, offset=offset)
        ax.text(x, -0.72, f"{offset:.0%}", ha="center", va="top", fontsize=TICK, color=rules.GRAY)
    rules.finish_schematic(ax, 3.55)


def _draw_true_sizes(ax: plt.Axes, examples: list) -> None:
    """Silhouettes of the offset lineages at the same scale."""
    spacing = 100.0
    x, top, previous = 0.0, 0.0, None
    for (_, labels), (_, name) in zip(examples, OFFSETS):
        height, width = np.array(labels.shape) * UM_PER_VOXEL
        if previous is not None:
            x += max(spacing, previous + 14 + width / 2)
        silhouette = np.zeros((*labels.shape, 4))
        silhouette[labels > 0] = (*to_rgb("#9A9A9A"), 1)
        ax.imshow(silhouette, extent=[x - width / 2, x + width / 2, 0, height], interpolation="nearest")
        ax.text(x, -8, name.replace("Baseline ", "").strip("()"), ha="center", va="top", fontsize=TEXT)
        top, previous = max(top, height), width / 2
    left, right = -spacing / 2, x + previous + 22
    ax.plot([right, right], [0, 50], color="black", lw=1.4, solid_capstyle="butt", clip_on=False)
    ax.text(right + 8, 25, "50 µm", ha="left", va="center", fontsize=TEXT)
    ax.text((left + right) / 2, -44, "true relative size", ha="center", va="top", fontsize=TEXT, color=rules.GRAY)
    ax.set_xlim(left, right + 95)
    ax.set_ylim(-82, top + 3)
    ax.set_aspect("equal")
    ax.set_anchor("S")
    ax.axis("off")


def make() -> dict[str, Figure]:
    with plt.rc_context(rules.RC):
        figure = rules.RuleFigure([1.7, 2.3], gap=0.3)

        examples = [rules.load_example(condition) for condition, _ in IDENTITY]
        schematic, note, right = figure.add_row(0, "A", "Differentiation rule", [0.2, 1.0, 0.15])
        _draw_identity_rule(schematic)
        note.axis("off")
        note.text(0.5, 1.0, "all at 50% offset (equal-sized daughters)", ha="center", va="top", fontsize=TICK,
                  color=rules.GRAY, transform=note.transAxes)
        width, height = (size + 1 for size in rules.half_size(examples))
        spaces = right.subgridspec(2, 1, height_ratios=[0.2, 1], hspace=0)[1].subgridspec(1, 3, wspace=0.04)
        for space, example, (_, name) in zip(spaces, examples, IDENTITY):
            ax = figure.fig.add_subplot(space)
            shape = figure.shape(ax)
            half_height = max(height, width * shape) * 1.04
            rules.draw_lineage(ax, *example, half_height / shape, half_height)
            ax.set_title(name, fontsize=TEXT + 0.5, pad=2, linespacing=1.05)
        rules.scale_bar(ax, 10)

        examples = [rules.load_example(condition) for condition, _ in OFFSETS]
        schematic, sizes, right = figure.add_row(1, "B", "Offset shift", [0.2, 0.95, 1.7])
        _draw_offset_rule(schematic)
        _draw_true_sizes(sizes, examples)
        for space, example, (_, name) in zip(right.subgridspec(1, 4, wspace=0.04, hspace=0.6), examples, OFFSETS):
            ax = figure.fig.add_subplot(space)
            shape = figure.shape(ax)
            width, height = rules.half_size([example])
            half_height = max(height, width * shape) * 1.06
            rules.draw_lineage(ax, *example, half_height / shape, half_height)
            rules.scale_bar(ax, 10 if 2 * height < 80 else 50)
            area = (example[1] > 0).sum() * UM_PER_VOXEL**2
            ax.text(0.5, -0.1, f"{area:,.0f} µm²", transform=ax.transAxes, ha="center", va="top", fontsize=TICK)
            ax.set_title(name, fontsize=TEXT + 0.5, pad=2, linespacing=1.05)
        return {"fig3": figure.finish(key_shift=-0.05)}
