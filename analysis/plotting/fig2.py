"""Figure 2: a peripheral NB needs a stable apical axis."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure

from analysis.plotting import rules
from analysis.plotting.rules import BASELINE, SAVE_OPTIONS, TICK, TEXT  # noqa: F401

# Letter: title, then the condition and title of each example lineage.
PANELS = {
    "A": ("Apical axis reorientation", [
        (BASELINE, "Baseline"), (f"{BASELINE}_reorientMean0Stdev15", "σ = 15°"),
        (f"{BASELINE}_reorientMean0Stdev30", "σ = 30°"), (f"{BASELINE}_reorientMean0Stdev45", "σ = 45°")]),
    "B": ("Persistent apical axis rotation", [
        (BASELINE, "Baseline"), (f"{BASELINE}_reorientMean5Stdev0", "5°/div"),
        (f"{BASELINE}_reorientMean10Stdev0", "10°/div"), (f"{BASELINE}_reorientMean15Stdev0", "15°/div")]),
    "C": ("Division orientation range", [
        (BASELINE, "Baseline"), ("wt_divMean0Stdev24", "σ = 24°"), ("wt_divMean0Stdev57", "σ = 57°"),
        ("wt_divMean0Stdev90", "σ = 90°")]),
}

# Angles of the apical axis and of the division plane in the four example divisions, chosen to illustrate each rule.
EXAMPLE_ANGLES = {
    "A": ([0, 25, -10, 35], [0, 0, 0, 0]),
    "B": ([0, 15, 30, 45], [0, 0, 0, 0]),
    "C": ([0, 0, 0, 0], [0, 35, -50, 20]),
}

DIVISIONS = 25
WT_SD = 8
LIGHT_TO_DARK = ("#DEDEDE", "#ADADAD", "#727272")
BAND_LABELS = ("#9A9A9A", "#6E6E6E", "#3A3A3A")
LINES = ("#B0B0B0", "#707070", "#2E2E2E")


def _draw_rule(ax: plt.Axes, letter: str) -> None:
    for number, angles in enumerate(zip(*EXAMPLE_ANGLES[letter])):
        rules.draw_division(ax, number, *angles)
        ax.text(number, -0.72, "div 1" if number == 0 else f"{number + 1}", ha="center", va="top", fontsize=TICK,
                color=rules.GRAY)
    ax.text(3.85, 0, "…", ha="center", va="center", fontsize=rules.HEADING + 4, color=rules.GRAY)
    rules.finish_schematic(ax, 4.1)


def _label_lines(ax: plt.Axes, labels: list[tuple[float, str, str]]) -> None:
    """Write labels to the right of a plot at the given heights, moved apart where they would overlap."""
    low, high = ax.get_ylim()
    points = (high - low) / (ax.get_position().height * ax.figure.get_figheight() * 72)
    previous = None
    for y, text, color in sorted(labels):
        y = max(y, 11.5 * points if previous is None else previous + 10.5 * points)
        ax.text(DIVISIONS + 0.6, y, text, color=color, fontsize=TICK, va="center")
        previous = y


def _draw_angles(ax: plt.Axes, letter: str) -> None:
    """Expected division-plane angle after each division: mean (line) and ±1 SD (band)."""
    n = np.arange(DIVISIONS + 1)
    ax.set_xlim(0, DIVISIONS)
    if letter == "A":  # random turns add up
        ax.set(ylim=(-240, 240), yticks=[-180, -90, 0, 90, 180])
        bands = [(sd, np.sqrt(n * sd**2 + WT_SD**2)) for sd in (45, 30, 15)]
        baseline = "baseline\n(σ = 0°)"
    elif letter == "C":  # each division starts again from the fixed axis
        ax.set(ylim=(-100, 100), yticks=[-90, -45, 0, 45, 90])
        bands = [(sd, np.full(len(n), float(sd))) for sd in (90, 57, 24)]
        baseline = "baseline\n(σ = 8°)"
    else:  # the same turn every time
        ax.set(ylim=(-260, 400), yticks=[-180, 0, 180, 360])
        for turn, color in zip((5, 10, 15), LINES):
            ax.fill_between(n, turn * n - WT_SD, turn * n + WT_SD, color=color, alpha=0.35, lw=0)
            ax.plot(n, turn * n, color=color, lw=1.2)
        ax.plot(n, 0 * n, color="black", lw=1.2)
        _label_lines(ax, [(turn * DIVISIONS, f"{turn}°/div", color) for turn, color in zip((5, 10, 15), LINES)])
        baseline = "baseline\n(0°/div)"
    if letter != "B":
        for (_, band), color in zip(bands, LIGHT_TO_DARK):
            ax.fill_between(n, -band, band, color=color, lw=0)
        ax.fill_between(n, -WT_SD, WT_SD, color="#2B2B2B", lw=0)
        _label_lines(ax, [(band[-1], f"σ = {sd}°", color) for (sd, band), color in zip(bands, BAND_LABELS)])
    rules.label_first_line_on_zero(ax, DIVISIONS + 0.6, baseline)
    ax.set_xlabel("NB division", fontsize=TEXT, labelpad=1)
    ax.set_ylabel("change in division\nplane angle (°)", fontsize=TEXT, labelpad=1)
    ax.tick_params(labelsize=TICK, pad=1)
    ax.spines[["top", "right"]].set_visible(False)


def make() -> dict[str, Figure]:
    with plt.rc_context(rules.RC):
        examples = {letter: [rules.load_example(condition) for condition, _ in lineages]
                    for letter, (_, lineages) in PANELS.items()}
        half_width, half_height = rules.half_size([example for row in examples.values() for example in row])
        figure = rules.RuleFigure([1.75, 1.75, 1.75], gap=0.2)
        for number, (letter, (title, lineages)) in enumerate(PANELS.items()):
            schematic, angles, right = figure.add_row(number, letter, title, [0.2, 1.2, 1.3])
            _draw_rule(schematic, letter)
            _draw_angles(angles, letter)
            spaces = right.subgridspec(1, 4, wspace=0.04, hspace=0.25)
            for space, example, (_, name) in zip(spaces, examples[letter], lineages):
                ax = figure.fig.add_subplot(space)
                rules.draw_lineage(ax, *example, half_width + 1, half_height + 1)
                ax.set_title(name, fontsize=TEXT + 0.5, pad=2, linespacing=1.05)
            rules.scale_bar(ax, 10)
        return {"fig2": figure.finish()}
