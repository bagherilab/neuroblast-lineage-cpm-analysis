"""Make the data panels of the paper's figures.

    python make_figures.py                    every panel, and figures/statistics.txt
    python make_figures.py --only fig2,figS   only these figures

Needs the data from download_data.py, or your own from run_simulations.sh and process_data.py.
"""

import argparse
import importlib
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

from analysis import paths, style  # noqa: E402
from analysis.conditions import FIGURES  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", help="figures to make, separated by commas")
    args = parser.parse_args()
    figures = args.only.split(",") if args.only else FIGURES
    for figure in figures:
        if figure not in FIGURES:
            parser.error(f"unknown figure: {figure}. Choose from {', '.join(FIGURES)}.")

    style.use_style()
    report = []
    for figure in figures:
        module = importlib.import_module(f"analysis.plotting.{figure}")
        try:
            panels = module.make()
            if hasattr(module, "statistics"):
                report += [f"## {figure}", "", *module.statistics(), ""]
        except FileNotFoundError as error:
            sys.exit(f"Cannot make {figure}: some data is missing.\n{error}\n"
                     f"Run python download_data.py first. Data is expected in {paths.DATA}")
        folder = paths.FIGURES / figure
        folder.mkdir(parents=True, exist_ok=True)
        options = getattr(module, "SAVE_OPTIONS", {"bbox_inches": "tight"})
        for name, panel in panels.items():
            for kind in ("png", "svg"):
                metadata = {"Date": None} if kind == "svg" else None  # the same file every time
                panel.savefig(folder / f"{name}.{kind}", facecolor="white", metadata=metadata, **options)
            plt.close(panel)
            print(f"Saved {folder / name}.png and .svg", flush=True)
    if not args.only:
        (paths.FIGURES / "statistics.txt").write_text("\n".join(report))
        print(f"Saved {paths.FIGURES / 'statistics.txt'}")


if __name__ == "__main__":
    main()
