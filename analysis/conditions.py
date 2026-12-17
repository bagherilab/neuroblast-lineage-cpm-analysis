"""Read simulation_setup_files/simulations.csv, the list of simulations each figure uses."""

import pandas as pd

from analysis import paths

FIGURES = ("fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7", "figS")


def load_simulations(figure: str | None = None, include_extra: bool = False) -> pd.DataFrame:
    """Return one row per figure and condition.

    Simulations that were run but are not plotted are left out unless `include_extra` is set.
    """
    table = pd.read_csv(paths.SETUP_FILES / "simulations.csv")
    table["shown"] = table["shown"].map({"yes": True, "no": False}).astype(bool)
    if figure is not None:
        if figure not in FIGURES:
            raise ValueError(f"Unknown figure '{figure}'. Choose from {', '.join(FIGURES)}.")
        table = table[table["figure"] == figure]
    if not include_extra:
        table = table[table["shown"]]
    return table.reset_index(drop=True)
