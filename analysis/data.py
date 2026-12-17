"""Load the processed data the figures use."""

from functools import lru_cache

import numpy as np
import pandas as pd

from analysis import paths
from analysis.simulations import UM_PER_VOXEL

UM2_PER_VOXEL = UM_PER_VOXEL**2

# The five measurements used to calibrate the model: column, title, unit.
CALIBRATION_METRICS = [
    ("lineage_area", "Lineage area", "µm²"),
    ("nb_area", "Total NB area", "µm²"),
    ("mean_nb_area", "Mean NB area", "µm²/cell"),
    ("n_progeny", "Pros count", "cells"),
    ("n_nb", "NB count", "cells"),
]


@lru_cache
def _simulations() -> pd.DataFrame:
    return pd.read_csv(paths.PROCESSED_SIM / "metrics.csv")


@lru_cache
def _experiments() -> pd.DataFrame:
    return pd.read_csv(paths.PROCESSED_EXP / "metrics.csv")


def simulated(condition: str, rule: str) -> pd.DataFrame:
    """Measurements of the simulations of one condition, one row per seed."""
    table = _simulations()
    selected = table[(table["condition"] == condition) & (table["rule"] == rule)]
    if selected.empty:
        raise FileNotFoundError(f"{condition} / {rule} is not in {paths.PROCESSED_SIM / 'metrics.csv'}")
    return selected.sort_values("seed").reset_index(drop=True)


def was_run(condition: str, rule: str) -> bool:
    table = _simulations()
    return ((table["condition"] == condition) & (table["rule"] == rule)).any()


def experimental(genotype: str) -> pd.DataFrame:
    """Measurements of the experimental lineages of one genotype ("wt" or "mudmut")."""
    table = _experiments()
    return table[table["genotype"] == genotype].reset_index(drop=True)


def values(table: pd.DataFrame, metric: str) -> np.ndarray:
    """One column of measurements, with areas converted to µm²."""
    column = table[metric].to_numpy(dtype=float)
    return column * UM2_PER_VOXEL if metric.endswith("area") else column


@lru_cache
def _grids(genotype: str) -> np.ndarray:
    with np.load(paths.PROCESSED_EXP / f"{genotype}_grids.npz") as file:
        return file["grids"]


def load_lineage(row: pd.Series) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Load one experimental lineage: its grid (neuroblast and progeny layers) and its geometry."""
    path = paths.PROCESSED_EXP / "lineages" / row["genotype"] / f"{row['lobe']}_{row['lineage_index']}.npz"
    with np.load(path) as file:
        geometry = {key: file[key] for key in file.files if "vertices" not in key and "faces" not in key}
    return _grids(row["genotype"])[row["grid_row"]], geometry


def describe(name: str, table: pd.DataFrame) -> list[str]:
    """One line of text per calibration measurement."""
    lines = []
    for metric, title, unit in CALIBRATION_METRICS:
        numbers = values(table, metric)
        low, high = np.percentile(numbers, [25, 75])
        lines.append(f"{name}, {title} ({unit}): median {np.median(numbers):.2f}, IQR {low:.2f}-{high:.2f}, "
                     f"mean {numbers.mean():.2f}, "
                     f"SD {numbers.std(ddof=1):.2f}, n = {len(numbers)}")
    return lines
