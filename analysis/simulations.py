"""Read ARCADE output.

ARCADE writes two files per snapshot: CELLS (what each cell is) and LOCATIONS (which grid
sites, or voxels, it fills). Cell types are stored as population numbers: 1 neuroblast,
2 GMC, 3 neuron.
"""

import json
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

from analysis import paths
from analysis.conditions import load_simulations

FINAL_TICK = 2161
UM_PER_VOXEL = 0.3
CELL_TYPES = (1, 2, 3)


def result_folder(condition: str, rule: str) -> Path:
    return paths.SIMULATIONS / condition / rule


def list_seeds(condition: str, rule: str) -> list[int]:
    """Seeds with a final snapshot, in order."""
    files = result_folder(condition, rule).glob(f"*_{FINAL_TICK:06d}.CELLS.json")
    return sorted(int(path.name.split("_")[-2]) for path in files)


def read_snapshot(condition: str, rule: str, seed: int) -> tuple[list[dict], list[dict]]:
    """Return the contents of the final CELLS and LOCATIONS files."""
    stem = f"{condition}_{rule}_{seed:04d}_{FINAL_TICK:06d}"
    contents = []
    for kind in ("CELLS", "LOCATIONS"):
        path = result_folder(condition, rule) / f"{stem}.{kind}.json"
        try:
            contents.append(json.loads(path.read_text()))
        except json.JSONDecodeError as error:
            raise ValueError(f"Cannot read {path}: {error}") from error
    return contents[0], contents[1]


@lru_cache(maxsize=None)
def grid_size(condition: str, rule: str) -> int:
    """Width of the simulation grid, from the setup file."""
    table = load_simulations(include_extra=True)
    match = table[(table["condition"] == condition) & (table["rule"] == rule)]
    if match.empty:
        raise ValueError(f"{condition} / {rule} is not in simulation_setup_files/simulations.csv")
    setup = (paths.ROOT / match["setup_file"].iloc[0]).read_text()
    return int(re.search(r'\blength="(\d+)"', setup)[1])


def voxels_by_cell(locations: list[dict]) -> dict[int, np.ndarray]:
    """Map each cell's id to its voxels, as an (n, 2) array of x and y."""
    voxels = {}
    for cell in locations:
        points = [voxel[:2] for region in cell["location"] for voxel in region["voxels"]]
        if points:
            voxels[cell["id"]] = np.array(points, dtype=int)
    return voxels


def to_grid(cells: list[dict], locations: list[dict], size: int) -> tuple[np.ndarray, np.ndarray]:
    """Draw a snapshot on a `size` x `size` grid, centered on the lineage.

    Returns `channels`, with one 0/1 layer each for neuroblasts, GMCs and neurons, and
    `labels`, with the cell id at each site (0 where empty).
    """
    channels = np.zeros((size, size, len(CELL_TYPES)), dtype=np.float32)
    labels = np.zeros((size, size), dtype=np.int32)
    voxels = voxels_by_cell(locations)
    if not voxels:
        return channels, labels

    everything = np.concatenate(list(voxels.values()))
    middle = (everything.min(axis=0) + everything.max(axis=0)) / 2
    shift = np.round((size - 1) / 2 - middle).astype(int)
    cell_type = {cell["id"]: cell["pop"] for cell in cells}
    for cell_id, points in voxels.items():
        if cell_type.get(cell_id) not in CELL_TYPES:
            continue
        points = points + shift
        x, y = points[((points >= 0) & (points < size)).all(axis=1)].T
        channels[y, x, cell_type[cell_id] - 1] = 1
        labels[y, x] = cell_id
    return channels, labels


def load_snapshot(condition: str, rule: str, seed: int, size: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Load the final snapshot of one simulation as `(channels, labels)`; see `to_grid`.

    The grid has the size used in the simulation unless `size` is given.
    """
    cells, locations = read_snapshot(condition, rule, seed)
    return to_grid(cells, locations, size or grid_size(condition, rule))
