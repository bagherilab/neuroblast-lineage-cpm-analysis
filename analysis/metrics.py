"""Measure simulated lineages. Areas are in voxels (0.3 x 0.3 µm)."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy import ndimage

from analysis import simulations


def nb_exposed_fraction(channels: np.ndarray, labels: np.ndarray | None = None) -> float:
    """Fraction of the neuroblast perimeter that faces extracellular space.

    The first layer of `channels` marks neuroblasts and the others mark their progeny.
    `labels` holds the cell id at each site. With it, a side shared by two neuroblasts counts as
    covered for both of them. Without it, neuroblasts cannot be told apart and those sides are skipped.
    """
    nb = channels[..., 0] > 0
    progeny = (channels[..., 1:] > 0).any(axis=-1)
    empty = ~(nb | progeny)
    exposed = covered = 0
    for a, b in ((np.s_[:, :-1], np.s_[:, 1:]), (np.s_[:-1, :], np.s_[1:, :])):
        exposed += int((nb[a] & empty[b]).sum() + (empty[a] & nb[b]).sum())
        covered += int((nb[a] & progeny[b]).sum() + (progeny[a] & nb[b]).sum())
        if labels is not None:
            covered += 2 * int((nb[a] & nb[b] & (labels[a] != labels[b])).sum())
    perimeter = exposed + covered
    return exposed / perimeter if perimeter else np.nan


def nb_connectivity(channels: np.ndarray) -> tuple[bool, int]:
    """Whether all neuroblasts form one connected group, and the number of groups.

    Neuroblasts are connected when they share at least one side of a voxel.
    """
    _, groups = ndimage.label(channels[..., 0] > 0)
    return groups == 1, groups


def measure_simulation(cells: list[dict], locations: list[dict], size: int) -> dict:
    """Count and measure the cells in one snapshot."""
    areas = {cell_id: len(points) for cell_id, points in simulations.voxels_by_cell(locations).items()}
    by_type = {kind: [areas.get(cell["id"], 0) for cell in cells if cell["pop"] == kind]
               for kind in simulations.CELL_TYPES}
    nbs, gmcs, neurons = by_type.values()
    channels, labels = simulations.to_grid(cells, locations, size)
    connected, groups = nb_connectivity(channels)
    return {
        "n_nb": len(nbs),
        "nb_area": sum(nbs),
        "mean_nb_area": float(np.mean(nbs, dtype=np.float32)) if nbs else np.nan,
        "n_gmc": len(gmcs),
        "gmc_area": sum(gmcs),
        "n_neuron": len(neurons),
        "neuron_area": sum(neurons),
        "n_progeny": len(gmcs) + len(neurons),
        "progeny_area": sum(gmcs) + sum(neurons),
        "lineage_area": sum(nbs) + sum(gmcs) + sum(neurons),
        "nb_exposed_fraction": nb_exposed_fraction(channels, labels),
        "nbs_connected": connected,
        "n_nb_groups": groups,
    }


def _measure_seed(job: tuple[str, str, int]) -> dict:
    condition, rule, seed = job
    cells, locations = simulations.read_snapshot(condition, rule, seed)
    size = simulations.grid_size(condition, rule)
    return {"condition": condition, "rule": rule, "seed": seed, **measure_simulation(cells, locations, size)}


def measure_all(conditions: list[tuple[str, str]], workers: int | None = None) -> pd.DataFrame:
    """Measure the final snapshot of every simulation of the given (condition, rule) pairs."""
    jobs = [(condition, rule, seed) for condition, rule in conditions
            for seed in simulations.list_seeds(condition, rule)]
    with ProcessPoolExecutor(workers) as pool:
        return pd.DataFrame(pool.map(_measure_seed, jobs, chunksize=10))


def count_nb_divisions(cells: list[dict]) -> tuple[int, int]:
    """Count symmetric NB divisions (those that made another NB) and all NB divisions."""
    types = {cell["id"]: cell["pop"] for cell in cells}
    daughters = [cell["pop"] for cell in cells if types.get(cell["parent"]) == 1]
    return daughters.count(1), len(daughters)
