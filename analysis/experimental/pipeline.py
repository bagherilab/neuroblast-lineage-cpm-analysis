"""Process every brain lobe and save the results."""

import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import trimesh
from scipy.sparse.csgraph import connected_components

from analysis import metrics, paths
from analysis.experimental import geometry
from analysis.experimental.lineages import Lineage, load_lobe
from analysis.simulations import UM_PER_VOXEL

# Genotype, as named here and in the raw file names.
GENOTYPES = {"mudmut": "mud", "wt": "control"}
PROJECTION_SIDES = Path(__file__).with_name("projection_sides.csv")


def load_projection_sides() -> dict[tuple[str, str, int], tuple[np.ndarray, np.ndarray]]:
    """Read the side each lineage was viewed from in the paper; see `geometry.principal_axes`."""
    sides = {}
    with PROJECTION_SIDES.open() as file:
        for row in csv.DictReader(file):
            axes = [np.array([float(row[f"axis{n}_{xyz}"]) for xyz in "xyz"]) for n in (1, 2)]
            sides[row["genotype"], row["lobe"], int(row["lineage_index"])] = (axes[0], axes[1])
    return sides


def find_lobes(folder: Path) -> list[tuple[str, str]]:
    """List the (genotype, lobe) pairs in the raw data, in order of lobe number."""
    lobes = []
    for genotype, name in GENOTYPES.items():
        files = (folder / genotype).glob(f"lobe*_{name}_lineages.wrl")
        found = [path.name.split("_")[0] for path in files]
        lobes += [(genotype, lobe) for lobe in sorted(found, key=lambda lobe: int(lobe[4:]))]
    return lobes


def nb_connectivity(dpn: list[trimesh.Trimesh], max_gap: float = 5.0) -> tuple[bool, int]:
    """Whether all neuroblasts form one connected group, and the number of groups.

    Dpn marks nuclei, which are smaller than cells, so two neuroblasts count as neighbors when
    their nuclei are at most `max_gap` µm apart.
    """
    neighbors = np.zeros((len(dpn), len(dpn)), dtype=bool)
    for a in range(len(dpn)):
        for b in range(a + 1, len(dpn)):
            _, gaps, _ = trimesh.proximity.closest_point(dpn[b], dpn[a].vertices)
            neighbors[a, b] = gaps.min() <= max_gap
    groups, _ = connected_components(neighbors, directed=False)
    return groups == 1, int(groups)


def flatten(lineage: Lineage, side: tuple | None) -> dict[str, np.ndarray]:
    """Project one lineage and return everything saved about it."""
    vertices = np.asarray(lineage.mesh.vertices, dtype=np.float32)
    faces = np.asarray(lineage.mesh.faces, dtype=np.int32)
    center, first, second = geometry.principal_axes(vertices, side)
    shape = geometry.outline(geometry.project(vertices, center, first, second), faces, buffer=UM_PER_VOXEL / 2)

    result = {"lineage_vertices": vertices, "lineage_faces": faces,
              "center": center, "axis1": first, "axis2": second}
    for name, cells in (("dpn", lineage.dpn), ("pros", lineage.pros)):
        for number, cell in enumerate(cells):
            result[f"{name}_{number}_vertices"] = np.asarray(cell.vertices, dtype=np.float32)
            result[f"{name}_{number}_faces"] = np.asarray(cell.faces, dtype=np.int32)
        centers = [geometry.project(cell.vertices, center, first, second).mean(axis=0) for cell in cells]
        centers = np.array(centers, dtype=np.float32).reshape(-1, 2)
        result[f"{name}_centers_um"] = centers
        result[f"{name}_centers_px"] = geometry.to_pixels(centers, shape)
        result[f"{name}_volumes_um3"] = np.array([abs(cell.volume) for cell in cells], dtype=np.float32)
    outline = np.asarray(shape.exterior.coords, dtype=np.float32)
    result["outline_um"] = outline
    result["outline_px"] = geometry.to_pixels(outline, shape)
    result["grid"] = geometry.fill_outline(shape, result["dpn_centers_um"], result["pros_centers_um"],
                                           result["dpn_volumes_um3"], result["pros_volumes_um3"])
    return result


def measure(grid: np.ndarray, lineage: Lineage) -> dict:
    """Count and measure the cells in one flattened lineage. Areas are in pixels of 0.3 x 0.3 µm."""
    nb_area, progeny_area = (int(layer.sum()) for layer in np.moveaxis(grid, -1, 0))
    connected, groups = nb_connectivity(lineage.dpn)
    return {
        "n_nb": len(lineage.dpn), "nb_area": nb_area, "mean_nb_area": nb_area / len(lineage.dpn),
        "n_progeny": len(lineage.pros), "progeny_area": progeny_area, "lineage_area": nb_area + progeny_area,
        "nb_exposed_fraction": metrics.nb_exposed_fraction(grid),
        "nbs_connected": connected, "n_nb_groups": groups,
    }


def process_lobe(genotype: str, lobe: str) -> tuple[list[dict], list[dict], list[np.ndarray]]:
    """Process one lobe. Returns rows for kept and rejected lineages, and the kept grids."""
    stem = str(paths.RAW_EXP / genotype / f"{lobe}_{GENOTYPES[genotype]}")
    sides = load_projection_sides()
    folder = paths.PROCESSED_EXP / "lineages" / genotype
    folder.mkdir(parents=True, exist_ok=True)
    kept, rejected, grids = [], [], []
    for lineage in load_lobe(*(Path(f"{stem}_{kind}.wrl") for kind in ("lineages", "dpn", "pros"))):
        row = {"genotype": genotype, "lobe": lobe, "lineage_index": lineage.index}
        if lineage.rejected:
            rejected.append(row | {"n_dpn": len(lineage.dpn), "n_pros": len(lineage.pros),
                                   "reason": lineage.rejected})
            continue
        side = sides.get((genotype, lobe, lineage.index))
        if side is None:
            print(f"{genotype} {lobe} lineage {lineage.index} is not in {PROJECTION_SIDES.name}; "
                  "it may come out mirrored on another computer.")
        flat = flatten(lineage, side)
        grid = flat.pop("grid")
        np.savez_compressed(folder / f"{lobe}_{lineage.index}.npz", **flat)
        kept.append(row | measure(grid, lineage))
        grids.append(grid)
    return kept, rejected, grids


def process_all(workers: int | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Process all lobes and save the tables and grids. Returns the kept and rejected lineages."""
    lobes = find_lobes(paths.RAW_EXP)
    if not lobes:
        raise FileNotFoundError(f"No raw experimental data in {paths.RAW_EXP}")
    kept, rejected, grids = [], [], {}
    with ProcessPoolExecutor(workers) as pool:
        for (genotype, lobe), (rows, left_out, lobe_grids) in zip(lobes, pool.map(process_lobe, *zip(*lobes))):
            print(f"{genotype} {lobe}: kept {len(rows)} of {len(rows) + len(left_out)} lineages", flush=True)
            kept += rows
            rejected += left_out
            grids.setdefault(genotype, []).extend(lobe_grids)
    for genotype, stack in grids.items():
        np.savez_compressed(paths.PROCESSED_EXP / f"{genotype}_grids.npz", grids=np.stack(stack))
    kept, rejected = pd.DataFrame(kept), pd.DataFrame(rejected)
    kept.insert(0, "lineage_id", range(len(kept)))
    kept.insert(4, "grid_row", kept.groupby("genotype").cumcount())
    kept.to_csv(paths.PROCESSED_EXP / "metrics.csv", index=False)
    rejected.to_csv(paths.PROCESSED_EXP / "rejected_lineages.csv", index=False)
    return kept, rejected
