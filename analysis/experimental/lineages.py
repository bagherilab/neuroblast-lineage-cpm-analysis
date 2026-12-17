"""Sort segmented nuclei into lineages and drop lineages that cannot be used."""

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import trimesh

from analysis.experimental.wrl import read_meshes


@dataclass
class Lineage:
    """One segmented lineage and its nuclei. `rejected` says why it was left out, if it was."""

    index: int
    mesh: trimesh.Trimesh
    dpn: list[trimesh.Trimesh] = field(default_factory=list)
    pros: list[trimesh.Trimesh] = field(default_factory=list)
    rejected: str = ""


def assign_by_bounding_box(cells: list, lineages: list, min_fraction: float = 0.95) -> np.ndarray:
    """Give each cell the lineage whose bounding box holds most of its vertices.

    Returns a lineage number per cell, or -1 if no box holds at least `min_fraction`.
    """
    assigned = []
    for cell in cells:
        inside = [((cell.vertices >= low) & (cell.vertices <= high)).all(axis=1).mean()
                  for low, high in (lineage.bounds for lineage in lineages)]
        best = int(np.argmax(inside))
        assigned.append(best if inside[best] >= min_fraction else -1)
    return np.array(assigned, dtype=int)


def assign_by_containment(cells: list, lineages: list, min_fraction: float = 0.60, samples: int = 20) -> np.ndarray:
    """Give each cell the lineage whose mesh contains most of a sample of its vertices.

    Returns a lineage number per cell, or -1 if no mesh contains at least `min_fraction`.
    """
    random = np.random.default_rng(0)
    assigned = []
    for cell in cells:
        vertices = np.asarray(cell.vertices)
        low, high = cell.bounds
        if len(vertices) > samples:
            vertices = vertices[random.choice(len(vertices), size=samples, replace=False)]
        best, best_fraction = -1, 0.0
        for index, lineage in enumerate(lineages):
            lineage_low, lineage_high = lineage.bounds
            if (low > lineage_high).any() or (high < lineage_low).any():
                continue
            fraction = lineage.contains(vertices).mean()
            if fraction > best_fraction:
                best, best_fraction = index, fraction
        assigned.append(best if best_fraction >= min_fraction else -1)
    return np.array(assigned, dtype=int)


def is_connected(mesh: trimesh.Trimesh, min_faces: int = 50, max_volume: float = 5.0) -> bool:
    """Whether a lineage is in one piece.

    Extra pieces with few faces or a small volume (µm³) come from the segmentation and are ignored.
    """
    pieces = sorted(mesh.split(only_watertight=False, repair=False), key=lambda piece: -len(piece.faces))
    return all(len(piece.faces) < min_faces or abs(piece.volume) < max_volume for piece in pieces[1:])


def load_lobe(lineage_file: Path, dpn_file: Path, pros_file: Path) -> list[Lineage]:
    """Read the three files for one brain lobe and return all its lineages."""
    lineages = [Lineage(index, mesh) for index, mesh in enumerate(read_meshes(lineage_file))]
    meshes = [lineage.mesh for lineage in lineages]
    dpn, pros = read_meshes(dpn_file), read_meshes(pros_file)
    for cell, index in zip(dpn, assign_by_containment(dpn, meshes)):
        if index >= 0:
            lineages[index].dpn.append(cell)
    for cell, index in zip(pros, assign_by_bounding_box(pros, meshes)):
        if index >= 0:
            lineages[index].pros.append(cell)
    for lineage in lineages:
        if not is_connected(lineage.mesh):
            lineage.rejected = "disconnected"
        elif not lineage.dpn:
            lineage.rejected = "no Dpn+ nucleus"
    return lineages
