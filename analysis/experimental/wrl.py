"""Read the surface meshes exported from Imaris as VRML (.wrl) files."""

import re
from pathlib import Path

import numpy as np
import trimesh

POINTS = re.compile(r"Coordinate\s*\{[^}]*?point\s*\[([^\]]*)\]", re.S)
FACES = re.compile(r"coordIndex\s*\[([^\]]*)\]", re.S)
NUMBER = re.compile(r"[-+]?\d*\.\d+|[-+]?\d+")


def _points(text: str) -> np.ndarray:
    values = np.array(NUMBER.findall(text), dtype=np.float32)
    return values[: len(values) // 3 * 3].reshape(-1, 3)


def _triangles(text: str) -> np.ndarray:
    """Faces are lists of point numbers ending in -1. Split each into triangles."""
    triangles, face = [], []
    for index in [int(number) for number in re.findall(r"-?\d+", text)] + [-1]:
        if index != -1:
            face.append(index)
            continue
        triangles += [(face[0], face[k], face[k + 1]) for k in range(1, len(face) - 1)]
        face = []
    return np.array(triangles, dtype=np.int32).reshape(-1, 3)


def read_meshes(path: Path) -> list[trimesh.Trimesh]:
    """Return one mesh per shape in the file.

    Some files list all points once and others repeat them for each shape, so each shape
    uses the last list of points before it.
    """
    text = Path(path).read_text(errors="ignore")
    point_lists = [(match.end(), _points(match[1])) for match in POINTS.finditer(text)]
    if not point_lists:
        raise ValueError(f"No mesh points found in {path}")

    meshes = []
    current = 0
    for match in FACES.finditer(text):
        while current + 1 < len(point_lists) and match.start() > point_lists[current + 1][0]:
            current += 1
        triangles = _triangles(match[1])
        if len(triangles):
            used, renumbered = np.unique(triangles, return_inverse=True)
            meshes.append(trimesh.Trimesh(
                vertices=point_lists[current][1][used],
                faces=renumbered.reshape(triangles.shape).astype(np.int32),
                process=False,
            ))
    return meshes
