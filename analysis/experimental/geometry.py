"""Flatten a 3D lineage onto a plane and divide its outline among its cells."""

import numpy as np
import shapely
from shapely.geometry import Polygon

from analysis.simulations import UM_PER_VOXEL

GRID = 200


def principal_axes(vertices: np.ndarray, side: tuple | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the center of a mesh and the two directions along which it is most spread out.

    These directions define the plane a lineage is projected onto. They do not say which side
    to view the plane from, and different computers can give mirror images. `side` is a pair of
    reference axes: each axis is flipped, if needed, to point the same way as its reference.
    """
    vertices = np.asarray(vertices, dtype=np.float32)
    center = vertices.mean(axis=0)
    _, _, axes = np.linalg.svd(vertices - center, full_matrices=False)
    first, second = axes[0], axes[1]
    if side is not None:
        first = first if np.dot(first, side[0]) >= 0 else -first
        second = second if np.dot(second, side[1]) >= 0 else -second
    return center, first, second


def project(vertices: np.ndarray, center: np.ndarray, first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """Project 3D points onto the plane of `first` and `second`."""
    offsets = np.asarray(vertices, dtype=np.float32) - center
    return np.column_stack([offsets @ first, offsets @ second]).astype(np.float32)


def outline(points: np.ndarray, faces: np.ndarray, buffer: float) -> Polygon:
    """Outline of a projected mesh: all its triangles merged, then widened by `buffer`.

    If the triangles do not form one piece, the convex hull is used instead.
    """
    triangles = shapely.polygons(points[faces].astype(np.float64))
    triangles = triangles[shapely.is_valid(triangles) & (shapely.area(triangles) > 0)]
    if len(triangles) == 0:
        raise ValueError("The projected mesh has no area.")
    merged = shapely.unary_union(triangles)
    if buffer > 0:
        merged = merged.buffer(buffer).buffer(0)
    return merged if isinstance(merged, Polygon) else merged.convex_hull


def frame(shape: Polygon, size: int = GRID, width: float = UM_PER_VOXEL) -> tuple[float, float, int, int, int, int]:
    """Place a shape in the middle of a `size` x `size` grid with pixels `width` µm wide.

    Returns the lower corner (x, y), the pixels needed (columns, rows) and the first row and column.
    """
    x_min, y_min, x_max, y_max = shape.bounds
    x_min, y_min, x_max, y_max = x_min - width / 2, y_min - width / 2, x_max + width / 2, y_max + width / 2
    columns = int(np.ceil((x_max - x_min) / width))
    rows = int(np.ceil((y_max - y_min) / width))
    if max(rows, columns) > size:
        raise ValueError(f"A {rows} x {columns} lineage does not fit on a {size} x {size} grid.")
    return x_min, y_min, columns, rows, (size - rows) // 2, (size - columns) // 2


def to_pixels(points: np.ndarray, shape: Polygon) -> np.ndarray:
    """Convert positions in µm to grid positions (column, row)."""
    x_min, y_min, _, _, first_row, first_column = frame(shape)
    corner = np.array([x_min, y_min], dtype=np.float32)
    start = np.array([first_column, first_row], dtype=np.float32)
    return (np.asarray(points, dtype=np.float32).reshape(-1, 2) - corner) / np.float32(UM_PER_VOXEL) + start


def _distance_to_cells(x: np.ndarray, y: np.ndarray, centers: np.ndarray, volumes: np.ndarray) -> np.ndarray:
    """Distance from each pixel to the nearest cell's edge, treating cells as spheres. Negative inside."""
    nearest = np.full(x.shape, np.inf)
    for (center_x, center_y), volume in zip(np.asarray(centers, dtype=np.float64).reshape(-1, 2),
                                            np.asarray(volumes, dtype=np.float64)):
        radius = (3 * volume / (4 * np.pi)) ** (1 / 3)
        nearest = np.minimum(nearest, np.sqrt((x - center_x) ** 2 + (y - center_y) ** 2) - radius)
    return nearest


def fill_outline(shape: Polygon, dpn_centers: np.ndarray, pros_centers: np.ndarray, dpn_volumes: np.ndarray,
                 pros_volumes: np.ndarray, size: int = GRID, width: float = UM_PER_VOXEL) -> np.ndarray:
    """Divide a lineage outline between neuroblasts and progeny.

    Each nucleus is a circle with the radius of a sphere of its volume. Pixels inside a Dpn+
    circle are neuroblast, pixels inside only Pros+ circles are progeny, and the rest go to the
    cell with the nearest edge. Returns a grid with a neuroblast layer and a progeny layer.
    """
    x_min, y_min, columns, rows, first_row, first_column = frame(shape, size, width)
    x, y = np.meshgrid(x_min + (np.arange(columns) + 0.5) * width, y_min + (np.arange(rows) + 0.5) * width)
    to_dpn = _distance_to_cells(x, y, dpn_centers, dpn_volumes)
    to_pros = _distance_to_cells(x, y, pros_centers, pros_volumes)
    is_nb = (to_dpn < 0) | ((to_pros >= 0) & (to_dpn <= to_pros))

    shapely.prepare(shape)
    inside = shapely.contains_xy(shape, x, y)
    grid = np.zeros((size, size, 2), dtype=np.float32)
    window = np.s_[first_row:first_row + rows, first_column:first_column + columns]
    grid[window] = np.stack([is_nb & inside, ~is_nb & inside], axis=-1)
    return grid
