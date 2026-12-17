"""From raw meshes to flattened experimental lineages."""

import numpy as np
import pytest
import trimesh
from shapely.geometry import MultiPoint, box

from analysis.experimental import geometry, lineages, pipeline
from analysis.experimental.wrl import read_meshes


def cube(size, x=0.0, y=0.0):
    return trimesh.creation.box(
        extents=(size, size, size), transform=trimesh.transformations.translation_matrix([x, y, 0]))


def shape(indices, points=None):
    coordinates = f"coord Coordinate {{ point [{points}] }}" if points else ""
    return f"Shape {{ geometry IndexedFaceSet {{ {coordinates} coordIndex [{indices}] }} }}\n"


# --- reading meshes

def test_shapes_can_share_one_list_of_points(tmp_path):
    path = tmp_path / "shared.wrl"
    path.write_text(shape("0, 1, 2, 3, -1", "0 0 0, 1 0 0, 1 1 0, 0 1 0, 0 0 1") + shape("0, 1, 4, -1"))
    first, second = read_meshes(path)
    assert (len(first.faces), len(second.faces)) == (2, 1)  # the four-sided face becomes two triangles
    assert len(second.vertices) == 3


def test_each_shape_can_have_its_own_points(tmp_path):
    path = tmp_path / "separate.wrl"
    path.write_text(shape("0, 1, 2, -1", "0 0 0, 1 0 0, 0 1 0") + shape("0, 1, 2, -1", "10 0 0, 11 0 0, 10 1 0"))
    assert np.allclose(read_meshes(path)[1].vertices[0], [10, 0, 0])


def test_file_without_points_is_reported(tmp_path):
    path = tmp_path / "empty.wrl"
    path.write_text("#VRML V2.0 utf8")
    with pytest.raises(ValueError, match="empty.wrl"):
        read_meshes(path)


# --- sorting cells into lineages

def test_pros_cells_go_to_the_lineage_whose_box_holds_them():
    cells = [cube(0.5), cube(0.5, x=5), cube(0.5, x=20)]
    assert lineages.assign_by_bounding_box(cells, [cube(2), cube(2, x=5)]).tolist() == [0, 1, -1]


def test_dpn_cells_go_to_the_lineage_that_contains_them():
    assert lineages.assign_by_containment([cube(1), cube(1, x=20)], [cube(4)]).tolist() == [0, -1]


def test_lineages_without_a_nb_or_in_pieces_are_rejected():
    pieces = trimesh.util.concatenate([trimesh.creation.icosphere(radius=2), cube(0.1)])
    far = trimesh.creation.icosphere(radius=2)
    far.apply_translation([10, 0, 0])
    broken = trimesh.util.concatenate([trimesh.creation.icosphere(radius=2), far])
    assert lineages.is_connected(pieces)  # a tiny fragment is tolerated
    assert not lineages.is_connected(broken)


# --- flattening

@pytest.fixture
def points():
    return np.random.default_rng(1).normal(size=(200, 3)) * [5, 3, 1]


def test_plane_is_the_two_widest_directions(points):
    _, first, second = geometry.principal_axes(points)
    assert abs(first[0]) > 0.95 and abs(second[1]) > 0.95


@pytest.mark.parametrize("flip", [(1, 1), (-1, 1), (1, -1), (-1, -1)])
def test_side_chooses_the_direction_of_each_axis_and_nothing_else(points, flip):
    center, first, second = geometry.principal_axes(points)
    side = (first * flip[0], second * flip[1])
    again = geometry.principal_axes(points, side)
    assert np.array_equal(again[0], center)
    assert np.array_equal(again[1], side[0]) and np.array_equal(again[2], side[1])


L_POINTS = np.array([[0, 0], [4, 0], [4, 2], [0, 2], [0, 4], [2, 4], [2, 2]], dtype=np.float32)
L_FACES = np.array([[0, 1, 2], [0, 2, 3], [3, 6, 5], [3, 5, 4]])


def test_outline_follows_the_mesh_instead_of_its_convex_hull():
    assert geometry.outline(L_POINTS, L_FACES, buffer=0).area == pytest.approx(12)
    assert MultiPoint(L_POINTS).convex_hull.area == pytest.approx(14)


def test_outline_in_two_pieces_falls_back_to_the_convex_hull():
    two = np.array([[0, 0], [1, 0], [0, 1], [5, 0], [6, 0], [5, 1]], dtype=np.float32)
    result = geometry.outline(two, np.array([[0, 1, 2], [3, 4, 5]]), buffer=0)
    assert result.area == pytest.approx(MultiPoint(two).convex_hull.area)


def test_outline_of_a_mesh_seen_edge_on_is_an_error():
    with pytest.raises(ValueError, match="no area"):
        geometry.outline(np.zeros((3, 2), dtype=np.float32), np.array([[0, 1, 2]]), buffer=0)


def fill(nb, progeny, nb_volume, progeny_volume, **options):
    return geometry.fill_outline(box(0, 0, 10, 10), np.array([nb]), np.array([progeny]),
                                 np.array([nb_volume]), np.array([progeny_volume]), **options)


def test_nb_wins_where_its_circle_overlaps_another_cell():
    grid = fill([5.0, 5.0], [5.1, 5.0], 200.0, 1.0, size=50, width=0.25)
    assert grid[25, 25].tolist() == [1, 0]


def test_larger_cells_get_more_of_the_lineage():
    grid = fill([2.5, 5.0], [7.5, 5.0], 800.0, 100.0, size=50, width=0.25)
    assert grid[..., 0].sum() > grid[..., 1].sum() > 0
    assert set(np.unique(grid.sum(axis=-1))) == {0, 1}  # no pixel belongs to both
    assert grid.sum() * 0.25**2 == pytest.approx(100, rel=0.06)  # the outline is filled


def test_lineage_larger_than_the_grid_is_an_error():
    with pytest.raises(ValueError, match="does not fit"):
        fill([1.0, 1.0], [2.0, 2.0], 1.0, 1.0, size=4, width=1.0)


# --- neighboring NBs

@pytest.mark.parametrize("gap, connected, groups", [(4.0, True, 1), (6.0, False, 2)])
def test_nbs_within_five_microns_are_neighbors(gap, connected, groups):
    assert pipeline.nb_connectivity([cube(2), cube(2, x=2 + gap)]) == (connected, groups)


def test_chain_of_neighbors_is_one_group():
    assert pipeline.nb_connectivity([cube(2, x=x) for x in (0, 6, 12)]) == (True, 1)


def test_projection_table_has_every_lineage_in_the_paper():
    table = pipeline.load_projection_sides()
    assert len(table) == 119
    assert len({key for key in table if key[0] == "wt"}) == 60
    for first, second in table.values():
        assert np.dot(first, second) == pytest.approx(0, abs=1e-5)
