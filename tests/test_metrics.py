"""Lineage measurements on small grids with known answers."""

import numpy as np
import pytest

from analysis import metrics


def grid(*rows):
    """Draw a lineage: N = neuroblast, G = GMC, n = neuron, . = empty."""
    letters = np.array([list(row) for row in rows])
    return np.stack([letters == kind for kind in "NGn"], axis=-1).astype(np.float32)


def test_exposed_fraction():
    # The NB has four sides: one touches a GMC, three face empty space.
    assert metrics.nb_exposed_fraction(grid("....", ".NG.", "....")) == pytest.approx(0.75)


def test_enclosed_nb_is_not_exposed():
    assert metrics.nb_exposed_fraction(grid("...n...", "..nNG..", "...n...")) == 0


def test_shared_sides_between_nbs_are_covered_for_both():
    channels = grid(".....", ".NNn.", ".....")
    labels = np.array([[0] * 5, [0, 1, 2, 3, 0], [0] * 5])
    assert metrics.nb_exposed_fraction(channels, labels) == pytest.approx(5 / 8)


def test_sides_inside_one_nb_do_not_count():
    channels = grid(".....", ".NNn.", ".....")
    labels = np.array([[0] * 5, [0, 1, 1, 2, 0], [0] * 5])
    assert metrics.nb_exposed_fraction(channels, labels) == pytest.approx(5 / 6)


def test_shared_sides_are_skipped_without_labels():
    assert metrics.nb_exposed_fraction(grid(".....", ".NNn.", ".....")) == pytest.approx(5 / 6)


def test_exposed_fraction_without_nbs_is_undefined():
    assert np.isnan(metrics.nb_exposed_fraction(grid("...", ".n.", "...")))


@pytest.mark.parametrize("rows, connected, groups", [
    (("NN..", "...."), True, 1), (("N..N", "...."), False, 2),
    (("N...", ".N.."), False, 2),  # touching at a corner is not connected
    (("....", ".n.."), False, 0),
])
def test_nb_connectivity(rows, connected, groups):
    assert metrics.nb_connectivity(grid(*rows)) == (connected, groups)


def test_simulation_metrics():
    cells = [{"id": 1, "pop": 1}, {"id": 2, "pop": 1}, {"id": 3, "pop": 2}, {"id": 4, "pop": 3}]

    def location(cell_id, *voxels):
        return {"id": cell_id, "location": [{"region": "UNDEFINED", "voxels": [[x, y, 0] for x, y in voxels]}]}

    locations = [location(1, (0, 0), (1, 0), (2, 0)), location(2, (5, 0)), location(3, (3, 0)), location(4, (3, 1), (4, 1))]
    row = metrics.measure_simulation(cells, locations, size=20)
    assert (row["n_nb"], row["nb_area"], row["mean_nb_area"]) == (2, 4, 2.0)
    assert (row["n_gmc"], row["gmc_area"], row["n_neuron"], row["neuron_area"]) == (1, 1, 1, 2)
    assert (row["n_progeny"], row["progeny_area"], row["lineage_area"]) == (2, 3, 7)
    assert (row["nbs_connected"], row["n_nb_groups"]) == (False, 2)
