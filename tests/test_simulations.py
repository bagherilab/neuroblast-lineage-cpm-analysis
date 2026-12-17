"""Reading simulation snapshots and turning them into grids."""

import json

import numpy as np
import pytest

from analysis import paths, simulations

CELLS = [{"id": 1, "pop": 1}, {"id": 2, "pop": 2}, {"id": 3, "pop": 3}]


def location(cell_id, *voxels):
    return {"id": cell_id, "location": [{"region": "UNDEFINED", "voxels": [[x, y, 0] for x, y in voxels]}]}


LOCATIONS = [location(1, (10, 20), (11, 20)), location(2, (12, 20)), location(3, (12, 21), (13, 21))]


def test_grid_is_centered_and_separates_cell_types():
    channels, labels = simulations.to_grid(CELLS, LOCATIONS, size=10)
    assert channels.shape == (10, 10, 3)
    assert channels.sum(axis=(0, 1)).tolist() == [2, 1, 2]
    rows, cols = np.where(labels > 0)
    assert (rows.min(), rows.max(), cols.min(), cols.max()) == (4, 5, 3, 6)
    assert labels[4, 3:6].tolist() == [1, 1, 2]
    assert labels[5, 5:7].tolist() == [3, 3]


def test_voxels_beyond_the_grid_are_dropped():
    channels, _ = simulations.to_grid(CELLS, [location(1, *[(x, 0) for x in range(30)])], size=10)
    assert channels[..., 0].sum() == 10


def test_empty_lineage_gives_an_empty_grid():
    channels, labels = simulations.to_grid([], [], size=5)
    assert not channels.any() and not labels.any()


@pytest.fixture
def results(tmp_path, monkeypatch):
    monkeypatch.setattr(paths, "SIMULATIONS", tmp_path)
    folder = tmp_path / "wt_divMean0Stdev8" / "vcv1_noreg"
    folder.mkdir(parents=True)
    for seed in (1, 2):
        stem = folder / f"wt_divMean0Stdev8_vcv1_noreg_{seed:04d}_002161"
        stem.with_name(stem.name + ".CELLS.json").write_text(json.dumps(CELLS))
        stem.with_name(stem.name + ".LOCATIONS.json").write_text(json.dumps(LOCATIONS))
    return folder


def test_load_snapshot_uses_the_grid_size_of_the_setup(results):
    channels, labels = simulations.load_snapshot("wt_divMean0Stdev8", "vcv1_noreg", 2)
    assert channels.shape == (600, 600, 3)
    assert set(np.unique(labels)) == {0, 1, 2, 3}


def test_seeds_are_listed_in_order(results):
    assert simulations.list_seeds("wt_divMean0Stdev8", "vcv1_noreg") == [1, 2]


def test_missing_and_broken_files_name_the_file(results):
    with pytest.raises(FileNotFoundError, match="0007_002161.CELLS.json"):
        simulations.load_snapshot("wt_divMean0Stdev8", "vcv1_noreg", 7)
    broken = next(results.glob("*0001*CELLS.json"))
    broken.write_text("[{")
    with pytest.raises(ValueError, match=broken.name):
        simulations.load_snapshot("wt_divMean0Stdev8", "vcv1_noreg", 1)
