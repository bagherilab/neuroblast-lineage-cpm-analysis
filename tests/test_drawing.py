"""Cropping, choosing examples and drawing cell outlines."""

import numpy as np
import pandas as pd
import pytest

from analysis import drawing


def test_edges_are_one_pixel_wide_and_never_outside_cells():
    labels = np.array([[0, 0, 0, 0], [0, 1, 2, 0], [0, 0, 0, 0]])
    assert drawing.cell_edges(labels).tolist() == (labels > 0).tolist()
    solid = np.zeros((7, 7), dtype=int)
    solid[1:6, 1:6] = 3
    assert drawing.cell_edges(solid).sum() == 16  # only the rim of a 5 x 5 cell


def test_crop_is_centered_on_the_lineage():
    grid = np.zeros((20, 20))
    grid[2:5, 12:15] = 1
    assert np.array_equal(np.argwhere(drawing.crop_centered(grid, 5)).min(axis=0), [1, 1])


def test_crop_stays_inside_the_grid():
    grid = np.zeros((20, 20))
    grid[0, 0] = 1
    assert drawing.crop_centered(grid, 8).shape == (8, 8)


def test_window_includes_every_lineage():
    small, large = np.zeros((50, 50)), np.zeros((50, 50))
    small[20:25, 20:25] = 1
    large[10:40, 20:25] = 1
    assert drawing.shared_window([small, large], pad=2) == 34


def test_examples_are_closest_to_each_percentile_and_not_repeated():
    table = pd.DataFrame({"seed": [1, 2, 3, 4, 5], "lineage_area": [10, 10, 10, 40, 100]})
    picked = drawing.pick_percentiles(table, "lineage_area", (0.1, 0.5, 1.0), "seed")
    assert picked.seed.tolist() == [1, 2, 5]
