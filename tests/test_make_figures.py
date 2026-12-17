"""make_figures.py as a reader would run it."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
HAS_DATA = (ROOT / "data/processed/simulations/metrics.csv").is_file()


def run(*args, **env):
    return subprocess.run([sys.executable, str(ROOT / "make_figures.py"), *args],
                          capture_output=True, text=True, env=os.environ | env)


def test_missing_data_gives_one_clear_message(tmp_path):
    result = run("--only", "fig1", NEUROBLAST_DATA=str(tmp_path), NEUROBLAST_FIGURES=str(tmp_path / "panels"))
    assert result.returncode != 0
    assert "download_data.py" in result.stderr and str(tmp_path) in result.stderr
    assert "Traceback" not in result.stderr


def test_unknown_figure_is_rejected():
    result = run("--only", "fig9")
    assert result.returncode != 0 and "fig9" in result.stderr


@pytest.mark.skipif(not HAS_DATA, reason="needs the downloaded data")
def test_only_makes_the_requested_figure(tmp_path):
    panels = tmp_path / "a folder with spaces"
    result = run("--only", "fig1", NEUROBLAST_FIGURES=str(panels))
    assert result.returncode == 0, result.stderr
    assert sorted(path.name for path in panels.rglob("*.*")) == [
        "fig1C_examples.png", "fig1C_examples.svg", "fig1D_calibration.png", "fig1D_calibration.svg"]


@pytest.mark.skipif(not HAS_DATA, reason="needs the downloaded data")
def test_fig7_works_without_the_extra_conditions(monkeypatch):
    from analysis import data
    from analysis.plotting import fig7
    table = data._simulations()
    monkeypatch.setattr(data, "_simulations", lambda: table[~table["condition"].str.contains("adh45|adh30")])
    lines = "\n".join(fig7.statistics())
    assert "J=40" in lines and "J=45" not in lines and "J=30" not in lines


@pytest.mark.skipif(not HAS_DATA, reason="needs the downloaded data")
def test_turned_lineages_still_fit_their_outline():
    import numpy as np
    from matplotlib.path import Path as Shape
    from analysis import data
    from analysis.plotting import fig1
    wt = data.experimental("wt").set_index("lineage_id", drop=False)
    y, x = np.indices((200, 200))
    for lineage_id, degrees in fig1.ROTATIONS.items():
        grid, lineage = fig1._turn(*data.load_lineage(wt.loc[lineage_id]), degrees)
        inside = Shape(lineage["outline_px"]).contains_points(np.c_[x.ravel(), y.ravel()]).reshape(200, 200)
        drawn = grid.any(axis=-1)
        assert (inside & drawn).sum() / (inside | drawn).sum() > 0.95
