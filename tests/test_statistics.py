"""Numbers quoted in the paper."""

import pytest

from analysis import data, metrics, paths


def test_symmetric_divisions_are_nbs_born_from_nbs():
    cells = [{"id": 1, "parent": 0, "pop": 1}, {"id": 2, "parent": 1, "pop": 1}, {"id": 3, "parent": 1, "pop": 2},
             {"id": 4, "parent": 3, "pop": 3}]
    assert metrics.count_nb_divisions(cells) == (1, 2)


@pytest.mark.skipif(not (paths.PROCESSED_EXP / "metrics.csv").is_file(), reason="needs the downloaded data")
def test_experimental_numbers():
    wt, mud = data.experimental("wt"), data.experimental("mudmut")
    assert (len(wt), len(mud)) == (60, 59)
    assert (wt["n_nb"] == 1).all()
    assert mud["nbs_connected"].sum() == 54
    several = mud[mud["n_nb"] > 1]
    assert (several["nbs_connected"].sum(), len(several)) == (29, 34)
