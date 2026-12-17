"""The setup files and simulation_setup_files/simulations.csv agree with each other and with the paper."""

import json
import re
from collections import Counter

import pytest

from analysis import paths
from analysis.conditions import load_simulations

SETUP_FILES = sorted(paths.SETUP_FILES.glob("fig*/*.xml"))


def attribute(text: str, tag: str, name: str) -> str:
    return re.search(rf'<{tag}\b[^>]*?\b{name}="([^"]*)"', text, re.S)[1]


def test_number_of_setups_in_each_folder():
    counts = Counter(path.parent.name for path in SETUP_FILES)
    assert counts == {"fig1": 1, "fig2": 11, "fig3": 5, "fig5": 1, "fig6": 5, "fig7": 26, "figS": 6}


@pytest.mark.parametrize("path", SETUP_FILES, ids=lambda path: path.stem)
def test_output_is_named_after_the_condition(path):
    text = path.read_text()
    assert attribute(text, "set", "prefix") == ""
    assert attribute(text, "series", "name") == path.stem
    assert (attribute(text, "series", "start"), attribute(text, "series", "end")) == ("1", "50")


def test_setup_names_are_unique():
    assert len({path.stem for path in SETUP_FILES}) == len(SETUP_FILES) == 55


def test_table_lists_every_setup_and_only_existing_files():
    table = load_simulations(include_extra=True)
    assert set(table.setup_file) == {str(p.relative_to(paths.ROOT)) for p in SETUP_FILES}
    for cells in table.initial_cells.unique():
        assert (paths.ROOT / f"{cells}.LOCATIONS.json").is_file()


def test_starting_cells_match_the_grid():
    table = load_simulations(include_extra=True).drop_duplicates("setup_file")
    for row in table.itertuples():
        length = attribute((paths.ROOT / row.setup_file).read_text(), "series", "length")
        assert row.initial_cells.split("/")[-1].split("x")[0] == length
        assert json.loads((paths.ROOT / f"{row.initial_cells}.LOCATIONS.json").read_text())


@pytest.mark.parametrize("figure, shown, everything", [
    ("fig1", 1, 1), ("fig2", 12, 12), ("fig3", 6, 6), ("fig4", 17, 17),
    ("fig5", 2, 2), ("fig6", 6, 6), ("fig7", 9, 26),
])
def test_conditions_per_figure(figure, shown, everything):
    assert len(load_simulations(figure)) == shown
    assert len(load_simulations(figure, include_extra=True)) == everything


def test_default_simulations():
    assert load_simulations().setup_file.nunique() == 38


def test_unknown_figure_is_rejected():
    with pytest.raises(ValueError, match="fig9"):
        load_simulations("fig9")
