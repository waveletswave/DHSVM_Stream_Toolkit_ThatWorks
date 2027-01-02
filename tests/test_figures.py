"""The figures of the pages for users, scripts/figures/, as far as they can be
held beside the package without the network and without matplotlib: the two
cases that they show can still be made, the commands in them exist, and the
pages show them."""

import importlib
import re
from pathlib import Path

import pytest

from forktail.cli import main

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "scripts" / "figures"
ADDRESS = re.compile(r"https://raw\.githubusercontent\.com/waveletswave/"
                     r"forktail/(main|v[0-9.]+)/")


@pytest.fixture
def cases(monkeypatch):
    """scripts/figures/cases.py."""
    monkeypatch.syspath_prepend(FIGURES)
    return importlib.import_module("cases")


@pytest.mark.parametrize("name", ("chiwawa", "cane_creek"))
def test_the_cases_of_the_figures_can_be_made(cases, name, tmp_path,
                                              monkeypatch):
    """Each has a configuration that can be used, and it is written once."""
    monkeypatch.setattr(cases, "boundary", lambda name, path: path.touch())
    config = cases.configuration(tmp_path, name)
    assert config.name == name and config.models == ("dhsvm",)
    assert config.basin_polygon.parent == tmp_path / name
    assert config.cache_dir == tmp_path / "cache"
    assert config.dem_path is None and config.dem_as_of     # the same map
    path = tmp_path / name / "forktail.yaml"
    path.write_text(path.read_text().replace(f"name: {name}", "name: mine"))
    assert cases.configuration(tmp_path, name).name == "mine"


def test_a_value_that_is_changed_has_its_place_in_the_example(cases):
    """`changed` puts no key beside those of a section without a word."""
    with pytest.raises(KeyError):
        cases.changed({"grid": {"crs": 1}}, {"grids": {"crs": 2}})
    assert cases.changed({"grid": {"crs": 1, "resolution": 30}},
                         {"grid": {"crs": 2}}) == {
                             "grid": {"crs": 2, "resolution": 30}}


def test_the_commands_in_the_figures_exist(capsys):
    said = set(re.findall(r'"forktail (\w+)"', (FIGURES / "draw.py")
                          .read_text(encoding="utf-8")))
    assert said == {"init", "build", "report"}
    for command in said:
        with pytest.raises(SystemExit) as stop:
            main([command, "--help"])
        assert stop.value.code == 0
        assert f"forktail {command}" in capsys.readouterr().out


def test_the_pages_show_the_figures():
    """README.md shows every figure, and one of the pages in docs/ explains
    each, all with words for who cannot see them. The overview is in README.md
    alone. There the address of the repository stands in front, because PyPI
    shows that page too and has no files beside it."""
    shown = []
    for page in (ROOT / "README.md", *(ROOT / "docs").glob("*.md")):
        for words, link in re.findall(
                r"!\[([^\]]*)\]\(([^)]+)\)", page.read_text(encoding="utf-8")):
            assert len(words.split()) > 10, link
            path = page.parent / link
            if page.name == "README.md":
                assert ADDRESS.match(link)
                path = ROOT / ADDRESS.sub("", link)
            assert path.resolve().parent == ROOT / "docs" / "figures", link
            shown.append(path.stem)
    drawn = re.search(r"\nFIGURES = .*?\(\n(.*?)\)\}", (FIGURES / "draw.py")
                      .read_text(encoding="utf-8"), re.DOTALL)[1]
    there = sorted(path.stem for path in (ROOT / "docs" / "figures").glob(
        "*.png"))
    assert sorted([*re.findall(r"\w+", drawn), "precipitation"]) == there
    assert sorted(shown[:len(there)]) == there      # README.md comes first
    assert sorted(["overview", *shown[len(there):]]) == there
