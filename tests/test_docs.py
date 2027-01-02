"""The pages for users: README.md, docs/quick_start.md,
docs/adding_a_model.md and the programs in docs/examples.

What a page shows is held beside the package, without the network and without
a model: every change to a configuration has its place in the example that
`forktail init` writes, what comes out of the changes is a configuration
that can be used, and a message that is quoted is one that the package has.
The walk through the quick start on a new computer is an acceptance run
(scripts/acceptance/t24_quick_start.py)."""

import ast
import importlib
import os
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from rasterio.crs import CRS
from scipy.ndimage import binary_erosion
from test_dhsvm_input import camp_branch
from test_routing import CAMP_BRANCH

from forktail import ADDRESS, threedep
from forktail.basin import BasinError
from forktail.cli import main
from forktail.config import load_config, parse_config, template_text
from forktail.dhsvm.directions import (StrandedWaterError,
                                       check_stranded_water)
from forktail.grid import RegularGrid
from forktail.nldas2 import TOKEN
from forktail.routing import flow_graph
from forktail.terrain import terrain_case

ROOT = Path(__file__).parents[1]
DOCS = ROOT / "docs"
README, CHANGES = ROOT / "README.md", ROOT / "CHANGELOG.md"
QUICK, MODEL = DOCS / "quick_start.md", DOCS / "adding_a_model.md"
PAGES = {path.name: path.read_text(encoding="utf-8")
         for path in (QUICK, MODEL)}


@pytest.fixture(scope="module")
def script():
    """scripts/acceptance/t24_quick_start.py."""
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(ROOT / "scripts" / "acceptance")
        yield importlib.import_module("t24_quick_start")


def changed(text, box):
    """``text`` with the change of a box `diff`, whose place is there once."""
    old, new = ("".join(line[1:] + "\n" for line in box if line[:1] != sign)
                for sign in "+-")
    assert ("\n" + text).count("\n" + old) == 1, old
    return ("\n" + text).replace("\n" + old, "\n" + new)[1:]


def commands(boxes):
    """Every command of the boxes `bash`, as a list of words."""
    return [shlex.split(line) for kind, _, body in boxes if kind == "bash"
            for line in body]


# ------------------------------- the pages -----------------------------
@pytest.mark.parametrize("path", (README, CHANGES, QUICK, MODEL),
                         ids=lambda path: path.name)
def test_a_link_leads_somewhere(path):
    """To a file that is there and, if it names one, to a heading in it. The
    links of README.md and CHANGELOG.md have the address of the repository in
    front: PyPI shows the one and the page of a release the other, and neither
    has files beside it."""
    links = re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8"))
    assert links
    for link in links:
        ours = re.match(re.escape(ADDRESS) + "/(blob|tree)/main/", link)
        if link.startswith("http") and not ours:
            continue
        assert ours or path not in (README, CHANGES), link
        name, _, wanted = link[ours.end() if ours else 0:].partition("#")
        there = (ROOT if ours else path.parent) / name if name else path
        assert there.exists(), link
        assert not ours or there.is_dir() == (ours[1] == "tree"), link
        if wanted:
            heads = re.findall(r"^#+ (.+)$", there.read_text(
                encoding="utf-8"), re.MULTILINE)
            assert wanted in {re.sub(r"[^\w\- ]", "", head.lower()).replace(
                " ", "-") for head in heads}, link


@pytest.mark.parametrize("name", PAGES)
def test_a_file_that_is_named_is_there(name):
    named = set(re.findall(r"`((?:docs|tests|scripts)/[\w./]+)`",
                           PAGES[name]))
    assert named
    # the one that the page on models tells to write
    for path in named - {"tests/test_bucket.py"}:
        assert (ROOT / path).exists(), path


# --------------------------- the quick start ---------------------------
def test_the_configurations_of_the_quick_start_can_be_used(script, tmp_path):
    """Do in one folder what the page does to its configurations."""
    boxes = script.boxes(PAGES[QUICK.name])
    used = set()
    for kind, name, body in boxes:
        path = tmp_path / name
        if kind == "diff":
            path.write_text(changed(path.read_text(), body))
        elif kind == "yaml":
            path.write_text(path.read_text() + "\n".join(body) + "\n")
        elif kind == "bash":
            for words in map(shlex.split, body):
                if words[:2] == ["forktail", "init"]:
                    (tmp_path / words[2]).write_text(template_text())
                elif words[0] == "cp" and words[1].endswith(".yaml"):
                    shutil.copy(tmp_path / words[1], tmp_path / words[2])
                elif words[:2] == ["forktail", "build"]:
                    config = load_config(tmp_path / words[2])
                    used.add((config.name, config.output_dir.name,
                              config.models))
    assert used == {("camp_branch", "output", ("dhsvm",)),
                    ("camp_branch", "second", ("dhsvm",)),
                    ("camp_branch", "both", ("ef5", "dhsvm")),
                    ("cane_creek", "output", ("dhsvm",))}
    first, second, both = (load_config(tmp_path / f"{name}.yaml")
                           for name in ("camp_branch", "second", "both"))
    assert first.dhsvm.start is None
    assert second.dhsvm.start == both.dhsvm.start
    assert second.dhsvm.start.folder == tmp_path / "output/dhsvm/output"
    assert second.dhsvm.start.stamp == "09.30.2015.19.00.00"
    assert [c.report.wader.name for c in (first, second, both)] == [
        "wader.json", "wader_second.json", "wader_both.json"]
    creek = load_config(tmp_path / "cane_creek.yaml")
    assert creek.soil.missing_in_basin == "nearest"
    assert creek.dem_path.name == "dem_lowered.tif"


def test_the_commands_of_the_quick_start_exist(script):
    said = commands(script.boxes(PAGES[QUICK.name]))
    ours = {words[1] for words in said if words[0] == "forktail"}
    assert ours == {"--version", "init", "validate", "build", "report"}
    toolkit = "../forktail/"
    files = {word for words in said for word in words
             if word.startswith(toolkit)}
    assert len(files) == 4
    for path in files:
        assert (ROOT / path.removeprefix(toolkit)).is_file(), path


def test_the_pins_of_the_quick_start_are_those_of_the_checks(script):
    """The page builds the versions that the acceptance runs take."""
    page, said = PAGES[QUICK.name], commands(script.boxes(PAGES[QUICK.name]))
    pin, = (words[-1] for words in said if "checkout" in words)
    setup = ROOT / "scripts" / "diagnostics" / "chiwawa_ef5" / "setup.sh"
    assert pin in setup.read_text()
    for commit in ("e6f333d", "ac5b513"):
        assert commit in page and commit in (ROOT / "AGENTS.md").read_text()


def test_a_message_that_is_quoted_is_one_of_the_package():
    """The left column of section 8, in the texts of the source. A text that
    is put together there from parts is one part here where nothing is
    filled in."""
    page = PAGES[QUICK.name]
    table = page[page.index("| the message has"):page.index("## 9.")]
    left = re.findall(r"^\| (`.+?) \|", table, re.MULTILINE)
    quoted = re.findall(r"`([^`]+)`", "\n".join(left))
    assert len(quoted) == 14
    texts = "\n".join(
        node.value for path in (ROOT / "src" / "forktail").rglob("*.py")
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(node, ast.Constant) and isinstance(node.value, str))
    for part in quoted:
        # the names of the map, of its section and of the variable with the
        # token are filled in
        for piece in part.split(".missing_in_basin"):
            assert piece.removeprefix("Set soil").removeprefix(
                TOKEN) in texts, part


def test_the_walk_types_what_the_page_says(script, tmp_path):
    """A small page: the script makes the changes and finds what is wrong
    with the page."""
    page = ("```bash\nprintf 'a: 1\\nb: 2\\n' > new.yaml\necho done\n```\n"
            "```text\ndone\n```\n"
            "```diff new.yaml\n-a: 1\n+a: 3\n b: 2\n```\n"
            "```yaml new.yaml\nc: 4\n```\n"
            "```console\nnobody types this\n```\n"
            "```bash\ncat new.yaml\n```\n"
            "```text\na: ...\n...\nc: 4\n```\n")
    walk = script.walk(page).replace("python - ", f"{sys.executable} - ")
    ran = subprocess.run(["bash", "-c", walk], cwd=tmp_path, text=True,
                         capture_output=True)
    assert ran.stderr == ""
    assert yaml.safe_load((tmp_path / "new.yaml").read_text()) == {
        "a": 3, "b": 2, "c": 4}
    assert script.problems(page, ran.stdout) == []
    # another answer, a command that fails, and a walk that breaks off
    assert "box 1" in script.problems(
        page.replace("```text\ndone", "```text\nDONE"), ran.stdout)[0]
    failed = ran.stdout.replace("done\n", "done\n#### failed: echo done\n", 1)
    assert "failed: echo done" in script.problems(page, failed)[0]
    assert "did not come to its end" in script.problems(
        page, ran.stdout[:ran.stdout.index("#### box 5")])[0]


def test_a_build_that_stops_where_the_page_says_so(script):
    page = "```bash\nforktail build a.yaml\n```\n```text\n{}\n```\n"
    log = ("#### $ forktail build a.yaml\nforktail: no\n"
           "#### failed: forktail build a.yaml\n#### box 0: 1 s\n")
    assert script.problems(page.format("forktail: ..."), log) == []
    assert "failed" in script.problems(page.format("..."), log)[0]
    went = log.replace("#### failed: forktail build a.yaml\n", "")
    assert "did not stop" in script.problems(
        page.format("forktail: ..."), went)[0]


# ----------------------------- the examples ----------------------------
def example(name, *words, folder):
    ran = subprocess.run([sys.executable, DOCS / "examples" / name, *words],
                         cwd=folder, text=True, capture_output=True)
    assert ran.returncode == 0, ran.stderr
    return ran.stdout


def refused(name, *words, folder):
    """What the program says when it stops."""
    ran = subprocess.run([sys.executable, DOCS / "examples" / name, *words],
                         cwd=folder, text=True, capture_output=True)
    assert ran.returncode == 1 and "Traceback" not in ran.stderr, ran.stderr
    return ran.stderr


def test_the_boundary_of_the_second_basin():
    import geopandas as gpd
    basin = gpd.read_file(DOCS / "examples" / "cane_creek.geojson")
    assert len(basin) == 1 and basin.is_valid.all()
    assert basin.to_crs(32617).area.sum() / 1e6 == pytest.approx(19.57,
                                                                 abs=0.01)


@pytest.fixture
def lower_dem(monkeypatch):
    monkeypatch.syspath_prepend(DOCS / "examples")
    return importlib.import_module("lower_dem")


def test_the_way_ends_at_the_first_channel_cell(lower_dem):
    """Water that runs to the east. A dam and level ground are lowered, a
    cell that is lower already is not, and neither is what lies behind the
    first cell of a channel."""
    height = np.array([3, 5, 3, 1, 1, 4, 9], "float32")
    cells = lower_dem.way(0, np.arange(1, 8), np.arange(7) > 3)
    assert cells == [0, 1, 2, 3, 4]
    lower_dem.cut(height, cells)
    assert height == pytest.approx([3, 2.999, 2.998, 1, 0.999, 4, 9],
                                   abs=1e-6)


def camp_branch_with(tmp_path, change):
    """Camp Branch with another DEM. ``change`` gets its elevation and the
    case that is made of it, and changes the first."""
    path = camp_branch(tmp_path)
    data, config = yaml.safe_load(path.read_text()), load_config(path)
    with rasterio.open(CAMP_BRANCH / "dem.tif") as src:
        dem, profile = src.read(1), src.profile
        assert src.crs == config.crs        # so its cells are the grid's
    case, _ = terrain_case(config, crop=False)
    assert case.grid.shape == dem.shape
    change(dem, case)
    with rasterio.open(tmp_path / "changed.tif", "w", **profile) as out:
        out.write(dem, 1)
    data["dem"]["path"] = "changed.tif"
    path.write_text(yaml.safe_dump(data))
    return path, data, dem


def on_slopes(case, around=3):
    """The cells of the basin that have no channel and no divide within
    ``around`` cells, those with the most water first."""
    free = case.fields["basin_mask"].values == 1
    free[case.network.channel_cells.row, case.network.channel_cells.col] = 0
    free = binary_erosion(free, np.ones((2 * around + 1,) * 2))
    area = np.where(free, case.fields["drainage_area"].values, 0)
    order = np.argsort(-area, axis=None, kind="stable")[:free.sum()]
    return list(zip(*np.unravel_index(order, area.shape)))


def wall(dem, case):
    """A wall of 20 m around a cell, two cells thick, and so no way out."""
    row, col = on_slopes(case)[0]
    kept = dem[row, col]
    dem[row - 2:row + 3, col - 2:col + 3] += 20
    dem[row, col] = kept


def raster(path):
    with rasterio.open(path) as src:
        return src.read(1), src.crs, src.transform


PLACE = re.compile(r"x (\S+) y (\S+): (\d+) cells?;")


def test_a_dam_is_lowered_and_the_case_can_be_built(tmp_path, capsys):
    """The build stops and names a place, and lower_dem.py the same one,
    also from another folder. After it the build goes through."""
    path, data, dem = camp_branch_with(tmp_path, wall)
    assert main(["build", str(path)]) == 1
    said = capsys.readouterr().err
    assert "DHSVM would leave water on the ground" in said
    place, = PLACE.findall(said)
    here = tmp_path.name
    said = example("lower_dem.py", f"{here}/{path.name}",
                   f"{here}/lowered.tif", folder=tmp_path.parent)
    assert PLACE.findall(said) == [place]
    lowered, crs, transform = raster(tmp_path / "lowered.tif")
    assert crs == load_config(path).crs
    assert transform == raster(tmp_path / "changed.tif")[2]
    fall = np.nan_to_num(dem - lowered)
    count = (fall > 0).sum()
    assert (fall >= 0).all() and 1 < count < 20 and fall.max() < 20.1
    assert fall[fall > 0].min() < fall.max() - 1
    assert f"\n{count} cells are lower now" in said
    assert f"{count} lower on the way" in said
    assert f"by {fall.max():.3f} m at most" in said
    by = raster(tmp_path / "lowered_by.tif")[0]
    assert (np.nan_to_num(by) == fall).all() and np.isnan(by[fall == 0]).all()
    # what it prints for the configuration
    data["dem"] = yaml.safe_load(said.partition("has under dem:\n")[2])
    assert data["dem"] == {
        "map": "file", "path": "lowered.tif", "source":
        f"3DEP, in cells of 28.1577 m, {count} of them lowered by up to "
        f"{fall.max():.3f} m with docs/examples/lower_dem.py of Forktail",
        "version": "2022-07-25", "license": "public domain"}
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    # now there is nothing to do, and no file is written
    said = example("lower_dem.py", path.name, "again.tif", folder=tmp_path)
    assert "nothing is lowered" in said and not list(tmp_path.glob("again*"))


def test_the_new_dem_says_what_map_it_was_made_of(script, lower_dem,
                                                  monkeypatch, tmp_path):
    """Once it was changed the map of 3DEP is a file of the user, and the case
    knows its tiles and their days from the configuration alone. The lines of
    the page are those that the program prints there."""
    change, = (body for kind, _, body in script.boxes(PAGES[QUICK.name])
               if kind == "diff" and "+  map: file" in body)
    config = parse_config({**yaml.safe_load(template_text()),
                           "dem": {"map": "3dep"}}, tmp_path)
    days = {"n37w080": "2021-03-05", "n36w080": "2024-06-11"}
    monkeypatch.setattr(lower_dem, "elevations", lambda _: SimpleNamespace(
        map=SimpleNamespace(days=days), source=SimpleNamespace(
            title=threedep.TITLE, license=threedep.LICENSE)))
    path = lower_dem.named(tmp_path / "data" / "dem_lowered.tif", tmp_path)
    assert lower_dem.section(config, path, 15, 0.4211).splitlines() == [
        line[1:] for line in change if line.startswith("+")]
    # a file elsewhere can be named by its whole path
    monkeypatch.chdir(tmp_path)
    for dem, folder, name in (("own/new.tif", "own", "new.tif"),
                              ("new.tif", ".", "new.tif"),
                              ("new.tif", "own", tmp_path / "new.tif")):
        assert lower_dem.named(Path(dem), Path(folder)) == Path(name)


def test_a_new_dem_of_a_file_of_which_nothing_is_known(lower_dem, tmp_path):
    """What is not known is left out, so that the lines can be read."""
    (tmp_path / "dem.tif").touch()
    data = yaml.safe_load(template_text())
    data["dem"] = {"path": "dem.tif"}
    data["dem"] = yaml.safe_load(lower_dem.section(
        parse_config(data, tmp_path), Path("new.tif"), 2, 1.5))
    assert data["dem"] == {
        "map": "file", "path": "new.tif", "source": "dem.tif, in cells of 30 "
        "m, 2 of them lowered by up to 1.500 m with docs/examples/"
        "lower_dem.py of Forktail"}
    assert parse_config(data, tmp_path).dem_path == tmp_path / "new.tif"


def flat(dem, case):
    """A thirtieth of the height, and bumps. NumPy keeps the numbers of
    RandomState as they are in every version. With most others the river
    leaves elsewhere, or a case that the tests look for does not come up."""
    bumps = np.random.RandomState(0).normal(0, 0.5, dem.shape)
    dem[:] = 800 + dem / 30 + bumps


def test_many_places_on_flat_land(tmp_path):
    """Water stays in many places, and once they are open in others too,
    because channels begin elsewhere then. One run of the program is enough for
    all of them. Each place has a cut of its own, and the deepest comes
    first."""
    path, _, dem = camp_branch_with(tmp_path, flat)
    said = example("lower_dem.py", path.name, "new.tif", folder=tmp_path)
    first, later = map(int, re.search(
        r"stayed in (\d+) places, and in (\d+) more when these were open",
        said).groups())
    assert first > 20 and later and len(PLACE.findall(said)) == first + later
    fall = np.nan_to_num(dem - raster(tmp_path / "new.tif")[0])
    cuts = [float(cut) for cut in re.findall(r"by (\S+) m at most", said)]
    assert cuts == sorted(cuts, reverse=True) and cuts[-1] < 0.1 < cuts[0]
    assert cuts[0] == pytest.approx(fall.max(), abs=0.001)
    assert "note: with cells of 30 m and channels that begin at 0.0476 km2" \
        in said
    config = replace(load_config(path), dem_path=tmp_path / "new.tif")
    check_stranded_water(terrain_case(config)[0], 0)


@pytest.mark.parametrize("share, size, area, said", [
    (0.06, 30, 1e5, "with cells of 30 m and channels that begin at 0.1 km2 "
                    "most basins in hills and mountains have less than 5%"),
    (0.11, 10, 1e5, "with cells of 10 m and channels that begin at 0.1 km2 "
                    "most basins in hills and mountains have less than 10%"),
    (0.17, 30, 1e6, "with cells of 30 m and channels that begin at 1 km2 "
                    "most basins in hills and mountains have less than 16%"),
    (0.08, 10, 5e4, "with cells of 10 m and channels that begin at 0.05 km2 "
                    "most basins in hills and mountains have less than 7%"),
    (0.04, 30, 1e5, None), (0.09, 10, 1e5, None), (0.15, 30, 1e6, None)])
def test_a_note_where_water_may_really_stay(lower_dem, share, size, area,
                                            said):
    """A finer grid has more places without a way out, in hills too, and with
    fewer channels more of the water comes to one of them."""
    note = lower_dem.note(share, size, area)
    assert note is None if said is None else said in note


def test_a_point_is_in_its_cell(lower_dem):
    """Anywhere in the cell, for a user can take the point from a map."""
    grid = RegularGrid(CRS.from_epsg(32617), 5e5, 4e6, 30, 10, 3, 4)
    for cell in range(12):
        x, y = grid.centers(*np.unravel_index(cell, grid.shape))
        for east, north in (0, 0), (14.9, 4.9), (-14.9, -4.9):
            assert lower_dem.cell_at(grid, x + east, y + north) == cell
    for x, y in ((499999, 3999999), (500121, 3999999), (500001, 4000001),
                 (500001, 3999969)):
        with pytest.raises(SystemExit, match="is not on the DEM"):
            lower_dem.cell_at(grid, x, y)


def test_the_search_has_an_end(tmp_path, lower_dem, monkeypatch):
    path, _, _ = camp_branch_with(tmp_path, wall)
    monkeypatch.setattr(lower_dem, "ROUNDS", 1)
    with pytest.raises(SystemExit, match="still stays after 1 rounds"):
        lower_dem.lowered(load_config(path))


def test_no_file_is_overwritten(tmp_path):
    """Neither the DEM of the case, given by mistake as the new one, nor what
    is there from before."""
    path, _, dem = camp_branch_with(tmp_path, wall)
    said = refused("lower_dem.py", path.name, "changed.tif", folder=tmp_path)
    assert "changed.tif exists" in said
    assert (raster(tmp_path / "changed.tif")[0] == dem).all()
    (tmp_path / "new_by.tif").write_text("mine")
    said = refused("lower_dem.py", path.name, "new.tif", folder=tmp_path)
    assert "new_by.tif exists" in said
    assert (tmp_path / "new_by.tif").read_text() == "mine"
    assert not (tmp_path / "new.tif").exists()


def test_a_place_can_be_left_as_it_is(tmp_path, capsys):
    """Three holes of 60 m: one that is left, one on its slope above, whose
    water would have to pass it, and one far from both. Only that is opened,
    and the build goes on with the share that the program gives. With all
    three left there is nothing to write."""
    holes = []

    def dig(dem, case):
        below = flow_graph(case.fields["flow_direction"].values).idxs_ds
        cells = on_slopes(case, 1)[::-1]    # those with the least water first
        for above in cells:
            cell = np.ravel_multi_index(above, dem.shape)
            for _ in range(5):
                cell = below[cell]
            left = np.unravel_index(cell, dem.shape)
            if left in cells:
                break
        far = next(cell for cell in cells if all(
            np.hypot(cell[0] - row, cell[1] - col) > 15
            for row, col in (left, above)))
        holes.extend([left, above, far])
        for hole in holes:
            dem[hole] -= 60

    path, data, dem = camp_branch_with(tmp_path, dig)
    grid = terrain_case(load_config(path), crop=False)[0].grid
    x, y = grid.centers(*holes[0])
    said = example("lower_dem.py", path.name, "new.tif", "--leave", str(x),
                   str(y), folder=tmp_path)
    places = [place[:2] for place in PLACE.findall(said)]
    assert len(places) == 3
    left = re.findall(r"x (\S+) y (\S+): .*; left as it is(.*)", said)
    assert sorted(left) == sorted([
        (f"{x:.1f}", f"{y:.1f}", ""),
        (*map("{:.1f}".format, grid.centers(*holes[1])),
         ", because its water would pass a place that is left")])
    assert said.index("lower on the way") < said.index("left as it is")
    fall = np.nan_to_num(dem - raster(tmp_path / "new.tif")[0])
    rows, cols = np.nonzero(fall)
    for (row, col), opened in zip(holes, (False, False, True)):
        near = np.hypot(rows - row, cols - col) < 3
        assert near.any() == opened
    share = float(re.search(r"routing.max_stranded_share: (\S+)", said)[1])
    assert share > 0
    data["dem"]["path"] = "new.tif"
    for allowed, status in (share - 0.0001, 1), (share, 0):
        data["routing"]["max_stranded_share"] = allowed
        path.write_text(yaml.safe_dump(data))
        assert main(["build", str(path)]) == status
    assert "DHSVM would leave water on the ground" in capsys.readouterr().err
    data["dem"]["path"] = "changed.tif"
    path.write_text(yaml.safe_dump(data))
    said = example("lower_dem.py", path.name, "none.tif", *(
        word for place in places for word in ("--leave", *place)),
        folder=tmp_path)
    assert "no cell is lower, and no file is written" in said
    assert said.count("left as it is\n") == 3 and "wrote" not in said
    said = refused("lower_dem.py", path.name, "none.tif", "--leave",
                   str(grid.west + 1), str(grid.north - 1), folder=tmp_path)
    assert "no water stays at" in said and not list(tmp_path.glob("none*"))


def test_every_second_place_is_left(tmp_path, lower_dem):
    """On flat land no cell is lower whose water ran to a place that is left,
    and the share that the program gives is just enough for the build. Some of
    these places lose their water all the same, because the cell of a channel
    beside them is lower for another place. The program says so."""
    path, _, _ = camp_branch_with(tmp_path, flat)
    config = load_config(path)
    place, _, found, _ = lower_dem.stuck(terrain_case(config, crop=False)[0])
    left = found["places"][1::2]
    said = example("lower_dem.py", path.name, "new.tif", *(
        str(word) for at in left for word in ("--leave", at["x"], at["y"])),
        folder=tmp_path)
    fall = np.nan_to_num(raster(tmp_path / "new_by.tif")[0]).ravel()
    assert fall[place % 2 == 1].any()
    assert not fall[(place > 0) & (place % 2 == 0)].any()
    lost = said.count("left as it is, and yet its water has a way now")
    assert lost and lost + said.count("left as it is\n") == len(left)
    share = float(re.search(r"routing.max_stranded_share: (\S+)", said)[1])
    case, _ = terrain_case(replace(config, dem_path=tmp_path / "new.tif"))
    check_stranded_water(case, share)
    with pytest.raises(StrandedWaterError):
        check_stranded_water(case, share - 0.0001)


def test_a_river_that_takes_another_way_is_told(tmp_path, lower_dem,
                                                monkeypatch):
    """On flat land a lower DEM can send the river out elsewhere, and the
    build would stop at the polygon. Then nothing is written."""
    path, _, _ = camp_branch_with(tmp_path, wall)
    made = []

    def another(config, **words):
        if made:
            raise BasinError("no river drains the polygon's 3.39 km2. Check")
        made.append(terrain_case(config, **words))
        return made[0]

    monkeypatch.setattr(lower_dem, "terrain_case", another)
    monkeypatch.setattr(sys, "argv", ["lower_dem.py", str(path),
                                      str(tmp_path / "new.tif")])
    with pytest.raises(SystemExit, match="river takes another way: no river "
                       "drains the polygon's 3.39 km2. Leave"):
        lower_dem.main()
    assert made and not list(tmp_path.glob("new*"))


@pytest.mark.parametrize("left, same, fine, said", [
    (0.001, True, True, "0.001 mm is left, no more than the report allows"),
    (-0.5, True, True, "-0.500 mm is left, no more than the report allows"),
    (-0.501, True, False, "-0.501 mm is left, more than the report allows"),
    (0.001, False, False, "did not compute the same")])
def test_the_mass_error_that_is_left(monkeypatch, left, same, fine, said):
    """The script of the page says what it found. It does not say that no
    water is lost, for less than the report allows can be."""
    monkeypatch.syspath_prepend(ROOT / "scripts" / "acceptance")
    mass_error = importlib.import_module("t24_mass_error")
    passed, words = mass_error.verdict(left, 0.5, same)
    assert passed == fine and words.endswith(said) and "lost" not in words


def test_the_runoff_of_a_month(tmp_path):
    """The first line of DHSVM's flow has no number."""
    folder = tmp_path / "output" / "dhsvm" / "output"
    folder.mkdir(parents=True)
    times = pd.date_range("2014-10-01", "2014-12-01", freq="h",
                          inclusive="left")
    lines = [f"{time:%m.%d.%Y-%H:%M:%S} " + "200.0 " * (i > 0)
             for i, time in enumerate(times)]
    (folder / "Streamflow.Only").write_text(
        "\n".join(["DATE outlet_1 ", *lines]) + "\n")
    said = example("monthly_runoff.py", "2", "output", folder=tmp_path)
    # 200 m3 in an hour on 2 km2 are 0.1 mm
    assert said.split() == ["output", "2014-10", "74.3", "2014-11", "72.0",
                            "sum", "146.3"]


# ------------------------- the page on a model -------------------------
def test_the_model_of_the_page_works(script, tmp_path):
    """Put the boxes into a copy of the package, run the tests that the page
    has, and let the model run on a case."""
    shutil.copytree(ROOT / "src" / "forktail",
                    tmp_path / "src" / "forktail",
                    ignore=shutil.ignore_patterns("__pycache__"))
    boxes = script.boxes(PAGES[MODEL.name])
    for kind, name, body in boxes:
        path = tmp_path / name
        if kind == "diff":
            path.write_text(changed(path.read_text(encoding="utf-8"), body),
                            encoding="utf-8")
        elif kind == "python":
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("\n".join(body) + "\n", encoding="utf-8")

    def run(*words, folder=tmp_path):
        ran = subprocess.run([sys.executable, *words], cwd=folder, text=True,
                             capture_output=True, env={
                                 **os.environ, "PYTHONPATH": os.pathsep.join(
                                     map(str, (tmp_path / "src",
                                               tmp_path / "tests",
                                               ROOT / "tests")))})
        assert ran.returncode == 0, ran.stdout + ran.stderr
        return ran.stdout
    assert " passed" in run("-m", "pytest", "-q", "-p", "no:cacheprovider",
                            "tests/test_bucket.py")
    (tmp_path / "case").mkdir()
    run("-c", "from pathlib import Path; from test_bucket import built; "
              "built(Path('case').resolve(), {'capacity_mm': 30})")
    said = run(tmp_path / "bucket.py", "run.txt",
               folder=tmp_path / "case" / "out" / "bucket")
    assert [said.rstrip("\n")] in [body for kind, _, body in boxes
                                   if kind == "text"]
    rain, flow, left = map(float, re.findall(r"([\d.]+) m3", said))
    assert flow > 0 and rain == pytest.approx(flow + left, abs=0.01)
    # the example of the package can still be read
    run("-c", "from forktail.config import template_text; import yaml; "
              "assert yaml.safe_load(template_text())")
