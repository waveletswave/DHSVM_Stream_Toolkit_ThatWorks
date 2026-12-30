"""The pages for users: docs/quick_start.md, docs/adding_a_model.md and the
programs in docs/examples.

What a page shows is held beside the package, without the network and without
a model: every change to a configuration has its place in the example that
`casewright init` writes, what comes out of the changes is a configuration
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
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from test_dhsvm_input import camp_branch
from test_routing import CAMP_BRANCH

from casewright.cli import main
from casewright.config import load_config, template_text

ROOT = Path(__file__).parents[1]
DOCS = ROOT / "docs"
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


# ----------------------------- both pages ------------------------------
@pytest.mark.parametrize("name", PAGES)
def test_a_link_leads_somewhere(name):
    page = PAGES[name]
    heads = {re.sub(r"[^\w\- ]", "", head.lower()).replace(" ", "-")
             for head in re.findall(r"^#+ (.+)$", page, re.MULTILINE)}
    links = re.findall(r"\]\(([^)]+)\)", page)
    assert links
    for link in links:
        if link.startswith("#"):
            assert link[1:] in heads, link
        elif not link.startswith("http"):
            assert (DOCS / link.partition("#")[0]).exists(), link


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
                if words[:2] == ["casewright", "init"]:
                    (tmp_path / words[2]).write_text(template_text())
                elif words[0] == "cp" and words[1].endswith(".yaml"):
                    shutil.copy(tmp_path / words[1], tmp_path / words[2])
                elif words[:2] == ["casewright", "build"]:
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
    ours = {words[1] for words in said if words[0] == "casewright"}
    assert ours == {"--version", "init", "validate", "build", "report"}
    toolkit = "../DHSVM_Stream_Toolkit_ThatWorks/"
    files = {word for words in said for word in words
             if word.startswith(toolkit)}
    assert len(files) == 5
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
    quoted = re.findall(r"^\| `([^`]+)`", table, re.MULTILINE)
    assert len(quoted) == 10
    texts = "\n".join(
        node.value for path in (ROOT / "src" / "casewright").rglob("*.py")
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(node, ast.Constant) and isinstance(node.value, str))
    for part in quoted:
        # the names of the map and of its section are filled in
        for piece in part.split(".missing_in_basin"):
            assert piece.removeprefix("Set soil") in texts, part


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
    page = "```bash\ncasewright build a.yaml\n```\n```text\n{}\n```\n"
    log = ("#### $ casewright build a.yaml\ncasewright: no\n"
           "#### failed: casewright build a.yaml\n#### box 0: 1 s\n")
    assert script.problems(page.format("casewright: ..."), log) == []
    assert "failed" in script.problems(page.format("..."), log)[0]
    went = log.replace("#### failed: casewright build a.yaml\n", "")
    assert "did not stop" in script.problems(
        page.format("casewright: ..."), went)[0]


# ----------------------------- the examples ----------------------------
def example(name, *words, folder):
    ran = subprocess.run([sys.executable, DOCS / "examples" / name, *words],
                         cwd=folder, text=True, capture_output=True)
    assert ran.returncode == 0, ran.stderr
    return ran.stdout


def test_the_boundary_of_the_second_basin():
    import geopandas as gpd
    basin = gpd.read_file(DOCS / "examples" / "cane_creek.geojson")
    assert len(basin) == 1 and basin.is_valid.all()
    assert basin.to_crs(32617).area.sum() / 1e6 == pytest.approx(19.57,
                                                                 abs=0.01)


def test_the_way_ends_at_the_outlet(monkeypatch):
    """Water that runs to the east: a level cell and a dam. The cell behind
    the outlet is higher too, but it is not in the basin."""
    monkeypatch.syspath_prepend(DOCS / "examples")
    lowered = importlib.import_module("lower_dem").lowered
    fields = {"elevation": [[3, 2, 2, 5, 5]], "basin_mask": [[1, 1, 1, 1, 0]],
              "flow_direction": [[1, 1, 1, 1, 0]]}
    case = SimpleNamespace(fields={
        name: SimpleNamespace(values=np.array(
            values, "float32" if name == "elevation" else "uint8"))
        for name, values in fields.items()})
    assert lowered(case)[0] == pytest.approx([3, 2, 1.999, 1.998, 5])


def test_a_dam_is_lowered_and_the_case_can_be_built(tmp_path, capsys):
    """Close a side valley of Camp Branch: the build stops. After
    lower_dem.py it goes through, and only cells on the way are lower."""
    path = camp_branch(tmp_path)
    data = yaml.safe_load(path.read_text())
    config = load_config(path)
    with rasterio.open(CAMP_BRANCH / "dem.tif") as src:
        dem, profile = src.read(1), src.profile
        assert src.crs == config.crs        # so its cells are the grid's
    # a wall of 20 m around one cell of a slope, and so no way out
    row, col = pit_of(config, dem)
    walled = dem.copy()
    walled[row - 1:row + 2, col - 1:col + 2] += 20
    walled[row, col] = dem[row, col]
    with rasterio.open(tmp_path / "walled.tif", "w", **profile) as out:
        out.write(walled, 1)
    data["dem"]["path"] = "walled.tif"
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 1
    assert "DHSVM would leave water on the ground" in capsys.readouterr().err
    said = example("lower_dem.py", path.name, "lowered.tif", folder=tmp_path)
    with rasterio.open(tmp_path / "lowered.tif") as src:
        lowered = src.read(1)
        assert src.crs == config.crs and src.transform == profile["transform"]
    assert np.nanmax(lowered - walled) <= 0
    count = int(np.nansum(lowered < walled))
    assert f"lowered {count} cells" in said and 1 <= count < 20
    data["dem"]["path"] = "lowered.tif"
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0


def pit_of(config, dem):
    """A cell of the basin of which no neighbour holds a channel and through
    which only its own water runs."""
    from casewright.terrain import terrain_case
    case, _ = terrain_case(config, crop=False)
    area = case.fields["drainage_area"].values
    inside = case.fields["basin_mask"].values == 1
    assert area.shape == dem.shape
    cells = case.network.channel_cells
    near = np.zeros(area.shape, bool)
    for row, col in zip(cells.row, cells.col):
        near[max(row - 3, 0):row + 4, max(col - 3, 0):col + 4] = True
    whole = np.array([[inside[max(r - 3, 0):r + 4, max(c - 3, 0):c + 4].all()
                       for c in range(area.shape[1])]
                      for r in range(area.shape[0])])
    rows, cols = np.nonzero(inside & ~near & whole)
    most = np.argmax(area[rows, cols])
    return rows[most], cols[most]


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
    shutil.copytree(ROOT / "src" / "casewright",
                    tmp_path / "src" / "casewright",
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
    run("-c", "from casewright.config import template_text; import yaml; "
              "assert yaml.safe_load(template_text())")
