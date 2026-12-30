"""What a build leaves for the report: what it said, the configuration that it
read, the checksums of the input that it wrote, and what its checks of the
basin looked at."""

import hashlib
import stat

import numpy as np
import pandas as pd
import pytest
import yaml
from test_dhsvm_input import CHIWAWA, DHSVM, GIVEN, camp_branch, settled
from test_ef5_input import EF5, WEATHER
from test_routing import configuration

from casewright.basin import Basin, looked_at
from casewright.checksums import as_built
from casewright.cli import main
from casewright.dhsvm.settings import CHIWAWA as THEIRS
from casewright.dhsvm.settings import CONSTANTS, of_chiwawa
from casewright.standard_case import CaseError, new_file, read_case


# ------------------------------ what it said ---------------------------
def test_the_build_keeps_every_line_that_it_prints(tmp_path, capsys):
    path = camp_branch(tmp_path, models={"dhsvm": DHSVM, "ef5": EF5},
                       forcing=WEATHER)
    assert main(["build", str(path)]) == 0
    said = (tmp_path / "out" / "build.txt").read_text(encoding="utf-8")
    assert said == capsys.readouterr().out
    # from the first to the last
    assert said.startswith("routing: ")
    assert said.endswith("start EF5 in that folder: ef5 control.txt > "
                         "ef5.log\n")


def test_the_build_says_which_input_it_does_not_write(tmp_path, capsys):
    assert main(["build", str(configuration(tmp_path))]) == 0
    said = capsys.readouterr().out
    assert said.endswith("dhsvm: models.dhsvm has no settings, so its input "
                         "files are not written\n")
    assert (tmp_path / "out" / "build.txt").read_text() == said
    assert not (tmp_path / "out" / "dhsvm").exists()


def test_the_build_keeps_the_configuration_as_it_read_it(tmp_path, capsys,
                                                         monkeypatch):
    path = configuration(tmp_path)
    read = b"# mine, \xc3\xbc\n" + path.read_bytes()
    path.write_bytes(read)

    def changed_meanwhile(*_):
        path.write_text("schema_version: 2")
        return []
    monkeypatch.setattr("casewright.cli.check_stranded_water",
                        changed_meanwhile)
    assert main(["build", str(path)]) == 0
    assert (tmp_path / "out" / "build.yaml").read_bytes() == read


def test_the_build_keeps_the_checksums_of_the_input_of_the_models(
        tmp_path, capsys):
    """In the form of sha256sum, whose -c then looks at them."""
    path = camp_branch(tmp_path, models={"dhsvm": DHSVM, "ef5": EF5},
                       forcing=WEATHER)
    assert main(["build", str(path)]) == 0
    out = tmp_path / "out"
    files = [item for name in ("dhsvm", "ef5")
             for item in sorted((out / name).rglob("*")) if item.is_file()]
    assert len(files) > 70
    lines = (out / "build.sha256").read_text(encoding="utf-8")
    assert lines.splitlines() == [
        f"{hashlib.sha256(item.read_bytes()).hexdigest()}  "
        f"{item.relative_to(out).as_posix()}" for item in files]
    assert lines.endswith("\n")
    found = as_built(out)
    assert {name: (item.files, item.changed, item.missing)
            for name, item in found.items()} == {
        name: (sum(name in item.relative_to(out).parts for item in files),
               (), ()) for name in ("dhsvm", "ef5")}


def test_a_build_without_input_of_a_model_has_no_checksums(tmp_path, capsys):
    assert main(["build", str(configuration(tmp_path))]) == 0
    assert not (tmp_path / "out" / "build.sha256").exists()
    assert as_built(tmp_path / "out") is None


@pytest.mark.parametrize("text", [
    "INPUT\n", "abc  dhsvm/INPUT\n", f"{'0' * 64}  INPUT\n",
    f"{'0' * 64} dhsvm/INPUT\n", f"{'0' * 64}  dhsvm/../../a\n",
    f"{'0' * 64}  /dhsvm/INPUT\n"])
def test_a_file_that_has_no_checksums(tmp_path, text):
    (tmp_path / "build.sha256").write_text(f"{'0' * 64}  dhsvm/a\n{text}")
    with pytest.raises(CaseError, match="build.sha256, line 2: is no "
                                        "checksum of a file"):
        as_built(tmp_path)


def test_a_build_that_fails_keeps_nothing(tmp_path, capsys):
    path = camp_branch(tmp_path, settled("start", {"folder": "."}))
    assert main(["build", str(path)]) == 1
    assert "is not there" in capsys.readouterr().err
    assert not list((tmp_path / "out").glob("*"))
    assert not list((tmp_path / "out").glob(".*"))


@pytest.mark.parametrize("name", ["build.txt", "build.yaml",
                                  "build.sha256"])
def test_what_another_build_said_is_not_overwritten(name, tmp_path, capsys):
    path = configuration(tmp_path)
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / name).write_text("before")
    assert main(["build", str(path)]) == 1
    said = capsys.readouterr()
    assert f"{name} exists; it is never overwritten" in said.err
    assert said.out == ""                       # before the work
    assert [(p.name, p.read_text()) for p in (tmp_path / "out").iterdir()
            ] == [(name, "before")]


def test_a_file_appears_when_it_is_complete(tmp_path):
    """Others may read it. One that is there stays, unless it is to be
    replaced, and also then until the new one is complete."""
    path = tmp_path / "folder" / "a.txt"
    with new_file(path) as draft:
        draft.write_text("first")
        assert not path.exists()
    assert path.read_text() == "first"
    assert stat.S_IMODE(path.stat().st_mode) == 0o644
    with pytest.raises(CaseError, match="exists; it is never overwritten"):
        with new_file(path):
            pass
    with pytest.raises(ValueError):
        with new_file(path, replace=True) as draft:
            draft.write_text("half of the sec")
            raise ValueError
    assert path.read_text() == "first"
    assert [item.name for item in path.parent.iterdir()] == ["a.txt"]
    with new_file(path, replace=True) as draft:
        draft.write_text("second")
    assert path.read_text() == "second"
    assert [item.name for item in path.parent.iterdir()] == ["a.txt"]


# ------------------------ the constants of DHSVM -----------------------
def test_the_constants_of_the_chiwawa_example():
    assert {CONSTANTS[name].key.upper(): value
            for name, value in THEIRS.items()} == {
        key: float(value) for key, value in CHIWAWA.items()
        if key not in ("SNOW LAI MULTIPLIER", "OUTSIDE BASIN VALUE")}
    assert set(CONSTANTS) - set(THEIRS) == {"max_surface_snow_layer",
                                            "fresh_snow_albedo"}
    # the example configuration has another height, for lower trees
    assert set(GIVEN) - set(of_chiwawa(GIVEN)) == {
        "reference_height", "max_surface_snow_layer", "fresh_snow_albedo"}
    assert of_chiwawa({"reference_height": 36, "albedo_melting_min": 0.31}
                      ) == []


def test_the_build_says_whose_constants_they_are(tmp_path, capsys):
    path = camp_branch(tmp_path)
    assert main(["build", str(path)]) == 0
    said = capsys.readouterr().out
    assert ("note: DHSVM gets the 16 numbers of models.dhsvm.constants for "
            "the whole basin, and this package calibrates none of them. 13 "
            "are those of PNNL's Chiwawa example, another basin: "
            "ground_roughness, snow_roughness, rain_threshold, ") in said
    data = yaml.safe_load(path.read_text())
    data["case"]["output_dir"] = "other"
    data["models"]["dhsvm"]["constants"] = {
        name: value * (0.9 if name != "reference_height" else 1)
        for name, value in GIVEN.items()}
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    assert ("this package calibrates none of them. None is that of PNNL's "
            "Chiwawa example") in capsys.readouterr().out


# ---------------------------- the basin rules --------------------------
def test_the_case_keeps_what_the_rules_of_the_basin_looked_at(tmp_path,
                                                              capsys):
    assert main(["build", str(configuration(tmp_path))]) == 0
    said = capsys.readouterr().out
    case = read_case(tmp_path / "out" / "standard_case")
    outline = case.checks["basin.outline"].found
    inside = case.fields["basin_mask"].values == 1
    size = case.grid.dx * case.grid.dy
    assert outline["basin_area"] == pytest.approx(inside.sum() * size)
    assert (f"{outline['basin_area'] / 1e6:.2f} km2; the polygon has "
            f"{outline['polygon_area'] / 1e6:.2f} km2, overlap "
            f"{outline['overlap']:.1%}\n") in said
    assert 0.97 < outline["overlap"] < 0.98
    assert outline["touches_the_edge_of_the_dem"] is False
    assert case.checks["basin.outlets"].found == {
        "above_the_lowest_place": 0.0,
        "cells_from_the_lowest_place_of_the_polygon": 0,
        "share_of_the_others": 0.0}


def test_a_basin_that_breaks_the_rules():
    """Four columns that run down to the south, 100 m2 a cell; the smaller
    of two outlets is the lower one, and the polygon ends elsewhere. The
    water of one cell leaves the basin without a channel."""
    height = np.add.outer([50.0, 40.0, 30.0, 20.0], [0.0, 1.0, 2.0, -5.0])
    mask = np.ones((4, 4), bool)
    mask[:, 0] = False
    outlets = pd.DataFrame({"reach_id": [1, 2], "row": [3, 3],
                            "col": [3, 1], "drainage_area": [300.0, 800.0]})
    inside = np.zeros((4, 4), bool)
    inside[0, 1:] = True            # the lowest of these is at column 3
    basin = Basin(mask, (3, 1), 1200.0, 300.0, 0.25, True)
    found = looked_at(basin, outlets, inside, height)
    assert found["basin.outline"].found == {
        "basin_area": 1200.0, "polygon_area": 300.0, "overlap": 0.25,
        "touches_the_edge_of_the_dem": True}
    assert found["basin.outlets"].found == {
        "above_the_lowest_place": 6.0,
        "cells_from_the_lowest_place_of_the_polygon": 3,
        "share_of_the_others": 0.25}
