"""The folder from which EF5 runs, its control file, and the looks at it
before a run."""

import copy
import shutil
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pytest
import rasterio
import yaml
from rasterio.transform import from_origin
from test_config import REMOVE, problems
from test_dhsvm_input import DHSVM, camp_branch, complete
from test_ef5 import GOOD_LOG, program
from test_forcing import FORCING

from casewright import __version__
from casewright.cli import main
from casewright.config import Raster, parse_config, template_text
from casewright.ef5.check import check_inputs, read_control, run_ef5
from casewright.ef5.forcing import write_forcing
from casewright.ef5.input_set import (CONTROL, DISCHARGE, OUTPUT, STATES,
                                      write_input_set)
from casewright.ef5.parameters import make_parameters, overfull
from casewright.ef5.settings import DERIVED, PARAMETERS, parameters_of
from casewright.ef5.snow import melt_factors
from casewright.ef5.terrain import EF5Error, read_ascii
from casewright.standard_case import read_case

UTC = timezone.utc
GIVEN = {"wm": DERIVED, "b": DERIVED, "im": 0, "ke": 1, "fc": DERIVED,
         "iwu": 100, "under": DERIVED, "leaki": DERIVED, "alpha": DERIVED,
         "beta": DERIVED, "alpha0": DERIVED}
EF5 = {"snow": "none", "overland_manning_n": 0.1, "parameters": GIVEN,
       "start": "cold"}
MELT = {"uadj": 0.05, "mbase": 0, "mfmax": 1.2, "mfmin": 0.4, "tipm": 0.2,
        "nmf": 0.15, "plwhc": 0.04, "scf": 1}
SNOWY = {**EF5, "snow": "snow17", "temperature_lapse_rate": -0.0065,
         "parameters": {**GIVEN, **MELT}}
WEATHER = {**FORCING, "wind_height_m": 10}
GRIDS = ("alpha", "alpha0", "b", "fc", "leaki", "th", "under", "wm")


# ----------------------------- the helpers -----------------------------
def settled(place=None, value=None, settings=EF5):
    """The settings of EF5 with one of them changed."""
    settings = copy.deepcopy(settings)
    if place is not None:
        *parents, last = place.split(".")
        target = settings
        for parent in parents:
            target = target.setdefault(parent, {})
        if value is REMOVE:
            del target[last]
        else:
            target[last] = value
    return settings


def whole(settings=EF5, **sections):
    """A configuration with every section that EF5 needs."""
    return complete(**{"models": {"ef5": settings}, "forcing": WEATHER,
                       **sections})


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """What `casewright build` writes for Camp Branch."""
    folder = tmp_path_factory.mktemp("camp_branch")
    path = camp_branch(folder, models={"ef5": EF5}, forcing=WEATHER)
    assert main(["build", str(path)]) == 0
    return folder / "out"


@pytest.fixture
def folder(built, tmp_path):
    """A copy of the folder for EF5 to break."""
    return shutil.copytree(built / "ef5", tmp_path / "ef5")


@pytest.fixture(scope="module")
def snowy(built, tmp_path_factory):
    """The folder for EF5 of the same case with snow."""
    return again(built, tmp_path_factory.mktemp("with"), SNOWY, name="snow")[0]


@pytest.fixture
def cold(snowy, tmp_path):
    """A copy of it to break."""
    return shutil.copytree(snowy, tmp_path / "ef5")


def again(built, tmp_path, settings=EF5, change=None, name="again"):
    """Write the input of EF5 once more for the case of ``built``, with other
    settings; ``change`` may alter the case first."""
    case = read_case(built / "standard_case")
    if change is not None:
        change(case)
    config = parse_config(whole(settings), tmp_path)
    folder = tmp_path / name
    folder.mkdir()
    notes = write_input_set(case, config.ef5, config.period, folder)
    return folder, "\n".join(notes)


def as_ef5_reads(path):
    """The control file as EF5 takes it (Config.cpp:80-290 at ac5b513): a
    value ends at the first space or line end; [(kind, name, {key: values})]
    in the order of the file."""
    text, found, at = path.read_text(), [], 0
    while at < len(text):
        c = text[at]
        if c in " \t\r\n":
            at += 1
        elif c == "#" or text[at:at + 2] == "//":
            at = text.index("\n", at)
        elif c == "[":
            end = text.index("]", at)
            assert "\n" not in text[at:end]
            kind, _, name = text[at + 1:end].partition(" ")
            assert len(kind) < 256 and len(name) < 256
            found.append((kind.lower(), name.lower(), {}))
            at = end + 1
        else:
            end = text.index("=", at)
            key = text[at:end]
            assert not set(key) & set(" \n"), key
            at = stop = end + 1
            while text[stop] not in " \r\n":
                stop += 1
            assert 0 < stop - at < 256
            found[-1][2].setdefault(key.lower(), []).append(text[at:stop])
            at = stop
    return found


def section(path, kind):
    found, = [keys for k, _, keys in as_ef5_reads(path) if k == kind]
    return found


def read(path):
    with rasterio.open(path) as src:
        return src.read(1)


# ----------------------------- the folder ------------------------------
def test_the_folder_holds_all_that_ef5_needs(built):
    folder = built / "ef5"
    assert sorted(p.name for p in folder.iterdir()) == sorted(
        (CONTROL, "terrain", "precip", "pet", "parameters", STATES, OUTPUT))
    assert sorted(p.name for p in (folder / "terrain").iterdir()) == [
        "ddm.asc", "dem.asc", "fam.asc"]
    assert sorted(p.stem for p in (folder / "parameters").iterdir()) == \
        list(GRIDS)
    for name in ("precip", "pet"):
        assert len(list((folder / name).iterdir())) == 24
    for name in (STATES, OUTPUT):
        assert not list((folder / name).iterdir())
    assert check_inputs(folder / CONTROL) == []


def test_the_control_file(built):
    path = built / "ef5" / CONTROL
    found = as_ef5_reads(path)
    kinds = [kind for kind, _, _ in found]
    # a section stands before those that name it
    assert kinds == ["basic", "precipforcing", "petforcing", "gauge",
                     "basin", "crestparamset", "kwparamset", "task",
                     "execute"]
    names = {kind: name for kind, name, _ in found}
    case = read_case(built / "standard_case")
    outlet = case.network.outlets.loc[0]
    assert section(path, "basic") == {
        "dem": ["terrain/dem.asc"], "ddm": ["terrain/ddm.asc"],
        "fam": ["terrain/fam.asc"], "proj": ["LAEA"], "esriddm": ["true"],
        "selffam": ["true"]}
    assert section(path, "precipforcing") == {
        "type": ["TIF"], "unit": ["mm/h"], "freq": ["1h"],
        "loc": ["precip"], "name": ["precip_YYYYMMDDHH.tif"]}
    assert section(path, "petforcing") == {
        "type": ["TIF"], "unit": ["mm/h"], "freq": ["1h"], "loc": ["pet"],
        "name": ["pet_YYYYMMDDHH.tif"]}
    assert section(path, "gauge") == {
        "cellx": [str(int(outlet.col))], "celly": [str(int(outlet.row))],
        "outputts": ["true"], "wantco": ["true"]}
    assert names["gauge"] == "outlet"
    assert section(path, "basin") == {"gauge": ["outlet"]}
    assert section(path, "task") == {
        "style": ["SIMU"], "model": ["CREST"], "routing": ["KW"],
        "basin": [names["basin"]], "precip": [names["precipforcing"]],
        "pet": [names["petforcing"]], "output": ["output/"],
        "param_set": [names["crestparamset"]],
        "routing_param_set": [names["kwparamset"]], "timestep": ["1h"],
        "time_begin": ["201606010000"], "time_end": ["201606020000"],
        "co_file": [DISCHARGE], "states": ["states"],
        "time_state": ["201606020000"]}
    # MODEL and ROUTING before the parameter sets that belong to them
    keys = list(section(path, "task"))
    assert keys.index("model") < keys.index("param_set")
    assert keys.index("routing") < keys.index("routing_param_set")
    assert section(path, "execute") == {"task": [names["task"]]}
    head = path.read_text().splitlines()[0]
    assert "camp_branch" in head and __version__ in head


def test_the_parameters_in_the_control_file(built):
    folder = built / "ef5"
    water, routing = (section(folder / CONTROL, kind) for kind in (
        "crestparamset", "kwparamset"))
    assert water.pop("gauge") == routing.pop("gauge") == ["outlet"]
    assert water == {
        "wm": ["1"], "wm_grid": ["parameters/wm.tif"],
        "b": ["1"], "b_grid": ["parameters/b.tif"], "im": ["0"], "ke": ["1"],
        "fc": ["1"], "fc_grid": ["parameters/fc.tif"], "iwu": ["100"]}
    assert routing == {
        "under": ["1"], "under_grid": ["parameters/under.tif"],
        "leaki": ["1"], "leaki_grid": ["parameters/leaki.tif"],
        "th": ["1"], "th_grid": ["parameters/th.tif"],
        "isu": ["0"], "alpha": ["1"], "alpha_grid": ["parameters/alpha.tif"],
        "beta": ["0.6"], "alpha0": ["1"],
        "alpha0_grid": ["parameters/alpha0.tif"]}
    # each says what it is and where it comes from
    text = (folder / CONTROL).read_text()
    for item in parameters_of(snow=False).values():
        assert item.meaning in text
    assert text.count("derived: ") == 8 and "not calibrated" in text


def test_the_channels_of_ef5(built):
    case = read_case(built / "standard_case")
    drained = read_ascii(built / "ef5" / "terrain" / "fam.asc")[0]
    channel = drained > read(built / "ef5" / "parameters" / "th.tif")
    channel &= case.fields["basin_mask"].values == 1
    cells = case.network.channel_cells
    assert channel.sum() == len(cells)
    assert channel[cells.row, cells.col].all()


def test_numbers_and_rasters_in_the_control_file(built, tmp_path):
    case = read_case(built / "standard_case")
    path = tmp_path / "my fc.tif"
    with rasterio.open(path, "w", driver="GTiff", dtype="float32", count=1,
                       height=case.grid.rows, width=case.grid.cols,
                       crs=case.grid.crs, transform=case.grid.transform
                       ) as dst:
        dst.write(np.full(case.grid.shape, 7, "float32"), 1)
    settings = settled("parameters.fc", {
        "path": str(path), "factor": 0.5, "source": "a\nstudy # of mine"})
    settings["parameters"]["b"] = 1.25e-05
    settings["parameters"]["im"] = {"path": str(path), "factor": 2}
    folder, said = again(built, tmp_path, settings)
    water = section(folder / CONTROL, "crestparamset")
    assert water["fc"] == ["0.5"] and water["fc_grid"] == [
        "parameters/fc.tif"]
    assert (read(folder / "parameters" / "fc.tif")[
        case.fields["basin_mask"].values == 1] == 7).all()
    assert float(water["b"][0]) == 1.25e-05
    assert "my fc.tif, a study # of mine" in (folder / CONTROL).read_text()
    # EF5 takes a grid of im as shares; the note has it in the units of the
    # configuration
    assert water["im"] == ["0.02"] and "  im: 14 %, my fc.tif" in said
    assert "  fc: 3.5 mm h-1, my fc.tif" in said
    folder, said = again(built, tmp_path, settled("parameters.im", 5),
                         name="paved")
    assert section(folder / CONTROL, "crestparamset")["im"] == ["5"]
    assert "  im: 5 %, configuration" in said


def test_a_folder_that_was_moved(built, tmp_path):
    """Nothing in it names the place where it was written, so it may lie in a
    folder with a space in its name."""
    moved = shutil.copytree(built / "ef5", tmp_path / "a new place" / "ef5")
    assert check_inputs(moved / CONTROL) == []
    assert str(built) not in (moved / CONTROL).read_text()


def test_a_second_build_writes_the_same_files(built, tmp_path):
    folder, _ = again(built, tmp_path)
    first = sorted(p.relative_to(built / "ef5") for p in (
        built / "ef5").rglob("*"))
    assert first == sorted(p.relative_to(folder) for p in folder.rglob("*"))
    for path in first:
        if (folder / path).is_file():
            assert (folder / path).read_bytes() == (
                built / "ef5" / path).read_bytes(), path


def test_the_flow_of_every_reach(built, tmp_path):
    folder, _ = again(built, tmp_path, settled("output.streamflow", "all"))
    network = read_case(built / "standard_case").network
    found = [(name, keys) for kind, name, keys in as_ef5_reads(
        folder / CONTROL) if kind == "gauge"]
    assert len(found) == len(network.reaches) > 1
    ends = network.channel_cells.sort_values("sequence").groupby(
        "reach_id").last()
    outlet = network.outlets.loc[0]
    for name, keys in found:
        place = int(keys["celly"][0]), int(keys["cellx"][0])
        if name == "outlet":
            assert place == (outlet.row, outlet.col)
            assert keys["outputts"] == ["true"]
        else:
            end = ends.loc[int(name.removeprefix("reach_"))]
            assert place == (end.row, end.col)
            assert keys["outputts"] == ["false"]
        assert keys["wantco"] == ["true"]
    assert section(folder / CONTROL, "basin")["gauge"] == [
        name for name, _ in found]
    assert check_inputs(folder / CONTROL) == []


def test_what_the_build_says(built, tmp_path):
    def cold(case):
        case.forcing.values["precipitation"][:4] = 1.0
        case.forcing.values["precipitation"][12:13] = 6.0
        case.forcing.values["air_temperature"][:4] = 0.5
        case.forcing.values["air_temperature"][4:] = 9.0
    _, said = again(built, tmp_path, change=cold)
    assert "not calibrated" in said
    for name in PARAMETERS:
        assert (f"  {name}: " in said) == (name in GIVEN)
    assert "note: EF5 gets no snow model" in said
    assert "40% of the precipitation" in said


def test_the_interflow_beside_a_channel(built, tmp_path):
    """EF5 lets it into the channel at the rate of leaki, whatever under
    says. A derived leaki reckons with that; one of the user may not."""
    settings = settled("parameters.under", 0.004)
    settings["parameters"]["leaki"] = 0.6
    folder, said = again(built, tmp_path, settings)
    line, = (line for line in said.splitlines() if "beside a channel" in line)
    assert line.startswith("note: ") and "in every step" in line
    assert section(folder / CONTROL, "kwparamset")["leaki"] == ["0.6"]
    _, said = again(built, tmp_path, name="derived")
    assert "beside a channel" not in said


def test_the_interflow_of_another_time_step(built, tmp_path):
    """Three times as much of it leaves a cell in three hours as in one."""
    case = read_case(built / "standard_case")
    data = whole()
    data["period"]["timestep_minutes"] = 180
    config = parse_config(data, tmp_path)
    (tmp_path / "slow").mkdir()
    write_input_set(case, config.ef5, config.period, tmp_path / "slow")
    inside = case.fields["basin_mask"].values == 1
    one, three = (read(folder / "parameters" / "leaki.tif")[inside]
                  for folder in (built / "ef5", tmp_path / "slow"))
    assert 0 < one.max() < 1 / 3
    assert three == pytest.approx(3 * one, rel=1e-6)


def test_more_interflow_than_the_soil_can_hold(built, tmp_path):
    """EF5's store has no upper limit, and the build says where that will
    show: by the mean precipitation of the period."""
    def wet(case):
        case.forcing.values["precipitation"][:] = [[0.0], [4.0]] * 12

    settings = settled("parameters.under", 1e-9)
    settings["parameters"]["leaki"] = 0.5
    _, said = again(built, tmp_path, settings, wet)
    case = read_case(built / "standard_case")
    wet(case)
    config = parse_config(whole(settings), tmp_path)
    cells, over = int((case.fields["basin_mask"].values == 1).sum()), overfull(
        case, make_parameters(case, config.ef5, config.period.timestep),
        config.period.timestep, 2.0)
    assert 0.5 * cells < over < cells
    line, = (line for line in said.splitlines() if "no upper limit" in line)
    assert line.startswith("note: ")
    assert f" {over} of the {cells} cells of the basin" in line
    assert f"({100 * over / cells:.1f}%)" in line
    # nothing to say: it does not rain, or all of it is gone after a step
    _, said = again(built, tmp_path, settings, name="dry")
    assert "no upper limit" not in said
    settings["parameters"] |= {"under": 1000, "leaki": 1}
    _, said = again(built, tmp_path, settings, wet, name="quick")
    assert "no upper limit" not in said


def test_a_dry_period_has_no_share_of_snow(built, tmp_path):
    _, said = again(built, tmp_path)
    assert "no snow model" in said and "0% of the precipitation" in said


# ------------------------------ the snow -------------------------------
def test_what_a_run_with_snow_has_besides(built, snowy):
    def files(folder):
        return {str(p.relative_to(folder)) for p in folder.rglob("*")
                if p.is_file()}
    more = files(snowy) - files(built / "ef5")
    assert files(built / "ef5") <= files(snowy)
    assert more == {"terrain/dem.tif"} | {
        f"temp/temp_2016060{day}{hour:02}.tif" for day, hour in [
            (1, hour) for hour in range(1, 24)] + [(2, 0)]}
    # and what both have is the same
    for name in files(built / "ef5") - {CONTROL}:
        assert (snowy / name).read_bytes() == (
            built / "ef5" / name).read_bytes(), name
    case = read_case(built / "standard_case")
    inside = case.fields["basin_mask"].values == 1
    assert (read(snowy / "terrain" / "dem.tif")[inside]
            == case.fields["elevation"].values[inside]).all()
    assert check_inputs(snowy / CONTROL) == []


def test_the_control_file_of_a_run_with_snow(built, snowy):
    without, found = (as_ef5_reads(folder / CONTROL)
                      for folder in (built / "ef5", snowy))
    kinds = [kind for kind, _, _ in found]
    assert kinds == ["basic", "precipforcing", "petforcing", "tempforcing",
                     "gauge", "basin", "crestparamset", "kwparamset",
                     "snow17paramset", "task", "execute"]
    names = {kind: name for kind, name, _ in found}
    assert section(snowy / CONTROL, "tempforcing") == {
        "type": ["TIF"], "unit": ["C"], "freq": ["1h"], "loc": ["temp"],
        "name": ["temp_YYYYMMDDHH.tif"], "dem": ["terrain/dem.tif"]}
    assert section(snowy / CONTROL, "snow17paramset") == {
        "gauge": ["outlet"], **{name: [f"{value:g}"]
                                for name, value in MELT.items()}}
    task = section(snowy / CONTROL, "task")
    # SNOW before the parameter set that belongs to it
    keys = list(task)
    assert keys.index("snow") < keys.index("snow_param_set")
    assert (task.pop("snow"), task.pop("temp"), task.pop("snow_param_set")
            ) == (["SNOW17"], [names["tempforcing"]],
                  [names["snow17paramset"]])
    # all else is that of a run without snow
    assert task == section(built / "ef5" / CONTROL, "task")
    assert [part for part in found if part[0] not in (
        "tempforcing", "snow17paramset", "task")] == [
            part for part in without if part[0] != "task"]
    text = (snowy / CONTROL).read_text()
    for item in PARAMETERS.values():
        assert item.meaning in text


def test_a_raster_among_the_parameters_of_the_snow(built, tmp_path):
    """Forest and open land, say."""
    case = read_case(built / "standard_case")
    inside = case.fields["basin_mask"].values == 1
    values = np.where(np.indices(inside.shape)[1] % 2, 0.25, 0.75)
    with rasterio.open(tmp_path / "melt.tif", "w", driver="GTiff", count=1,
                       dtype="float32", height=case.grid.rows,
                       width=case.grid.cols, crs=case.grid.crs,
                       transform=case.grid.transform) as dst:
        dst.write(values.astype("float32"), 1)
    folder, said = again(built, tmp_path, settled(
        "parameters.mfmin", {"path": str(tmp_path / "melt.tif")}, SNOWY))
    snow = section(folder / CONTROL, "snow17paramset")
    assert (snow["mfmin"], snow["mfmin_grid"]) == (
        ["1"], ["parameters/mfmin.tif"])
    assert (read(folder / "parameters" / "mfmin.tif")[inside]
            == values[inside]).all()
    assert "  mfmin: 0.25 to 0.75 mm degC-1 (6 h)-1, melt.tif" in said
    # the note on the melt factor has that of the mean of the basin
    june, _ = melt_factors(date(2001, 6, 21), values[inside].mean(),
                           MELT["mfmax"])
    assert f"{june:.2f} on June 21" in said
    # it is looked at as those of CREST are
    (folder / "parameters" / "mfmin.tif").unlink()
    broken(folder, "parameters/mfmin.tif", "missing")


def lines_of(said, *words):
    return [line for line in said.splitlines()
            if all(word in line for word in words)]


def test_what_the_build_says_of_the_snow(built, tmp_path):
    def cold(case):
        case.forcing.values["precipitation"][:4] = 1.0
        case.forcing.values["precipitation"][12:13] = 6.0
        case.forcing.values["air_temperature"][:4] = -5
        case.forcing.values["air_temperature"][4:] = 9.0
    _, said = again(built, tmp_path, SNOWY, cold)
    for name in PARAMETERS:
        assert f"  {name}: " in said
    assert "no snow model" not in said
    line, = lines_of(said, "snow: EF5 takes")
    assert "below 1 degC" in line and "40% of that of the period" in line
    assert "-6.5 degC/km" in line
    # the parenthesis in the wrong place
    line, = lines_of(said, "not the published one")
    assert line.startswith("note: ") and "0.44 on April 1" in line
    assert "0.48 on June 21" in line and "0.88 and 1.20 mm" in line
    # the step that counts twice
    line, = lines_of(said, "lets snow get colder")
    assert line.startswith("note: in steps of 1h") and "0.17 times" in line
    assert "6 times the published nmf" in line
    assert "there is no snow, and no water on the ground" in said


def test_snow_that_ef5_treats_as_published(built, tmp_path):
    """With one melt factor for the year and steps of six hours there is
    nothing to say of either."""
    case = read_case(built / "standard_case")
    data = whole(settled("parameters.mfmin", MELT["mfmax"], SNOWY))
    data["period"]["timestep_minutes"] = 360
    config = parse_config(data, tmp_path)
    (tmp_path / "slow").mkdir()
    said = "\n".join(write_input_set(case, config.ef5, config.period,
                                     tmp_path / "slow"))
    assert "snow: EF5 takes" in said
    assert not lines_of(said, "published")
    assert section(tmp_path / "slow" / CONTROL, "tempforcing")["freq"] == [
        "6h"]


# ------------------------------ the start ------------------------------
SNOW_STATES = ("snow17_wi", "snow17_wq", "snow17_deficit", "snow17_ati")


def states(folder, case, stamp="20151001_0000", snow=False, **other):
    """State files as EF5 writes them: no data is -9."""
    folder.mkdir()
    inside = case.fields["basin_mask"].values == 1
    for name in ("crest_SM", "kwr_pCQ", "kwr_pOQ", "kwr_IR"
                 ) + SNOW_STATES * snow:
        values = np.where(inside, 1.5 if name != "snow17_ati" else -1.5, -9)
        values = other.get(name, lambda v: v)(values)
        with rasterio.open(
                folder / f"{name}_{stamp}.tif", "w", driver="GTiff",
                dtype="float32", count=1, height=values.shape[0],
                width=values.shape[1], crs="EPSG:4326", nodata=-9,
                transform=case.grid.transform) as dst:
            dst.write(values.astype("float32"), 1)
    return folder


def warm(folder, of=EF5, **more):
    settings = settled("start", {"folder": str(folder), **more}, of)
    del settings["parameters"]["iwu"]
    return settings


def test_a_start_from_the_state_of_an_earlier_run(built, tmp_path):
    case = read_case(built / "standard_case")
    states(tmp_path / "earlier", case)
    folder, said = again(built, tmp_path, warm(tmp_path / "earlier",
                                               stamp="20151001_0000"))
    # EF5 looks for the date of the start of the run
    assert sorted(p.name for p in (folder / STATES).iterdir()) == [
        f"{name}_20160601_0000.tif" for name in (
            "crest_SM", "kwr_IR", "kwr_pCQ", "kwr_pOQ")]
    assert (folder / STATES / "crest_SM_20160601_0000.tif").read_bytes() == (
        tmp_path / "earlier" / "crest_SM_20151001_0000.tif").read_bytes()
    assert "start from the state of 20151001_0000" in said
    assert section(folder / CONTROL, "crestparamset")["iwu"] == ["0"]
    # without a stamp, that of the start of the period
    with pytest.raises(EF5Error, match="crest_SM_20160601_0000.tif"):
        again(built, tmp_path, warm(tmp_path / "earlier"), name="b")


@pytest.mark.parametrize("name, change, said", [
    ("kwr_pCQ", lambda v: np.where(v > 0, np.nan, v), "no value"),
    ("kwr_IR", lambda v: np.where(v > 0, -9, v), "no value"),
    ("kwr_IR", lambda v: np.where(v > 0, -1, v), "below 0"),
    ("crest_SM", lambda v: v[:-1], "rows")])
def test_a_state_that_does_not_fit(name, change, said, built, tmp_path):
    case = read_case(built / "standard_case")
    states(tmp_path / "earlier", case, "20160601_0000", **{name: change})
    with pytest.raises(EF5Error) as exc:
        again(built, tmp_path, warm(tmp_path / "earlier"))
    assert name in str(exc.value) and said in str(exc.value)


def test_a_state_of_a_run_with_another_step(built, tmp_path):
    """EF5 keeps the interflow in mm divided by the seconds of a step."""
    case = read_case(built / "standard_case")
    earlier = tmp_path / "earlier"
    earlier.mkdir()
    states(earlier / "states", case, "20160601_0000")
    control = (built / "ef5" / CONTROL).read_text()
    (earlier / CONTROL).write_text(control)
    folder, said = again(built, tmp_path, warm(earlier / "states"))
    assert "same time step" not in said
    (earlier / CONTROL).write_text(control.replace("TIMESTEP=1h",
                                                   "TIMESTEP=3h"))
    with pytest.raises(EF5Error, match="steps of 3h.*1h"):
        again(built, tmp_path, warm(earlier / "states"), name="b")
    (earlier / CONTROL).unlink()
    _, said = again(built, tmp_path, warm(earlier / "states"), name="c")
    assert "note: " in said and "same time step" in said


def test_no_state_at_the_end(built, tmp_path):
    folder, _ = again(built, tmp_path, settled("output.state_at_end", False))
    task = section(folder / CONTROL, "task")
    assert "time_state" not in task and "states" not in task
    assert not (folder / STATES).exists()
    # one at the start is read all the same
    states(tmp_path / "earlier", read_case(built / "standard_case"),
           "20160601_0000")
    settings = warm(tmp_path / "earlier")
    settings["output"] = {"state_at_end": False}
    folder, _ = again(built, tmp_path, settings, name="warm")
    task = section(folder / CONTROL, "task")
    assert "time_state" not in task and task["states"] == [STATES]
    assert len(list((folder / STATES).iterdir())) == 4


def test_a_state_with_more_water_than_the_soil_takes(built, tmp_path):
    case = read_case(built / "standard_case")
    inside = case.fields["basin_mask"].values == 1
    full = read(built / "ef5" / "parameters" / "wm.tif")
    ten = tuple(np.argwhere(inside)[:10].T)

    def start(more):
        def water(values):
            values = np.where(inside, full, values)
            values[ten] += more
            return values
        folder = states(tmp_path / f"{more} more", case, "20160601_0000",
                        crest_SM=water)
        return again(built, tmp_path, warm(folder), name=f"with {more}")[1]
    # a soil that is full, but for the rounding of a 4-byte float
    assert "than wm" not in start(1e-5)
    said = start(3)
    assert f"note: in 10 of the {inside.sum()} cells" in said
    assert f"{30 / inside.sum():.3g} mm over the basin" in said


def test_a_start_with_snow_on_the_ground(built, tmp_path):
    case = read_case(built / "standard_case")
    states(tmp_path / "earlier", case, snow=True)
    settings = warm(tmp_path / "earlier", SNOWY, stamp="20151001_0000")
    folder, said = again(built, tmp_path, settings)
    assert sorted(p.name for p in (folder / STATES).iterdir()) == sorted(
        f"{name}_20160601_0000.tif" for name in (
            "crest_SM", "kwr_IR", "kwr_pCQ", "kwr_pOQ", *SNOW_STATES))
    for name in SNOW_STATES:
        assert (folder / STATES / f"{name}_20160601_0000.tif").read_bytes(
            ) == (tmp_path / "earlier" / f"{name}_20151001_0000.tif"
                  ).read_bytes()
    # 1.5 mm of ice and as much water
    assert "the given state has 3 mm of water in the snow" in said
    assert "note: the given state" not in said and "cold start" not in said
    assert check_inputs(folder / CONTROL) == []
    # a part that is missing later
    (folder / STATES / "snow17_wq_20160601_0000.tif").unlink()
    broken(folder, "snow17_wq_20160601_0000.tif", "missing")


@pytest.mark.parametrize("name, change, said", [
    ("snow17_wi", lambda v: np.where(v > 0, -1, v), "below 0"),
    ("snow17_deficit", lambda v: np.where(v > 0, np.nan, v), "no value"),
    ("snow17_ati", lambda v: np.where(v > -9, 0.5, v), "above 0"),
    ("snow17_ati", lambda v: np.where(v > -9, -270, v), "below -100"),
    ("snow17_wq", lambda v: v[:-1], "rows")])
def test_a_state_of_the_snow_that_does_not_fit(name, change, said, built,
                                               tmp_path):
    case = read_case(built / "standard_case")
    states(tmp_path / "earlier", case, "20160601_0000", snow=True,
           **{name: change})
    with pytest.raises(EF5Error) as exc:
        again(built, tmp_path, warm(tmp_path / "earlier", SNOWY))
    assert name in str(exc.value) and said in str(exc.value)


def test_the_state_of_a_run_without_snow(built, tmp_path):
    """EF5 would begin without snow and say so in its log alone."""
    states(tmp_path / "earlier", read_case(built / "standard_case"),
           "20160601_0000")
    with pytest.raises(EF5Error, match="snow17_wi_20160601_0000.tif.*missing"):
        again(built, tmp_path, warm(tmp_path / "earlier", SNOWY))


def test_snow_that_a_run_without_it_leaves_out(built, tmp_path):
    states(tmp_path / "earlier", read_case(built / "standard_case"),
           "20160601_0000", snow=True)
    folder, said = again(built, tmp_path, warm(tmp_path / "earlier"))
    line, = lines_of(said, "in the snow")
    assert line.startswith("note: ") and " 3 mm " in line
    assert "leaves it out" in line
    assert len(list((folder / STATES).iterdir())) == 4


def test_directions_that_run_in_a_circle(built, tmp_path):
    """They are found first. The slope of a cell goes down the way of its
    water to a lower one, and in a circle that would never end."""
    def turned(case):
        codes = case.fields["flow_direction"].values
        row, col = np.argwhere(codes == 4)[0]           # it drains south
        codes[row + 1, col] = 64                        # and back again
    with pytest.raises(EF5Error, match="basin cells do not drain to"):
        again(built, tmp_path, change=turned)


def test_a_build_looks_at_what_it_wrote(built, tmp_path, monkeypatch):
    def all_but_one(case, period, folder, lapse_rate):
        write_forcing(case, period, folder, lapse_rate)
        (folder / RAIN).unlink()
    monkeypatch.setattr("casewright.ef5.input_set.write_forcing",
                        all_but_one)
    with pytest.raises(EF5Error, match="could not run.*\n.*" + RAIN[7:]):
        again(built, tmp_path)


# ------------------------- the looks before a run ----------------------
def broken(folder, *said):
    """The one thing that is wrong with a folder; EF5 is not started."""
    found, = check_inputs(folder / CONTROL)
    for text in said:
        assert text in found, found
    ran = folder.parent / "ran"
    stand_in = program(folder.parent, GOOD_LOG)
    stand_in.write_text(stand_in.read_text() + f"open({str(ran)!r}, 'w')\n")
    with pytest.raises(EF5Error, match="was not started"):
        run_ef5(stand_in, folder / CONTROL)
    assert not ran.exists()


def rewrite(path, change=lambda v: v, **profile):
    """Write a grid again with other values or in another form."""
    with rasterio.open(path) as src:
        values, form = src.read(1), dict(src.profile)
    for key in ("blockxsize", "blockysize", "interleave"):
        form.pop(key, None)
    form.update(profile)
    values = change(values)
    form.update(height=values.shape[0], width=values.shape[1])
    with rasterio.open(path, "w", **form) as dst:
        dst.write(values.astype(form["dtype"]), 1)


def without_a_cell(values):
    values = values.copy()
    row, col = np.argwhere(values != -9999)[100]
    values[row, col] = -9999
    return values


def without_a_half(values):
    values = values.copy()
    values[:len(values) // 2] = -9999
    return values


RAIN = "precip/precip_2016060107.tif"


def test_a_grid_over_half_of_the_basin(folder):
    rewrite(folder / RAIN, without_a_half)
    broken(folder, RAIN, "cells of the basin have no value")


@pytest.mark.parametrize("name", [RAIN, "pet/pet_2016060200.tif",
                                  "parameters/wm.tif"])
@pytest.mark.parametrize("change, said", [
    (without_a_cell, "1 cell of the basin has no value"),
    (lambda v: np.where(v == v[45, 45], np.nan, v), "no value"),
    (lambda v: v[:, :-1], "rows")])
def test_a_cell_without_a_value(name, change, said, folder):
    rewrite(folder / name, change)
    broken(folder, name, said)


@pytest.mark.parametrize("name", [RAIN, "parameters/fc.tif"])
def test_a_grid_at_another_place(name, folder):
    """EF5 takes any grid with as many rows and columns cell by cell."""
    with rasterio.open(folder / name) as src:
        there = src.transform
    rewrite(folder / name, transform=from_origin(
        there.c + 3 * there.a, there.f, there.a, there.a))
    broken(folder, name, "3 cells", "of the DEM")


@pytest.mark.parametrize("east, north, said", [
    (1, 0, "lies 1 cell away"), (0, -1, "lies 1 cell away"),
    (0.11, 0, "lies 0.11 cells away"), (0, 0.11, "lies 0.11 cells away"),
    (0.09, 0, None), (0, -0.09, None)])
def test_a_grid_a_little_beside_its_place(east, north, said, folder):
    """A tenth of a cell is a matter of rounding. One cell is a mistake."""
    with rasterio.open(folder / RAIN) as src:
        there = src.transform
    rewrite(folder / RAIN, transform=from_origin(
        there.c + east * there.a, there.f + north * there.a, there.a,
        there.a))
    if said:
        broken(folder, RAIN, said)
    else:
        assert check_inputs(folder / CONTROL) == []


COLD_HOUR = "temp/temp_2016060107.tif"


@pytest.mark.parametrize("change, said", [
    (without_a_cell, "1 cell of the basin has no value, which EF5 reads as "
                     "0 degC"),
    (lambda v: np.where(v == -9999, v, v + 273.15), "above 70"),
    (lambda v: np.where(v == -9999, v, v - 273.15), "below -100"),
    (lambda v: v[:, :-1], "rows")])
def test_a_temperature_that_cannot_be(change, said, cold):
    rewrite(cold / COLD_HOUR, change)
    broken(cold, COLD_HOUR, said)


@pytest.mark.parametrize("name", [COLD_HOUR, "terrain/dem.tif"])
def test_a_missing_file_of_the_temperature(name, cold):
    (cold / name).unlink()
    broken(cold, name.rpartition("/")[2], "missing")


def test_a_basin_below_the_sea(cold):
    """The heights of the temperature may have any sign."""
    rewrite(cold / "terrain" / "dem.tif", lambda v: np.where(
        v == -9999, v, v - 2000))
    assert check_inputs(cold / CONTROL) == []


def test_the_temperature_is_no_matter_without_snow(folder):
    """EF5 does not open what the task does not ask for."""
    path = folder / CONTROL
    path.write_text(path.read_text() + "\n[TempForcing temp]\nTYPE=TIF\n"
                    "FREQ=1h\nLOC=nowhere\nNAME=none.tif\n")
    assert check_inputs(path) == []


def test_a_place_that_stands_in_another_file(folder):
    """GDAL believes a file beside a raster rather than the raster. EF5 does
    not know it."""
    with rasterio.open(folder / RAIN) as src:
        there = src.transform
    rewrite(folder / RAIN, transform=from_origin(
        there.c + 3 * there.a, there.f, there.a, there.a))
    (folder / f"{RAIN}.aux.xml").write_text(
        "<PAMDataset><GeoTransform>" + ", ".join(
            f"{v:.17g}" for v in there.to_gdal())
        + "</GeoTransform></PAMDataset>")
    with rasterio.open(folder / RAIN) as src:
        assert src.transform.almost_equals(there, 1e-6)
    broken(folder, RAIN, "3 cells", "of the DEM")


@pytest.mark.parametrize("wide, high, fits", [
    (10, 10, False), (0.11, 0, False), (0, 0.11, False), (-0.11, 0, False),
    (0.09, 0.09, True), (0, -0.09, True)])
def test_a_grid_with_other_cells(wide, high, fits, folder):
    """By how many cells it is too wide and too high in all."""
    with rasterio.open(folder / RAIN) as src:
        there, (rows, columns) = src.transform, src.shape
    rewrite(folder / RAIN, transform=from_origin(
        there.c, there.f, there.a * (1 + wide / columns),
        there.a * (1 + high / rows)))
    if fits:
        assert check_inputs(folder / CONTROL) == []
    else:
        broken(folder, RAIN, "has cells of", "of the DEM")


@pytest.mark.parametrize("name", [
    RAIN, "pet/pet_2016060101.tif", "parameters/under.tif"])
def test_a_missing_file(name, folder):
    (folder / name).unlink()
    broken(folder, name.rpartition("/")[2], "missing")


@pytest.mark.parametrize("name", [RAIN, "parameters/b.tif"])
@pytest.mark.parametrize("form, said", [
    (dict(dtype="float64"), "float64"), (dict(dtype="int16"), "int16"),
    (dict(tiled=True, blockxsize=16, blockysize=16), "tiles"),
    (dict(tiled=True, blockxsize=256, blockysize=256), "tiles"),
    (dict(interleave="band"), "PlanarConfiguration 2"),
    (dict(compress="zstd"), "compression")])
def test_a_file_in_a_form_that_ef5_does_not_read(name, form, said, folder):
    rewrite(folder / name, lambda v: np.where(v > 1e5, 1e4, v), **form)
    broken(folder, name, said)


def test_a_file_that_is_no_raster(folder):
    (folder / RAIN).write_text("nothing")
    broken(folder, RAIN, "cannot be read")


def test_a_nought_in_a_parameter(folder):
    """EF5 reads it as 0.01."""
    rewrite(folder / "parameters" / "b.tif",
            lambda v: np.where(v > 0, 0, v))
    broken(folder, "parameters/b.tif", "0.01")
    # in a forcing it is a number like others


def test_values_that_cannot_be(folder):
    rewrite(folder / RAIN, lambda v: np.where(v == v[45, 45], -1, v))
    broken(folder, RAIN, "below 0")


def test_a_path_with_a_space(folder):
    path = folder / CONTROL
    (folder / "precip").rename(folder / "rain and snow")
    path.write_text(path.read_text().replace("LOC=precip",
                                             "LOC=rain and snow"))
    broken(folder, "rain and snow", "first space")


def test_a_run_that_was_made_before(folder):
    """EF5 adds the discharge of a second run to that of the first."""
    (folder / DISCHARGE).write_text("2016-06-01 01:00,outlet,1.0\n")
    broken(folder, DISCHARGE, "adds")


@pytest.mark.parametrize("name", [OUTPUT, STATES])
def test_a_folder_to_write_to_that_is_not_there(name, folder):
    (folder / name).rmdir()
    broken(folder, name, "no folder")


def test_a_part_of_the_state_is_missing(built, tmp_path):
    case = read_case(built / "standard_case")
    states(tmp_path / "earlier", case, "20160601_0000")
    folder, _ = again(built, tmp_path, warm(tmp_path / "earlier"))
    assert check_inputs(folder / CONTROL) == []
    (folder / STATES / "kwr_IR_20160601_0000.tif").unlink()
    broken(folder, "kwr_IR_20160601_0000.tif", "missing")


@pytest.mark.parametrize("name, what", [
    ("ddm.asc", "flow directions"), ("fam.asc", "drainage areas")])
def test_terrain_that_lies_elsewhere(name, what, folder):
    path = folder / "terrain" / name
    head, _, rest = path.read_text().partition("xllcorner")
    at, _, rest = rest.partition("\n")
    path.write_text(f"{head}xllcorner {float(at) + 30}\n{rest}")
    broken(folder, what, "different grids")


def test_a_gauge_outside_the_basin(folder):
    path = folder / CONTROL
    path.write_text(path.read_text().replace("CELLX=", "CELLX=1"))
    broken(folder, "gauge", "outside the basin")


def test_many_faults_are_told_at_once_and_briefly(folder):
    for path in (folder / "precip").iterdir():
        rewrite(path, without_a_half)
    (folder / "parameters" / "wm.tif").unlink()
    found = check_inputs(folder / CONTROL)
    assert len(found) == 2
    assert "24 files" in found[0] or "24 files" in found[1]


def test_a_run_from_the_folder(folder):
    """The program starts in the folder of the control file and gets its
    name, so that a space in the path does no harm."""
    folder = folder.rename(folder.parent / "a b")
    stand_in = folder.parent / "ef5.py"
    program(folder.parent, GOOD_LOG).rename(stand_in)
    stand_in.write_text(stand_in.read_text().replace(
        "import os, sys", "import os, sys\n"
        "assert sys.argv[1:] == ['control.txt'], sys.argv\n"
        "assert os.path.basename(os.getcwd()) == 'a b'", 1))
    run_ef5(stand_in, folder / CONTROL)
    assert (folder / "ef5.log").read_text() == GOOD_LOG + "\n"


@pytest.mark.parametrize("word", ["WARNING", "ERROR"])
def test_the_log_may_warn_of_nothing(word, folder):
    stand_in = program(folder.parent, GOOD_LOG + f"\x1b[33m{word}:x.cpp(3): "
                       "\x1b[0mtoo large\n")
    with pytest.raises(EF5Error, match="too large"):
        run_ef5(stand_in, folder / CONTROL)


def test_ef5_says_that_it_missed_a_file(folder):
    with pytest.raises(EF5Error, match="missingQPE is 2"):
        run_ef5(program(folder.parent, GOOD_LOG, missing=2),
                folder / CONTROL)


# --------------------------- the configuration -------------------------
def test_the_settings_of_ef5(tmp_path):
    config = parse_config(whole(), tmp_path)
    assert config.models == ("ef5",) and config.dhsvm is None
    given = config.ef5
    assert given.parameters == {
        k: v if v == DERIVED else float(v) for k, v in GIVEN.items()}
    assert (given.snow, given.roughness, given.start, given.streamflow,
            given.state_at_end) == ("none", 0.1, None, "outlets", True)
    both = parse_config(whole(models={"ef5": EF5, "dhsvm": DHSVM}), tmp_path)
    assert both.ef5 == given and both.dhsvm is not None


def test_a_raster_a_start_and_the_output(tmp_path):
    settings = settled("parameters.im", {"path": "im.tif", "factor": 2,
                                         "source": "NLCD"})
    settings.update(
        start={"folder": "warm", "stamp": "20151001_0000"},
        output={"streamflow": "all", "state_at_end": False},
        overland_manning_n={"forest": 0.1, "meadow": 0.3})
    del settings["parameters"]["iwu"]
    given = parse_config(whole(settings), tmp_path).ef5
    assert given.parameters["im"] == Raster(
        (tmp_path / "im.tif").resolve(), 2.0, ("NLCD", "", ""))
    assert "iwu" not in given.parameters
    assert given.start.folder == (tmp_path / "warm").resolve()
    assert given.start.stamp == "20151001_0000"
    assert (given.streamflow, given.state_at_end) == ("all", False)
    assert given.roughness == {"forest": 0.1, "meadow": 0.3}


@pytest.mark.parametrize("place, value, key, said", [
    ("snow", REMOVE, "snow", "is missing"),
    ("snow", "snow-17", "snow", "must be one of none, snow17"),
    ("start", REMOVE, "start", "is missing"),
    ("start", "warm", "start", "must be cold, or"),
    ("start", {"folder": "x", "stamp": "10.01.2015.00.00.00"},
     "start.stamp", "20151001_0000"),
    ("wm", 100, "wm", "unknown key"),
    ("parameters", REMOVE, "parameters", "is missing"),
    ("parameters", 3, "parameters", "must be a mapping"),
    ("parameters.wm", REMOVE, "parameters.wm", "is missing"),
    ("parameters.leaki", REMOVE, "parameters.leaki", "is missing"),
    ("parameters.wmm", 1, "parameters.wmm", "unknown key"),
    ("parameters.isu", 0, "parameters.isu", "unknown key"),
    ("parameters.wm", 0.12, "parameters.wm", "from 1 to 5000 mm"),
    ("parameters.wm", True, "parameters.wm", "must be a number"),
    ("parameters.wm", float("nan"), "parameters.wm", "must be a number"),
    ("parameters.wm", float("inf"), "parameters.wm", "must be a number"),
    ("parameters.wm", "from the case", "parameters.wm", "derived"),
    ("parameters.ke", "derived", "parameters.ke", "cannot be derived"),
    ("parameters.im", 101, "parameters.im", "from 0 to 100 %"),
    ("parameters.iwu", {"path": "iwu.tif"}, "parameters.iwu",
     "must be a number"),
    ("parameters.wm", {"path": "wm.tif", "units": "m"},
     "parameters.wm.units", "unknown key"),
    ("parameters.wm", {"factor": 2}, "parameters.wm.path", "is missing"),
    ("parameters.wm", {"path": "a", "factor": 0}, "parameters.wm.factor",
     "positive"),
    ("overland_manning_n", REMOVE, "overland_manning_n", "is missing"),
    ("overland_manning_n", 0, "overland_manning_n", "positive"),
    ("overland_manning_n", 30, "overland_manning_n", "at most 5"),
    ("overland_manning_n", {}, "overland_manning_n", "vegetation class"),
    ("overland_manning_n", {"forest": -1}, "overland_manning_n.forest",
     "positive"),
    ("output", 3, "output", "must be a mapping"),
    ("output.maps", [], "output.maps", "unknown key"),
    ("output.streamflow", "some", "output.streamflow", "outlets, all"),
    ("output.state_at_end", 1, "output.state_at_end", "true or false")])
def test_mistakes_in_the_settings(place, value, key, said, tmp_path):
    settings = settled(place, value)
    if place == "start" and isinstance(value, dict):
        del settings["parameters"]["iwu"]
    found, = problems(whole(settings), tmp_path)
    assert found.startswith(f"models.ef5.{key}: "), found
    assert said in found, found


def test_keys_that_would_be_read_by_nothing(tmp_path):
    settings = settled("start", {"folder": "warm"})
    found, = problems(whole(settings), tmp_path)
    assert found.startswith("models.ef5.parameters.iwu: is not used")
    found, = problems(whole(settled("parameters.alpha0", 2)), tmp_path)
    assert found.startswith("models.ef5.overland_manning_n: is not used")


def test_the_settings_of_the_snow(tmp_path):
    given = parse_config(whole(SNOWY), tmp_path).ef5
    assert (given.snow, given.lapse_rate) == ("snow17", -0.0065)
    assert given.has_snow and not parse_config(whole(), tmp_path).ef5.has_snow
    assert given.parameters == {
        k: v if v == DERIVED else float(v)
        for k, v in {**GIVEN, **MELT}.items()}
    assert parse_config(whole(), tmp_path).ef5.lapse_rate is None


@pytest.mark.parametrize("place, value, key, said", [
    ("temperature_lapse_rate", REMOVE, "temperature_lapse_rate",
     "is missing"),
    ("temperature_lapse_rate", "steep", "temperature_lapse_rate",
     "must be a number"),
    # what has to be there depends on this one, so nothing is said of that
    ("snow", REMOVE, "snow", "is missing"),
    ("snow", "snow-17", "snow", "must be one of none, snow17"),
    # degC for each km
    ("temperature_lapse_rate", -6.5, "temperature_lapse_rate", "-0.02"),
    ("parameters.mfmin", REMOVE, "parameters.mfmin", "is missing"),
    ("parameters.mfmin", "derived", "parameters.mfmin", "cannot be derived"),
    ("parameters.plwhc", 4, "parameters.plwhc", "from 0 to 0.4"),
    ("parameters.tipm", 1.5, "parameters.tipm", "from 0 to 1"),
    ("parameters.scf", 0, "parameters.scf", "from 0.1 to 5"),
    ("parameters.pxtemp", 1, "parameters.pxtemp", "unknown key"),
    ("parameters.mfmin", 1.3, "parameters",
     "mfmin, 1.3, is above mfmax, 1.2")])
def test_mistakes_in_the_settings_of_the_snow(place, value, key, said,
                                              tmp_path):
    found, = problems(whole(settled(place, value, SNOWY)), tmp_path)
    assert found.startswith(f"models.ef5.{key}: "), found
    assert said in found, found


def test_a_melt_factor_of_0(tmp_path):
    """In December it may be; EF5 divides by that of June."""
    settings = settled("parameters.mfmin", 0, SNOWY)
    given = parse_config(whole(settings), tmp_path).ef5.parameters
    assert given["mfmin"] == 0
    settings["parameters"]["mfmax"] = 0
    found, = problems(whole(settings), tmp_path)
    assert found.startswith("models.ef5.parameters.mfmax: must be ")
    assert "from 0.01 to 20" in found


def test_settings_of_the_snow_where_there_is_none(tmp_path):
    settings = settled("snow", "none", SNOWY)
    found = problems(whole(settings), tmp_path)
    assert sorted(text.partition(": ")[0] for text in found) == sorted(
        f"models.ef5.{name}" for name in (
            "temperature_lapse_rate", *(f"parameters.{k}" for k in MELT)))
    assert all("is not used" in text for text in found)


def test_the_sections_that_ef5_needs(tmp_path):
    found = problems(whole(forcing=REMOVE), tmp_path)
    assert "models.ef5: the input files of EF5 need the section forcing" \
        in found
    # the vegetation needs a soil too
    found, = problems(whole(soil=REMOVE, vegetation=REMOVE), tmp_path)
    assert found.startswith("models.ef5: wm, b, fc, under, leaki cannot be "
                            "derived without the section soil")
    flat = copy.deepcopy(whole()["soil"])
    del flat["depth"]
    found, = problems(whole(soil=flat), tmp_path)
    assert found.startswith("models.ef5: under and leaki cannot be derived "
                            "without the section soil.depth")


def test_sections_that_nothing_is_derived_from(tmp_path):
    """Numbers alone need the forcing and the network."""
    settings = settled()
    settings["parameters"].update(wm=100, b=1, fc=5, under=0.1, leaki=0.5)
    assert parse_config(whole(settings, soil=REMOVE, vegetation=REMOVE),
                        tmp_path).ef5 is not None
    # one roughness for all, or one for each class of the vegetation
    settings["overland_manning_n"] = {"forest": 0.1}
    found, = problems(whole(settings, soil=REMOVE, vegetation=REMOVE),
                      tmp_path)
    assert found.startswith("models.ef5.overland_manning_n: ")
    assert "section vegetation" in found


def test_the_wind_needs_a_height(tmp_path):
    found, = problems(whole(forcing=FORCING), tmp_path)
    assert found.startswith("models.ef5: ")
    assert "forcing.wind_height_m" in found


@pytest.mark.parametrize("pair", [("alpha", "beta"), ("under", "leaki")])
def test_two_parameters_that_are_one_equation(pair, tmp_path):
    for name in pair:
        found, = problems(whole(settled(f"parameters.{name}", 0.7)),
                          tmp_path)
        assert " and ".join(pair) + " are one equation" in found
    settings = settled(f"parameters.{pair[0]}", 0.7)
    settings["parameters"][pair[1]] = 0.6
    assert parse_config(whole(settings), tmp_path).ef5 is not None


def test_ef5_without_settings(tmp_path):
    config = parse_config(whole(models={"ef5": None}), tmp_path)
    assert config.ef5 is None and config.models == ("ef5",)
    found, = problems(whole("yes"), tmp_path)
    assert found.startswith("models.ef5: must be a mapping")


# --------------------------- the command line --------------------------
def test_build_and_validate_say_what_they_do(tmp_path, capsys):
    path = camp_branch(tmp_path, models={"ef5": EF5}, forcing=WEATHER)
    assert main(["validate", str(path)]) == 0
    said = capsys.readouterr().out
    assert "  ef5        cold start, no snow; " in said
    assert "derived: wm, b, fc, under, leaki, alpha, beta, alpha0" in said
    path.write_text(yaml.safe_dump({
        **yaml.safe_load(path.read_text()), "models": {"ef5": SNOWY}}))
    assert main(["validate", str(path)]) == 0
    assert "  ef5        cold start, Snow-17; " in capsys.readouterr().out
    path.write_text(yaml.safe_dump({
        **yaml.safe_load(path.read_text()), "models": {"ef5": EF5}}))
    assert main(["build", str(path)]) == 0
    said = capsys.readouterr().out
    folder = tmp_path / "out" / "ef5"
    assert f"wrote {folder}" in said
    assert f"start EF5 in that folder: ef5 {CONTROL} > ef5.log" in said
    assert "reference evapotranspiration: " in said
    assert "not made yet" not in said
    # nothing is overwritten
    shutil.rmtree(tmp_path / "out" / "standard_case")
    assert main(["build", str(path)]) == 1
    assert f"{folder} exists" in capsys.readouterr().err
    assert not (tmp_path / "out" / "standard_case").exists()


def test_both_models_from_one_configuration(tmp_path, capsys):
    path = camp_branch(tmp_path, models={"dhsvm": DHSVM, "ef5": EF5},
                       forcing=WEATHER)
    assert main(["build", str(path)]) == 0
    said = capsys.readouterr().out
    for name in ("dhsvm", "ef5"):
        assert (tmp_path / "out" / name).is_dir()
        assert f"wrote {tmp_path / 'out' / name}" in said


def test_all_or_nothing(tmp_path, capsys):
    """A model that fails leaves no folder of the others behind."""
    settings = settled("overland_manning_n", {"nowhere": 0.1})
    path = camp_branch(tmp_path, models={"dhsvm": DHSVM, "ef5": settings},
                       forcing=WEATHER)
    assert main(["build", str(path)]) == 1
    assert "overland_manning_n" in capsys.readouterr().err
    assert not list((tmp_path / "out").glob("*"))


def test_ef5_without_settings_gets_the_standard_case_alone(tmp_path, capsys):
    path = camp_branch(tmp_path, models={"ef5": None}, forcing=WEATHER)
    assert main(["validate", str(path)]) == 0
    assert "no settings: no input files" in capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    assert "models.ef5 has no settings" in capsys.readouterr().out
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == [
        "build.txt", "build.yaml", "standard_case"]
    # the case has what a model needs once there is one that needs it
    case = read_case(tmp_path / "out" / "standard_case")
    assert "reference_evapotranspiration" not in case.forcing.values


def test_the_example_shows_the_settings_of_ef5(tmp_path):
    """What stands in the comments of the example is a configuration that is
    read, once its section is put in force."""
    lines = template_text().splitlines()
    first = next(i for i, line in enumerate(lines)
                 if line.startswith("  # ef5:"))
    block = []
    for line in lines[first:]:
        if not line.startswith("  #"):
            break
        block.append("  " + line[4:])
    data = yaml.safe_load("models:\n" + "\n".join(block))
    whole_ = yaml.safe_load(template_text())
    whole_["models"]["ef5"] = data["models"]["ef5"]
    given = parse_config(whole_, tmp_path).ef5
    assert set(given.parameters) == set(PARAMETERS)


def test_a_step_that_ends_on_no_full_hour(built, tmp_path):
    """Names and times have minutes then."""
    case = read_case(built / "standard_case")
    config = parse_config(whole(), tmp_path)
    start = datetime(2016, 6, 1, 0, 30, tzinfo=UTC)
    object.__setattr__(case.forcing, "start", start)
    period = type(config.period)(start, start + timedelta(days=1),
                                 config.period.timestep)
    folder = tmp_path / "a"
    folder.mkdir()
    write_input_set(case, config.ef5, period, folder)
    task = section(folder / CONTROL, "task")
    assert (task["timestep"], task["time_begin"]) == (
        ["60u"], ["201606010030"])
    assert (folder / "precip" / "precip_201606010130.tif").is_file()
    assert check_inputs(folder / CONTROL) == []


def test_the_files_are_named_as_the_control_file_says(built):
    control = read_control(built / "ef5" / CONTROL)
    kinds = {kind for kind, _ in control}
    assert {"basic", "task", "gauge"} <= kinds
