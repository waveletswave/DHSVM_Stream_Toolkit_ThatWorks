"""EF5's terrain files, the uniform-rain case, and what the checks catch.

EF5 itself is not run here: scripts/acceptance/t10_ef5_uniform_rain.py does.
A small program that prints EF5's lines stands in for it.
"""

import sys
from datetime import datetime, timedelta

import numpy as np
import pytest
from test_routing import configuration

from casewright.config import load_config
from casewright.ef5.check import (EF5_STEPS, check_inputs, check_log,
                                  forcing_names, length, moment,
                                  read_control, run_ef5, states_in_log,
                                  version_in_log)
from casewright.ef5.terrain import (EF5Error, count_reaching, read_ascii,
                                    write_terrain)
from casewright.ef5.uniform_rain import run_uniform_rain, write_uniform_rain
from casewright.grid import RegularGrid
from casewright.standard_case import ESRI_STEPS
from casewright.terrain import terrain_case

GOOD_LOG = "INFO: Walked 4276 (out of 4276) nodes for outlet!\n"


@pytest.fixture
def case(tmp_path):
    return terrain_case(load_config(configuration(tmp_path)))[0]


def program(tmp_path, text, status=0, flow=None, missing=0):
    """A stand-in for EF5 that prints ``text``, may write a hydrograph, and
    writes at its end how many steps had no precipitation; None: it does not
    get there."""
    path = tmp_path / "program"
    lines = [f"#!{sys.executable}", "import os, sys", f"print({text!r})"]
    if missing is not None:
        lines += [
            "place = 'output/' if os.path.isdir('output') else ''",
            "open(place + 'results.json', 'w').write("
            f"'{{\\n\"missingQPE\": {missing},\\n\"missingQPF\": 0\\n}}')"]
    if flow is not None:
        table = "Time,Discharge\n" + "".join(f"t,{v}\n" for v in flow)
        lines.append(f"open('ts.outlet.crest.csv', 'w').write({table!r})")
    path.write_text("\n".join([*lines, f"sys.exit({status})"]) + "\n")
    path.chmod(0o755)
    return path


# ------------------------------ terrain --------------------------------
def test_terrain_files(case, tmp_path):
    outlet = write_terrain(case, tmp_path / "ef5")
    mask = case.fields["basin_mask"].values == 1
    dem, header = read_ascii(tmp_path / "ef5" / "dem.asc")
    codes, _ = read_ascii(tmp_path / "ef5" / "ddm.asc")
    cells, _ = read_ascii(tmp_path / "ef5" / "fam.asc")
    for values in (dem, codes, cells):
        assert ((values != -9999) == mask).all()
    # the original elevation, to the millimetre
    assert np.abs(dem - case.fields["elevation"].values)[mask].max() < 6e-4
    assert float(header["cellsize"]) == pytest.approx(case.grid.dx, abs=1e-9)
    assert float(header["yllcorner"]) == pytest.approx(
        case.grid.north - case.grid.rows * case.grid.dy, abs=1e-5)
    assert cells[outlet] == mask.sum() == cells[mask].max()
    assert count_reaching(codes, mask, outlet, ESRI_STEPS) == mask.sum()
    row, col = (a + b for a, b in zip(outlet, ESRI_STEPS[codes[outlet]]))
    assert not mask[row, col]


@pytest.mark.parametrize("direction", ["none", "inwards"])
def test_the_outlet_always_leads_out(case, tmp_path, direction):
    row, col = case.network.outlets.loc[0, ["row", "col"]].astype(int)
    mask = case.fields["basin_mask"].values == 1
    inwards = next(c for c, (r, k) in ESRI_STEPS.items()
                   if mask[row + r, col + k])
    case.fields["flow_direction"].values[row, col] = \
        0 if direction == "none" else inwards
    write_terrain(case, tmp_path / "ef5")
    codes, _ = read_ascii(tmp_path / "ef5" / "ddm.asc")
    step = ESRI_STEPS[codes[row, col]]
    assert not mask[row + step[0], col + step[1]]


def test_cases_that_ef5_cannot_take(case, tmp_path):
    grid = case.grid
    case.grid = RegularGrid(grid.crs, grid.west, grid.north, grid.dx,
                            grid.dy * 2, grid.rows, grid.cols)
    with pytest.raises(EF5Error, match="square cells"):
        write_terrain(case, tmp_path / "ef5")
    case.grid = grid
    head = case.network.channel_cells.iloc[0]
    case.fields["flow_direction"].values[int(head.row), int(head.col)] = 0
    with pytest.raises(EF5Error, match="do not drain to the outlet"):
        write_terrain(case, tmp_path / "ef5")
    case.network = None
    with pytest.raises(EF5Error, match="one outlet; this has 0"):
        write_terrain(case, tmp_path / "ef5")
    assert not (tmp_path / "ef5").exists()


def test_cells_in_a_circle_do_not_arrive():
    codes = np.array([[1, 1, 1], [1, 16, 1]])
    mask = np.ones((2, 3), dtype=bool)
    assert count_reaching(codes, mask, (0, 2), ESRI_STEPS) == 3


# ------------------------------- checks --------------------------------
def test_a_good_case_has_no_problems(case, tmp_path):
    control = write_uniform_rain(case, tmp_path / "ef5", days=2)
    assert check_inputs(control) == []
    assert len(list((tmp_path / "ef5" / "precip").iterdir())) == 48


def test_the_encoding_must_be_the_declared_one(case, tmp_path):
    control = write_uniform_rain(case, tmp_path / "ef5", days=1)
    text = control.read_text()
    # ESRI codes under EF5's name: 16 to 128 do not exist there
    control.write_text(text.replace("ESRIDDM=true", "ESRIDDM=false"))
    assert "are not codes of the encoding" in check_inputs(control)[0]
    # GRASS codes under EF5's name: every code exists, no water arrives
    path = tmp_path / "ef5" / "ddm.asc"
    lines = path.read_text().splitlines()
    grass = {"128": "1", "64": "2", "32": "3", "16": "4", "8": "5",
             "4": "6", "2": "7", "1": "8", "-9999": "-9999"}
    own = {str(e): str(k) for e, s in ESRI_STEPS.items()
           for k, t in EF5_STEPS.items() if s == t} | {"-9999": "-9999"}
    for table, said in ((grass, "cells lead to the gauge"), (own, None)):
        path.write_text("\n".join(lines[:6] + [
            " ".join(table[v] for v in line.split()) for line in lines[6:]]))
        found = check_inputs(control)
        assert said in found[0] if said else found == []


def test_missing_forcing_is_found_before_the_run(case, tmp_path):
    control = write_uniform_rain(case, tmp_path / "ef5", days=2)
    (tmp_path / "ef5" / "precip" / "P_2023060101.asc").unlink()
    (tmp_path / "ef5" / "pet" / "PET_20230603.asc").unlink()
    rain, pet = check_inputs(control)
    assert "precip: 1 files are missing" in rain and "P_2023060101" in rain
    assert "pet: 1 files are missing" in pet
    with pytest.raises(EF5Error, match="was not started"):
        run_ef5(program(tmp_path, GOOD_LOG), control)


def test_files_carry_the_end_of_their_interval():
    assert forcing_names("P_YYYYMMDDHH", "1h", "202306010000",
                         "202306010300") == ["P_2023060101", "P_2023060102",
                                             "P_2023060103"]
    # 25 hours in steps of 6: the last file ends after the run
    assert forcing_names("DDHH", "6h", "20230601", "2023060201")[-1] == "0206"
    # a run in June takes July's PET, and a winter turns the year
    assert forcing_names("PET_MM", "1m", "20230601", "20230611") == ["PET_07"]
    assert forcing_names("PET_MM", "m", "20231101", "20240201") == [
        "PET_12", "PET_01", "PET_02"]
    with pytest.raises(EF5Error, match="not supported"):
        forcing_names("YYYY", "1y", "2023", "2024")


def test_times_and_steps_of_a_control_file():
    assert length("h") == length("1H") == timedelta(hours=1)
    assert length("30u") == timedelta(minutes=30)
    assert moment("20161001") == datetime(2016, 10, 1)
    assert moment("201610010630") == datetime(2016, 10, 1, 6, 30)
    for read, text in ((length, "1 h"), (length, "1hour"), (length, ""),
                       (moment, "2016-10-01"), (moment, "20161301")):
        with pytest.raises(EF5Error, match=f"{text} is no time"):
            read(text)


def test_a_control_file_that_makes_no_sense(tmp_path):
    path = tmp_path / "control.txt"
    path.write_text("[Basic]\nDEM=a # a note\nnonsense\n")
    with pytest.raises(EF5Error, match="line 3"):
        read_control(path)
    path.write_text("[Basic]\nDEM=a # a note\n")
    assert read_control(path) == {("basic", ""): {"dem": "a"}}
    with pytest.raises(EF5Error, match=r"one section \[gauge\]"):
        check_inputs(path)


def test_the_log_is_read():
    assert check_log(GOOD_LOG) == []
    assert "does not say" in check_log("")[0]
    assert "only 1 of 9 cells" in check_log("Walked 1 (out of 9) nodes")[0]
    found = check_log(GOOD_LOG + " Missing precip file(a)... Assuming zeros."
                      * 2 + " Missing PET file(b)... Assuming zeros."
                      + " Missing Temp file(c)... Assuming zeros." * 3)
    assert found == ["2 steps without a precip file, read as zeros",
                     "1 step without a PET file, read as zeros",
                     "3 steps without a Temp file, read as zeros"]


def test_the_log_says_from_which_state_ef5_began():
    """A line for each grid, as EF5 prints it at ac5b513. One that is not
    there is no fault by itself: every cold start has four, and eight with
    snow."""
    read = "Using CREST SM State Grid states/crest_SM_20161001_0500.tif\n"
    lost = ("Kinematic Wave Routing pCQ State Grid "
            "states/kwr_pCQ_20161001_0500.tif not found!\n")
    assert states_in_log(GOOD_LOG) == ([], [])
    assert states_in_log(GOOD_LOG + read + lost) == (
        ["states/crest_SM_20161001_0500.tif"],
        ["states/kwr_pCQ_20161001_0500.tif"])
    assert check_log(GOOD_LOG + lost) == []

    snow = [f"Snow-17 {kind} State Grid states/snow17_{kind}_20161001_0500.tif"
            for kind in ("ati", "wq", "wi", "deficit")]
    log = f"Using {snow[0]}\n" + "".join(
        f"{line} not found!\n" for line in snow[1:])
    assert states_in_log(GOOD_LOG + log) == (
        ["states/snow17_ati_20161001_0500.tif"],
        [line.split()[-1] for line in snow[1:]])
    assert check_log(GOOD_LOG + log) == []


def test_the_log_begins_with_the_version_of_ef5():
    """In a box of asterisks (EF5.cpp:55-62 at ac5b513)."""
    line = "*" * 56 + "\n"
    log = (f"{line}**   Ensemble Framework For Flash Flood Forecasting   **\n"
           f"**{' ' * 19}Version 1.3.3{' ' * 20}**\n"
           f"**{' ' * 9}Last modified date: 2023-02-14{' ' * 13}**\n{line}")
    assert version_in_log(log + GOOD_LOG) == "1.3.3 of 2023-02-14"
    assert version_in_log(GOOD_LOG) is None


def test_runs(case, tmp_path):
    cells = int(case.fields["basin_mask"].values.sum())
    volume = 0.01 * cells * case.grid.dx ** 2
    good = program(tmp_path, GOOD_LOG, flow=[volume / 900 / 2] * 2)
    assert run_uniform_rain(good, case, tmp_path / "a", days=1) == \
        pytest.approx(1)
    assert "Walked" in (tmp_path / "a" / "ef5.log").read_text()
    with pytest.raises(EF5Error, match="without a precip file"):
        run_uniform_rain(program(tmp_path, GOOD_LOG + "Missing precip file"),
                         case, tmp_path / "b", days=1)
    with pytest.raises(EF5Error, match="status 3"):
        run_uniform_rain(program(tmp_path, GOOD_LOG, 3), case,
                         tmp_path / "c", days=1)
    with pytest.raises(EF5Error, match="missingQPE is 2 in results.json"):
        run_uniform_rain(program(tmp_path, GOOD_LOG, missing=2), case,
                         tmp_path / "d", days=1)
    with pytest.raises(EF5Error, match="did not come to its end"):
        run_uniform_rain(program(tmp_path, GOOD_LOG, missing=None), case,
                         tmp_path / "e", days=1)


def test_the_results_of_an_earlier_run_do_not_count(case, tmp_path):
    control = write_uniform_rain(case, tmp_path / "ef5", days=1)
    run_ef5(program(tmp_path, GOOD_LOG), control)
    assert (tmp_path / "ef5" / "results.json").is_file()
    with pytest.raises(EF5Error, match="did not come to its end"):
        run_ef5(program(tmp_path, GOOD_LOG, missing=None), control)
