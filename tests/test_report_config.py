"""The section `report` of the configuration."""

from datetime import timedelta

import pytest
import yaml

from casewright.config import (ConfigError, Expected, OtherFlow, Point,
                               ReportOptions, load_config, parse_config,
                               template_text)
from test_config import GOOD

FLOWS = {"name": "gauge at the bridge", "kind": "gauge", "form": "table",
         "path": "gauge.csv", "utc_offset_hours": -8, "stamp": "end",
         "source": "USGS", "version": "2026-12-29", "licence": "public",
         "points": [{"reach": "outlet", "column": "flow",
                     "drainage_area_km2": 440, "limit_pct": 5},
                    {"reach": 12, "column": "upper"}]}


def parsed(tmp_path, report):
    return parse_config({**GOOD, "report": report}, tmp_path).report


def problems(tmp_path, report):
    with pytest.raises(ConfigError) as caught:
        parsed(tmp_path, report)
    return caught.value.problems


def test_the_section_may_be_left_out(tmp_path):
    assert parse_config(GOOD, tmp_path).report == ReportOptions()
    assert parsed(tmp_path, None) == ReportOptions()
    assert parsed(tmp_path, {}) == ReportOptions()


def test_what_it_holds(tmp_path):
    found = parsed(tmp_path, {
        "wader": "wader.json", "leave_out_days": 0,
        "preparation": "gdalwarp cut dem.tif out of 3DEP",
        "expected_findings": [{"rule": "DHSVM-NET-014", "warnings": 8,
                               "says": "it ends in 8 places",
                               "reason": "flats of the DEM"}],
        "flows": [FLOWS, {
            "name": "the case of before", "kind": "model", "form": "dhsvm",
            "path": "old/Streamflow.Only", "utc_offset_hours": -8,
            "points": [{"reach": "outlet", "column": "outlet_1"}]}]})
    assert found.wader == tmp_path / "wader.json"
    assert found.leave_out == 0
    assert found.preparation == "gdalwarp cut dem.tif out of 3DEP"
    assert found.expected == (
        Expected("DHSVM-NET-014", 0, 8, "flats of the DEM",
                 "it ends in 8 places"),)
    assert found.flows == (
        OtherFlow("gauge at the bridge", "gauge", "table",
                  tmp_path / "gauge.csv", timedelta(hours=-8),
                  (Point(None, "flow", 440, 5), Point(12, "upper")), "end",
                  ("USGS", "2026-12-29", "public")),
        OtherFlow("the case of before", "model", "dhsvm",
                  tmp_path / "old" / "Streamflow.Only", timedelta(hours=-8),
                  (Point(None, "outlet_1"),)))


@pytest.mark.parametrize("report, said", [
    ({"wadder": "x"}, "report.wadder: unknown key"),
    ({"wader": 3}, "report.wader: must be text"),
    ({"leave_out_days": -1}, "report.leave_out_days: must be a whole number"),
    ({"leave_out_days": 1.5}, "report.leave_out_days: must be a whole"),
    ({"leave_out_days": 367}, "report.leave_out_days: must be a whole"),
    ({"expected_findings": {}}, "report.expected_findings: must be a list"),
    ({"expected_findings": [{"rule": "NET", "errors": 1, "says": "y",
                             "reason": "x"}]},
     "report.expected_findings.1.rule: must be a rule of wader"),
    ({"expected_findings": [{"rule": "DHSVM-NET-014, on flats", "errors": 1,
                             "says": "y", "reason": "x"}]},
     "report.expected_findings.1.rule: must be a rule of wader"),
    ({"preparation": ["gdalwarp"]}, "report.preparation: must be text"),
    ({"expected_findings": [{"rule": "DHSVM-NET-014", "errors": 1,
                             "says": "y"}]},
     "report.expected_findings.1.reason: is missing"),
    ({"expected_findings": [{"rule": "DHSVM-NET-014", "errors": 1,
                             "reason": "x"}]},
     "report.expected_findings.1.says: is missing"),
    ({"expected_findings": [{"rule": "DHSVM-NET-014", "says": "y",
                             "reason": "x"}]},
     "report.expected_findings.1: expects neither errors nor warnings"),
    ({"expected_findings": [{"rule": "DHSVM-NET-014", "errors": 1, "says": "y",
                             "reason": "x", "because": "z"}]},
     "report.expected_findings.1.because: unknown key"),
    ({"expected_findings": [{"rule": "DHSVM-NET-014", "errors": -1,
                             "says": "y", "reason": "x"}]},
     "report.expected_findings.1.errors: must be a whole number"),
    ({"expected_findings": [{"rule": "A-1", "errors": 1, "says": "y",
                             "reason": "x"}] * 2},
     "report.expected_findings: A-1 is there twice"),
    ({"flows": [{**FLOWS, "kind": "guess"}]}, "report.flows.1.kind: "),
    ({"flows": [{**FLOWS, "form": "excel"}]}, "report.flows.1.form: "),
    ({"flows": [{**FLOWS, "stamp": "middle"}]}, "report.flows.1.stamp: "),
    ({"flows": [{k: v for k, v in FLOWS.items() if k != "stamp"}]},
     "report.flows.1.stamp: is missing"),
    ({"flows": [{**FLOWS, "form": "dhsvm"}]},
     "report.flows.1.stamp: DHSVM names a step by its start"),
    ({"flows": [{**FLOWS, "utc_offset_hours": 15}]},
     "report.flows.1.utc_offset_hours: must be the hours"),
    ({"flows": [{**FLOWS, "utc_offset_hours": 5.001}]},
     "report.flows.1.utc_offset_hours: must be the hours"),
    ({"flows": [{k: v for k, v in FLOWS.items()
                 if k != "utc_offset_hours"}]},
     "report.flows.1.utc_offset_hours: is missing"),
    ({"flows": [FLOWS, FLOWS]},
     "report.flows: 'gauge at the bridge' is there twice"),
    ({"flows": [{**FLOWS, "name": "DHSVM"}]},
     "report.flows.1.name: DHSVM stands for the model of the case"),
    ({"flows": [{**FLOWS, "name": "ef5"}]},
     "report.flows.1.name: ef5 stands for the model of the case"),
    ({"flows": [{**FLOWS, "points": []}]},
     "report.flows.1.points: names no place"),
    ({"flows": [{**FLOWS, "points": [{"column": "a"}]}]},
     "report.flows.1.points.1.reach: is missing"),
    ({"flows": [{**FLOWS, "points": [{"reach": "mouth", "column": "a"}]}]},
     "report.flows.1.points.1.reach: must be outlet or the number"),
    ({"flows": [{**FLOWS, "points": [{"reach": True, "column": "a"}]}]},
     "report.flows.1.points.1.reach: must be outlet or the number"),
    ({"flows": [{**FLOWS, "points": [{"reach": 1, "colum": "a", "column": "b"
                                      }]}]},
     "report.flows.1.points.1.colum: unknown key"),
    ({"flows": [{**FLOWS, "points": [{"reach": 1, "column": "a"}] * 2}]},
     "report.flows.1.points: 1 is there twice"),
    ({"flows": [{**FLOWS, "points": [{"reach": 1, "column": "a",
                                      "limit_pct": 0}]}]},
     "report.flows.1.points.1.limit_pct: must be a positive number")])
def test_what_is_wrong_is_named(tmp_path, report, said):
    found = problems(tmp_path, report)
    assert len(found) == 1 and found[0].startswith(said), found


@pytest.mark.parametrize("hours", [-12, 14, 0, 5.75])
def test_the_clocks_that_there_are(tmp_path, hours):
    flow, = parsed(tmp_path, {"flows": [
        {**FLOWS, "utc_offset_hours": hours}]}).flows
    assert flow.clock == timedelta(hours=hours)


def test_a_flow_may_have_more_than_the_name_of_a_model(tmp_path):
    flow, = parsed(tmp_path, {"flows": [
        {**FLOWS, "name": "DHSVM of 2024"}]}).flows
    assert flow.name == "DHSVM of 2024"


def test_the_days_that_are_left_out(tmp_path):
    for days in (0, 366):
        assert parsed(tmp_path, {"leave_out_days": days}).leave_out == days
    assert parsed(tmp_path, {}).leave_out == 5
    assert parsed(tmp_path, {}).preparation is None


def test_a_build_does_not_ask_for_the_files_of_the_report(tmp_path):
    """They are made after it."""
    for name in "dem.tif", "basin.gpkg":
        (tmp_path / name).touch()
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump({
        **GOOD, "dem": {"path": "dem.tif"},
        "report": {"wader": "wader.json", "flows": [FLOWS]}}))
    found = load_config(path, check_files=True).report
    assert found.wader == tmp_path / "wader.json"
    assert found.flows[0].path == tmp_path / "gauge.csv"


def test_the_example_shows_the_section(tmp_path):
    """What stands in the comments of the example is a section that is read,
    once it is put in force, and it has every key that there is."""
    before, after = template_text().split("\n# report:\n")
    block = [line.removeprefix("#")[1:] for line in after.splitlines()]
    assert "report" not in yaml.safe_load(before)
    found = parse_config(yaml.safe_load(
        before + "\nreport:\n" + "\n".join("  " + line[2:] for line
                                           in block)), tmp_path).report
    assert found.wader == tmp_path / "wader.json"
    assert found.leave_out == ReportOptions().leave_out
    first, command = found.preparation.split("\n\n")
    assert first.startswith("basin.gpkg was drawn by hand. This cut ")
    assert command.startswith("    gdalwarp -t_srs EPSG:32617 -tr 28 28 ")
    assert command.endswith(" \\\n      -te 266000 3892000 270200 3896200 "
                            "USGS_1_n36w084.tif dem.tif\n")
    assert found.expected == (Expected(
        "DHSVM-NET-014", 0, 8, "flats of the DEM, which is not changed",
        "the water of 234 of 55056 basin cells (0.43%) reaches no channel; it "
        "ends in 8 places (8 routing neighbours)"),)
    assert [(flow.kind, flow.form, flow.stamp, flow.path.name, flow.points)
            for flow in found.flows] == [
        ("model", "dhsvm", "start", "Streamflow.Only",
         (Point(None, "outlet_1", 3.4, 5),)),
        ("gauge", "table", "start", "gauge.csv", (Point(None, "flow"),))]
    assert found.flows[1].described[0] == "the agency"
