"""What the acceptance scripts make of the findings of wader
(scripts/acceptance/wader_rules.py). wader is not run here: the results are
written by hand in the form in which it gives them."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"
                       / "acceptance"))

import wader_rules  # noqa: E402

CLOCK, STRANDED, MAPS = "DHSVM-CFG-001", "DHSVM-NET-014", "DHSVM-MAP-001"
STATES, RECORDS = "DHSVM-STA-003", "DHSVM-MET-004"
OTHERS = "DHSVM-CFG-003", "DHSVM-NET-013", "DHSVM-RUN-003"
RULES = CLOCK, STRANDED, MAPS, STATES, *OTHERS, RECORDS
# what the present cases have in the folders of their runs
PNNL = {"DHSVM_CFG_001": (1, 0), "DHSVM_CFG_003": (0, 2),
        "DHSVM_NET_013": (0, 1), "DHSVM_NET_014": (0, 6),
        "DHSVM_RUN_003": (0, 1), "DHSVM_STA_003": (1, 3)}
CAMP_BRANCH = {"DHSVM_CFG_003": (0, 1), "DHSVM_RUN_003": (0, 1)}


@pytest.fixture(autouse=True)
def rules(monkeypatch):
    monkeypatch.setattr(wader_rules, "rules", lambda: set(RULES))


def said(**findings):
    """Results of wader. Each rule passes but for the errors and warnings that
    are named, as in ``DHSVM_NET_014=(12, 0)``."""
    results = []
    for rule in RULES:
        errors, warnings = findings.get(rule.replace("-", "_"), (0, 0))
        results.append({
            "rule": {"id": rule}, "summary": f"what {rule} says",
            "outcome": "fail" if errors or warnings else "pass",
            "findings": [{"severity": "error"}] * errors
            + [{"severity": "warning"}] * warnings})
    return results


def problems(basin, engine, results, stamp="start", **more):
    return wader_rules.problems(wader_rules.rows(basin, results), basin,
                                engine, stamp, **more)


@pytest.mark.parametrize("basin, engine, stamp, findings", [
    ("chiwawa", "pyflwdir", "start",
     {"DHSVM_CFG_001": (1, 0), "DHSVM_NET_014": (0, 8)}),
    ("chiwawa", "grass", "start",
     {"DHSVM_CFG_001": (1, 0), "DHSVM_NET_014": (12, 0)}),
    ("chiwawa", "pyflwdir", "end", {"DHSVM_NET_014": (0, 8)}),
    ("chiwawa", "grass", "end", {"DHSVM_NET_014": (12, 0)}),
    ("chiwawa", "pnnl", "start", PNNL),
    ("camp_branch", "pnnl", "start", CAMP_BRANCH),
    ("camp_branch", "pyflwdir", "start", {}),
    ("camp_branch", "grass", "start", {})])
def test_what_is_expected_is_no_problem(basin, engine, stamp, findings):
    assert problems(basin, engine, said(**findings), stamp) == []


@pytest.mark.parametrize("basin, engine, stamp, findings, rule", [
    # an error that is not in the list
    ("camp_branch", "pyflwdir", "start", {"DHSVM_MAP_001": (1, 0)}, MAPS),
    # one that is in it and does not come
    ("chiwawa", "grass", "start", {"DHSVM_NET_014": (12, 0)}, CLOCK),
    # one of the other reading of the stamps
    ("chiwawa", "grass", "end",
     {"DHSVM_CFG_001": (1, 0), "DHSVM_NET_014": (12, 0)}, CLOCK),
    # what PNNL's first state has, in a case of this package
    ("chiwawa", "grass", "end",
     {"DHSVM_NET_014": (12, 0), "DHSVM_STA_003": (1, 3)}, STATES),
    # one place more, and the places of the other engine
    ("chiwawa", "grass", "end", {"DHSVM_NET_014": (13, 0)}, STRANDED),
    ("chiwawa", "pyflwdir", "end", {"DHSVM_NET_014": (12, 0)}, STRANDED),
    # a warning that is not in it
    ("camp_branch", "grass", "start", {"DHSVM_MAP_001": (0, 1)}, MAPS),
    # with the errors of PNNL's own case, one of its warnings less
    ("chiwawa", "pnnl", "start", {**PNNL, "DHSVM_STA_003": (1, 2)}, STATES),
    ("chiwawa", "pnnl", "start", {**PNNL, "DHSVM_NET_013": (0, 0)},
     "DHSVM-NET-013"),
    # one of them in the case of Camp Branch, and in one of this package
    ("camp_branch", "pnnl", "start", {**CAMP_BRANCH, "DHSVM_NET_014": (0, 6)},
     STRANDED),
    ("camp_branch", "grass", "start", {"DHSVM_CFG_003": (0, 1)},
     "DHSVM-CFG-003")])
def test_every_other_finding_is_one(basin, engine, stamp, findings, rule):
    found, = problems(basin, engine, said(**findings), stamp)
    assert found.startswith(f"{rule}: ")


def test_a_rule_that_is_missing_or_was_not_evaluated_is_one():
    results = said()
    assert problems("camp_branch", "grass", results[:-1]) == [
        f"{RECORDS} is missing"]
    results[2] |= {"outcome": "skip", "summary": "no map"}
    assert problems("camp_branch", "grass", results) == [
        f"{MAPS} was not evaluated: no map"]


def test_a_part_of_the_judgement():
    """For inputs that have files of PNNL: some rules alone."""
    results = said(DHSVM_MAP_001=(0, 2), DHSVM_STA_003=(0, 1))
    found, = problems("camp_branch", "grass", results, only=(MAPS,))
    assert found.startswith(f"{MAPS}: ")
    assert problems("camp_branch", "grass", results, only=(CLOCK,)) == []


@pytest.mark.parametrize("basin", ["camp_branch", "arrowwood"])
def test_a_station_file_that_is_not_here_is_not_described(basin):
    """The station files of these basins are not in the repository: a table
    says whether a rule that reads one finds an error, and nothing else."""
    results = said(DHSVM_CFG_001=(0, 1), DHSVM_MAP_001=(0, 1))
    clock, _, maps, *_ = wader_rules.rows(basin, results)
    assert clock == {"basin": basin, "rule": CLOCK,
                     "outcome": "no error", "errors": 0,
                     "warnings": wader_rules.NOT_GIVEN,
                     "summary": wader_rules.NOT_GIVEN}
    assert (maps["warnings"], maps["summary"]) == (1, f"what {MAPS} says")
    # with other weather the rule says all that it finds
    clock, *_ = wader_rules.rows(basin, results, False)
    assert (clock["warnings"], clock["summary"]) == (1, f"what {CLOCK} says")
    # an error is told, and is a problem
    results = said(DHSVM_CFG_001=(1, 0))
    clock, *_ = wader_rules.rows(basin, results)
    assert (clock["outcome"], clock["errors"]) == ("an error", 1)
    assert len(problems(basin, "grass", results)) == 1


def test_every_expected_finding_has_a_reason():
    for item in wader_rules.EXPECTED:
        assert item.errors or item.warnings
        assert item.reason
