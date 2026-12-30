"""What the report makes of the findings of wader
(casewright/report/wader.py). wader is not run here: its answers are written
by hand in the form in which it gives them."""

import json
import os

import pytest

from casewright.config import Expected
from casewright.report.runs import ResultError
from casewright.report.wader import (ERROR, RULES, WARNING, about_this,
                                     judge, lacking, read_answer)

CLOCK, FLATS, MAPS = "DHSVM-CFG-001", "DHSVM-NET-014", "DHSVM-MAP-001"
THREE = CLOCK, FLATS, MAPS


def says(rule):
    """The words of a rule in the answers here."""
    return f"what {rule} says"


def answer(folder, outcomes=None, rules=RULES, words=None, **findings):
    """An answer of wader about the INPUT in ``folder``, in which each rule
    has these errors and warnings, as in ``DHSVM_NET_014=(0, 8)``, and says
    what ``words`` has for it."""
    results = []
    for rule in rules:
        errors, warnings = findings.get(rule.replace("-", "_"), (0, 0))
        results.append({
            "rule": {"id": rule, "title": f"the title of {rule}",
                     "level": "L1", "severity": "error", "rationale": "...",
                     "evidence": []},
            "outcome": (outcomes or {}).get(
                rule, "fail" if errors or warnings else "pass"),
            "summary": (words or {}).get(rule, says(rule)), "params": {},
            "metrics": {},
            "findings": [{"severity": severity, "level": "L1",
                          "message": f"{severity} {number} of {rule}",
                          "where": {}, "values": {}}
                         for severity, count in (("error", errors),
                                                 ("warning", warnings))
                         for number in range(1, count + 1)]
            + [{"severity": "info", "level": "L1", "message": "by the way",
                "where": {}, "values": {}}]})
    return {"wader_version": "0.1.0", "model": "dhsvm", "input": "INPUT",
            "workdir": str(folder), "context": {"grid": "3 rows x 4 columns"},
            "counts": {}, "results": results}


@pytest.fixture
def folder(tmp_path):
    made = tmp_path / "dhsvm"
    for name in "input/dem.bin", "output/Streamflow.Only":
        (made / name).parent.mkdir(parents=True, exist_ok=True)
        (made / name).write_text("...")
    (made / "INPUT").write_text("...")
    return made


def read(folder, said=None, **more):
    path = folder.parent / "wader.json"
    path.write_text(json.dumps(said or answer(
        folder, **{"rules": THREE, **more})))
    return read_answer(path)


def judged(folder, expected=(), **more):
    return judge(read(folder, **more).rules, expected)


def test_what_wader_said(folder):
    found = read(folder, DHSVM_NET_014=(1, 2))
    assert found.version == "0.1.0"
    assert found.about == folder / "INPUT"
    assert found.context == {"grid": "3 rows x 4 columns"}
    assert [rule.id for rule in found.rules] == [CLOCK, FLATS, MAPS]
    flats = found.rules[1]
    assert (flats.outcome, flats.title, flats.summary) == (
        "fail", f"the title of {FLATS}", says(FLATS))
    assert (flats.count(ERROR), flats.count(WARNING)) == (1, 2)
    assert flats.findings[0] == ("error", f"error 1 of {FLATS}")
    assert about_this(found, folder) is None


def test_nothing_found_and_nothing_expected(folder):
    found = judged(folder)
    assert [rule.id for rule in found.clean] == [CLOCK, FLATS, MAPS]
    assert found.unknown == found.known == found.missing == \
        found.left_out == []
    assert found.beyond(ERROR) == found.beyond(WARNING) == 0


def test_a_finding_that_is_expected(folder):
    flats = Expected(FLATS, 0, 8, "flats of the DEM", says(FLATS))
    found = judged(folder, (flats,), DHSVM_NET_014=(0, 8))
    (rule, item), = found.known
    assert rule.id == FLATS and item is flats
    assert found.unknown == found.missing == []
    assert [rule.id for rule in found.clean] == [CLOCK, MAPS]


def test_how_many_of_the_findings_are_known(folder):
    """Only those that came count, and of these only as many as are
    listed."""
    expected = (Expected(CLOCK, 1, 0, "as the example has it", says(CLOCK)),
                Expected(FLATS, 2, 8, "flats of the DEM", says(FLATS)),
                Expected(MAPS, 1, 0, "gone since", says(MAPS)))
    found = judged(folder, expected, DHSVM_CFG_001=(1, 0),
                   DHSVM_NET_014=(3, 5))
    assert found.expected(ERROR) == {CLOCK: 1, FLATS: 2}
    assert found.expected(WARNING) == {FLATS: 5}
    assert found.accepted == "3 errors and 5 warnings"
    assert judged(folder, expected[:1],
                  DHSVM_CFG_001=(1, 0)).accepted == "1 error"


def test_none_of_the_findings_is_known(folder):
    found = judged(folder, DHSVM_NET_014=(1, 1))
    assert found.expected(ERROR) == found.expected(WARNING) == {}
    assert found.accepted == ""


def test_findings_that_nobody_expected(folder):
    found = judged(folder, DHSVM_NET_014=(2, 1), DHSVM_MAP_001=(0, 3))
    assert [(rule.id, *more) for rule, *more in found.unknown] == [
        (FLATS, 2, 1), (MAPS, 0, 3)]
    assert (found.beyond(ERROR), found.beyond(WARNING)) == (2, 4)


def test_more_of_them_than_expected(folder):
    flats = Expected(FLATS, 1, 0, "flats of the DEM", says(FLATS))
    found = judged(folder, (flats,), DHSVM_NET_014=(3, 1))
    assert [(rule.id, *more) for rule, *more in found.unknown] == [
        (FLATS, 2, 1)]
    assert [rule.id for rule, _ in found.known] == [FLATS]
    assert found.missing == []


@pytest.mark.parametrize("came, fewer", [
    ((0, 0), (2, 3)), ((1, 3), (1, 0)), ((2, 1), (0, 2))])
def test_an_expected_finding_that_does_not_come(folder, came, fewer):
    flats = Expected(FLATS, 2, 3, "flats of the DEM", says(FLATS))
    found = judged(folder, (flats,), DHSVM_NET_014=came)
    assert found.missing == [(flats, *fewer)]
    assert found.unknown == []
    assert bool(found.known) == any(came)


def test_an_expected_rule_that_wader_does_not_have(folder):
    item = Expected("DHSVM-XYZ-001", 1, 0, "an old name", "...")
    assert judged(folder, (item,)).missing == [(item, 1, 0)]


def test_another_finding_of_a_rule_with_a_known_one(folder):
    """The same rule finds as many errors as before, but of another kind:
    nobody has looked at that, and the known one did not come."""
    late = "the light lies around 15.3 h; the sun is down for 5.3% of it"
    early = "the light lies around 7.6 h; the sun is down for 44.2% of it"
    known = Expected(CLOCK, 1, 0, "read three hours late", late)
    found = judged(folder, (known,), DHSVM_CFG_001=(1, 0),
                   words={CLOCK: late})
    assert found.unknown == found.missing == []
    # how the words are broken into lines makes no other finding
    broken = Expected(CLOCK, 1, 0, known.reason, late.replace("; ", ";\n  "))
    assert judged(folder, (broken,), DHSVM_CFG_001=(1, 0),
                  words={CLOCK: late}).missing == []
    found = judged(folder, (known,), DHSVM_CFG_001=(1, 0),
                   words={CLOCK: early})
    assert [(rule.id, *more) for rule, *more in found.unknown] == [
        (CLOCK, 1, 0)]
    assert found.missing == [(known, 1, 0)] and found.known == []


def test_an_answer_that_lacks_rules(folder):
    """wader can be asked for some of them (--rules), and an older one has
    fewer. A newer one may have more."""
    assert len(RULES) == len(set(RULES)) == 40
    assert {CLOCK, FLATS, MAPS} < set(RULES)
    assert lacking(read(folder, rules=RULES)) == []
    more = (*RULES, "DHSVM-NET-999")
    assert lacking(read(folder, rules=more)) == []
    assert lacking(read(folder, rules=RULES[1:])) == [RULES[0]]
    assert lacking(read(folder, rules=())) == list(RULES)


@pytest.mark.parametrize("outcome", ["error", "something new"])
def test_a_rule_that_was_not_evaluated(folder, outcome):
    found = judged(folder, outcomes={MAPS: outcome})
    assert [rule.id for rule in found.left_out] == [MAPS]
    assert MAPS not in [rule.id for rule in found.clean]


def test_an_answer_about_another_input(folder, tmp_path):
    said = answer(tmp_path / "elsewhere")
    assert about_this(read(folder, said), folder) == \
        "wader was asked about another folder"
    said = {**answer(folder), "input": "INPUT.old"}
    assert about_this(read(folder, said), folder) == \
        "wader was asked about another folder"


def test_an_answer_about_the_input_as_it_was(folder):
    found = read(folder)
    os.utime(folder / "input" / "dem.bin", (found.written + 5,) * 2)
    # the output of a run and the log that somebody keeps come later
    (folder / "log").write_text("Step 1")
    for name in ("log", "output/Streamflow.Only"):
        os.utime(folder / name, (found.written + 9,) * 2)
    assert about_this(found, folder) == \
        "1 file of the input is newer than what wader said"
    os.utime(folder / "INPUT", (found.written + 5,) * 2)
    assert about_this(found, folder) == \
        "2 files of the input are newer than what wader said"


@pytest.mark.parametrize("text", ["", "[]", "{}", '{"model": "dhsvm"}',
                                  "The input has 3 errors"])
def test_a_file_that_is_no_answer_of_wader(tmp_path, text):
    path = tmp_path / "wader.json"
    path.write_text(text)
    with pytest.raises(ResultError, match="is not what `wader check dhsvm"):
        read_answer(path)
    with pytest.raises(ResultError, match="nothing.json: is not what"):
        read_answer(tmp_path / "nothing.json")


def test_an_answer_about_another_model(folder):
    with pytest.raises(ResultError, match="asked about ef5, not DHSVM"):
        read(folder, {**answer(folder), "model": "ef5"})
