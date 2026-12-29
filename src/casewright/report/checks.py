"""What of a case is in order, what is not, and what nobody has looked at.

A check has a limit, what was found, and one of three words. It is "not done"
where a file is missing or a model has not run, and never "passed" for that.
None of them is new: they repeat what the build and wader looked at, and look
at whether the runs are whole and belong to the input that is there now.
"""

from dataclasses import dataclass

from casewright.ef5.check import LOG
from casewright.forcing import CLOCK_LIMIT, LIKELY, RAIN_DAYS
from casewright.report import wader
from casewright.report.flow import largest
from casewright.report.page import count, number, signed
from casewright.report.runs import ERROR, RAIN, RESULTS
from casewright.standard_case import READ

PASSED, FAILED, OPEN = "passed", "not passed", "not done"
MASS_ERROR = 0.1            # %, of the precipitation, at most, but
LEAST = 1                   # mm in any case: DHSVM rounds in dry days too
NO_DHSVM = "the case has no input of DHSVM"
STRANDED = "dhsvm.stranded_water"


@dataclass(frozen=True)
class Check:
    """One of them."""

    what: str
    limit: str
    found: str
    word: str
    part: str                   # of the report, which says more


def checks(found):
    """All that there are for a case, a look.Look."""
    return [*_basin(found), *_stranded(found), *_weather(found),
            *_configuration(found), *_wader(found), *_dhsvm(found),
            *_ef5(found), *_flows(found)]


def _word(good):
    return PASSED if good else FAILED


# ------------------------------ the build ------------------------------
def _basin(found):
    limits = found.config.routing
    said = {name: item["found"] for name, item
            in found.manifest["checks"].items()}
    if not {"basin.outline", "basin.outlets"} <= said.keys():
        return [Check("The basin and its outlet", "",
                      "the case was made before the build kept what it finds "
                      "there; build it again", OPEN, "basin")]
    outline, outlets = said["basin.outline"], said["basin.outlets"]
    overlap = outline["overlap"]
    height = outlets["above_the_lowest_place"]
    cells = outlets["cells_from_the_lowest_place_of_the_polygon"]
    others = outlets["share_of_the_others"]
    more = len(found.case.network.outlets) - 1
    return [
        Check("The basin is the one of the polygon",
              f"at least {100 * limits.min_overlap:g}% of the area in both",
              f"{100 * overlap:.1f}%", _word(overlap >= limits.min_overlap),
              "basin"),
        Check("The outlet is the lowest place of the basin", "0 m above it",
              f"{height:.2f} m", _word(height <= 0), "basin"),
        Check("The outlet is where the polygon has its lowest place",
              f"at most {count(limits.max_outlet_distance, 'cell')} away",
              count(cells, "cell"),
              _word(cells <= limits.max_outlet_distance), "basin"),
        Check("What leaves the basin elsewhere",
              f"at most {100 * limits.other_outlets_limit:g}% of its area",
              f"{100 * others:.2f}%, at {count(more, 'other outlet')}"
              if more else "there is one outlet",
              _word(others <= limits.other_outlets_limit), "basin")]


def _stranded(found):
    item = found.manifest["checks"].get(STRANDED)
    if item is None:
        return []
    said, share = item["found"], found.config.routing.max_stranded_share
    return [Check(
        "Water that DHSVM leads to no channel",
        f"at most {100 * share:g}% of the basin" if share else "none",
        f"{100 * said['stranded_share']:.2f}%, {said['stranded_cells']:,} of "
        f"{said['basin_cells']:,} cells" if said["stranded_cells"]
        else "none", _word(said["stranded_share"] <= share), "basin")]


def _weather(found):
    """The two checks of the forcing for which the build goes on: the clock,
    if the user says so, and the means."""
    forcing, period = found.case.forcing, found.config.period
    if forcing is None:
        return []
    what = "The sunlight fits the clock and the place"
    limit = (f"at most {100 * CLOCK_LIMIT:g}% of its records above the top "
             "of the atmosphere")
    shares = {name: part for name, part
              in forcing.record.get("above_the_sky", {}).items()
              if part is not None}
    worst = max(shares, key=shares.get, default=None)
    made = [Check(what, limit, "the weather has no sunlight", OPEN, "ground")
            if worst is None else Check(
                what, limit, f"{100 * shares[worst]:.2f}%" + (
                    f" at {worst}" if len(shares) > 1 and shares[worst]
                    else ""), _word(shares[worst] <= CLOCK_LIMIT), "ground")]
    unlikely = forcing.record.get("unlikely", {})
    few = period.steps * period.timestep.total_seconds() < 86400 * RAIN_DAYS
    text = "; ".join(f"not that of the {name.replace('_', ' ')}, at "
                     + count(len(places), "place")
                     for name, places in unlikely.items()) or "all of them"
    if few:
        text += (f"; the precipitation of less than {RAIN_DAYS} days says "
                 "nothing")
    return [*made, Check(
        f"The means of the {len(LIKELY)} variables of the weather",
        "in the range that is expected on land", text, _word(not unlikely),
        "ground")]


def _configuration(found):
    what, limit = "The configuration is the one of the build", "no key changed"
    if found.changed is None:
        return [Check(what, limit, f"{READ} is missing", OPEN, "again")]
    keys = ", ".join(found.changed[:5])
    if len(found.changed) > 5:
        keys += f" and {len(found.changed) - 5} more"
    return [Check(what, limit, f"{count(len(found.changed), 'key')} changed: "
                  + keys if keys else "none changed", _word(not keys),
                  "again")]


# -------------------------------- wader --------------------------------
def _wader(found):
    what = "Errors in the input of DHSVM that nobody expected"
    limit = "none that wader finds"
    if found.no_answer:
        return [Check(what, limit, found.no_answer, OPEN, "wader")]
    judged = found.judged
    errors, warnings = (judged.beyond(kind) for kind in (
        wader.ERROR, wader.WARNING))
    text = count(errors, "error") if errors else "none in " + count(
        len(found.answer.rules), "rule")
    if errors:
        text += " of " + ", ".join(rule.id for rule, more, _
                                   in judged.unknown if more)
    if warnings:
        text += (f"; {count(warnings, 'warning')} that nobody expected")
    made = [Check(what, limit, text, _word(not errors), "wader")]
    if found.config.report.expected:
        lost = ", ".join(item.rule for item, *_ in judged.missing)
        made.append(Check(
            "Findings of wader that were expected", "all of them come",
            "fewer than expected: " + lost if lost else
            count(len(found.config.report.expected), "rule") + " as expected",
            _word(not lost), "wader"))
    if judged.left_out:
        made.append(Check(
            "Rules that wader did not evaluate", "none", ", ".join(
                rule.id for rule in judged.left_out), OPEN, "wader"))
    return made


# --------------------------------- runs --------------------------------
def _whole(run, last):
    """Whether a run came to its end and belongs to the input."""
    name = run.model
    if run.written is None:
        return [Check(f"{name} came to its end", count(run.steps, "step"),
                      f"{name} has not run", OPEN, "runs")]
    done = f"{run.done:,} of {count(run.steps, 'step')}"
    if run.done == run.steps and not run.finished:
        done += f", but no {last}"
    made = [
        Check(f"{name} came to its end", count(run.steps, "step"), done,
              _word(run.finished), "runs"),
        Check(f"{name} has read the input that is there now",
              "no file newer than the output",
              f"{count(len(run.newer), 'file')} newer, such as "
              f"{run.newer[0]}" if run.newer else "none is newer",
              _word(not run.newer), "runs"),
        *(Check(f"The output of {name}", "the steps of the input, each with "
                "a number", text, FAILED, "runs") for text in run.wrong)]
    return made


def _dhsvm(found):
    run = found.runs.get("dhsvm")
    if run is None:
        return [Check("DHSVM came to its end", "", NO_DHSVM, OPEN, "runs")]
    made = _whole(run, "balance after the last one")
    if run.written is None:
        return made
    error, rain = run.of_balance(ERROR), run.of_balance(RAIN)
    what = "The mass error of DHSVM"
    limit = f"at most {MASS_ERROR:g}% of the precipitation, or {LEAST:g} mm"
    if error is None or rain is None:
        return [*made, Check(what, limit, "DHSVM did not write its balance",
                             OPEN, "runs")]
    error = abs(error)
    text = (f"{100 * error / rain:.3f}%, {error:.2f} mm of "
            f"{number(rain, 0 if rain >= 10 else 2)} mm" if rain
            else f"{error:.2f} mm, without any precipitation")
    return [*made, Check(what, limit, text, _word(
        error <= max(LEAST, rain * MASS_ERROR / 100)), "runs")]


def _ef5(found):
    run = found.runs.get("ef5")
    if run is None:
        return [Check("EF5 came to its end", "",
                      "the case has no input of EF5", OPEN, "runs")]
    made = _whole(run, f"complete {RESULTS}, which it writes last")
    if run.written is None:
        return made
    if run.finished:
        made.append(Check(
            "EF5 found the precipitation of every step",
            "none is missing", f"it took {count(run.dry, 'step')} for dry"
            if run.dry else "none is missing", _word(not run.dry), "runs"))
    what, limit = "The log of EF5", "no missing file, no error, no warning"
    if run.log is None:
        return [*made, Check(what, limit, f"nobody kept it as {LOG}. Files "
                             "other than those of the precipitation that EF5 "
                             "did not find are named there alone", OPEN,
                             "runs")]
    return [*made, Check(what, limit, "; ".join(run.log) or "none",
                         _word(not run.log), "runs")]


# --------------------------------- flow --------------------------------
def _flows(found):
    asked = [item for item in found.flows
             if item.problem or any(place.limit for place in item.places)]
    named = {flow.name for flow in found.config.report.flows}
    made = []
    for item in asked:
        if item.name not in named:          # one model beside the other
            continue
        what = f"The flow of {item.model or 'a model'} beside {item.name}"
        if item.problem:
            made.append(Check(what, "", item.problem, OPEN, "flow"))
            continue
        for place in item.places:
            if place.limit is not None:
                made.append(_flow(f"{what}, {place.name}", place))
    if not named:
        made.append(Check(
            "The flow beside another run or a gauge", "", "the configuration "
            "names none to compare with, report.flows", OPEN, "flow"))
    elif not made:
        made.append(Check(
            "The flow beside another run or a gauge", "",
            "it is compared, but without a limit", OPEN, "flow"))
    return made


def _flow(what, place):
    worst, part = largest(place.volumes), ""
    if place.found.shared < place.found.asked:
        part = (f", in {place.found.shared:,} of "
                f"{count(place.found.asked, 'step')}")
    limit = (f"volume within {place.limit:g}%: all, each year, November to "
             "March")
    if worst is None:
        return Check(what, limit, "the other flow is 0", OPEN, "flow")
    word = FAILED if abs(worst) > place.limit else OPEN if part else PASSED
    return Check(what, limit, f"at most {signed(worst)}%{part}", word,
                 "flow")
