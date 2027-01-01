"""What of a case is in order, what is not, and what nobody has looked at.

A check has a limit, what was found, and one word. "Passed" and "not passed"
are for what was looked at. It is "not done" where a file is missing, a model
has not run or somebody still has to say whether what was found is a mistake,
and never "passed" for that. It "does not apply" to a model that the case is
not made for.

What the build and wader looked at in the input is repeated here, and no value
of it is judged anew. What is added is whether the models had the input that
the build wrote, and whether their runs are whole and give numbers that there
can be.
"""

from dataclasses import dataclass
from datetime import timezone

from casewright.ef5.check import LOG
from casewright.forcing import CLOCK_LIMIT, LIKELY, RAIN_DAYS
from casewright.report import heads, wader
from casewright.report.look import (MODELS, WHOLE, WINTER, at_the_edge,
                                    beside_the_build, names_of)
from casewright.report.outcome import (LOST, ROUNDED, as_it_should,
                                       in_the_channels, start_of)
from casewright.report.page import (NOTHING, SQUARE, count, number, plain,
                                    signed)
from casewright.report.rain import LEAST as LEAST_RAIN
from casewright.report.rain import SHARE, near
from casewright.report.runs import (ERROR, LEAST, MASS_ERROR, NEGATIVE, RAIN,
                                    RESULTS, lost, odd_lines)
from casewright.standard_case import READ
from casewright.terrain import STEP

PASSED, FAILED, OPEN = "passed", "not passed", "not done"
NONE = "does not apply"
STRANDED = "dhsvm.stranded_water"
# of wader, about water that is stranded and about the clock of the weather
FLATS, CLOCK = "DHSVM-NET-014", "DHSVM-CFG-001"
AS_THE_BUILD = "The input of {} is the one that the build wrote"
ENDS = "{} came to its end"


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
    return [*_basin(found), *_stranded(found), _heads(found),
            *_weather(found), *_configuration(found), *_wader(found),
            *_dhsvm(found), *_ef5(found), *_flows(found)]


def reason(found, rule):
    """Why the configuration accepts what this rule of wader finds, or
    None."""
    for item in found.config.report.expected:
        if item.rule == rule:
            return found.clean(item.reason).rstrip(".")
    return None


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
    edge = outline["touches_the_edge_of_the_dem"]
    return [
        Check("The basin is the one of the polygon",
              f"at least {100 * limits.min_overlap:g}% of the area in both",
              f"{100 * overlap:.1f}%", _word(overlap >= limits.min_overlap),
              "basin"),
        Check("The basin lies inside the elevation map",
              "no cell of it at the edge", _edge(found) if edge else
              "no cell of it is at the edge", OPEN if edge else PASSED,
              "basin"), *_tiles(said),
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


def _tiles(said):
    """What the build found where two tiles of the map of 3DEP meet. Of a file
    of the user it knows no tiles."""
    if "dem.tiles" not in said:
        return []
    cells, median, largest = (said["dem.tiles"][key] for key
                              in ("cells", "median", "largest"))
    step = largest > STEP
    return [Check(
        "Two tiles of the elevation map fit together in the basin",
        f"at most {STEP:g} m apart",
        f"at most {largest:.2f} m"
        + (f", and {median:.2f} m in the median" if step else "")
        + f", in {count(cells, 'cell')}"
        + (". Somebody has to say whether there is a step in the terrain"
           if step else "") if cells else "no two tiles meet in it",
        OPEN if step else PASSED, "basin")]


def _edge(found):
    where = at_the_edge(found.case)
    return ("it touches the edge" + (f" with {where}" if where else "")
            + ". Somebody has to say whether a part of the basin is missing "
            "there")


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


def _heads(found):
    """The area at which channels begin, by the constant drop test. One that
    does not pass is no mistake yet: a map of the streams has to say that."""
    good, text = heads.verdict(found.drops)
    return Check(heads.WHAT, heads.WANTED, text, PASSED if good else OPEN,
                 "network")


def _weather(found):
    """The two checks of the forcing for which the build goes on: the clock,
    if the user says so, and the means."""
    forcing, period = found.case.forcing, found.config.period
    if forcing is None:
        return []
    unlikely = forcing.record.get("unlikely", {})
    few = period.steps * period.timestep.total_seconds() < 86400 * RAIN_DAYS
    text = "; ".join(f"not that of the {name.replace('_', ' ')}, at "
                     + count(len(places), "place")
                     for name, places in unlikely.items()) or "all of them"
    if few:
        text += (f"; the precipitation of less than {RAIN_DAYS} days says "
                 "nothing")
    return [_clock(found, forcing), Check(
        f"The means of the {len(LIKELY)} variables of the weather",
        "in the range that is expected on land", text, _word(not unlikely),
        "ground")]


def _clock(found, forcing):
    what = "The sunlight fits the clock and the place"
    limit = (f"at most {100 * CLOCK_LIMIT:g}% of its records above the top "
             "of the atmosphere")
    shares = {name: part for name, part
              in forcing.record.get("above_the_sky", {}).items()
              if part is not None}
    if not shares:
        return Check(what, limit, "the weather has no sunlight", OPEN,
                     "ground")
    worst = max(shares, key=shares.get)
    text = f"{100 * shares[worst]:.2f}%" + (
        f" at {worst}" if len(shares) > 1 and shares[worst] else "")
    good = shares[worst] <= CLOCK_LIMIT
    if not good:                # the build stops here unless it is told to
        text += (". The configuration knows of it, and part 4 has its reason"
                 if reason(found, CLOCK) else ". The configuration lets the "
                 "build go on with it and gives no reason")
    return Check(what, limit, text, _word(good), "ground")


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
    if found.no_answer:
        return [Check(_beyond("Errors"), "none that wader finds",
                      found.no_answer, OPEN, "wader")]
    judged, lost = found.judged, wader.lacking(found.answer)
    made = []
    # An error is a mistake until somebody says why it is none. A warning may
    # be one: somebody has to look.
    for kind, word, more in (
            (wader.ERROR, FAILED, ""),
            (wader.WARNING, OPEN, ". Nobody has said why they are accepted")):
        beyond = judged.beyond(kind)
        text = "none in " + count(len(found.answer.rules), "rule")
        if beyond:
            text = f"{count(beyond, kind)} of " + ", ".join(
                rule.id for rule, *numbers in judged.unknown
                if numbers[kind == wader.WARNING]) + more
        if lost:
            text += (f"{';' if beyond else ', and'} the answer lacks "
                     f"{len(lost)} of the {len(wader.RULES)} that this "
                     f"report knows, such as {lost[0]}")
        known = judged.expected(kind)
        if known:
            number_ = sum(known.values())
            text += (f". {count(number_, kind)} "
                     f"{'is' if number_ == 1 else 'are'} known: "
                     + ", ".join(known))
        made.append(Check(
            _beyond(f"{kind.capitalize()}s"), "none that wader finds", text,
            word if beyond else OPEN if lost else PASSED, "wader"))
    listed = found.config.report.expected
    if listed:
        others = ", ".join(item.rule for item, *_ in judged.missing)
        made.append(Check(
            "The known findings of wader are unchanged",
            "as many as the configuration lists, in the same words",
            f"not as listed: {others}" if others else
            f"{judged.accepted} of {count(len(listed), 'rule')}, as "
            "listed", _word(not others), "wader"))
    if judged.left_out:
        made.append(Check(
            "Rules that wader did not evaluate", "none", ", ".join(
                rule.id for rule in judged.left_out), OPEN, "wader"))
    return made


def _beyond(findings):
    return f"{findings} in the input of DHSVM that nobody expected"


# --------------------------------- runs --------------------------------
def _run(found, key, last):
    """Whether the input of a model is the one of the build, and whether its
    run came to its end and had that input. Also the run, if there is one
    with an output."""
    name, run, period = MODELS[key], found.runs.get(key), found.config.period
    ends = ENDS.format(name)
    if run is None:
        there = key in found.config.models
        return None, [Check(
            ends, NOTHING, f"the case has no input of {name}" if there else
            f"the case is not for {name}", OPEN if there else NONE, "runs")]
    same, text = beside_the_build(found, key)
    made = [Check(AS_THE_BUILD.format(name),
                  "every file has the checksum of the build", text,
                  OPEN if same is None else _word(same), "runs")]
    limit = f"the {count(period.steps, 'step')} of the configuration"
    if run.written is None:
        return None, [*made, Check(ends, limit, f"{name} has not run", OPEN,
                                   "runs")]
    done = f"{run.done:,} of {count(period.steps, 'step')}"
    other = _other_time(run, period)
    if other:
        done += other
    elif run.done == run.steps and not run.finished:
        done += f", but no {last}"
    return run, [
        *made, Check(ends, limit, done, _word(run.finished and not other),
                     "runs"),
        Check(f"No input of {name} is newer than its output",
              "no file that the run cannot have read",
              f"{count(len(run.newer), 'file')} newer, such as "
              f"{run.newer[0]}" if run.newer else "none is newer",
              _word(not run.newer), "runs"),
        *(Check(f"The output of {name}", "the steps of the input, each with "
                "a number", text, FAILED, "runs") for text in run.wrong),
        _leaves(found, key, run)]


def _other_time(run, period):
    """How the time that the input of a model asks for is not that of the
    configuration, or None."""
    if run.steps != period.steps:
        return (f", {'for' if run.done == run.steps else 'but'} its input "
                f"asks for {run.steps:,}")
    if run.step != period.timestep:
        own, asked = (plain(step.total_seconds() / 3600)
                      for step in (run.step, period.timestep))
        return (f", but a step of its input has {own} h and one of the "
                f"configuration {asked} h")
    begin = run.begin - run.clock
    asked = period.start.astimezone(timezone.utc).replace(tzinfo=None)
    if begin != asked:
        return (f", but its input begins at {begin:%Y-%m-%d %H:%M} UTC and "
                "the time of the configuration at "
                f"{asked:%Y-%m-%d %H:%M} UTC")
    return None


def _leaves(found, key, run):
    """Whether the flow is one that there can be."""
    what, limit = f"The flow of {run.model}", "never below 0, nor always 0"
    name = names_of(found.case, None)[key]
    if run.flow is None or name not in run.flow.values:
        return Check(what, limit, "it has left none at the outlet", OPEN,
                     "flow")
    below = int((run.flow.values < 0).any(axis=1).sum())
    if below:
        return Check(what, limit, f"below 0 in {count(below, 'step')}",
                     FAILED, "flow")
    if not run.flow.values[name].any():
        return Check(what, limit, "0 at the outlet in every step. That can be "
                     "right in dry weather after a cold start; else water is "
                     "lost", OPEN, "flow")
    return Check(what, limit, "none is below 0, and water leaves", PASSED,
                 "flow")


def _dhsvm(found):
    run, made = _run(found, "dhsvm", "balance after the last one")
    if run is None:
        return made
    return [*made, *_balance(run), *_rain(run), *_channels(found, run)]


def _balance(run):
    """Whether the water of DHSVM adds up, by what it says of it, and what it
    says besides."""
    error, rain = run.of_balance(ERROR), run.of_balance(RAIN)
    what = "The mass error of DHSVM, without the rounding of its sums"
    limit = (f"at most {MASS_ERROR:g}% of the precipitation or {LEAST:g} mm, "
             "whichever is more")
    if error is None or rain is None:
        return [Check(what, limit, "DHSVM did not write its balance", OPEN,
                      "runs")]
    known, wrong, off = run.left is not None, lost(run), run.rounding
    size, much = abs(run.left if known else error), rain * MASS_ERROR / 100
    text = f"{size:.3f} mm, without any precipitation"
    if rain:
        text = (f"{number(100 * size / rain, 4)}%, {size:.3f} mm of "
                f"{number(rain, 0 if rain >= 10 else 2)} mm")
    if wrong is False and size + run.rain_unsure + (
            0 if known else off.most) > much:
        text += ("; " + f"above {MASS_ERROR:g}%, and " * bool(
            rain and size > much) + "passed only because it is not above "
            f"{LEAST:g} mm")
    if known:
        text += f"; with the rounding {abs(error):.3f} mm" + (
            ". DHSVM's sum of the precipitation can be off by up to "
            f"{number(run.rain_unsure, 2)} mm as well, and nobody can say by "
            "how much, because the case may have another one"
            if wrong is None else "")
    else:
        text += (". It has the rounding in it, " + (
            f"up to {number(off.most, 2)} mm, " if off.most else "")
            + f"and nobody can say how much that is: {off.unknown}")
    odd = odd_lines(run.balance)
    if odd:
        text += "; its lines do not add up: " + "; ".join(odd)
    return [Check(what, limit, text, FAILED if wrong or odd else OPEN
                  if wrong is None else PASSED, "runs"),
            Check("What DHSVM says of its own balance", "no error",
                  "; ".join(run.log) or "none", PASSED if not run.log else
                  FAILED if any(NEGATIVE in text for text in run.log)
                  else OPEN, "runs")]


def _rain(run):
    """Whether as much came into DHSVM as the weather of the case has."""
    got, asked = run.of_balance(RAIN), run.asked
    if got is None:
        return []
    what = "DHSVM got the precipitation of the case"
    limit = (f"within {SHARE:g}% or {LEAST_RAIN:g} mm, whichever is more, "
             "with its change by the elevation")
    if asked is None:
        return [Check(what, limit, "the lapse rate of the input takes more "
                      "away than there is, and DHSVM goes on with 0 there",
                      OPEN, "runs")]
    text = f"{number(got, 2)} mm, and the case has {number(asked, 2)} mm"
    word = _word(near(got, asked))
    if word == FAILED and abs(got - asked) <= run.rain_most:
        may_be = ("the sum of DHSVM can be off by "
                  f"{number(run.rain_most, 2)} mm")
        if run.rain_off is not None and near(asked + run.left, asked):
            word = PASSED
            text += (f"; passed only because {may_be} for its rounding, and "
                     "its balance adds up with what the case has")
        elif run.left is None or run.rain_off is not None:
            word = OPEN
            text += (f". For its rounding {may_be}, and its balance does not "
                     "tell what came in")
        else:               # it adds up with what DHSVM says came in
            more = run.left + got - asked
            text += (f". For its rounding {may_be}, but then "
                     f"{number(abs(more), 3)} mm of water are "
                     + ("lost" if more < 0 else "made"))
    return [Check(what, limit, text, word, "runs")]


def _channels(found, run):
    """Whether what runs into the channels leaves them. No other line shows
    water that a network loses, or a flow that is not that of this run."""
    water = in_the_channels(found, run)
    if water is None:
        return []
    what = "What runs into the channels of DHSVM leaves them at the outlet"
    limit = (f"within {LOST:g}% or {ROUNDED:g} mm, whichever is more, but for "
             "the first step and what the channels hold more at the end")
    if water.unknown:
        return [Check(what, limit, f"nobody can say: {water.unknown}", OPEN,
                      "runs")]
    return [Check(what, limit, f"{number(water.out, 3)} mm leave them, and by "
                  f"the balance it is {number(water.due, 3)} mm",
                  _word(not water.lost), "runs")]


def _ef5(found):
    run, made = _run(found, "ef5",
                     f"complete {RESULTS}, which it writes last")
    if run is None:
        return made
    if run.finished:
        made.append(Check(
            "EF5 found the precipitation of every step",
            "none is missing", f"it took {count(run.dry, 'step')} for dry"
            if run.dry else "none is missing", _word(not run.dry), "runs"))
    what, limit = "The log of EF5", "no missing file, no error, no warning"
    made.append(Check(
        what, limit, f"nobody kept it as {LOG}. Files other than those of "
        "the precipitation that EF5 did not find are named there alone",
        OPEN, "runs") if run.log is None else Check(
        what, limit, "; ".join(run.log) or "none", _word(not run.log),
        "runs"))
    good, text = as_it_should(found, run)
    return [*made, Check(
        "EF5 began as the configuration says", "cold, without a state"
        if start_of(found, run) is None else "from the state that it names",
        text, OPEN if good is None else _word(good), "runs")]


# --------------------------------- flow --------------------------------
def _flows(found):
    asked = [item for item in found.flows
             if item.problem or any(place.limit for place in item.places)]
    made = []
    for item in asked:
        if not item.named:                  # one model beside the other
            continue
        what = (f"The volume of the flow of {item.model or 'a model'} beside "
                f"{item.name}")
        if item.problem:
            made.append(Check(what, NOTHING, item.problem, OPEN, "flow"))
            continue
        for place in item.places:
            if place.limit is not None:
                made.append(_flow(f"{what}, {place.name} "
                                  f"({number(place.area, 2)} {SQUARE})",
                                  place))
    if not found.config.report.flows:
        made.append(Check(
            "The flow beside another run or a gauge", NOTHING,
            "the configuration names none to compare with, report.flows",
            OPEN, "flow"))
    elif not made:
        made.append(Check(
            "The flow beside another run or a gauge", NOTHING,
            "it is compared, but without a limit", OPEN, "flow"))
    return made


def _flow(what, place):
    """The largest difference of a volume, and how much of the run it is
    for: nobody has looked at the rest. It says nothing of the days, so the
    efficiency of the daily flow stands beside it."""
    parts = place.volumes
    limit = f"within {place.limit:g}%: " + ", ".join([
        WHOLE, *["each year"] * (len(place.years) > 1),
        *[WINTER] * (WINTER in parts)])
    if not parts:
        return Check(what, limit, "the other flow is 0", OPEN, "flow")
    where = max(parts, key=lambda name: abs(parts[name]))
    text = (f"largest difference {signed(parts[where])}% ({where}), in "
            f"{place.said}")
    little = 2 * place.compared < place.length
    lacks = place.found.shared < place.found.asked
    if little:
        text += ", less than half of the run"
    if lacks:
        text += ", for the rest is not in both flows"
    word = FAILED if abs(parts[where]) > place.limit else \
        OPEN if little or lacks else PASSED
    daily = number(place.measures["nse"], 4)
    if daily != NOTHING:                    # else there are too few days
        text += f"; daily NSE {daily}"
    return Check(what, limit, text, word, "flow")
