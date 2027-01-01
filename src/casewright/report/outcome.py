"""The parts of the report on what became of the case: what wader found in
the input of DHSVM, how far the models came, and their flow."""

from dataclasses import dataclass
from datetime import datetime, timedelta

import pandas as pd

from casewright.dhsvm.states import CHANNEL
from casewright.ef5.check import LOG
from casewright.forcing import clock_name
from casewright.report import figures
from casewright.report import wader as rules
from casewright.report.flow import marks, millimetres
from casewright.report.look import (MEASURED, MODEL, MODELS,
                                    beside_the_build, names_of)
from casewright.report.page import (NOTHING, SQUARE, count, items, join,
                                    number, para, plain, signed, table, tag)
from casewright.report.rain import near
from casewright.report.runs import (BALANCE, ERROR, FLOWS, INTO, LEAST,
                                    MASS_ERROR, RAIN, STREAMFLOW, lost,
                                    odd_lines)
from casewright.report.storage import FIRST as AT_FIRST
from casewright.report.storage import LAST as AT_LAST

FIRST = {"DHSVM-STA-003", "DHSVM-STA-004"}      # wader's of the first state
ASK = "wader check dhsvm INPUT --json > {}"
ANSWER = "../wader.json"        # if the configuration names no file
KEYS = {name: key for key, name in MODELS.items()}
OUTCOMES = {rules.PASSED: "in order", rules.IDLE: "does not apply"}
SHOWN = 5                       # messages of a rule that nobody expected
TOGETHER = 0.01                 # of the highest day: one curve hides the other
MOSTLY = 0.95                   # of the days, that a reader looks for it
# What runs into the channels of DHSVM and what leaves them: how far the two
# may be apart by its rounding, %, or mm if that is more. In 35 runs of 1 day
# to 3 years it was 0.0004% or 0.0005 mm at most. The second is for a run of a
# few days, whose whole flow can be less than 0.05 mm.
LOST, ROUNDED = 0.01, 0.005
# What DHSVM means by the lines of its balance (source: FinalMassBalance.c).
TERMS = {
    "Total Inflow": "what comes in",
    RAIN: "precipitation",
    "SnowVaporFlux": "from the air to the snow; below 0 from the snow to the "
                     "air",
    "Total Outflow": "what leaves",
    "ET": "evapotranspiration",
    INTO: "flow into the channels",
    "RoadInt": "flow into the ditches of roads",
    "Storage Change": "how much more water the basin holds at the end",
    AT_FIRST: "in the basin at the start",
    AT_LAST: "in the basin at the end",
    "Final SWQ": "of it in the snow",
    "Final Soil Moisture": "of it in the soil",
    "Final Surface": "of it on the ground",
    "Final Road Surface": "of it on roads",
    "Mass added to glacier": "snow that became ice",
    ERROR: "what does not add up"}


# --------------------------------- wader -------------------------------
def wader(found):
    """What wader found."""
    yield para(
        "wader looks through the finished input of DHSVM before a run. It "
        "knows mistakes that DHSVM does not report: files that do not fit "
        "together, numbers in another unit, water that finds no way out. It "
        "is a program of its own. casewright neither holds nor starts it; "
        "somebody asked it and kept its answer in a file.")
    answer = found.answer
    if answer is None:
        yield para(tag("strong", "wader was not asked, or its answer is not "
                       "here: "), found.clean(found.no_answer), ". Ask it in "
                   "the folder dhsvm before the run, ",
                   tag("code", ASK.format(ANSWER)),
                   ", and name the file under report.wader.")
        return
    if found.no_answer:
        yield para(tag("strong", "This answer is not about the input that is "
                       "there now: "), found.clean(found.no_answer), ".")
    judged, lost = found.judged, rules.lacking(answer)
    saw = "; ".join(f"{key}: {value}" for key, value
                    in answer.context.items())
    yield para(
        f"wader {found.clean(answer.version)} looked at "
        f"{count(len(answer.rules), 'rule')}"
        + (f" ({found.clean(saw)})" if saw else "") + ".")
    if lost:
        yield para(
            tag("strong", f"The answer lacks {len(lost)} of the "
                f"{len(rules.RULES)} rules that this report knows: "),
            ", ".join(lost), ". Nobody has looked at what they look at. Ask "
            "wader for all of its rules, or a newer wader.")
    yield tag("h3", "Findings that nobody expected")
    if judged.unknown:
        yield para(
            "Each of them can be a mistake. If one is none, the configuration "
            "can list it under report.expected_findings: its rule, how many "
            "errors and warnings, what wader says, and why that is accepted.")
        yield table(
            "unexpected", ["Rule", "What it looks at", "Beyond the expected",
                           "What it says"],
            [[*_named(found, rule), _severities(errors, warnings),
              join(found.clean(rule.summary), _messages(found, rule))]
             for rule, errors, warnings in judged.unknown])
    else:
        yield para("None.")
    if judged.missing:
        yield tag("h3", "Known findings that came otherwise or not at all")
        now = {rule.id: rule for rule in answer.rules}
        yield table(
            "lost", ["Rule", "What the configuration lists",
                     "What wader says now", "Why it was accepted"],
            [[_id(item.rule), _severities(item.errors, item.warnings) + ": "
              + found.clean(item.says), _now(found, now.get(item.rule)),
              found.clean(item.reason)] for item, *_ in judged.missing])
    if judged.known:
        yield tag("h3", "Known findings")
        yield table(
            "expected", ["Rule", "What it looks at", "What it found",
                         "Why that is so"],
            [[*_named(found, rule), _severities(
                rule.count(rules.ERROR), rule.count(rules.WARNING)) + ": "
              + found.clean(rule.summary), found.clean(item.reason)]
             for rule, item in judged.known])
    yield tag("h3", "Every rule")
    yield table(
        "rules", ["Rule", "What it looks at", "Outcome", "What it saw"],
        [[*_named(found, rule), tag("span", _outcome(rule), class_="fix"),
          found.clean(rule.summary)] for rule in answer.rules],
        widths={1: 34})


def _now(found, rule):
    """What a rule says in the answer, None for one that is not there."""
    if rule is None:
        return "the answer does not have this rule"
    return f"{_outcome(rule)}: {found.clean(rule.summary)}"


def _named(found, rule):
    """How wader calls a rule, and what it says that it looks at."""
    return [_id(found.clean(rule.id)), found.clean(rule.title)]


def _id(rule):
    return tag("span", rule, class_="fix")


def _outcome(rule):
    said = _severities(rule.count(rules.ERROR), rule.count(rules.WARNING))
    if rule.outcome == rules.FOUND or said:
        return said
    return OUTCOMES.get(rule.outcome, "not evaluated")


def _severities(errors, warnings):
    return " and ".join(count(n, what) for n, what in (
        (errors, "error"), (warnings, "warning")) if n)


def _messages(found, rule):
    """The first of its errors and warnings, the errors before."""
    said = [message for severity in (rules.ERROR, rules.WARNING)
            for kind, message in rule.findings if kind == severity]
    more = len(said) - SHOWN
    return items([found.clean(text) for text in said[:SHOWN]]
                 + ([f"and {more} more"] if more > 0 else []))


# --------------------------------- runs --------------------------------
def runs(found):
    """How far the models came."""
    there = {name: found.runs.get(key) for key, name in MODELS.items()}
    ran = {name: run for name, run in there.items() if run}
    for name, run in there.items():
        if run is None:
            yield para(f"The case has no input of {name}.")
    if not ran:
        return
    rows = [("The first step begins", lambda run: time(run.begin)),
            ("The last step ends", lambda run: time(run.end)),
            ("Length of a step", lambda run: step(run.step)),
            ("Steps of the input", lambda run: number(run.steps)),
            ("Steps of the output", lambda run: number(run.done)
             if run.written else "it has not run"),
            ("Came to its end", lambda run: "yes" if run.finished else "no"),
            ("Output written", lambda run: time(run.written) + " UTC"
             if run.written else NOTHING),
            ("Input beside what the build wrote", lambda run:
             beside_the_build(found, KEYS[run.model])[1]),
            ("Input that is newer than the output", lambda run:
             ", ".join(run.newer) if run.newer else "none"
             if run.written else NOTHING),
            ("Begins with", lambda run: beginning(found, run))]
    yield table("steps", ["", *ran], [
        [what, *(of(run) for run in ran.values())] for what, of in rows],
        "The clock is that of the report, "
        f"{clock_name(found.clock)}; only the time of the output is in UTC.")
    if any(start_of(found, run) not in (None, run.begin)
           for run in ran.values()):
        yield para(
            "A model needs months until the water in its soil no longer "
            "shows how the run began. So a run often begins with the state "
            "at the end of another one, even of another year: that is nearer "
            "to the truth than a cold start, and it is not the real state of "
            "this time.")
    for name, run in ran.items():
        for text in run.wrong:
            yield para(tag("strong", f"{name}: "), found.clean(text), ".")
    if "DHSVM" in ran:
        yield from _balance(found, ran["DHSVM"])
    if "EF5" in ran:
        yield from _of_ef5(found, ran["EF5"])


def start_of(found, run):
    """The time of the state that a run starts from, on the clock of the
    report; None for a cold start."""
    options = getattr(found.config, "dhsvm" if run.model == "DHSVM"
                      else "ef5", None)
    if options is None or options.start is None:
        return None
    stamp = options.start.stamp
    if stamp is None:
        return run.begin
    if run.model == "DHSVM":
        return datetime.strptime(stamp, "%m.%d.%Y.%H.%M.%S")
    return datetime.strptime(stamp, "%Y%m%d_%H%M") + run.clock


def as_it_should(found, run):
    """Whether EF5 began from the state of the configuration, or without
    one if it names none: None if nobody can say. Also in words."""
    if run.state is None:
        return None, (f"nobody kept its log as {LOG}, and nothing else says "
                      "it")
    there, gone = run.state
    if start_of(found, run) is None:
        return not there, (
            f"it read {count(len(there), 'grid')} of a state, such as "
            f"{there[0]}" if there else "it read no state")
    if gone:
        return False, (
            f"it did not find {len(gone)} of the "
            f"{count(len(there) + len(gone), 'grid')} of the state, such as "
            f"{gone[0]}, and began without "
            f"{'it' if len(gone) == 1 else 'them'}")
    if not there:
        return False, "its log names no state that it read"
    return True, f"it read the {count(len(there), 'grid')} of the state"


def beginning(found, run):
    """With what a run begins, in words: by the configuration, and by the log
    of EF5 where that says something else. DHSVM writes no such log."""
    good, said = as_it_should(found, run)
    return _planned(found, run) + (
        f". But that was not so: {said}" if good is False else "")


def _planned(found, run):
    """The start that the configuration asks for."""
    state = start_of(found, run)
    if state is None:
        return ("a cold start: no snow, and the soil at its field capacity"
                if run.model == "DHSVM" else
                "a cold start: no snow and empty channels")
    text = f"the state of {time(state)}"
    if state != run.begin:
        text += (", the end of another run, although this one begins "
                 f"{time(run.begin)}")
    return text


def _balance(found, run):
    yield tag("h3", "The water of DHSVM")
    if not run.balance:
        yield para(f"DHSVM wrote no {BALANCE}. It does so when it comes to "
                   "its end.")
        return
    rain = run.of_balance(RAIN)
    yield table(
        "balance", ["Line of DHSVM", "What it is", "mm",
                    "% of the precipitation"],
        [[name, TERMS.get(name, ""), number(value, 3),
          number(100 * value / rain, 2) if rain else NOTHING]
         for name, value in run.balance],
        f"The water of the whole run over the basin, from {BALANCE}.",
        (2, 3))
    if rain and found.case.forcing:
        yield para("The precipitation here is what DHSVM got. It can differ "
                   "a little from the sum in part 4: DHSVM changes it with "
                   "the elevation of each cell, takes each place of the "
                   "weather to lie on the middle of its cell, and rounds its "
                   "sum.")
    yield from _two_ways(found, run)
    yield from _through_the_channels(found, run)
    if run.of_balance(ERROR) is not None:
        yield para(_what_is_left(run))
    odd = odd_lines(run.balance)
    if odd:
        yield para(tag("strong", "The lines do not add up: "),
                   "; ".join(odd), ". DHSVM writes them all from the same "
                   "numbers, so somebody changed the file.")
    if run.log:
        yield para(
            tag("strong", "DHSVM says below these lines: "),
            "; ".join(found.clean(text) for text in run.log), ". It does so "
            "where the soil holds less than nothing, and where more water "
            "stands on the ground and on the plants at the end than a tenth "
            "of what came in. In a short or dry run little came in, and the "
            "second need be no mistake.")


def _what_is_left(run):
    """What does not add up in the balance of DHSVM, with the rounding of its
    sums and without it."""
    error, rain, off, left = (run.of_balance(ERROR), run.of_balance(RAIN),
                              run.rounding, run.left)
    cells = (f"{off.cells:,} cells" if off.cells else "cells") \
        + ", one after the other,"

    def share(part):
        return f", {number(100 * abs(part) / rain, 4)}% of the " \
            "precipitation" if rain else ""
    text = (
        f"What does not add up is {number(abs(error), 3)} mm by DHSVM's own "
        f"balance{share(error)}. "
        + (f"In each step DHSVM adds up the water in all {cells} and this "
           "one has more digits for that than the seven of the published "
           "DHSVM. " if off.mended else
           "That number includes a rounding: in each step DHSVM adds up the "
           f"water in all {cells} in a number of seven digits. "))
    more = (f"more than {MASS_ERROR:g}% of the precipitation and more than "
            f"{LEAST:g} mm")
    less = (error if left is None else left) < 0
    loses = f"this run {'loses' if less else 'makes'} water" + (
        f", or {'less' if less else 'more'} came in than the case has."
        if run.rain_off is not None and not near(rain, run.asked) else ".")
    if left is None:
        return text + (
            "This sum can be off at the start and at the end"
            + (f", by up to {number(off.most, 2)} mm together"
               if off.most else "")
            + f", and nobody can say by how much it is: {off.unknown}."
        ) + {None: " So water can be lost here, or none.", False: "",
             True: f" But even without that much, {more} are left: {loses}"
             }[lost(run)]
    return text + (
        f"This sum is off by {signed(off.start, 3)} mm at the start and by "
        f"{signed(off.end, 3)} mm at the end, and the balance takes the one "
        "from the other. "
        + ("The precipitation is added up cell by cell too, and that sum is "
           f"off by {signed(run.rain_off, 3)} mm in the whole run. "
           if rain and run.rain_off is not None else "")
        + f"Added up with more digits, {number(abs(left), 3)} mm are left"
        f"{share(left)}."
    ) + {True: f" That is {more}. Rounding does not explain it: {loses}",
         False: "", None:
         " The precipitation is added up cell by cell too, and that sum can "
         f"be off by up to {number(run.rain_unsure, 2)} mm. Nobody can say by "
         "how much, because the case may have another one. So water can be "
         "lost here, or none."}[lost(run)]


def _two_ways(found, run):
    """Why wader has another number for the water at the start."""
    if found.no_answer or run.of_balance(AT_FIRST) is None or not FIRST & {
            rule.id for rule in found.answer.rules
            if rule.outcome in (rules.PASSED, rules.FOUND)}:
        return
    start = run.rounding.start
    yield para(
        f"{AT_FIRST} is another number than wader finds in the files of the "
        f"first state (part 5, {' and '.join(sorted(FIRST))}), and neither "
        "is wrong: a channel takes a part of the soil of its cell away. DHSVM "
        "leaves the water of that part out, and wader counts it. What else "
        "lies between the two is the rounding of DHSVM's sum"
        + ("." if start is None else f", {signed(start, 3)} mm."))


@dataclass(frozen=True)
class Channels:
    """The water in the channels of DHSVM over a whole run, mm over the
    basin; None where no file says it."""

    into: float                 # what runs into them, by the balance
    out: float | None           # what leaves them at the outlets, by
    #                             STREAMFLOW, which lacks the first step
    first: float | None         # what leaves them in that step
    more: float | None          # what they hold more at the end

    @property
    def unknown(self):
        """The files that do not say it, in words; "" if all is there."""
        return " and ".join(text for value, text in (
            (self.out, f"{STREAMFLOW} lacks the flow of an outlet"),
            (self.first, f"{FLOWS} does not have the flow of the first step"),
            (self.more, f"{CHANNEL} of the start or of the end is not there"))
            if value is None)

    @property
    def due(self):
        """What has to leave them after the first step."""
        return self.into - self.first - self.more

    @property
    def lost(self):
        """Whether another volume leaves them than has to."""
        return not abs(self.out - self.due) <= max(
            ROUNDED, self.into * LOST / 100)


def in_the_channels(found, run):
    """The water in the channels of DHSVM; None for a run that did not come
    to its end."""
    if not run.finished or run.of_balance(INTO) is None:
        return None
    case, flow = found.case, run.flow.values
    names = [names_of(case, reach)["dhsvm"]
             for reach in case.network.outlets.reach_id]
    out = flow[names].sum().sum() if {*names} <= {*flow} else None
    area = case.grid.dx * case.grid.dy * int(
        (case.fields["basin_mask"].values == 1).sum())
    return Channels(run.of_balance(INTO), *(
        None if volume is None else millimetres(volume, area)
        for volume in (out, run.first, run.more)))


def _through_the_channels(found, run):
    """How the water that runs into the channels is another number than the
    flow at the outlet, or that the two do not go together."""
    water = in_the_channels(found, run)
    if water is None or water.out is None:
        return
    outlet = "outlet" if len(found.case.network.outlets) == 1 else "outlets"
    said = (f"{INTO}, {number(water.into, 3)} mm, is what runs into the "
            f"channels, and what leaves them at the {outlet} is "
            f"{number(water.out, 3)} mm by {STREAMFLOW}. ")
    if water.unknown:
        yield para(said, "Nobody can say whether the two go together: "
                   f"{water.unknown}.")
        return
    first = "the flow of the first step, which DHSVM does not write there, " \
        f"{number(water.first, 3)} mm"
    change = "the change of the water in the channels from the start to the " \
        f"end, {signed(water.more, 3)} mm"
    if not water.lost:
        yield para(said, f"Between the two lie {first}, and {change}.")
        return
    yield para(
        said, tag("strong", "These two numbers do not go together."),
        f" With {first}, and {change}, {number(water.due, 3)} mm have to "
        "leave. So water is lost or made on its way through the channels, or "
        "one of these files is not the one that this run wrote.")


def _of_ef5(found, run):
    yield tag("h3", "The water of EF5")
    if run.log:
        yield para("Its log complains: "
                   + "; ".join(found.clean(text) for text in run.log) + ".")
    if run.flow is None:
        yield para("EF5 left no flow at the outlet.")
        return
    volume = float(run.flow.values.outlet.sum())
    area = float(found.case.network.outlets.drainage_area.max())
    yield para(
        "EF5 writes no balance. The flow at the outlet is "
        f"{number(1000 * volume / area, 1)} mm over the basin in the "
        + ("whole run." if run.finished else
           f"{count(run.done, 'step')} that are there."))


# --------------------------------- flow --------------------------------
def flow(found):
    """The flow, beside others."""
    if not any(run.flow is not None for run in found.runs.values()):
        yield para("No model has left a flow.")
        return
    yield from _chart(found)
    named = {item.name for item in found.config.report.flows}
    if not named:
        yield para("The configuration names no other run and no gauge to "
                   "compare the flow with (report.flows).")
    if not any(item.kind == MEASURED for item in found.flows):
        yield para(tag("strong", "No flow in this report was measured. "),
                   "It shows how far results of models lie apart, and not "
                   "which of them is right.")
    if any(item.places for item in found.flows):
        yield _measures(found)
    for number_, item in enumerate(found.flows, start=1):
        yield from _beside(found, item, number_)


def _chart(found):
    """The daily flow at the outlet: of the models, and of the first flow
    that they are compared with there."""
    lines, other = [], None
    for item in found.flows:
        for place in item.places:
            if place.name == "the outlet" and item.named and not lines:
                lines.append((item.name, figures.OTHERS, figures.daily(
                    place.found.other, place.found.step)))
                other = item
    for key, run in found.runs.items():
        series = at_the_outlet(found, key)
        if series is not None:
            name = MODELS[key]
            lines.append((name, figures.SERIES[name],
                          figures.daily(series, run.flow.step)))
    lines = [line for line in lines if line[2].notna().any()]
    if not lines:
        yield para("No day is there as a whole, so the days have no curve.")
        return
    days = pd.date_range(min(line[2].index[0] for line in lines),
                         max(line[2].index[-1] for line in lines))
    said = "The mean flow of each day at the outlet."
    if other and other.name == lines[0][0] and other.clock != found.clock:
        said += (f" The days of {other.name} are those of its own clock, "
                 f"{clock_name(other.clock)}.")
    said += _together(lines)
    yield figures.figure(
        figures.lines(days, [(name, color, values.reindex(days) / 86400)
                             for name, color, values in lines],
                      "m\N{SUPERSCRIPT THREE}/s", "Daily flow at the outlet"),
        said)


def _together(lines):
    """Which curves lie on each other, so that one of them is hardly seen,
    and what that means here."""
    lines = [(name, values / 86400) for name, _, values in lines]
    near_ = TOGETHER * max(values.max() for _, values in lines)
    cubic, said = "m\N{SUPERSCRIPT THREE}/s", ""
    for place, (one, values) in enumerate(lines):
        for other, others in lines[place + 1:]:
            apart = (values - others).abs().dropna()
            near = int((apart <= near_).sum())
            if not near or near < MOSTLY * len(apart):
                continue
            said += f" The curves of {one} and {other} lie on each other"
            most = round(apart.max(), 3)
            if near < len(apart):
                day = apart.idxmax()
                said += (
                    f" on {near} of {len(apart)} days: there they differ by "
                    f"at most {number(near_, 3)} {cubic}, "
                    f"{100 * TOGETHER:g}% of the highest day of this figure. "
                    f"They are furthest apart on {day:%Y-%m-%d}, by "
                    f"{number(most, 3)} {cubic}: {number(values[day], 3)} and "
                    f"{number(others[day], 3)}.")
            elif most:
                said += (f": no day differs by more than {number(most, 3)} "
                         f"{cubic}.")
            else:
                said += ": they are the same."
    return said


def at_the_outlet(found, key):
    """The flow of a model at the largest outlet, m3 in each step; None if
    there is none. Every run is on the clock of the report."""
    run = found.runs[key]
    name = names_of(found.case, None)[key]
    if run.flow is None or name not in run.flow.values:
        return None
    return run.flow.values[name]


def _measures(found):
    """What the measures are, and an example of the two that need one."""
    days = found.config.report.leave_out
    place = next(item.places[0] for item in found.flows if item.places)
    cubic = "m\N{SUPERSCRIPT THREE}/s"
    (low, there), high = marks(place.found)
    a_day = "" if low != low else (
        f" In the first comparison below that day has {number(low, 3)} "
        f"{cubic} at {place.name}, and {number(there, 3)} {cubic} in the "
        "other flow.")
    return tag(
        "div", para("What the numbers mean:"), items([
            "All, a year, November to March: how much more water runs off in "
            "that time than in the other flow, in % of the other.",
            "Low flow: the same for one day with little water, the one that "
            "only 5% of the days stay below." + a_day,
            "High flow: the same for the water of the highest 1% of the "
            "steps of each flow. In the first comparison these are the steps "
            f"from {number(high[0], 3)} {cubic} on, and from "
            f"{number(high[1], 3)} {cubic} on in the other flow.",
            "Daily NSE, the efficiency of Nash and Sutcliffe: 1 where the "
            "flows of all days are the same, below 0 where the mean of the "
            "other flow would be the better guess.",
            f"The first {count(days, 'day')} of a run are left out "
            "(report.leave_out_days)." if days else
            "The whole time counts."]))


def _beside(found, item, number_):
    """The flow of a model beside another one."""
    yield tag("h3", f"{item.model or 'A model'} beside {item.name}")
    title, version, licence = item.described
    what = {MODEL: "the result of a model and was not measured",
            MEASURED: "measured at a gauge"}[item.kind]
    if not item.named:
        yield para("Both are results of models of this case. No limit is "
                   "set, for neither is the truth.")
    else:
        yield para(f"The other flow, {item.name}, is {what}. " + (
            f"It comes from {found.clean(title)}" if title else
            "The configuration does not say where it comes from")
            + (f" ({found.clean(version)})" if version else "")
            + (f"; its terms: {found.clean(licence)}" if licence else "")
            + ".")
    if item.problem:
        yield para(tag("strong", "Not compared: "), found.clean(item.problem),
                   ".")
        return
    years = list(dict.fromkeys(name for place in item.places
                               for name in place.years))
    limited = any(place.limit is not None for place in item.places)
    several = len(years) > 1
    yield table(
        f"flow_{number_}",
        ["Place", f"Drains here, {SQUARE}", f"Drains there, {SQUARE}",
         *(["Limit, %"] if limited else []), "All, %",
         *([f"{name}, %" for name in years] if several else []),
         "Nov to Mar, %", "Low flow, %", "High flow, %", "Daily NSE"],
        [[place.name, number(place.area, 3), number(place.theirs, 3),
          *([plain(place.limit) if place.limit is not None else NOTHING]
            if limited else []),
          signed(place.measures["volume"]),
          *([signed(place.years.get(name)) for name in years] if several
            else []),
          *(signed(place.measures[key]) for key in ("winter", "low",
                                                    "high")),
          number(place.measures["nse"], 4)] for place in item.places],
        f"How the flow of {item.model} differs from that of {item.name}.",
        range(1, 9 + limited + several * len(years)), wide=True)
    short = [place for place in item.places
             if place.found.shared < place.found.asked]
    if short:
        yield para("Not the whole time is compared: " + "; ".join(
            f"{place.name}, {place.found.shared:,} of "
            f"{count(place.found.asked, 'step')}" for place in short) + ".")
    months = list(dict.fromkeys(month for place in item.places
                                for month in place.months))
    yield table(
        f"flow_{number_}_months",
        ["Month", *(f"{place.name}, %" for place in item.places)],
        [[month, *(signed(place.months.get(month))
                   for place in item.places)] for month in months],
        f"The same by month, on a clock of {clock_name(item.clock)}.",
        range(1, 1 + len(item.places)), wide=True)


# --------------------------------- words -------------------------------
def time(moment):
    return f"{moment:%Y-%m-%d %H:%M}"


def step(length):
    hours = length / timedelta(hours=1)
    return f"{plain(hours)} h" if hours >= 1 \
        else f"{length // timedelta(minutes=1)} min"
