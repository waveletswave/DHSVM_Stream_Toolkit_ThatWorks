"""What wader found in the input of DHSVM, held against what is known of it.

wader looks through the finished input of DHSVM before a run. This package
neither imports nor starts it (PLAN.md 2.4). Somebody asks it, in the folder
of the input, and keeps its answer in a file, which the configuration names
(`report.wader`):

    wader check dhsvm INPUT --json > wader.json

The findings that are known beforehand, each with its reason, stand in the
configuration too (`report.expected_findings`), with the words that wader says
of them. A finding beyond them is one that nobody has looked at, and one of
them that does not come means that the list is wrong. A rule that finds as
much as before and says other words of it has found another thing: that is
both of the two.
"""

import json
from dataclasses import dataclass
from pathlib import Path

from casewright.dhsvm.input_set import INPUT
from casewright.report.page import count
from casewright.report.runs import ResultError, input_files

ADDRESS = "https://github.com/waveletswave/wader"
ERROR, WARNING = "error", "warning"
PASSED, FOUND, IDLE = "pass", "fail", "skip"    # else: not evaluated
# The rules for DHSVM that wader has at the commit KNOWN_AT, by `wader rules
# dhsvm`. It can be asked for some of them alone (--rules), and what an answer
# lacks was not looked at.
KNOWN_AT = "94c5b3c"
RULES = tuple(f"DHSVM-{part}-{number:03d}" for part, numbers in (
    ("CFG", range(1, 6)), ("MAP", range(1, 4)), ("MET", range(1, 5)),
    ("NET", (1, 3, 4, 5, 6, 7, 8, 10, 12, 13, 14)), ("RUN", range(1, 5)),
    ("SOIL", range(1, 4)), ("STA", (1, 3, 4)), ("VEG", range(1, 8)))
    for number in numbers)


@dataclass(frozen=True)
class Rule:
    """A rule of wader and what it found."""

    id: str
    title: str
    outcome: str
    summary: str
    findings: tuple             # (severity, message)

    def count(self, severity):
        """How many of its findings are of this severity."""
        return sum(kind == severity for kind, _ in self.findings)


@dataclass(frozen=True)
class Answer:
    """What wader said."""

    version: str
    about: Path                 # the file that it was asked about
    context: dict               # what it saw there, in words
    rules: tuple                # Rule
    written: float              # when the file with the answer was, s


@dataclass(frozen=True)
class Judged:
    """The rules, by what was known of them."""

    unknown: list               # (Rule, errors, warnings) beyond the known
    known: list                 # (Rule, Expected), of which some came
    missing: list               # (Expected, errors, warnings) that did not
    left_out: list              # Rule, not evaluated
    idle: list                  # Rule, of nothing that this input has
    clean: list                 # Rule, without an error or a warning

    def beyond(self, severity):
        """Errors or warnings that nobody expected."""
        place = 1 if severity == ERROR else 2
        return sum(item[place] for item in self.unknown)

    def expected(self, severity):
        """{rule: how many of its errors or warnings the configuration
        lists}, of those that came."""
        kind = "errors" if severity == ERROR else "warnings"
        made = {rule.id: min(rule.count(severity), getattr(item, kind))
                for rule, item in self.known}
        return {rule: number for rule, number in made.items() if number}

    @property
    def accepted(self):
        """The same for both and for all rules, in words; "" for none."""
        sums = {kind: sum(self.expected(kind).values())
                for kind in (ERROR, WARNING)}
        return " and ".join(count(number, kind) for kind, number
                            in sums.items() if number)


def read_answer(path):
    """Read what `wader check dhsvm ... --json` wrote."""
    path = Path(path)
    try:
        said = json.loads(path.read_text(encoding="utf-8"))
        if said["model"] != "dhsvm":
            raise ResultError(f"{path}: wader was asked about "
                              f"{said['model']}, not DHSVM")
        rules = tuple(Rule(
            item["rule"]["id"], item["rule"]["title"], item["outcome"],
            item["summary"], tuple((found["severity"], found["message"])
                                   for found in item["findings"]))
            for item in said["results"])
        return Answer(said["wader_version"],
                      Path(said["workdir"]) / said["input"],
                      dict(said["context"]), rules, path.stat().st_mtime)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ResultError(f"{path}: is not what `wader check dhsvm {INPUT} "
                          f"--json` writes: {type(exc).__name__}: {exc}"
                          ) from exc


def lacking(answer):
    """Those of RULES that the answer says nothing of."""
    there = {rule.id for rule in answer.rules}
    return [name for name in RULES if name not in there]


def judge(rules, expected):
    """Sort the rules by what ``expected``, config.Expected, says of them."""
    known = {item.rule: item for item in expected}
    judged = Judged([], [], [], [], [], [])
    came = {}
    for rule in rules:
        if rule.outcome not in (PASSED, FOUND):
            (judged.idle if rule.outcome == IDLE else judged.left_out
             ).append(rule)
            continue
        errors, warnings = rule.count(ERROR), rule.count(WARNING)
        item = known.get(rule.id)
        if item and item.says.split() != rule.summary.split():
            item = None                 # it is not the finding that is known
        listed = (item.errors, item.warnings) if item else (0, 0)
        more = max(errors - listed[0], 0), max(warnings - listed[1], 0)
        if any(more):
            judged.unknown.append((rule, *more))
        if item and (errors or warnings):
            judged.known.append((rule, item))
            came[rule.id] = errors, warnings
        elif not errors and not warnings:
            judged.clean.append(rule)
    for item in expected:
        errors, warnings = came.get(item.rule, (0, 0))
        fewer = max(item.errors - errors, 0), max(item.warnings - warnings, 0)
        if any(fewer):
            judged.missing.append((item, *fewer))
    return judged


def about_this(answer, folder):
    """Why the answer is not one about the input of DHSVM in ``folder`` as it
    is now, or None."""
    if answer.about.resolve() != (Path(folder) / INPUT).resolve():
        return "wader was asked about another folder"
    newer = [path for path in input_files(folder)
             if path.stat().st_mtime > answer.written]
    if newer:
        return (f"{count(len(newer), 'file')} of the input "
                f"{'is' if len(newer) == 1 else 'are'} newer than what wader "
                "said")
    return None
