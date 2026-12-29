"""What wader found in the input of DHSVM, held against what is known of it.

wader looks through the finished input of DHSVM before a run. This package
neither imports nor starts it (PLAN.md 2.4). Somebody asks it, in the folder
of the input, and keeps its answer in a file, which the configuration names
(`report.wader`):

    wader check dhsvm INPUT --json > wader.json

The findings that are known beforehand, each with its reason, stand in the
configuration too (`report.expected_findings`). A finding beyond them is one
that nobody has looked at, and one of them that does not come means that the
list is wrong.
"""

import json
from dataclasses import dataclass
from pathlib import Path

from casewright.dhsvm.input_set import INPUT
from casewright.report.page import count
from casewright.report.runs import ResultError, input_files

ERROR, WARNING = "error", "warning"
PASSED, FOUND, IDLE = "pass", "fail", "skip"    # else: not evaluated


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


def judge(rules, expected):
    """Sort the rules by what ``expected``, config.Expected, says of them."""
    known = {item.rule: item for item in expected}
    judged = Judged([], [], [], [], [], [])
    for rule in rules:
        item = known.get(rule.id)
        errors, warnings = rule.count(ERROR), rule.count(WARNING)
        listed = (item.errors, item.warnings) if item else (0, 0)
        if rule.outcome not in (PASSED, FOUND):
            (judged.idle if rule.outcome == IDLE else judged.left_out
             ).append(rule)
            continue
        more = max(errors - listed[0], 0), max(warnings - listed[1], 0)
        if any(more):
            judged.unknown.append((rule, *more))
        if item and (errors or warnings):
            judged.known.append((rule, item))
        elif not errors and not warnings:
            judged.clean.append(rule)
    said = {rule.id: (rule.count(ERROR), rule.count(WARNING))
            for rule in rules}
    for item in expected:
        errors, warnings = said.get(item.rule, (0, 0))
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
