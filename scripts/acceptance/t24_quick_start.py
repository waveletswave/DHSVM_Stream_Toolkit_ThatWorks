"""T24: walk through docs/quick_start.md on a new computer.

    python t24_quick_start.py write docs/quick_start.md > walk.sh   # here
    bash walk.sh > walk.log 2>&1        # there, in an empty folder
    python t24_quick_start.py check docs/quick_start.md walk.log    # here

`write` takes the boxes of the page in their order and makes one shell script
of them that does what a reader does, and nothing else:

    bash        type the lines, one after the other, in the same window
    diff FILE   change that file: the lines with - go, those with + come. The
                place has to be there exactly once
    yaml FILE   add the lines at the end of that file

Any other box is not typed. A box `text` is what the box `bash` before it has
to print, with `...` for what is left out. `check` compares the two, and looks
for commands that failed: a build may stop only where the page says so, in a
box with a line that begins with "casewright: ". Exit status 0 if the page is
right.
"""

import re
import shlex
import sys

CHANGE = '''change() {
python - "$1" "$2" <<'END'
import sys
path, box = sys.argv[1:]
lines = box.split("\\n")
old, new = ("".join(line[1:] + "\\n" for line in lines if line[:1] != sign)
            for sign in "+-")
with open(path) as f:
    text = f.read()
if ("\\n" + text).count("\\n" + old) != 1:
    sys.exit(f"{path} has this not once:\\n{old}")
with open(path, "w") as f:
    f.write(("\\n" + text).replace("\\n" + old, "\\n" + new)[1:])
END
}'''
MARK = "#### "      # in front of what the walk says itself


def boxes(page):
    """The boxes of a page: (what it is, the file it is for, its lines)."""
    found = []
    for head, body in re.findall(r"^```(.+)\n((?:.*\n)*?)```$", page,
                                 re.MULTILINE):
        kind, _, name = head.partition(" ")
        found.append((kind, name, body.splitlines()))
    return found


def walk(page):
    """The shell script that types the page."""
    lines = ["# written by scripts/acceptance/t24_quick_start.py", CHANGE,
             "STARTED=$SECONDS",
             f"trap 'echo \"{MARK}failed: $BASH_COMMAND\"' ERR"]
    for number, (kind, name, body) in enumerate(boxes(page)):
        if kind == "bash":
            for command in body:
                lines += [f"echo {shlex.quote(f'{MARK}$ {command}')}", command]
        elif kind == "diff":
            lines.append(f"change {name} {shlex.quote(chr(10).join(body))}")
        elif kind == "yaml":
            lines += [f"cat >> {name} <<'END'", *body, "END"]
        else:
            continue
        lines.append(f'echo "{MARK}box {number}: $((SECONDS - STARTED)) s"')
    return "\n".join(lines) + "\n"


def pattern(body):
    """A regular expression for the lines of a box `text`."""
    text = "".join("(?:.*\n)*?" if line == "..." else ".*?".join(
        re.escape(part) for part in line.split("...")) + "\n"
                   for line in body)
    return re.compile(text)


def problems(page, log):
    """What of the page did not come true in the walk, a list of texts."""
    found = []
    said, start = {}, 0
    for mark in re.finditer(rf"^{MARK}box (\d+): .*\n", log, re.MULTILINE):
        said[int(mark[1])] = log[start:mark.start()]
        start = mark.end()
    last, stops = None, set()
    for number, (kind, name, body) in enumerate(boxes(page)):
        if kind in ("bash", "diff", "yaml"):
            if number not in said:
                found.append(f"box {number}, {kind} {name}: the walk did not "
                             "come to its end")
            last = number if kind == "bash" else last
        elif kind == "text":
            shown = "".join(line + "\n" for line in said.get(
                last, "").splitlines() if not line.startswith(MARK))
            if not pattern(body).fullmatch(shown):
                found.append(f"box {number}: this did not come out:\n"
                             + "\n".join(body) + "\nbut this:\n" + shown)
            if any(line.startswith("casewright: ") for line in body):
                stops.add(last)
    for number, text in said.items():
        failed = re.findall(rf"^{MARK}failed: (.*)$", text, re.MULTILINE)
        if number in stops:
            if len(failed) != 1 or "casewright build" not in failed[0]:
                found.append(f"box {number}: the build did not stop")
        elif failed:
            found.append(f"box {number}: failed: {'; '.join(failed)}")
    return found


def main(what, path, log=None):
    with open(path, encoding="utf-8") as f:
        page = f.read()
    if what == "write":
        print(walk(page), end="")
        return 0
    with open(log, encoding="utf-8") as f:
        said = f.read()
    found = problems(page, said)
    took = re.findall(rf"^{MARK}box \d+: (\d+) s$", said, re.MULTILINE)
    print("\n\n".join(found)
          or f"the walk went as the page says, in {took[-1]} s")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
