"""The pieces of HTML that a report is made of.

The report is one file that any browser opens without a network and prints:
no script, no font and no picture of another place. Everything that comes from
a file is escaped, and no absolute path is printed, because one can hold the
name of a person or of a machine.
"""

import getpass
import os
import re
from html import escape
from pathlib import Path

GONE = "\N{HORIZONTAL ELLIPSIS}/"       # in place of the folders of a path
LONG = 32                       # letters of a word that a table may break
NOTHING = "\N{EN DASH}"                 # a number that there is not
SQUARE = "km\N{SUPERSCRIPT TWO}"
CSS = """
:root { color-scheme: light; --ink: #0b0b0b; --soft: #52514e;
  --line: #d9d8d3; --good: #006300; --bad: #b3261e; --open: #7a4b00; }
* { box-sizing: border-box; }
body { font: 15px/1.5 system-ui, "Segoe UI", Helvetica, Arial, sans-serif;
  color: var(--ink); background: #fff; margin: 0 auto; padding: 24px 20px;
  max-width: 820px; overflow-wrap: break-word; }
h1 { font-size: 26px; line-height: 1.25; margin: 0 0 4px; }
h2 { font-size: 20px; margin: 36px 0 8px; padding-top: 12px;
  border-top: 1px solid var(--line); }
h3 { font-size: 16px; margin: 20px 0 6px; }
p, ul, ol { margin: 8px 0; }
.under, figcaption, caption { color: var(--soft); font-size: 13px; }
table { border-collapse: collapse; margin: 10px 0 14px; width: 100%;
  font-size: 13px; line-height: 1.4; }
caption { text-align: left; padding: 0 0 4px; }
th, td { text-align: left; vertical-align: top; padding: 4px 10px 4px 0;
  border-bottom: 1px solid var(--line); }
th { color: var(--soft); font-weight: 600; }
td.n, th.n { text-align: right; font-variant-numeric: tabular-nums; }
tr.group th { color: var(--ink); padding-top: 10px; }
table.slim { width: auto; min-width: 45%; }
.long, .sum, a { overflow-wrap: anywhere; }
.sum { font-size: 10px; }
.fix, .word { white-space: nowrap; }
figure { margin: 14px 0; }
svg { display: block; width: 100%; height: auto; }
svg text { font-family: system-ui, "Segoe UI", Helvetica, Arial, sans-serif; }
code, pre { font: 12px/1.45 ui-monospace, Menlo, Consolas, monospace; }
pre { white-space: pre-wrap; border: 1px solid var(--line);
  padding: 8px 10px; margin: 8px 0; }
pre.two { columns: 2; }
blockquote { margin: 8px 0 14px; padding-left: 14px;
  border-left: 3px solid var(--line); }
.word { font-weight: 600; }
.good { color: var(--good); } .bad { color: var(--bad); }
.open { color: var(--open); } .none { color: var(--soft); }
nav ol { columns: 2; padding-left: 22px; }
a { color: #1f5fae; }
@page { margin: 15mm; }
@media print {
  body { max-width: none; padding: 0; font-size: 10pt; line-height: 1.4; }
  h1 { font-size: 17pt; } h2 { font-size: 13pt; margin-top: 18pt; }
  h3 { font-size: 11pt; margin-top: 10pt; }
  table { font-size: 8.5pt; line-height: 1.3; }
  th, td { padding: 2pt 7pt 2pt 0; }
  .under, figcaption, caption { font-size: 8.5pt; }
  pre { font-size: 7.5pt; }
  h2, h3, caption { break-after: avoid; }
  tr, figure { break-inside: avoid; } tr.group { break-after: avoid; }
  thead { display: table-header-group; }
  a { color: inherit; text-decoration: none; }
}
@media (max-width: 560px) { nav ol, pre.two { columns: 1; }
  .wide { overflow-x: auto; } .wide table { min-width: 520px; } }
"""


class Html(str):
    """Text that is HTML already."""


BREAK = Html("<br>")


def html(value):
    """A value as HTML: as it is if it is that, else escaped."""
    return value if isinstance(value, Html) else Html(escape(str(value)))


def join(*parts, by=""):
    """Several values as one piece of HTML."""
    return Html(html(by).join(html(part) for part in parts))


def tag(name, *inside, **attributes):
    """An element. ``class_`` stands for class; None leaves one out."""
    said = "".join(f' {key.rstrip("_").replace("_", "-")}='
                   f'"{escape(str(value))}"'
                   for key, value in attributes.items() if value is not None)
    return Html(f"<{name}{said}>{join(*inside)}</{name}>")


def para(*inside, **attributes):
    """A paragraph."""
    return tag("p", *inside, **attributes)


def items(rows):
    """A list."""
    return tag("ul", *(tag("li", row) for row in rows))


def table(name, head, rows, caption=None, numbers=(), wide=False,
          widths=None, once=()):
    """A table with the id ``name``. ``numbers`` are the columns that are set
    to the right, ``widths`` {column: its share of the width, %}. A row that
    is one text is the heading of those below. In the columns ``once`` a text
    that holds for several rows, one below the other, stands there once."""
    kinds = ["n" if i in numbers else None for i in range(len(head))]
    wide_ = {i: f"width:{part}%" for i, part in (widths or {}).items()}
    rows = list(rows)
    made = tag(
        "table", *([tag("caption", caption)] if caption else []),
        tag("thead", tag("tr", *(
            tag("th", cell, class_=kind, scope="col", style=wide_.get(i))
            for i, (cell, kind) in enumerate(zip(head, kinds))))),
        tag("tbody", *(_row(row, kinds, spans) for row, *spans in zip(
            rows, *(_spans(rows, i) if i in once else [1] * len(rows)
                    for i in range(len(head)))))), id=name,
        class_="slim" if len(head) < 3 else None)
    return tag("div", made, class_="wide") if wide else made


def _spans(rows, column):
    """For each row over how many rows its cell in the ``column`` goes; 0 if
    it is in the cell of a row above."""
    found, first = [1] * len(rows), None
    for i, row in enumerate(rows):
        if isinstance(row, str):
            first = None
        elif first is not None and row[column] == rows[first][column]:
            found[first], found[i] = found[first] + 1, 0
        else:
            first = i
    return found


def _row(row, kinds, spans):
    if isinstance(row, str):
        return tag("tr", tag("th", row, colspan=len(kinds), scope="rowgroup"),
                   class_="group")
    return tag("tr", *(
        tag("td", cell, class_=kind or _long(cell),
            rowspan=span if span > 1 else None)
        for cell, kind, span in zip(row, kinds, spans) if span))


def _long(cell):
    """The class of a cell with a word that is too long for a column."""
    return None if isinstance(cell, Html) or all(
        len(word) <= LONG for word in str(cell).split()) else "long"


def number(value, decimals=0):
    """A number with commas; NOTHING for None and NaN."""
    if value is None or value != value:
        return NOTHING
    text = f"{value:,.{decimals}f}"
    return text.removeprefix("-") if not text.strip("-0.,") else text


def signed(value, decimals=2):
    """A difference, with its sign."""
    text = number(value, decimals)
    return text if text.startswith("-") or text == NOTHING \
        or not text.strip("0.,") else "+" + text


def share(part):
    """A part of 1 in %, with one decimal. What is not 0 does not look so."""
    return "< 0.1" if 0 < part < 0.0005 else number(100 * part, 1)


def plain(value):
    """A number in as few digits as say it."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return str(value)
    text = f"{value:.7g}"
    if "e" in text:
        text = f"{value:.12f}".rstrip("0") if 1e-12 < abs(value) < 1 \
            else text
    return text


def count(number_, one, more=None):
    """``1 cell`` or ``3 cells``."""
    return f"{number_:,} {one if number_ == 1 else more or one + 's'}"


def _cut(path):
    """What is to stand for the folders of a path that was found, or for all
    of it if its last part is the name of a person."""
    return "~" if path[1] else f"{Paths.LESS}/"


class Paths:
    """Takes out of a text what names a person or a machine or opens a door:
    the folders of absolute paths, the names of users, and the passwords and
    keys in addresses."""

    # Two letters that stand for an ELLIPSIS while a text is cleaned. Behind
    # TOLD, for the folders above the output, the path is told; behind LESS,
    # for folders that are known or that a rule finds, only its last part is.
    # An ELLIPSIS that is in the text can be somebody's own and says nothing of
    # what is behind it.
    TOLD, LESS = "\ue000", "\ue001"
    # And one that comes between an option and its path: -I/data/include.
    THEN = "\ue002"
    LETTER = (rf"""(?:[^\s/\\"'<>|:;,()\[\]{{}}{THEN}]|"""
              r"""\([^()/\\\n]*\)|'(?=s\b))""")
    PEOPLE = r"(?:Users|home|Volumes|mnt|media)"
    # What is right before a path cannot be a part of one. A Chinese sentence
    # has no space there, and its last letter can be that of a folder as well.
    # So behind one only what names a person or a machine is a path: APART.
    BEFORE = rf"(?<![\w./\\~{TOLD}-])"
    APART = rf"(?<!(?a:[\w./\\~{TOLD}-]))"
    # A name can have a mark of a Chinese sentence in it, but it ends there if
    # another path is right behind, or behind a word if it is one of a person,
    # a known one or one that begins with a dot
    MARKS = "，。；：、！？"
    MARK = f"[{MARKS}]"
    NEXT = (rf"{MARK}(?:[\\/]|[^\\/{MARKS}]*(?:[~{TOLD}{LESS}]|"
            rf"{APART}(?:\.{{1,2}}[\\/]|/{PEOPLE}/)))")
    WORD = rf"(?:(?!{NEXT}){LETTER})+"
    # A folder can have spaces in its name. After a path the sentence goes on
    # as well, "in /data/dem.tif and a/b": a name has no word that ends like a
    # file or a sentence, none with another path behind it, and few words, but
    # where people name folders by hand
    AND = (rf"(?:(?!\S*\.(?:[A-Za-z]\w{{0,4}})?(?:[ ]|{MARK})){WORD}[ ]"
           rf"(?![{TOLD}{LESS}]|[.~]{{1,2}}[\\/]))")
    PLAIN = rf"(?:{AND}{{0,2}}{WORD}[\\/]+)"
    SPACED = rf"(?:{AND}*{WORD}[\\/]+)"
    # Only an option, the mark of a list or an ellipsis comes between the two.
    OPTION = re.compile(rf"({APART}(?:-+[A-Za-z]*|_+|(?:\d+\.)+)|"
                        r"(?<![\\/])\.{3,})(?=[/\\~]|[A-Za-z]:[\\/])")
    ROOT = r"(?:(?<!:)//+|/(?!/))"      # and not the // of an address
    # A folder that is known, as /data, can also be a part of another path: of
    # given/data, ./data, ../data or the address of a source. That of a person
    # is taken out there too, but not out of one that begins at a root.
    ALONE = rf"(?<!(?a:[\w~{TOLD}{LESS}]))(?<!(?<!(?a:\w))\.)"
    INSIDE = rf"(?:{ALONE}|{APART}((?a:[~\w.-][\w./-]*?)))"
    # The last part of a path is the name of a person right behind one of two
    # folders. A Chinese sentence goes on behind it without a space.
    WHO = "|".join(rf"(?<=[\\/]{name}[\\/]{{{n}}})"
                   for name in ("home", "Users") for n in (1, 2))
    LAST = rf"(?:(?!{MARK}){LETTER})+"
    PERSON = rf"((?:{WHO}){LAST})?"
    # In Windows it can have anything but what is no letter of a name there,
    # and so can the folder of a person that has more of the path behind it.
    WIDE = (rf"(?:(?![{TOLD}{LESS}{THEN}]|[A-Za-z]:[\\/]|{NEXT})"
            r"""(?:[^\\/:*?"'<>|,;()\n]|\([^()\\/\n]*\)))""")
    WINDOWS = (rf"(?:(?:{WHO})(?:{WIDE}++(?<![ ])[\\/]+)+)?"
               rf"((?:{WHO})(?:(?!{MARK}){WIDE})+(?<![ ]))?")
    # Names of a machine and of folders in an address of the web are public.
    WEB = r"(?:https?|s3|gs|ftps?)://"
    ADDRESS = re.compile(rf"({WEB}[^\s\"'<>\u0080-\U0010ffff]+)")
    # (what is taken out, what is to stand there), in this order
    RULES = tuple((re.compile(pattern), said) for pattern, said in (
        # https://user:password@host and ?token=...
        (rf"({WEB})[^\s/@\"'<>]+@", r"\1"),
        (r"(?i)([?&#](?:sig|sas|sid|jwt|key|code|auth|pass|pwd?|user(?:name)?|"
         r"login|e?mail|[^=&\s]*(?:token|secret|passw|signature|credential|"
         r"authoriz|api[_-]?key|access[_-]?key|session)[^=&\s]*)=)"
         r"[^&\s#\"'<>]+", "\\1\N{HORIZONTAL ELLIPSIS}"),
        # file://, sftp://user@host/ and the like, and user@host:path
        (rf"(?<!(?a:[\w+.-]))(?!{WEB})[A-Za-z][\w+.-]*://[^\s/\\\"'<>]*[\\/]+"
         rf"{SPACED}*{PERSON}", _cut),
        (r"(?<![\w.@/+-])[\w.+-]+@[\w.-]+:(?=[^\s/\\]+[\\/]|[\\/])", ""),
        # the folders of a path, and the last one if it is that of a person
        (rf"{APART}(?:[A-Za-z]:[\\/]+|\\\\){SPACED}+{WINDOWS}", _cut),
        (rf"{APART}{ROOT}{PLAIN}*{PEOPLE}/+{SPACED}+{PERSON}", _cut),
        (rf"{APART}{ROOT}{PLAIN}*(?:Users|home)/+{LAST}", "~"),
        # ~anna is the folder of a person, and ~1/3 a number
        (rf"(?:{BEFORE}{ROOT}|{APART}~(?=[A-Za-z_])){PLAIN}+{PERSON}", _cut),
        # user@host; an address for mail has a dot behind the @
        (r"(?<![\w.@/+-])[\w.+-]+@[\w-]+(?![\w.-]*\.\w|[\w@-])",
         "\N{HORIZONTAL ELLIPSIS}")))

    def __init__(self, known, people=()):
        """``known`` are the folders that a path of this case can begin with,
        each with what is to stand for it. ``people`` are names of users,
        which can be those of a folder anywhere in a path."""
        self.known = [(re.compile(
            (self.INSIDE if re.search(rf"/{self.PEOPLE}/", f"{folder}/")
             else f"{self.ALONE}()") + re.escape(folder)
            + rf"""(?=[/\\\s"',;:)]|$|{self.MARK})"""), said)
            for folder, said in sorted(
                ((str(folder).rstrip("/\\"), said)
                 for folder, said in known.items()),
                key=lambda item: -len(item[0]))
            if folder]                  # not the root of a disk
        names = "|".join(map(re.escape, sorted(filter(None, people))))
        self.people = names and re.compile(
            rf"(?<=[\\/])(?:{names})(?=[\\/\s\"',;:)\u0080-\U0010ffff]|\.?$|"
            rf"\.\s)|(?<!(?a:[\w.~/\\-]))(?:{names})(?=[\\/])")

    @classmethod
    def of(cls, folder, base, *settings):
        """Those of a case in ``folder`` whose configuration is in ``base``.
        A path is told as it is seen from there. ``settings`` are
        configurations as they were read: a folder that they name is known
        then, whatever is in its name."""
        # "pnnl/dem.bin" as the source of a map is no path below "."
        folder, base = Path(folder).absolute(), Path(base).absolute()
        here, there = base.resolve(), folder.resolve()
        said = f"./{there.relative_to(here)}" if there.is_relative_to(here) \
            else f"{cls.TOLD}/{there.name}"
        own = {folder: said, there: said} | {base: ".", here: "."}
        known = {Path.home(): "~"}
        for value in _texts(settings):
            if "/" in value or "\\" in value:
                try:
                    named = Path(base, Path(value).expanduser())
                    forms = {named, named.resolve()}
                except (OSError, RuntimeError, ValueError):
                    continue            # no path after all
                for form in forms:
                    above = form.parent
                    if above.name not in ("home", "Users"):
                        known[above] = cls.LESS
                    elif above not in own:
                        # what is in there has the name of a person, see
                        # RULES, but not if it is a file
                        if above.parent.name:
                            known[above] = f"{cls.LESS}/{above.name}"
                        if os.path.isfile(form):
                            known[form] = f"{cls.LESS}/{form.name}"
        people = {Path.home().name}
        try:
            people.add(getpass.getuser())
        except (ImportError, KeyError, OSError):
            pass                        # a user without a name
        # A user can be called "data", and so can a folder of the case. That
        # one stays: it tells nobody the name of a user, and without it the
        # path of a file is a wrong one.
        for name in tuple(people):
            if any((place / name).is_dir() and place / name != Path.home()
                   for place in (base, folder, folder / "dhsvm",
                                 folder / "ef5")):
                people.remove(name)
        return cls(known | own, people)

    def __call__(self, text):
        text = re.sub(f"[{self.TOLD}{self.LESS}{self.THEN}]",
                      "\N{REPLACEMENT CHARACTER}", str(text))
        text = self.OPTION.sub(rf"\1{self.THEN}", text)
        for pattern, said in self.known:
            text = pattern.sub(lambda found: (found[1] or "") + said, text)
        for pattern, said in self.RULES:
            text = pattern.sub(said, text)
        text = re.sub(f"{self.LESS}(?=[~{self.LESS}])", "", text)
        text = re.sub(f"[{self.TOLD}{self.LESS}]", GONE[0], text)
        text = text.replace(self.THEN, "")
        if not self.people:
            return text
        # each second part is an address
        return "".join(part if i % 2 else self.people.sub("~", part)
                       for i, part in enumerate(self.ADDRESS.split(text)))


def _texts(value):
    """Every text in nested lists and mappings."""
    if isinstance(value, str):
        yield value
    elif isinstance(value, (list, tuple, dict)):
        for item in value.values() if isinstance(value, dict) else value:
            yield from _texts(item)


def page(title, body):
    """The whole file."""
    return (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, '
        'initial-scale=1">\n'
        f"{tag('title', title)}\n<style>{CSS}</style>\n</head>\n<body>\n"
        + "\n".join(body) + "\n</body>\n</html>\n")
