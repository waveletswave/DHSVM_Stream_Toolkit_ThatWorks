"""What a release says of itself.

The files that name the version or the authors name the same ones, and Zenodo
can read CITATION.cff. What only the day of a release can fill in is marked and
may be open while the version ends in .dev0. A release has nothing open."""

import re
import tomllib
from datetime import date
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).parents[1]
OPEN = "TO FILL IN"                     # the mark of what is not decided yet
FILES = ("pyproject.toml", "CITATION.cff", "CHANGELOG.md", "README.md",
         "docs/quick_start.md")


def read(files):
    """The version and the names of the authors in pyproject.toml, and what
    is in CITATION.cff."""
    project = tomllib.loads(files["pyproject.toml"])["project"]
    return (project["version"], [one["name"] for one in project["authors"]],
            yaml.safe_load(files["CITATION.cff"]))


def disagreements(files):
    """Where the files say different things, at any time."""
    version, authors, citation = read(files)
    newest = re.search(r"^## (\S+) \(", files["CHANGELOG.md"], re.MULTILINE)
    below = re.search(r"^\*\*Authors?:\*\* (.+)$", files["README.md"],
                      re.MULTILINE)
    cited = {f"{one['given-names']} {one['family-names']}": one["affiliation"]
             for one in citation["authors"]}
    return [text for wrong, text in (
        (citation["version"] != version, "CITATION.cff: version"),
        ([*cited] != authors, "pyproject.toml: authors"),
        (below is None or below[1] != ", ".join(
            f"{name} ({place})" for name, place in cited.items()),
         "README.md: authors"),
        (newest is None or newest[1] != version.removesuffix(".dev0"),
         "CHANGELOG.md: version of the first section"),
        (f"\nforktail {version}\n" not in files["docs/quick_start.md"],
         "docs/quick_start.md: the version that comes out")) if wrong]


def open_places(files):
    """What keeps the files from being those of a release."""
    version, _, citation = read(files)
    day = citation.get("date-released")
    return [*(f"{name}: {line.strip()}" for name, text in files.items()
              for line in text.splitlines() if OPEN in line), *(
        text for wrong, text in (
            (not re.fullmatch(r"\d+\.\d+\.\d+", version),
             "pyproject.toml: version"),
            (not isinstance(day, date), "CITATION.cff: date-released"),
            (f"\n## {version} ({day})\n" not in files["CHANGELOG.md"],
             "CHANGELOG.md: day of the first section"),
            # PyPI shows this page as it was on the day, for good
            ("is not out yet" in files["README.md"]
             or "pip install forktail" not in files["README.md"],
             "README.md: how to install it")) if wrong)]


@pytest.fixture
def files():
    return {name: (ROOT / name).read_text(encoding="utf-8") for name in FILES}


def test_the_files_agree(files):
    assert disagreements(files) == []


def test_a_release_has_nothing_open(files):
    assert read(files)[0].endswith(".dev0") or open_places(files) == []


def right_orcid(address):
    """Whether the last figure of an ORCID iD is that of the others
    (ISO 7064, 11-2). Zenodo takes no release with a wrong one."""
    found = re.fullmatch(r"https://orcid\.org/((?:\d{4}-){3}\d{3}[\dX])",
                         address)
    total = 0
    for figure in found[1].replace("-", "")[:-1] if found else "":
        total = (total + int(figure)) * 2
    last = "0123456789X"[(12 - total % 11) % 11]
    return bool(found) and found[1][-1] == last


def test_an_orcid_with_a_wrong_figure():
    # the example of ORCID itself
    assert right_orcid("https://orcid.org/0000-0002-1825-0097")
    assert right_orcid("https://orcid.org/0000-0002-1694-233X")
    for wrong in ("https://orcid.org/0000-0002-1825-0079",
                  "https://orcid.org/0000-0002-1825-009",
                  "0000-0002-1825-0097"):
        assert not right_orcid(wrong)


def test_zenodo_can_read_the_citation(files):
    """A release whose CITATION.cff Zenodo cannot read gets no DOI. It takes
    one license and not a list, though the format allows one
    (github.com/zenodo/zenodo-rdm/issues/1509)."""
    citation = read(files)[2]
    assert citation["cff-version"] == "1.2.0"
    assert citation["license"] == "MIT"
    for key in "title", "abstract", "message":
        assert isinstance(citation[key], str) and citation[key].strip(), key
    assert all(isinstance(word, str) for word in citation["keywords"])
    for one in citation["authors"]:
        assert set(one) <= {"given-names", "family-names", "affiliation",
                            "orcid"}
        assert "orcid" not in one or right_orcid(one["orcid"]), one


# ------------------------------ the check -----------------------------
RELEASE = {
    "pyproject.toml": '[project]\nversion = "1.2.3"\n'
                      'authors = [{name = "Ann Lee"}, {name = "Bo Ito"}]\n',
    "CITATION.cff": "version: 1.2.3\ndate-released: 2031-01-02\nauthors:\n"
                    "  - given-names: Ann\n    family-names: Lee\n"
                    "    affiliation: Here\n"
                    "  - given-names: Bo\n    family-names: Ito\n"
                    "    affiliation: There\n",
    "CHANGELOG.md": "# Changes\n\n## 1.2.3 (2031-01-02)\n\n## 1.2.2 (...)\n",
    "README.md": "pip install forktail\n\n"
                 "**Authors:** Ann Lee (Here), Bo Ito (There)\n",
    "docs/quick_start.md": "...\nforktail 1.2.3\n"}


def test_the_files_of_a_release():
    assert disagreements(RELEASE) == open_places(RELEASE) == []


@pytest.mark.parametrize("name, old, new, said", [
    ("CITATION.cff", "1.2.3", "1.2.2", ["CITATION.cff: version"]),
    ("CITATION.cff", "Bo\n", "B.\n",
     ["pyproject.toml: authors", "README.md: authors"]),
    ("CITATION.cff", "There", "Here", ["README.md: authors"]),
    ("pyproject.toml", ', {name = "Bo Ito"}', "", ["pyproject.toml: authors"]),
    ("README.md", "Ann Lee (Here), ", "", ["README.md: authors"]),
    ("CHANGELOG.md", "## 1.2.3 (2031-01-02)\n\n", "",
     ["CHANGELOG.md: version of the first section"]),
    ("docs/quick_start.md", "1.2.3", "1.2.3.dev0",
     ["docs/quick_start.md: the version that comes out"])])
def test_files_that_do_not_agree(name, old, new, said):
    assert old in RELEASE[name]
    changed = {**RELEASE, name: RELEASE[name].replace(old, new)}
    assert disagreements(changed) == said


@pytest.mark.parametrize("name, old, new", [
    ("pyproject.toml", "[{name", f"[  # {OPEN}\n  {{name"),
    ("pyproject.toml", '1.2.3"', '1.2.3.dev0"'),
    ("CITATION.cff", "authors:", f"authors:  # {OPEN}"),
    ("CITATION.cff", "date-released: 2031-01-02\n", ""),
    ("CHANGELOG.md", "2031-01-02", "2031-01-03"),
    ("README.md", "pip", "Version 1.2 is not out yet.\npip"),
    ("README.md", "install forktail", "install .")])
def test_what_a_release_may_not_have(name, old, new):
    assert old in RELEASE[name]
    changed = {**RELEASE, name: RELEASE[name].replace(old, new)}
    assert any(text.startswith(name) for text in open_places(changed))
