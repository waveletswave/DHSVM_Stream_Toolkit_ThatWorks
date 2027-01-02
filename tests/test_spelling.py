"""The repository is in American spelling, inside names too (AGENTS.md)."""

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]
BRITISH = re.compile(
    r"neighbour|centre|licence|metre|vapour|grey|nought|colour|behaviour|"
    r"favour|honour|judgement|artefact|acknowledgement|misspelt|"
    r"(?:label|model|travel)l(?:ed|er|ing)|analyse(?!s)|"
    r"(?:character|digit|discret|general|initial|maxim|minim|normal|optim|"
    r"organ|parameter|raster|recogn|summar|util|vector)is(?:e|ing|ation)",
    re.IGNORECASE)
# The words of others: what wader prints, the units in the file of a user, and
# the titles of three papers. ReadMetRecord is a file of DHSVM, and two names
# of an earlier Forktail are in scripts/acceptance/t14_leaf_area.py
KEPT = re.compile(
    r"\d+ routing neighbours\)|\"metres?\": \"m\"|"
    r"improving hydrological modelling\.|a modelling approach to detect|"
    r"explicitly modelling forest-snow|ReadMetRecord|"
    r"\"licence\", \"license\"|\"vapour\", \"vapor\"")
# texts that are not ours, and the pages that `forktail report` wrote
LEFT_OUT = re.compile(
    r"LICENSES/|docs/reports/.*\.html$|tests/test_spelling\.py$")


def british(text):
    return BRITISH.findall(KEPT.sub("", text))


def test_a_british_word_is_found_in_a_name_and_not_in_a_quotation():
    assert british("_pixel_centre = 30  # metres") == ["centre", "metre"]
    assert not british("the parameters of a center (8 routing neighbours)")
    assert not british("ReadMetRecord.c:61-82")


@pytest.mark.skipif(not (ROOT / ".git").exists(), reason="git says which "
                    "files to look at, and the archive of a release has none")
def test_the_repository_is_in_american_spelling():
    names = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True,
                           capture_output=True, text=True).stdout.split("\0")
    found = {}
    for name in filter(None, names):
        path = ROOT / name
        data = path.read_bytes() if path.is_file() else b"\0"
        if not LEFT_OUT.match(name) and b"\0" not in data:
            found[name] = british(f"{name}\n{data.decode('utf-8')}")
    assert len(found) > 100
    assert not {name: words for name, words in found.items() if words}
