"""What no file of the repository has: a British spelling, inside names too
(AGENTS.md), and the path of a folder that is somebody's own."""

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
# on a Mac, and of an account such as ab123 on a cluster
OWN_FOLDER = re.compile(
    r"/Users/\w+/(?:Desktop|Documents|Downloads|Projects)/|"
    r"/(?:group/\w+|home|scratch|work)/[a-z]{2,3}\d{1,4}\b")


def british(text):
    return BRITISH.findall(KEPT.sub("", text))


def test_a_british_word_is_found_in_a_name_and_not_in_a_quotation():
    assert british("_pixel_centre = 30  # metres") == ["centre", "metre"]
    assert not british("the parameters of a center (8 routing neighbours)")
    assert not british("ReadMetRecord.c:61-82")


def test_a_folder_of_somebody_is_found_and_not_an_example():
    for path in "/Users/ann/Desktop/a.tif", "/group/lab/ab123/x", "/work/ab1":
        assert OWN_FOLDER.search(path), path
    assert not OWN_FOLDER.search("/path/to/dem.tif, /home/you/first/cache")


@pytest.fixture(scope="module")
def texts():
    """Every text of the repository, by the name of its file."""
    if not (ROOT / ".git").exists():
        pytest.skip("git says which files to look at, and the archive of a "
                    "release has none")
    names = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True,
                           capture_output=True, text=True).stdout.split("\0")
    files = {name: (ROOT / name).read_bytes() for name in names
             if (ROOT / name).is_file()}
    found = {name: data.decode("utf-8") for name, data in files.items()
             if b"\0" not in data}
    assert len(found) > 100
    return found


def test_the_repository_is_in_american_spelling(texts):
    found = {name: british(f"{name}\n{text}") for name, text in texts.items()
             if not LEFT_OUT.match(name)}
    assert not {name: words for name, words in found.items() if words}


def test_no_file_names_a_folder_of_somebody(texts):
    assert not [name for name, text in texts.items()
                if name != "tests/test_spelling.py"
                and OWN_FOLDER.search(text)]
