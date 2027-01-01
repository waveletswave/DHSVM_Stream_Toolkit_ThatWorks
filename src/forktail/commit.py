"""From which commit of its repository the code of the package is.

A version that is not out yet has one number for many commits, so a case that
somebody wants to make again needs the commit as well. The code knows it in
two places: in a clone, where git can say it, and where pip took the package
from a repository and wrote the commit down (PEP 610). Both know as well
whether the code was changed since, and whether the repository at ADDRESS has
the commit: one of somebody's own, or of a fork, is not there. A package from
PyPI is that of a release, and the tag of the release names the commit.
"""

import base64
import csv
import hashlib
import json
import os
import re
import subprocess
from importlib.metadata import PackageNotFoundError, distribution
from pathlib import Path

from forktail import ADDRESS

HERE = Path(__file__).resolve().parent
OWN = re.compile(r'(?m)^name *= *"forktail"')     # in pyproject.toml
# The address before the repository was called forktail. GitHub sends it on to
# the one of now, so a clone from that time still has it
FORMERLY = "https://github.com/waveletswave/DHSVM_Stream_Toolkit_ThatWorks"
# The address as git takes it: https://..., git@github.com:... and the like
PUBLIC = re.compile(r"(?i)(\w+://)?([^/@]*@)?(" + "|".join(
    re.escape(address.partition("://")[2]).replace("/", "[:/]", 1)
    for address in (ADDRESS, FORMERLY)) + r")(\.git)?/*")


def of_the_code(package=HERE):
    """The commit of the code in the folder ``package``, as {"id": its 40
    letters or its tag, "changed": whether a file of the package is another
    one than there, "public": whether the repository at ADDRESS is known to
    have it}. None where nobody can say it."""
    return _of_the_clone(package) or _of_pip(package)


def _of_the_clone(package):
    """What git says, if the folder is that of a clone of this repository. An
    environment can lie in the clone of something else, and so can a copy of
    the code."""
    root = package.parent.parent
    # in a hook of git these name the repository of the hook
    around = {name: value for name, value in os.environ.items()
              if not name.startswith("GIT_")}

    def git(*arguments):
        done = subprocess.run(
            ["git", "--no-optional-locks", "-C", str(root), *arguments],
            capture_output=True, text=True, env=around)
        return done.stdout.strip() if done.returncode == 0 else None
    try:
        if not (root / ".git").exists() or not OWN.search(
                (root / "pyproject.toml").read_text(encoding="utf-8",
                                                    errors="replace")):
            return None
        name = git("rev-parse", "HEAD")
        changed = git("status", "--porcelain", "--", str(package)) != ""
        return name and {"id": name, "changed": changed,
                         "public": _was_fetched(git, name)}
    except OSError:                     # there is no such file, or no git
        return None


def _was_fetched(git, name):
    """Whether a branch or a version that came from the repository at ADDRESS
    has the commit ``name``. git asks nobody for that: it knows what was
    there when somebody last fetched. It does not know from where a tag is,
    so in a clone of that repository each one counts as a version."""
    theirs = []
    for line in (git("config", "--get-regexp", r"^remote\..*\.url$")
                 or "").splitlines():
        key, _, address = line.partition(" ")
        if PUBLIC.fullmatch(address):
            remote = key.removeprefix("remote.").removesuffix(".url")
            theirs.append(f"refs/remotes/{remote}")
    return bool(theirs and git("for-each-ref", "--count=1", "--contains",
                               name, "refs/tags", *theirs))


def _of_pip(package):
    """What pip wrote down, if it is the package in this folder that it
    installed. Without its list of the files nobody can say whether they are
    still the ones that it took. Of a package from PyPI it writes no origin.
    Its version is that of a tag then: the workflow that uploads it sees to
    that."""
    first = Path(package.name, "__init__.py")
    try:
        found = distribution("forktail")
        origin = found.read_text("direct_url.json")
        there = Path(found.locate_file(first)).resolve()
        if origin is None and ".dev" not in found.version:
            name, address = f"v{found.version}", ADDRESS
        else:
            said = json.loads(origin)
            name, address = said["vcs_info"]["commit_id"], said["url"]
        files = [(file, checksum) for file, checksum, _ in csv.reader(
            found.read_text("RECORD").splitlines())]
    except (PackageNotFoundError, AttributeError, KeyError, TypeError,
            ValueError):
        return None
    if there != package.parent / first:
        return None
    return {"id": name, "changed": any(
        _is_another(found.locate_file(file), checksum)
        for file, checksum in files
        if checksum and Path(file).parts[0] == package.name),
        "public": bool(PUBLIC.fullmatch(address))}


def _is_another(path, checksum):
    """Whether a file has not the ``checksum`` that pip wrote down for it, as
    "sha256=...", or is not there."""
    kind, _, letters = checksum.partition("=")
    try:
        made = hashlib.new(kind, Path(path).read_bytes()).digest()
    except OSError:
        return True
    return base64.urlsafe_b64encode(made).decode().rstrip("=") != letters
