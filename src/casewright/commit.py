"""From which commit of its repository the code of the package is.

A version that is not out yet has one number for many commits, so a case that
somebody wants to make again needs the commit as well. The code knows it in
two places: in a clone, where git can say it, and where pip took the package
from a repository and wrote the commit down (PEP 610).
"""

import json
import os
import re
import subprocess
from importlib.metadata import PackageNotFoundError, distribution
from pathlib import Path

HERE = Path(__file__).resolve().parent
OWN = re.compile(r'(?m)^name *= *"casewright"')     # in pyproject.toml


def of_the_code(package=HERE):
    """The commit of the code in the folder ``package``, as {"id": its 40
    letters, "changed": whether a file of the package is another one than
    there}. None where nobody can say it."""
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
    except OSError:                     # there is no such file, or no git
        return None
    return name and {"id": name, "changed": changed}


def _of_pip(package):
    first = Path(package.name, "__init__.py")
    try:
        found = distribution("casewright")
        said = json.loads(found.read_text("direct_url.json"))
        there = Path(found.locate_file(first)).resolve()
        name = said["vcs_info"]["commit_id"]
    except (PackageNotFoundError, KeyError, TypeError, ValueError):
        return None
    return {"id": name, "changed": False} \
        if there == package.parent / first else None
