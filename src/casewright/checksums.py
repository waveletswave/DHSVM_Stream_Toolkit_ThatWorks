"""The checksums of the input that a build wrote for the models.

A model runs with the files that lie in its folder, and a report speaks of
the standard case that they were made from. In between somebody can change a
file, and the time of a file does not always show it. So a build keeps the
SHA-256 of every file that it writes for a model in `build.sha256`:

    <checksum>  dhsvm/INPUT

That is the form of `sha256sum`, and `sha256sum -c build.sha256` looks at the
files as well.
"""

import re
from dataclasses import dataclass

from casewright.standard_case import SUMS, CaseError, checksum

_LINE = re.compile(r"([0-9a-f]{64})  ([^/]+)/(.+)")


@dataclass(frozen=True)
class AsBuilt:
    """How the input of a model lies beside what the build wrote."""

    files: int                  # that the build wrote
    changed: tuple = ()         # names in the folder of the model
    missing: tuple = ()

    @property
    def same(self):
        return not self.changed and not self.missing


def lines_of(folder, name):
    """The lines for all files in the ``folder`` of a model, which has or
    will have the ``name``."""
    return [f"{checksum(path)}  {name}/{path.relative_to(folder).as_posix()}"
            for path in sorted(folder.rglob("*")) if path.is_file()]


def as_built(folder):
    """How the input of the models of the case in ``folder`` lies beside what
    its build wrote, as {name of the model: AsBuilt}; None if the build did
    not keep it. A file that somebody added is no input and is not named."""
    kept = folder / SUMS
    if not kept.is_file():
        return None
    files, changed, missing = {}, {}, {}
    for number, line in enumerate(kept.read_text(encoding="utf-8")
                                  .splitlines(), start=1):
        found = _LINE.fullmatch(line)
        if not found or ".." in found[3].split("/"):
            raise CaseError(f"{kept}, line {number}: is no checksum of a "
                            f"file: {line}")
        total, model, name = found.groups()
        files[model] = files.get(model, 0) + 1
        path = folder / model / name
        if not path.is_file():
            missing.setdefault(model, []).append(name)
        elif checksum(path) != total:
            changed.setdefault(model, []).append(name)
    return {model: AsBuilt(number, tuple(changed.get(model, ())),
                           tuple(missing.get(model, ())))
            for model, number in files.items()}
