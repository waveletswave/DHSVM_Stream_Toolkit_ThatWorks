"""How much of the mass error of DHSVM is the rounding of one sum (T24).

    python scripts/acceptance/t24_mass_error.py RUN SOURCE WORK

RUN is the folder `dhsvm` of a case in which DHSVM has run, SOURCE the source
of DHSVM at e6f333d, for instance ~/.cache/wader/dhsvm/e6f333d/src, and WORK a
folder that is empty or not there yet.

In every step DHSVM adds up the soil water of all cells of the basin, one
after the other, in a number of single precision (Aggregate.c:148, 153;
data.h:629), and takes the change of that sum for the change of what is
stored. With 1.4 m of water in the soil of 20,000 cells the sum comes to
28,000 m, and there such a number has steps of 2 mm. This builds a copy of
DHSVM in which that one sum is in double precision, runs the case again, and
prints for both the mass error at the end and the largest on the way.

1. With the copy the error is no more than the report on a case allows, 0.1% of
   the precipitation, or 0.5 mm if that is more.
2. The flow at the outlet and the state at the end are the same, byte for byte.

Then the report would pass the case without the rounding of that sum. What is
left with the copy comes from elsewhere, and this does not tell from where.
Other numbers of DHSVM are in single precision too. Their rounding is small and
grows with the length of the run: 0.02 mm in a year of Cane Creek, 0.08 there
with cells of 10 m, and 0.25 in three years of Arrowwood. Water that is lost
can be in what is left as well.

Exit status 1 if one of the two fails. A minute for a month of a basin of 20
km2, and as long as the run itself for more.
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from casewright.report.runs import (BALANCE, ERROR, RAIN, STREAMFLOW,
                                    allowed, read_balance)

FOR_NEW_COMPILERS = {"CMAKE_POLICY_VERSION_MINIMUM": "3.5",
                     "CFLAGS": "-std=gnu17 -fpermissive"}
FILE = "DHSVM/sourcecode/Aggregate.c"
CELL = "Total->SoilWater += SoilMap[y][x].Moist"
EDITS = {       # what stands there, how often, and what comes in its place
    "  float DeepDepth;": (1, "  double SumOfSoilWater = 0;\n"
                              "  float DeepDepth;"),
    CELL: (2, "SumOfSoilWater += (double) SoilMap[y][x].Moist"),
    "Total->SoilWater /= NPixels;":
        (1, "Total->SoilWater = SumOfSoilWater / NPixels;")}


def build(source, work):
    """Build the copy as the quick start builds DHSVM; return its program."""
    shutil.copytree(source, work / "src",
                    ignore=shutil.ignore_patterns(".git"))
    path = work / "src" / FILE
    text = path.read_text(encoding="latin-1")
    for old, (count, new) in EDITS.items():
        if text.count(old) != count:
            sys.exit(f"{FILE} does not have {count} times {old}")
        text = text.replace(old, new)
    path.write_text(text, encoding="latin-1")
    with open(work / "build.log", "w") as log:
        for command in (        # as in wader's build_dhsvm.sh
                ["-S", work / "src", "-B", work / "build", "-D",
                 "CMAKE_BUILD_TYPE=Release", "-D", "DHSVM_USE_X11=OFF", "-D",
                 "DHSVM_USE_NETCDF=OFF"], ["--build", work / "build"]):
            subprocess.run(["cmake", *command], stdout=log, stderr=log,
                           check=True, env={**FOR_NEW_COMPILERS, **os.environ})
    return work / "build" / "DHSVM" / "sourcecode" / "DHSVM"


def errors(run):
    """The mass error at the end and the largest on the way, in mm."""
    steps = pd.read_csv(run / "output" / "Mass.Balance", sep=r"\s+",
                        skiprows=1, header=None)
    end = dict(read_balance(run / "output" / BALANCE))[ERROR]
    return end, max(abs(end), 1000 * steps.iloc[:, -1].cumsum().abs().max())


def verdict(left, limit, same):
    """Whether the two criteria are met, and what was found. ``left`` is the
    mass error of the copy, in mm, and ``same`` whether it computed the same
    as DHSVM."""
    if not same:
        return False, "the copy of DHSVM did not compute the same"
    fine = abs(left) <= limit
    return fine, (f"with an exact sum of the soil water {left:.3f} mm is "
                  f"left, {'no more' if fine else 'more'} than the report "
                  "allows")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ("run", "source", "work"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    program = build(args.source, args.work.resolve())
    again = args.work / "run"
    shutil.copytree(args.run, again, ignore=shutil.ignore_patterns("output"))
    (again / "output").mkdir()
    with open(again / "again.log", "w") as log:
        subprocess.run([program, "INPUT"], cwd=again, stdout=log, stderr=log,
                       check=True)
    for name, run in ("DHSVM as it is", args.run), ("the copy", again):
        last, most = errors(run)
        print(f"{name}: {last:.3f} mm at the end, {most:.3f} at most")
    limit = allowed(dict(read_balance(args.run / "output" / BALANCE))[RAIN])
    print(f"the report on the case allows {limit:.3f} mm")
    files = [STREAMFLOW] + sorted(
        path.name for path in (args.run / "output").glob("*.State.*"))
    same = all((args.run / "output" / name).read_bytes()
               == (again / "output" / name).read_bytes() for name in files)
    print(f"the flow and the {len(files) - 1} files of the last state are "
          + ("the same, byte for byte" if same else "NOT the same"))
    fine, words = verdict(last, limit, same)
    print("ok:" if fine else "FAILED:", words)
    return 0 if fine else 1


if __name__ == "__main__":
    sys.exit(main())
