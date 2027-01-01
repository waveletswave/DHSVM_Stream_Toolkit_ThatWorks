"""Whether the rounding that the report takes out of DHSVM's mass error is what
is wrong with it (T19).

    python scripts/acceptance/t19_mass_error.py SOURCE WORK NAME=RUN [...]
        [--loss MM] [--at-once N] [--write FILE]

SOURCE is the source of DHSVM at e6f333d, for instance
~/.cache/wader/dhsvm/e6f333d/src, WORK a folder that is empty or not there yet,
and RUN the folder `dhsvm` of a case in which DHSVM has run and left its states
at the end; NAME is what the table calls it.

The report adds up the water in the cells at the start and at the end once
more, as DHSVM does it and with more digits (src/casewright/report/storage.py),
and it knows from the case what fell (rain.py). What DHSVM's sums differ from
that it takes out of the mass error. DHSVM itself can say whether that is
right. This builds four copies of it and runs each case again with them:

- `soil`: the sum of the water in the soil is in double precision. That is one
  word of the source (data.h:629);
- `stores`: so are the other four of the water that is in the cells
  (Aggregate.c);
- `all`: so are the six of what falls, evaporates and runs off in a step, and
  those over the steps of the run (data.h);
- `loses`: the sums are as they were, but in the last step the soil below the
  roots loses MM of water in every cell, 1 mm if nothing else is asked for, and
  no balance is told. Not earlier, because DHSVM can fill that soil again: up
  to its field capacity, where a cell has less and gives water to the next ones
  (DistributeSatflow.c:112-119).

1. What the report leaves of the mass error of a run is the mass error of
   `all`, and what it takes for the precipitation is that of `all`, both within
   0.01 mm.
2. The flow and the states at the end of `soil`, `stores` and `all` are those
   of DHSVM as it is, byte for byte: nothing but the balance has other numbers.
3. Of the run of `loses` the report leaves MM less than of the run as it is,
   within 0.01 mm. So it finds the water that is lost.
4. Of the runs of `soil`, `stores` and `all` it leaves what it leaves of the
   run as it is, within 0.01 mm. So it knows a DHSVM in which somebody mended
   these sums.

In an even storm over many cells the sum of the precipitation can lack about as
much as `loses` takes away. Then the balance adds up with what DHSVM says came
in, and the report cannot tell the one from the other. It says so in the check
of the precipitation, with the water that is lost if the case is right, and
that is what is left here.

The table has the mass error that DHSVM gives, how far its sums are off at the
start, at the end and for the precipitation, what is left without that, and
what the report does not pass.

Exit status 1 if one of them fails. As many runs are made at the same time as
the computer has processors, or N. Each takes as long as the run itself: half a
minute for a month of 20,000 cells, ten times as much for 200,000.
"""

import argparse
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from casewright.report import rain, runs
from casewright.standard_case import CASE, read_case

CELLS, STEPS = "Aggregate.c", "data.h"      # what adds them up
FOR_NEW_COMPILERS = {"CMAKE_POLICY_VERSION_MINIMUM": "3.5",
                     "CFLAGS": "-std=gnu17 -fpermissive"}
STORES = ("CanopyWater", "SoilWater", "Snow.Swq", "Soil.SatFlow",
          "Soil.IExcess")
FLOWS = ("Precip.Precip", "Evap.ETot", "Snow.VaporMassFlux",
         "Snow.CanopyVaporMassFlux", "ChannelInt", "RoadInt")
OF_A_RUN = ("PrecipIn", "ET", "IExcess", "ChannelInt", "RoadInt",
            "SnowVaporFlux")
LAYERS = {"SoilWater": 2}       # where it is added up: the roots, and below
ONE_WORD = STEPS, "  float SoilWater;", "  double SoilWater;", 1
BEGIN = "  NPixels = 0;\n"
BELOW = "\t\tTotal->Soil.Moist[Soil->MaxLayers] += "    # comes after the roots
CALL = "LAST_CALL"              # of the function that adds up the cells
NEAR = 0.01                     # mm


def exact(names, of_a_run=()):
    """What makes these sums of the basin, and these of the run, double."""
    for name in names:
        total, own = f"Total->{name}", "Sum" + name.replace(".", "")
        yield (CELLS, f"{total} += ", f"{own} += (double) ",
               LAYERS.get(name, 1))
        yield CELLS, f"{total} /= NPixels;", f"{total} = {own} / NPixels;", 1
        yield CELLS, BEGIN, f"  double {own} = 0;\n{BEGIN}", 1
    for name in of_a_run:
        yield STEPS, f"  float Cum{name};", f"  double Cum{name};", 1


def leaking(loss):
    """What makes every cell lose so many mm in the last step. The first call
    is for the water at the start."""
    yield CELLS, BEGIN, (
        "  static int Calls = 0, Last = 0;\n  if (Last == 0)\n"
        f'    Last = atoi(getenv("{CALL}"));\n{BEGIN}  Calls++;\n'), 1
    yield CELLS, BELOW, (
        "\t\tif (Calls == Last)\n\t\t\tSoilMap[y][x].Moist[NSoilL] -= "
        f"{loss / 1000!r} / ((SoilMap[y][x].Depth - DeepDepth) * "
        f"Network[y][x].Adjust[NSoilL]);\n{BELOW}"), 1


def build(source, work, changes):
    """Build DHSVM as wader's build_dhsvm.sh does it, with ``changes`` of its
    source, (file, old, new, how often it is there); return the program."""
    shutil.copytree(source, work / "src",
                    ignore=shutil.ignore_patterns(".git"))
    for name, old, new, count in changes:
        path = work / "src" / "DHSVM" / "sourcecode" / name
        text = path.read_text(encoding="latin-1")
        if text.count(old) != count:
            sys.exit(f"{name} does not have {count} times {old.strip()}")
        path.write_text(text.replace(old, new), encoding="latin-1")
    with open(work / "build.log", "w") as log:
        for command in (
                ["-S", work / "src", "-B", work / "build", "-D",
                 "CMAKE_BUILD_TYPE=Release", "-D", "DHSVM_USE_X11=OFF", "-D",
                 "DHSVM_USE_NETCDF=OFF"], ["--build", work / "build"]):
            subprocess.run(["cmake", *command], stdout=log, stderr=log,
                           check=True, env={**FOR_NEW_COMPILERS, **os.environ})
    return work / "build" / "DHSVM" / "sourcecode" / "DHSVM"


def again(program, run, folder):
    """Make the ``run`` once more in another folder."""
    shutil.copytree(run, folder, ignore=shutil.ignore_patterns("output"))
    (folder / "output").mkdir()
    with open(folder / "again.log", "w") as log:
        subprocess.run([program, "INPUT"], cwd=folder, stdout=log, stderr=log,
                       check=True, env={**os.environ, CALL: str(
                           runs.dhsvm(run, []).steps + 1)})
    return folder


def files(run):
    """The flow and the states at the end, {name: bytes}."""
    return {path.name: path.read_bytes() for path in sorted(
        (run / "output").iterdir()) if path.name == runs.STREAMFLOW
        or ".State." in path.name}


def asked(run):
    """The precipitation that the case of this run has for DHSVM, mm."""
    return rain.for_dhsvm(read_case(run.parent / CASE), runs.number_of([
        item for item in runs.read_input(run / runs.INPUT)
        if item.section == "CONSTANTS"], "Precipitation Lapse Rate"))


def row(name, copy, folder, fell):
    """What DHSVM says of a run, and what the report finds in its output."""
    run = runs.dhsvm(folder, [])
    run.asked = fell
    more = run.of_balance(runs.RAIN) - fell
    if run.left is None or abs(more) > run.rain_most:
        sys.exit(f"{folder}: {run.rounding.unknown or 'other weather'}")
    told = run.rain_off is not None     # or the balance adds up without it
    return {"case": name, "dhsvm": copy, "cells": run.rounding.cells,
            "steps": run.steps, **{
                key: round(value, 3) + 0.0 for key, value in (
                    ("precipitation_mm", run.of_balance(runs.RAIN)),
                    ("water_at_the_start_mm", run.of_balance(
                        "Initial Storage")),
                    ("mass_error_mm", run.of_balance(runs.ERROR)),
                    ("off_at_the_start_mm", run.rounding.start),
                    ("off_at_the_end_mm", run.rounding.end),
                    ("precipitation_off_mm", more),
                    ("left_mm", run.left if told else run.left + more))},
            "not_passed": "precipitation" if not told else
            "mass error" if runs.lost(run) else "none"}


def main():
    parser = argparse.ArgumentParser(description=" ".join(
        __doc__.partition("\n\n")[0].split()))
    parser.add_argument("source", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("cases", nargs="+", metavar="NAME=RUN")
    parser.add_argument("--loss", type=float, default=1.0, metavar="MM")
    parser.add_argument("--at-once", type=int, default=os.cpu_count(),
                        metavar="N")
    parser.add_argument("--write", type=Path, metavar="FILE")
    args = parser.parse_args()
    work, rows, wrong = args.work.resolve(), [], []
    cases = {name: Path(run).resolve() for name, _, run in (
        case.partition("=") for case in args.cases)}
    with ThreadPoolExecutor(args.at_once) as pool:
        programs = {copy: pool.submit(build, args.source, work / copy, changes)
                    for copy, changes in (
                        ("soil", [ONE_WORD]), ("stores", exact(STORES)),
                        ("all", exact(STORES + FLOWS, OF_A_RUN)),
                        ("loses", leaking(args.loss)))}
        programs = {copy: made.result() for copy, made in programs.items()}
        made = {(name, copy): pool.submit(again, program, run,
                                          work / name / copy)
                for name, run in cases.items()
                for copy, program in programs.items()}
        made = {both: folder.result() for both, folder in made.items()}
    for name, run in cases.items():
        folders = {"as it is": run, **{
            copy: made[name, copy] for copy in programs}}
        fell = asked(run)
        found = {copy: row(name, copy, folder, fell)
                 for copy, folder in folders.items()}
        rows += found.values()
        left, exactly, lost = (found["as it is"]["left_mm"],
                               found["all"]["mass_error_mm"],
                               found["loses"]["left_mm"])
        if abs(left - exactly) > NEAR:
            wrong.append(f"{name}: the report leaves {left} mm, and the "
                         f"exact sums {exactly} mm")
        if abs(fell - found["all"]["precipitation_mm"]) > NEAR:
            wrong.append(f"{name}: the case has {fell:.3f} mm of precipitation"
                         f", and the exact sum of DHSVM "
                         f"{found['all']['precipitation_mm']} mm")
        if abs(left - lost - args.loss) > NEAR:
            wrong.append(f"{name}: of {args.loss} mm that are lost the report "
                         f"finds {left - lost:.3f} mm")
        for copy in "soil", "stores", "all":
            if abs(found[copy]["left_mm"] - left) > NEAR:
                wrong.append(f"{name}: of {copy} the report leaves "
                             f"{found[copy]['left_mm']} mm, and of DHSVM as "
                             f"it is {left} mm")
            if files(folders[copy]) != files(run):
                wrong.append(f"{name}: {copy} has another flow or state")
    table = pd.DataFrame(rows)
    print(table.to_string(index=False, na_rep=""))
    if args.write:
        table.to_csv(args.write, index=False, lineterminator="\n")
    print("\n" + ("\n".join(wrong) or "all criteria are met"))
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
