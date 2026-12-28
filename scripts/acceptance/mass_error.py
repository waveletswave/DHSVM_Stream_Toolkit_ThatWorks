"""Where DHSVM's mass error in the runs of T18 comes from.

    python scripts/acceptance/mass_error.py [BASIN ...] [--write FOLDER]

with the variables of t18_end_to_end.py, and after it. CB_DHSVM has to be a
DHSVM that wader's build_dhsvm.sh built: its source is in ../src then.

DHSVM keeps its numbers in single precision. In every step it turns the
moisture of each soil layer into a depth of water, takes the transpiration
away, and turns the rest into a moisture again (EvapoTranspiration.c:162-171).
This script builds a copy of DHSVM that has these lines in double precision,
and nothing else changed. With it, it makes the runs of T18 again that have a
limit and those that they are compared with, all in the second pass. The table
has, for DHSVM as it is and for the copy,

- `printed_mm`: the mass error that DHSVM gives at the end of a run;
- `added_up_mm`: the same balance from the values of every step, which are in
  Mass.Balance, added up in double precision. DHSVM adds them up in single
  precision (data.h:594-604, MassBalance.c:81-87);

and how much more water comes to the channels with the copy, in percent.

Nine runs of one to three years, four at a time, in about five minutes.
"""

import argparse
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import t16_input_set as t16  # noqa: E402
import t18_end_to_end as t18  # noqa: E402

FILE = "DHSVM/sourcecode/EvapoTranspiration.c"
EDITS = {"float SoilMoisture;": "double SoilMoisture;",
         "SoilMoisture = Moist[i] *": "SoilMoisture = (double) Moist[i] *",
         "SoilMoisture / (VType->": "SoilMoisture / ((double) VType->"}


def exact_dhsvm(folder):
    """Build the copy; return its executable."""
    shutil.copytree(Path(os.environ["CB_DHSVM"]).resolve().parents[1] / "src",
                    folder / "src", ignore=shutil.ignore_patterns(".git"))
    path = folder / "src" / FILE
    text = path.read_text(encoding="latin-1")
    for old, new in EDITS.items():
        if text.count(old) != 1:
            raise SystemExit(f"{FILE} does not have one line with {old}")
        text = text.replace(old, new)
    path.write_text(text, encoding="latin-1")
    with open(folder / "log", "w") as log:
        for command in (        # as in build_dhsvm.sh
                ["-S", folder / "src", "-B", folder / "build",
                 "-D", "CMAKE_BUILD_TYPE=Release", "-D", "DHSVM_USE_X11=OFF",
                 "-D", "DHSVM_USE_NETCDF=OFF"],
                ["--build", folder / "build", "-j", "4"]):
            if subprocess.run(["cmake", *command], stdout=log,
                              stderr=subprocess.STDOUT).returncode:
                raise SystemExit(f"DHSVM is not built, see {log.name}")
    return folder / "build" / "DHSVM" / "sourcecode" / "DHSVM"


def run_again(dhsvm, old):
    """Make a run again in a folder beside its own, because INPUT may name
    files from there; return this folder."""
    new = old.with_name(f"{old.name}_exact")
    shutil.copytree(old, t16.empty(new), dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("output"))
    (new / "output").mkdir()
    with open(new / "log", "w") as log:
        if subprocess.run([dhsvm, "INPUT"], cwd=new, stdout=log,
                          stderr=subprocess.STDOUT).returncode:
            raise SystemExit(f"DHSVM stopped, see {new / 'log'}")
    return new


def balance(folder):
    """The mass error of a run as DHSVM gives it and added up in double
    precision, and the water that comes to the channels, all in mm. None of
    the cases has roads."""
    said = t18.balance(folder)
    steps = 1000 * pd.read_csv(folder / "output" / "Mass.Balance", sep=r"\s+",
                               index_col=0).sum()
    error = (said["final_storage_mm"] - said["initial_storage_mm"]
             + steps["TotalET"] + steps["ChannelInt"] - steps["Precip(m)"]
             - steps["SnowVaporFlux"] - steps["CanopySnowVaporFlux"])
    return said["mass_error_mm"], error, steps["ChannelInt"]


def row(basin, run, old, new):
    """What the two runs say."""
    (printed, added, before), (printed_2, added_2, after) = (
        balance(folder) for folder in (old, new))
    return {"basin": basin, "run": run, "printed_mm": printed,
            "added_up_mm": round(added, 3), "copy_printed_mm": printed_2,
            "copy_added_up_mm": round(added_2, 3),
            "to_the_channels_pct": round(100 * (after / before - 1), 3)}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    known = {kind.name: kind
             for kind in (t18.Chiwawa, t18.CampBranch, t18.Arrowwood)}
    parser.add_argument("basins", nargs="*", metavar="BASIN",
                        help=f"one or more of {', '.join(known)}; all "
                        "without it")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    if set(args.basins) - set(known):
        parser.error(f"the basins are {', '.join(known)}")

    basins = [kind() for name, kind in known.items()
              if name in (args.basins or known)]
    dhsvm = exact_dhsvm(t16.empty(basins[0].folder / "exact_dhsvm"))
    jobs = []
    with ThreadPoolExecutor(4) as pool:
        for basin in basins:
            made, against, _ = basin.compared[0]
            runs = {against: basin.folder_of(f"{against}_{t18.SECOND}")}
            for engine in t18.ENGINES:
                runs[f"{engine}_{made}"] = (
                    basin.folder / f"{engine}_{made}_{t18.SECOND}" / "out"
                    / "dhsvm")
            jobs += [(basin.name, run, folder,
                      pool.submit(run_again, dhsvm, folder))
                     for run, folder in runs.items()]
    table = pd.DataFrame([row(*job, again.result()) for *job, again in jobs])
    print(table.to_string(index=False))
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        table.to_csv(args.write / "mass_error.csv", index=False,
                     lineterminator="\n")


if __name__ == "__main__":
    main()
