"""Acceptance of T10: EF5 brings uniform rain to the outlet.

    python scripts/acceptance/t10_ef5_uniform_rain.py CHIWAWA EF5 \\
        [--write FOLDER]

CHIWAWA is the folder TestCase/Chiwawa/input of pnnl/DHSVM-PNNL at e6f333d,
EF5 the program built from chrimerss/EF5 at ac5b513. GRASS must be installed.
Takes about a minute.

uniform_rain.csv  Chiwawa and Camp Branch, both routing engines
mistakes.csv      three mistakes made on purpose on Camp Branch: what the
                  check before the run, EF5 itself (its exit status) and the
                  check of its log say

Exit status 1 if a cell does not reach the outlet, a volume is more than 1%
off, or a mistake is not caught.
"""

import argparse
import csv
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from t08_outlets import camp_branch, chiwawa

from casewright.basin import derive_basin
from casewright.ef5.check import check_inputs, check_log
from casewright.ef5.terrain import NODATA, read_ascii, write_ascii
from casewright.ef5.uniform_rain import (BEGIN, run_uniform_rain,
                                         write_uniform_rain)
from casewright.network import build_network
from casewright.routing import ENGINES, route, to_grass
from casewright.standard_case import Field, Source, StandardCase

LIMIT = 0.01


def standard_case(name, dem, grid, polygon, threshold, engine):
    flow = route(dem, grid, threshold, engine)
    basin = derive_basin(flow, polygon, grid)
    made = {"elevation": dem.astype("float32"),
            "basin_mask": basin.mask.astype("uint8"),
            "flow_direction": flow.direction,
            "drainage_area": flow.drainage_area}
    return StandardCase(
        name=name, grid=grid,
        fields={k: Field(v, ("dem",), flow.engine) for k, v in made.items()},
        sources={"dem": Source(name, "", "not stated")},
        network=build_network(flow, basin.mask, dem, grid, ("dem",)),
        software={"routing": flow.engine})


def rain_line(program, case, folder):
    ratio = run_uniform_rain(program, case, folder)    # stops if one is lost
    outlet = case.network.outlets.iloc[0]
    return dict(basin=case.name, engine=case.software["routing"],
                basin_cells=int(case.fields["basin_mask"].values.sum()),
                outlet_row=int(outlet.row), outlet_col=int(outlet.col),
                every_cell_reaches_outlet="yes",
                outlet_volume_over_rain=f"{ratio:.4f}")


def grass_codes(folder, case):
    """GRASS's codes passed off as EF5's own."""
    codes, _ = read_ascii(folder / "ddm.asc")
    mask = codes != NODATA
    esri = np.where(mask, codes, 0).astype("uint8")
    write_ascii(folder / "ddm.asc", np.where(mask, to_grass(esri), NODATA),
                case.grid, "%d")
    control = folder / "control.txt"
    control.write_text(control.read_text().replace("ESRIDDM=true",
                                                   "ESRIDDM=false"))


def no_rain(folder, case):
    """The one file with rain in it."""
    (folder / "precip" / f"P_{BEGIN:%Y%m%d}01.asc").unlink()


def no_pet(folder, case):
    next((folder / "pet").iterdir()).unlink()


def mistake_line(program, case, folder, mistake):
    control = write_uniform_rain(case, folder)
    mistake(folder, case)
    before = check_inputs(control)
    done = subprocess.run([program, control], stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    after = check_log(done.stdout.decode(errors="replace"))
    return dict(mistake=mistake.__name__, before_the_run="; ".join(before),
                ef5_exit_status=done.returncode,
                from_the_log="; ".join(after))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("chiwawa", type=Path)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    program = args.ef5.resolve()
    os.environ["OMP_NUM_THREADS"] = "1"     # four run at a time
    cases = [standard_case(name, *basin, engine)
             for name, basin in (("Chiwawa", chiwawa(args.chiwawa)),
                                 ("Camp Branch", camp_branch()))
             for engine in ENGINES]
    work = Path(tempfile.mkdtemp(prefix="casewright-ef5-"))
    try:
        with ThreadPoolExecutor(4) as pool:
            rain = list(pool.map(lambda i: rain_line(
                program, cases[i], work / str(i)), range(len(cases))))
            mistakes = list(pool.map(lambda m: mistake_line(
                program, cases[2], work / m.__name__, m),
                (grass_codes, no_rain, no_pet)))
    finally:
        shutil.rmtree(work)
    for name, lines in (("uniform_rain", rain), ("mistakes", mistakes)):
        for line in lines:
            print(line)
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            with open(args.write / f"{name}.csv", "w", newline="") as f:
                writer = csv.DictWriter(f, list(lines[0]),
                                        lineterminator="\n")
                writer.writeheader()
                writer.writerows(lines)
    good = all(abs(float(x["outlet_volume_over_rain"]) - 1) <= LIMIT
               for x in rain) and all(
        x["before_the_run"] and x["from_the_log"] for x in mistakes)
    raise SystemExit(not good)


if __name__ == "__main__":
    main()
