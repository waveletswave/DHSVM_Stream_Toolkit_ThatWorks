"""What EF5 does with its parameters, seen on a small valley (T20).

    python scripts/acceptance/t20_rules_of_ef5.py EF5 WORK [--write FOLDER]

EF5 is the program built from chrimerss/EF5 at ac5b513, WORK a folder that
the script may fill.

The valley has 12 rows and 11 columns. Its sides drain to the middle column,
the channel, which drains south: 12 of the 132 cells are channels, and 24
drain into one. casewright writes the input. What it never writes is changed
in the files after that.

Each row of rules.csv has a statement of settings.py, parameters.py or
PLAN.md, 3.4, the lines of EF5 that say so, and what the runs gave. The
script stops where a run does not agree. Half a minute.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from rasterio.crs import CRS  # noqa: E402

from casewright.config import Ef5Options, Period  # noqa: E402
from casewright.ef5.grids import Writer  # noqa: E402
from casewright.ef5.input_set import write_input_set  # noqa: E402
from casewright.evapotranspiration import NAME as PET  # noqa: E402
from casewright.grid import RegularGrid  # noqa: E402
from casewright.standard_case import (Field, Forcing, Network,  # noqa: E402
                                      StandardCase)
from t20_ef5 import discharge, table  # noqa: E402

ROWS, COLS, MIDDLE = 12, 11, 5
START = datetime(2023, 1, 1, tzinfo=timezone.utc)
# All that falls becomes interflow at once; none of it leaves the hillside.
WET = {"wm": 1, "b": 0.5, "im": 0, "ke": 0, "fc": 1e5, "iwu": 100,
       "under": 1e-9, "leaki": 1, "alpha": 0.001, "beta": 0.6, "alpha0": 0.001}


def valley(rain, minutes, size):
    """The case with cells of ``size`` m and this rain, mm in each step."""
    row, col = np.mgrid[:ROWS, :COLS]
    away = np.abs(col - MIDDLE)
    cells = np.where(away == 0, (row + 1) * COLS, MIDDLE + 1 - away)
    steps, step = len(rain), timedelta(minutes=minutes)
    fields = {
        "basin_mask": np.ones((ROWS, COLS), "uint8"),
        "elevation": 500.0 + 10 * away + 2 * (ROWS - 1 - row),
        "flow_direction": np.where(away == 0, 4, np.where(
            col < MIDDLE, 1, 16)).astype("uint8"),
        "drainage_area": cells * float(size) ** 2}
    weather = dict(air_temperature=10, wind_speed=2, relative_humidity=80,
                   shortwave=0, longwave=300)
    grid = RegularGrid(CRS.from_epsg(32617), 3e5, 3.9e6, size, size, ROWS,
                       COLS)
    return StandardCase(
        name="valley", grid=grid, sources={},
        fields={name: Field(v, ()) for name, v in fields.items()},
        network=Network(
            reaches=pd.DataFrame({"reach_id": [1], "downstream_id": [0]}),
            channel_cells=pd.DataFrame({
                "reach_id": 1, "sequence": np.arange(ROWS),
                "row": np.arange(ROWS), "col": MIDDLE}),
            outlets=pd.DataFrame({"reach_id": [1], "row": [ROWS - 1],
                                  "col": [MIDDLE]}),
            sources=(), method="made"),
        forcing=Forcing(
            form="stations", start=START, step=step, values={
                **{name: np.full((steps, 1), float(v))
                   for name, v in weather.items()},
                "precipitation": np.array(rain, float)[:, None],
                PET: np.zeros((steps, 1))},
            elevation=np.array([500.0]), x=np.array([3e5]),
            y=np.array([3.9e6]), interpolation="nearest", sources=(),
            names=("s",)))


class Run:
    """A run of EF5 on the valley."""

    program = None              # EF5; main() says where it is

    def __init__(self, folder, rain, minutes=60, size=100, change=(),
                 grids=None, **parameters):
        """``change`` has pairs of a pattern and what stands for it in the
        control file; ``grids`` has a grid for a parameter, {name: values},
        which EF5 multiplies with the number that is there."""
        shutil.rmtree(folder, ignore_errors=True)
        folder.mkdir(parents=True)
        case = valley(rain, minutes, size)
        self.seconds, self.area = 60 * minutes, ROWS * COLS * size ** 2
        self.fell = sum(rain) / 1000 * self.area                # m3
        end = START + len(rain) * timedelta(minutes=minutes)
        write_input_set(case, Ef5Options(parameters={
            name: float(v) for name, v in {**WET, **parameters}.items()}),
            Period(START, end, timedelta(minutes=minutes)), folder)
        control = folder / "control.txt"
        text = control.read_text()
        for name, values in (grids or {}).items():
            Writer(case).write(folder / "parameters" / f"{name}.tif",
                               np.broadcast_to(values, (ROWS, COLS)).ravel())
            change = [*change, (rf"(?m)^({name.upper()}=.*)$",
                                rf"\1\n{name.upper()}_GRID=parameters/{name}"
                                ".tif")]
        for pattern, new in change:
            text, count = re.subn(pattern, new, text)
            assert count == 1, pattern
        control.write_text(text)
        done = subprocess.run(
            [self.program, "control.txt"], cwd=folder, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert done.returncode == 0 and "ERROR" not in done.stdout \
            and "WARNING" not in done.stdout, done.stdout
        self.table = table(folder)
        self.out = discharge(folder)["outlet"].astype(float).sum() \
            * self.seconds
        self.state = {}
        for path in (folder / "states").iterdir():
            with rasterio.open(path) as src:
                self.state[path.name[4:7]] = src.read(1).astype(float)

    def share(self):
        """What left the basin, of what fell on it."""
        return self.out / self.fell

    def same(self, other):
        return self.table.equals(other.table)


def curves(work):
    """Steady rain on ground that takes nothing in: what is in the model at
    the end is what fell and did not flow out."""
    size, given = 1000, dict(alpha=7, beta=0.75, alpha0=2.5)
    run = Run(work / "curves", [50 / 6] * 2400, 10, size, im=100, **given)
    there = run.fell - run.out
    ground = run.state["pCQ"].copy()
    ground[:, MIDDLE] = run.state["pOQ"][:, MIDDLE]
    channel = run.state["pCQ"][:, MIDDLE]
    one = (2.5 * ground ** 0.6).sum() * size ** 2 \
        + (7 * channel ** 0.75).sum() * size
    other = ((ground / 2.5) ** (1 / 0.6)).sum() * size ** 2 \
        + ((channel / 7) ** (1 / 0.75)).sum() * size
    assert abs(one / there - 1) < 0.001 and other / there < 0.5
    return ("a channel carries Q on the area ALPHA Q^BETA, and a hillside q "
            "at the depth ALPHA0 q^0.6; not Q = ALPHA A^BETA",
            "KinematicRoute.cpp:277-300, 348-406",
            f"after 400 h of 50 mm/h {one / there:.4f} of the water in the "
            f"model by the first form, {other / there:.4f} by the second")


def beside(work):
    """One wet hour and ten days, with interflow that hardly moves."""
    rain, found = [10] + [0] * 239, {}
    for leaki in (1, 0.5, 0):
        run = Run(work / "beside", rain, leaki=leaki)
        found[leaki] = run.share()
        store = run.state["IR_"][:, MIDDLE - 1:MIDDLE + 2] * run.seconds
        wanted = [10, 0, 10] if leaki == 0 else [0, 0, 0]
        assert np.abs(store - wanted).max() < 0.001, store
    share = 12 / 132, 36 / 132
    for leaki, value in found.items():
        assert abs(value - share[leaki > 0]) < 0.001, found
    return ("a cell that drains into a channel gives it the share LEAKI of "
            "its interflow in every step, however small UNDER is",
            "KinematicRoute.cpp:310-341, 541-592",
            "with UNDER 1e-9 m/s the share of an hour of rain that left in "
            "ten days is " + ", ".join(
                f"{value:.4f} with LEAKI {leaki:g}"
                for leaki, value in found.items())
            + f"; {share[0]:.4f} of the cells are channels, "
            f"{share[1] - share[0]:.4f} drain into one")


def no_channel(work):
    run = Run(work / "no_channel", [10] + [0] * 239, under=1, change=[
        (r"(?m)^TH=1\b.*\n", "TH=1000\n"), (r"(?m)^TH_GRID=.*\n", "")])
    assert run.share() < 0.01
    return ("interflow whose way leads to no channel cell is lost at the "
            "outlet", "KinematicRoute.cpp:310-341, 541-592",
            f"with TH above every cell {run.share():.4f} of the rain left, "
            f"and {run.state['IR_'].sum() * run.seconds / 1320:.4f} of it is "
            "in the interflow store")


def start(work):
    """The interflow at the start of a dry run, and what of it flows out:
    channel cells give none of it."""
    found = {}
    for minutes in (60, 15):
        run = Run(work / "start", [0] * 240, minutes, under=1,
                  change=[(r"(?m)^ISU=0\b", "ISU=0.01")])
        found[minutes] = 1000 * run.out / run.area * 132 / 120
        assert abs(found[minutes] / (0.6 * minutes) - 1) < 0.01, found
    return ("ISU, and the state kwr_IR, are mm divided by the seconds of a "
            "step", "KinematicRoute.cpp:310-314, 440-442",
            "ISU=0.01 gives " + " and ".join(
                f"{mm:.1f} mm with steps of {minutes} min"
                for minutes, mm in found.items()))


def grids(work):
    """How EF5 takes a grid of a parameter."""
    rain = ([4, 2, 0, 0, 7, 0] * 20)
    soil = dict(wm=100, ke=0, iwu=30, fc=2, under=0.01)

    def run(**more):
        return Run(work / "grids", rain, **{**soil, **more})
    plain = run()
    assert run(wm=1, grids={"wm": 100}).same(plain)
    nought, low = run(im=1, grids={"im": 0}), run(im=1)
    assert nought.same(low) and not nought.same(plain)
    # im is % as a number, and a share as a grid
    assert run(im=1, grids={"im": 0.05}).same(run(im=5))
    half = np.full((ROWS, COLS), 100.0)
    half[:6] = -9999
    lost = run(wm=1, grids={"wm": half})
    assert not lost.same(plain)
    metres = run(change=[(r"(?m)^UNIT=mm/h\b(?=[^\[]*precip/?\b)", "UNIT=m/h")
                         ])
    assert metres.same(plain)
    return [
        ("a parameter is its number times its grid",
         "CRESTModel.cpp:313-327, KinematicRoute.cpp:449-465",
         "WM=1 with a grid of 100 gives the table of WM=100"),
        ("a 0 in the grid of a parameter is read as 0.01",
         "CRESTModel.cpp:313-327, KinematicRoute.cpp:449-465",
         "IM=1 with a grid of 0 gives the table of IM=1 (%)"),
        ("IM is % as a number and a share as a grid", "CRESTModel.cpp:305-307",
         "IM=1 with a grid of 0.05 gives the table of IM=5"),
        ("a cell without a value takes the number that stands for no data",
         "CRESTModel.cpp:313-371",
         "WM with no data in half of the basin: no message, and "
         f"{100 * lost.out / plain.out:.1f}% of the outflow"),
        ("of UNIT only the part after the slash counts",
         "Simulator.cpp:95-107", "UNIT=m/h gives the table of UNIT=mm/h")]


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    Run.program, work = args.ef5.resolve(), args.work.resolve() / "rules"
    rows = [curves(work), beside(work), no_channel(work), start(work),
            *grids(work)]
    for row in rows:
        print("\n".join(row), end="\n\n")
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        with open(args.write / "rules.csv", "w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(("rule", "source", "run"))
            writer.writerows(rows)


if __name__ == "__main__":
    main()
