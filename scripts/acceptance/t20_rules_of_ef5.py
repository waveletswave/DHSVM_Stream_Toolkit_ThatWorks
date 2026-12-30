"""What EF5 does with its parameters, seen on a small valley (T20).

    python scripts/acceptance/t20_rules_of_ef5.py EF5 WORK [--write FOLDER]

EF5 is the program built from chrimerss/EF5 at ac5b513, WORK a folder that
the script may fill.

The valley has 12 rows and 11 columns. Its sides drain to the middle column,
the channel, which drains south: 12 of the 132 cells are channels, and 24
drain into one. casewright writes the input. What it never writes is changed
in the files after that.

Each row of rules.csv, and for the snow of snow_rules.csv, has a statement of
settings.py, parameters.py, snow.py, input_set.py or PLAN.md, 3.4, the lines
of EF5 that say so, and what the runs gave. The script stops where a run does
not agree. Half a minute.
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
from casewright.ef5.snow import melt_factors  # noqa: E402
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
SNOW = {"uadj": 0.05, "mbase": 0, "mfmax": 1, "mfmin": 1, "tipm": 0.1,
        "nmf": 0.15, "plwhc": 0.04, "scf": 1}


def valley(rain, minutes, size, air=10, dry=0):
    """The case with cells of ``size`` m and this rain, mm in each step.
    ``air``, degC, and the evapotranspiration ``dry``, mm in a step, may be
    numbers or have one for each step."""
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
    weather = {"air_temperature": air, PET: dry, "wind_speed": 2,
               "relative_humidity": 80, "shortwave": 0, "longwave": 300}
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
                **{name: np.broadcast_to(np.array(v, float), steps)[:, None]
                   for name, v in weather.items()},
                "precipitation": np.array(rain, float)[:, None]},
            elevation=np.array([500.0]), x=np.array([3e5]),
            y=np.array([3.9e6]), interpolation="nearest", sources=(),
            names=("s",)))


class Run:
    """A run of EF5 on the valley."""

    program = None              # EF5; main() says where it is

    def __init__(self, folder, rain, minutes=60, size=100, change=(),
                 grids=None, air=10, dry=0, snow=None, spoil=None, warns=False,
                 **parameters):
        """``change`` has pairs of a pattern and what stands for it in the
        control file; ``grids`` has a grid for a parameter, {name: values},
        which EF5 multiplies with the number that is there. ``snow`` has the
        ice in mm at the start of a run with Snow-17, None is one without;
        ``spoil`` may change the folder before EF5 starts."""
        shutil.rmtree(folder, ignore_errors=True)
        folder.mkdir(parents=True)
        case = valley(rain, minutes, size, air, dry)
        self.seconds, self.area = 60 * minutes, ROWS * COLS * size ** 2
        self.fell = sum(rain) / 1000 * self.area                # m3
        end = START + len(rain) * timedelta(minutes=minutes)
        given = {**WET, **({} if snow is None else SNOW), **parameters}
        write_input_set(case, Ef5Options(
            parameters={name: float(v) for name, v in given.items()},
            snow="none" if snow is None else "snow17",
            lapse_rate=None if snow is None else 0.0),
            Period(START, end, timedelta(minutes=minutes)), folder)
        for name, value in (("wi", snow), ("wq", 0), ("deficit", 0),
                            ("ati", 0)) if snow else ():
            Writer(case).write(
                folder / "states" / f"snow17_{name}_{START:%Y%m%d_%H%M}.tif",
                np.full(ROWS * COLS, float(value)))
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
        if spoil:
            spoil(folder)
        done = subprocess.run(
            [self.program, "control.txt"], cwd=folder, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.log = done.stdout
        assert done.returncode == 0 and "ERROR" not in self.log \
            and ("WARNING" in self.log) == warns, self.log
        self.table = table(folder)
        self.out = discharge(folder)["outlet"].astype(float).sum() \
            * self.seconds
        self.state = {}
        for path in (folder / "states").glob(f"*_{end:%Y%m%d_%H%M}.tif"):
            name = path.name.removesuffix(f"_{end:%Y%m%d_%H%M}.tif")
            self.state[name.partition("_")[2]] = _read(path)
        # of a run that writes its grids: what CREST got in all, mm
        self.came = [_read(path) for path in (folder / "output").glob(
            "qpeaccum.*.tif")]

    def share(self):
        """What left the basin, of what fell on it."""
        return self.out / self.fell

    def ice(self):
        """The water in the snow at the end, mm."""
        return float((self.state["wi"] + self.state["wq"]).mean())

    def same(self, other):
        return self.table.equals(other.table)


def _read(path):
    with rasterio.open(path) as src:
        return src.read(1).astype(float)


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
        store = run.state["IR"][:, MIDDLE - 1:MIDDLE + 2] * run.seconds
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
            f"and {run.state['IR'].sum() * run.seconds / 1320:.4f} of it is "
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


# ------------------------------ the snow -------------------------------
def threshold(work):
    """2 mm in an hour, at temperatures around 1 degC; next to no melt."""
    air = 0.999, 1.0
    found = {t: Run(work / "threshold", [2], air=t, snow=0, mfmax=1e-9,
                    mfmin=1e-9).ice() for t in air}
    assert [round(mm, 6) for mm in found.values()] == [2, 0], found
    return ("it snows where the temperature is below 1 degC, and rains at 1 "
            "degC; no parameter says so", "Snow17Model.cpp:137, 156-159",
            "of 2 mm " + " and ".join(f"{mm:.2f} mm are snow at {t:g} degC"
                                      for t, mm in found.items()))


def season(work):
    """A year of 10 degC on 9 m of ice, in steps of a day."""
    run = Run(work / "season", [0] * 365, 1440, air=10, snow=9000, mfmin=0,
              plwhc=0)
    ice = np.r_[9000, run.table.swe]
    share = pd.Series(-np.diff(ice) / 40, run.table.index)
    dates = [pd.Timestamp(2023, *day) for day in (
        (1, 2), (4, 1), (6, 21), (10, 1), (12, 31))]
    known = {day: melt_factors(day.date(), 0, 1) for day in share.index}
    off = max(abs(share[day] - own) for day, (own, _) in known.items())
    assert off < 0.001, off
    return ("on the way from MFMIN to MFMAX the melt factor is at 0.5 sin((J "
            "- 81 x 2 pi) / 366) + 0.5, J the days since January 1; as "
            "published at 0.5 sin(2 pi N / 366) + 0.5, N those since March "
            "21", "Snow17Model.cpp:143-148",
            "melt of a year at 10 degC; on " + ", ".join(
                f"{day:%B} {day.day}" for day in dates) + " the run has "
            + ", ".join(f"{share[day]:.3f}" for day in dates)
            + ", the published season " + ", ".join(
                f"{known[day][1]:.3f}" for day in dates)
            + f"; on no day is the run {off:.1e} from the source")


def cooling(work):
    """A day of -10 degC on 500 mm of ice."""
    def deficit(minutes, nmf=0.15):
        return float(Run(work / "cooling", [0] * (1440 // minutes), minutes,
                         air=-10, snow=500, nmf=nmf).state["deficit"].mean())
    steps = 360, 180, 60, 30
    found = [deficit(minutes) for minutes in steps]
    more = [deficit(minutes, 0.15 * 360 / minutes) for minutes in steps]
    assert max(found) > 11 * min(found) and max(more) < 1.1 * min(more), more
    return ("how fast snow gets colder depends on the length of a step: its "
            "share in 6 h counts twice, once within the melt factor",
            "Snow17Model.cpp:145-148, 204-208",
            "after a day of -10 degC the snow can freeze "
            + ", ".join(f"{mm:.2f}" for mm in found) + " mm in steps of "
            + ", ".join(f"{minutes / 60:g}" for minutes in steps)
            + " h, and with NMF x 6 h / step " + ", ".join(
                f"{mm:.2f}" for mm in more) + " mm")


def ripe(work):
    """A month of 12 h with -5 and 12 h with 5 degC on 500 mm of ice; all
    that comes to the soil is counted."""
    air, found = ([-5] * 4 + [5] * 4) * 30, {}
    for plwhc in (0, 0.04, 0.2):
        run = Run(work / "ripe", [0] * 240, 180, air=air, snow=500, nmf=0.3,
                  plwhc=plwhc, change=[("STYLE=SIMU", "STYLE=SIMU\\n"
                                        "OUTPUT_GRIDS=precipaccum")])
        found[plwhc] = 500 - run.ice() - float(run.came[0].mean())
    assert abs(found[0]) < 0.001 and found[0.2] > 4.9 * found[0.04] * 0.7 \
        and found[0.04] > 1, found
    return ("water is lost when snow gets ripe that has to freeze some of it "
            "first: PLWHC times what freezes", "Snow17Model.cpp:276-286",
            "of 500 mm a month of frost and thaw loses " + ", ".join(
                f"{abs(mm):.2f} mm with PLWHC {plwhc:g}"
                for plwhc, mm in found.items()))


def no_temperature(work):
    """2 mm in every hour at 5 degC, but for what is not there in one."""
    name = f"temp_{START + timedelta(hours=3):%Y%m%d%H}.tif"

    def missing(folder):
        (folder / "temp" / name).unlink()

    def half(folder):
        values = np.full((ROWS, COLS), 5.0)
        values[:6] = -9999
        Writer(valley([0], 60, 100)).write(folder / "temp" / name,
                                           values.ravel())
    found = {}
    for what, spoil in (("without its file", missing),
                        ("without values in half of the basin", half)):
        run = Run(work / "no_temperature", [2] * 6, air=5, snow=0,
                  spoil=spoil)
        found[what] = run.table.swe.iloc[2]
        assert ("Missing Temp file" in run.log) == (spoil is missing)
    assert list(found.values()) == [2, 1], found
    return ("a step without a file of the temperature, and a cell without a "
            "value, have 0 degC, and it snows there; EF5 says so of the file "
            "alone", "Simulator.cpp:867-917, TempReader.cpp:72-103",
            "of 2 mm in an hour at 5 degC " + " and ".join(
                f"{mm:.2f} mm are snow in an hour {what}"
                for what, mm in found.items()))


def heights(work):
    """The file that DEM= of the temperature names."""
    def higher(folder):
        case = valley([0], 60, 100)
        Writer(case).write(folder / "terrain" / "dem.tif",
                           case.fields["elevation"].values.ravel() + 1000)

    def none(folder):
        (folder / "terrain" / "dem.tif").unlink()
    more = dict(rain=[2] * 6, air=[2, 1.5, 0.5, 0.5, 1.5, 2], snow=0)
    plain = Run(work / "heights", **more)
    assert Run(work / "heights", **more, spoil=higher).same(plain)
    assert Run(work / "heights", **more, spoil=none, warns=True).same(plain)
    return ("EF5 looks at the heights of DEM= only where the grid of the "
            "temperature is another one than its DEM; without the file it "
            "warns and goes on", "TempReader.cpp:9-20, 83-103",
            "heights 1000 m above the others, and none, give the same table")


def under_the_snow(work):
    """Evapotranspiration from a soil with and without snow on it."""
    more = dict(rain=[0] * 240, air=-5, dry=0.1, ke=1, wm=100, iwu=50)
    bare, white = (Run(work / "under_the_snow", **more, snow=ice)
                   for ice in (None, 500))
    assert (bare.table.soil_water == white.table.soil_water).all()
    assert white.table.swe.iloc[-1] == 500
    gone = 50 - bare.table.soil_water.iloc[-1]
    assert gone > 5
    return ("the evapotranspiration is taken from the soil as if no snow lay "
            "on it", "Simulator.cpp:1381-1405, CRESTModel.cpp:130-279",
            f"ten days of -5 degC and 0.1 mm/h take {gone:.2f} mm out of the "
            "soil, with 500 mm of snow on it as without")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    Run.program, work = args.ef5.resolve(), args.work.resolve() / "rules"
    for name, rows in (
            ("rules", [curves(work), beside(work), no_channel(work),
                       start(work), *grids(work)]),
            ("snow_rules", [rule(work) for rule in (
                threshold, season, cooling, ripe, no_temperature, heights,
                under_the_snow)])):
        for row in rows:
            print("\n".join(row), end="\n\n")
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            with open(args.write / f"{name}.csv", "w", newline="") as file:
                writer = csv.writer(file, lineterminator="\n")
                writer.writerow(("rule", "source", "run"))
                writer.writerows(rows)


if __name__ == "__main__":
    main()
