"""A trial: what if less of EF5's runoff went into its interflow (T20)?

    export CB_MET=...                         # and the others, as for
    export CHI_WORK=~/chiwawa_ef5             # t20_snow_against_dhsvm.py
    python scripts/acceptance/t20_limited_fc.py EF5 WORK [--write FOLDER]

EF5's store of the interflow has no upper limit, and a cell into which much
land drains comes to hold more water than its soil has room for. `fc` says how
much of the runoff goes into it in an hour. Here it is in each cell no more
than what the slopes below it can carry with a full soil, by Darcy's equation,
shared among all cells that drain through them. What is above it runs off over
the ground, and nothing has to be calibrated for that. The channel cells keep
theirs.

It is a trial, and nothing of it is in the package. Every case is one of the
two comparisons with DHSVM, whose runs have to be there: run
t20_snow_against_dhsvm.py first, and t20_against_dhsvm.py for the rows of Camp
Branch, which are left out where its runs are not there. EF5 runs through the
year twice as there, and is held against the same run of DHSVM, without the
first five days.

limited_fc.csv. About 8 minutes on 4 cores.
"""

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
import yaml  # noqa: E402

import t12_soil as t12  # noqa: E402
import t16_input_set as t16  # noqa: E402
import t18_end_to_end as t18  # noqa: E402
import t20_against_dhsvm as pair  # noqa: E402
import t20_ef5 as t20  # noqa: E402
import t20_snow  # noqa: E402
import t20_snow_against_dhsvm as snow  # noqa: E402
from crest_again import FAULTS, Case  # noqa: E402

from casewright.standard_case import read_case  # noqa: E402

LEAST = 0.001               # mm/h, the least fc that the package takes
TRIALS = {                  # name: (basin, folder of its runs, engine, faults)
    "chiwawa": ("chiwawa", "snow_against_dhsvm/pyflwdir", "pyflwdir", None),
    "chiwawa_grass": ("chiwawa", "snow_against_dhsvm/grass", "grass", None),
    "chiwawa_published": ("chiwawa", "snow_against_dhsvm/pyflwdir",
                          "pyflwdir", FAULTS),
    "camp_branch": ("camp_branch", "against_dhsvm/aorc_pyflwdir", "pyflwdir",
                    None),
    "camp_branch_grass": ("camp_branch", "against_dhsvm/aorc_grass", "grass",
                          None)}
STEPS = {"chiwawa": (snow.HOURS, snow.CLOCK), "camp_branch": (1, pair.CLOCK)}


def limited(case):
    """`fc` for every cell, mm/h."""
    speed, room = case.hillside()
    after, channel = case.next_cells()
    goes_on = ~channel & (after >= 0) & ~channel[after]
    order = np.argsort(case.maps["drainage_area"], kind="stable")
    through = np.ones(len(after))       # cells of the hillside, itself too
    for cell in order[goes_on[order]]:
        through[after[cell]] += through[cell]
    most = 3.6e6 * speed * room / case.lengths() / through
    for cell in order[goes_on[order]][::-1]:
        most[cell] = min(most[cell], most[after[cell]])
    own = case.soil()["fc"]
    return np.where(channel, own, np.clip(most, LEAST, own))


def raster(case, like, path):
    """Write it as a grid like another one."""
    with rasterio.open(like) as src:
        form = {name: src.profile[name] for name in (
            "driver", "height", "width", "count", "crs", "transform")}
    values = np.full(case.inside.shape, -9999, "float32")
    values[case.inside] = limited(case)
    with rasterio.open(path, "w", **form, dtype="float32",
                       nodata=-9999) as dst:
        dst.write(values, 1)


def trial(ef5, work, name):
    """Two runs of EF5 with that `fc`; the folder of the second."""
    basin, runs, _, mended = TRIALS[name]
    first, root = work / runs / "first", work / "limited_fc"
    data = yaml.safe_load((first / "case.yaml").read_text())
    path = root / f"{name}.tif"
    raster(Case(first / "out" / "standard_case"),
           next((first / "out" / "ef5" / "parameters").glob("*.tif")), path)
    return snow.alone(ef5, root / name, data, dict(t20_snow.CONIFERS)
                      if basin == "chiwawa" else {}, mended,
                      {"fc": {"path": str(path)}}).parent


def flow(folder, model, places, hours, clock):
    """The flow at these places, m3 in each step, on DHSVM's clock with the
    time where the step begins, without the first days."""
    if model == "dhsvm":
        table, outlet = t16.flow(folder / "dhsvm"), "outlet_1"
    else:                       # EF5 has the discharge at the end of a step
        table, outlet = t20.discharge(folder / "ef5").astype(float) \
            * 3600 * hours, "outlet"
        table.index = pd.to_datetime(table.index) - timedelta(
            hours=hours) + clock
    table = pd.DataFrame({
        place: table[f"reach_{reach}" if reach else outlet]
        for place, reach in places.items()})
    return table.loc[table.index[0] + t18.LEFT_OUT:]


def rows_of(work, name, folder):
    """How EF5's flow differs from that of DHSVM, without the trial and with
    it; how much of the runoff goes over the ground; and what is left as
    interflow at the end."""
    basin, runs, engine, mended = TRIALS[name]
    second, (hours, clock) = work / runs / "second" / "out", STEPS[basin]
    known = work / "snow_against_dhsvm" / "published" / "second" / "out" \
        if mended else second
    places, areas = pair.places_of(read_case(second / "standard_case"),
                                   engine, basin)
    old, rows = flow(second, "dhsvm", places, hours, clock), []
    for what, run in ("derived", known), ("limited", folder):
        new = flow(run, "ef5", places, hours, clock)
        assert new.index.equals(old.index)
        case = Case(run / "standard_case")
        room, (_, channel) = 1000 * case.hillside()[1], case.next_cells()
        path = sorted((run / "ef5" / "states").glob("kwr_IR_*.tif"))[-1]
        with rasterio.open(path) as src:
            left = src.read(1)[case.inside] * 3600 * hours
        table = t20.table(run / "ef5")
        for place in places:
            days = [t[place].resample("D").sum() for t in (new, old)]
            rows.append({
                "trial": name, "fc": what, "place": place,
                "km2": round(areas[place], 3),
                **t12.change(new[place], old[place]),
                "correlation_daily": round(float(
                    np.corrcoef(*days)[0, 1]), 4),
                "over_the_ground_pct": round(100 * float(
                    table.fast.sum() / (table.fast + table.slow).sum()), 1),
                "interflow_left_mm": round(float(left.mean()), 1),
                "cells_above_their_room": int(
                    (~channel & (left > 1.001 * room)).sum())})
    return rows


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    ef5, work = args.ef5.resolve(), args.work.resolve()
    os.environ["OMP_NUM_THREADS"] = "1"         # several run at a time
    (work / "limited_fc").mkdir(exist_ok=True)
    names = [name for name, (_, runs, *_) in TRIALS.items()
             if (work / runs / "second" / "out" / "ef5").is_dir()]
    begin, rows = time.time(), []
    with ProcessPoolExecutor(4) as pool:
        jobs = {name: pool.submit(trial, ef5, work, name) for name in names}
        for name, job in jobs.items():
            rows += rows_of(work, name, job.result())
            print(f"{name}: {time.time() - begin:.0f} s", flush=True)
    table = pd.DataFrame(rows)
    print(table.to_string(index=False))
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        table.to_csv(args.write / "limited_fc.csv", index=False,
                     lineterminator="\n")


if __name__ == "__main__":
    main()
