"""Camp Branch flows with the old and the new cut depth (T09).

    export CB_MET=/path/to/met_file.txt       # not in this repository
    export CB_DHSVM=/path/to/DHSVM            # built from DHSVM-PNNL e6f333d
    export CB_GDAL_PYTHON=/usr/bin/python3    # a Python with osgeo and numpy
    export CB_WORK=~/camp_branch
    python scripts/acceptance/t09_camp_branch_flows.py [--write FOLDER]

The case is the calibrated one of `standalone_CA`: its test fixture, its
stages for the maps, the soil depth and the states, and its configuration
template, 2016-01-01 to 2018-12-31. Only the three stream files and
Channel.State change:

    old          the old network with its cut depth of 0.10 m
    old_soil     the old network, 0.95 x soil depth
    old_bank     the old network, bank height from hydraulic geometry
    new_soil     this package's network (pyflwdir), 0.95 x soil depth
    new_bank     the same, bank height
    grass_soil   this package's network with GRASS, 0.95 x soil depth

One thing differs from `standalone_CA`: its bins.py gives soil and vegetation
class 0 to the cells outside the basin. DHSVM reads VType[class - 1] for them
too (InitTerrainMaps.c:616), before the start of the table, and may stop or
not. Here they get class 1.

Compared without the first five days, for the whole time, for November to
March and per year, at the outlet and at every reach of the old network. Six
runs of about 1.5 minutes, four at a time. There is no limit to pass: the
maintainer chooses the default from the result.

standing_water.csv, added on 2026-12-27: what is on the ground and the canopy
at the end of each run, and the cells from which DHSVM's own flow directions
lead to no channel cell of the run's network (casewright.dhsvm.directions).
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml

from casewright.channels import REGIONS, bank_cut_depths, cut_depths
from casewright.config import load_config
from casewright.dhsvm.directions import dhsvm_targets, stranded
from casewright.dhsvm.streams import write_streams
from casewright.terrain import terrain_case

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / "standalone_CA"
CLIPPED = OLD / "tests" / "fixtures" / "CA_28m"
FIXTURE = ROOT / "tests" / "fixtures" / "camp_branch"
WORK = Path(os.environ["CB_WORK"]).expanduser().resolve()
MAPS = WORK / "out"
BINS = MAPS / "DHSVM_input_binaries"
STREAMS = MAPS / "DHSVM_input_streams"
SHAPE = (74, 82)
MARGIN = 20                 # cells around the clipped grid in the fixture DEM
CELL = 28.15774009521518
REGION = "appalachian_highlands"
STATE = "Channel.State.01.01.2016.00.00.00"
INITIAL_DEPTH = 0.05        # m of water in the channels, as in states.py
START = "2016-01-06"        # without the first five days
WINTER = (11, 12, 1, 2, 3)
RUNS = ("old", "old_soil", "old_bank", "new_soil", "new_bank", "grass_soil")
PAIRS = (("old", "old_soil"), ("old_bank", "old_soil"),
         ("new_soil", "old_soil"), ("grass_soil", "old_soil"),
         ("new_bank", "new_soil"))


def prepare():
    """The maps, states and configuration that all runs share."""
    STREAMS.mkdir(parents=True, exist_ok=True)
    for path in CLIPPED.glob("*.tif"):
        shutil.copy(path, MAPS)
    for path in (CLIPPED / "expected").glob("stream.*.dat"):
        shutil.copy(path, STREAMS)
    env = {**os.environ, "DHSVM_OUT": str(MAPS), "DHSVM_CASE": "CA",
           "DHSVM_RUN_OUT": str(WORK / "run"),
           "DHSVM_MET_FILE": str(Path(os.environ["CB_MET"]).resolve()),
           "DHSVM_BIN": os.environ["CB_DHSVM"], "PYTHONDONTWRITEBYTECODE": "1"}
    gdal = os.environ["CB_GDAL_PYTHON"]
    for python, script in ((gdal, "pipeline/bins.py"),
                           (gdal, "pipeline/soildepth.py"),
                           (gdal, "pipeline/states.py"),
                           (sys.executable, "run/make_dhsvm_config.py")):
        script = OLD / script
        subprocess.run([python, script.name], cwd=script.parent, env=env,
                       check=True, stdout=subprocess.DEVNULL)
    for name in ("soil.bin", "veg.bin"):
        classes = np.fromfile(BINS / name, "i1")
        classes[classes == 0] = 1
        classes.tofile(BINS / name)


def set_entry(text, key, value):
    pattern = rf"(?m)^(\s*{re.escape(key)}\s*=)[^\n]*"
    text, count = re.subn(pattern, lambda m: f"{m[1]} {value}", text)
    if count != 1:
        raise SystemExit(f"{key} is in the template {count} times")
    return text


def data_lines(path):
    return [line.split() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def old_network(folder, cut, soil):
    """The old stream files with another cut depth in the map file."""
    for name in ("stream.network.dat", "stream.class.dat"):
        shutil.copy(STREAMS / name, folder)
    with rasterio.open(MAPS / "flow_acc.tif") as src:
        area = np.abs(src.read(1)) * CELL**2
    rows = data_lines(STREAMS / "stream.map.dat")
    largest = {}
    for col, row, reach, *_ in rows:
        here = area[int(row), int(col)]
        largest[reach] = max(largest.get(reach, 0), here)
    depths = []
    with open(folder / "stream.map.dat", "w") as out:
        out.write("# old network, another cut depth\n# col row id length "
                  "cut width aspect\n")
        for col, row, reach, length, depth, width, aspect in rows:
            deepest = 0.95 * soil[int(row), int(col)]
            bank = REGIONS[REGION].depth_at(largest[reach])
            depths.append({"old": float(depth), "soil": deepest,
                           "bank": min(deepest, bank)}[cut])
            out.write(f"{col} {row} {reach} {length} {depths[-1]:.4f} "
                      f"{width} {aspect}\n")
    return len(largest), depths


def configuration(folder, engine):
    """The configuration of this package for Camp Branch."""
    return {
        "schema_version": 1,
        "case": {"name": "camp_branch", "output_dir": str(folder / "case")},
        "basin": {"polygon": str(FIXTURE / "basin.geojson")},
        "grid": {"crs": "EPSG:32617", "resolution": CELL},
        "dem": {"path": str(FIXTURE / "dem.tif"), "source": "3DEP",
                "version": "2022-07-25", "licence": "public domain"},
        "routing": {"channel_area_m2": 47571.5, "engine": engine},
        "channels": {"hydraulic_geometry": REGION},
        "period": {"start": "2016-01-01", "end": "2018-12-31",
                   "timestep_minutes": 60},
        "models": ["dhsvm"]}


def new_network(folder, cut, soil, mask, engine):
    """This package's network, on the grid of the old case."""
    (folder / "case.yaml").write_text(yaml.safe_dump(
        configuration(folder, engine)))
    case, _ = terrain_case(load_config(folder / "case.yaml"), crop=False)
    network, cells = case.network, case.network.channel_cells
    cells["row"] -= MARGIN
    cells["col"] -= MARGIN
    if not mask[cells["row"], cells["col"]].all():
        raise SystemExit(f"{engine}: channel cells outside the old basin")
    rule = {"soil": cut_depths, "bank": bank_cut_depths}[cut]
    cells["cut_depth"] = rule(network, soil)
    limited = write_streams(network, soil, CELL**2, folder)
    if limited:                 # the record is for channels as they are
        raise SystemExit(f"{engine}: {limited[0]}")
    reaches = network.reaches
    (folder / "state" / STATE).write_text("".join(
        f"{r.reach_id} {r.width * r.length * INITIAL_DEPTH:.6f}\n"
        for r in reaches.itertuples()))
    return len(reaches), list(cells["cut_depth"])


def set_up(name):
    """Write the input of one run; return a line that describes it."""
    folder = WORK / "runs" / name
    shutil.rmtree(folder, ignore_errors=True)
    shutil.copytree(MAPS / "modelstate", folder / "state")
    (folder / "output").mkdir()
    soil = np.fromfile(BINS / "soildepth.bin", "<f4").reshape(SHAPE)
    mask = np.fromfile(BINS / "mask.bin", "i1").reshape(SHAPE) > 0
    network, _, cut = name.partition("_")
    if network == "old":
        reaches, depths = old_network(folder, cut or "old", soil)
    else:
        engine = {"new": "pyflwdir", "grass": "grass"}[network]
        reaches, depths = new_network(folder, cut, soil, mask, engine)

    # every reach is written to Stream.Flow
    path = folder / "stream.network.dat"
    path.write_text("".join(" ".join(line[:6]) + f' SAVE "r{line[0]}"\n'
                            for line in data_lines(path)))
    text = (WORK / "run" / "CA.dhs").read_text()
    for key, value in (
            ("Stream Map File", folder / "stream.map.dat"),
            ("Stream Network File", folder / "stream.network.dat"),
            ("Stream Class File", folder / "stream.class.dat"),
            ("Initial State Directory", f"{folder}/state/"),
            ("Output Directory", f"{folder}/output/")):
        text = set_entry(text, key, value)
    (folder / "INPUT").write_text(text)
    return {"run": name, "reaches": reaches, "channel_cells": len(depths),
            "cut_min": round(min(depths), 2),
            "cut_median": round(float(np.median(depths)), 2),
            "cut_max": round(max(depths), 2)}


def run(name):
    folder = WORK / "runs" / name
    with open(folder / "log", "w") as log:
        status = subprocess.run([os.environ["CB_DHSVM"], "INPUT"], cwd=folder,
                                stdout=log, stderr=subprocess.STDOUT)
    balance = folder / "output" / "Mass.Final.Balance"
    if status.returncode or not balance.exists():
        raise SystemExit(f"{name} stopped, see {folder / 'log'}")
    error = re.search(r"Mass Error \(mm\)\.*\s+(\S+)", balance.read_text())
    return float(error[1])


def standing_water(name):
    """What a run leaves on the ground, and where DHSVM's own directions, on
    the DEM that the run reads, lead to no channel cell of its network."""
    folder = WORK / "runs" / name
    dem = np.fromfile(BINS / "dem.bin", "<f4").reshape(SHAPE)
    mask = np.fromfile(BINS / "mask.bin", "i1").reshape(SHAPE) > 0
    channels = np.zeros(SHAPE, bool)
    for col, row, *_ in data_lines(folder / "stream.map.dat"):
        channels[int(row), int(col)] = True
    place, loop = stranded(dhsvm_targets(dem, mask, CELL), channels, mask)
    left = re.search(r"Final Surface\s*\.+\s+(\S+)", (
        folder / "output" / "Mass.Final.Balance").read_text())
    return {"run": name, "final_surface_mm": left[1],
            "stranded_cells": int((place > 0).sum()),
            "loop_cells": int(loop.sum())}


def flows(name):
    """Hourly outflow, m3, of every reach; and the reaches at the outlet."""
    folder = WORK / "runs" / name
    ends = [int(line[0]) for line in data_lines(folder / "stream.network.dat")
            if line[5] == "0"]
    # a line of a reach has seven fields, the line "Totals" eight
    table = pd.read_csv(folder / "output" / "Stream.Flow", sep=r"\s+",
                        header=None, names=list("tiabqcde"),
                        usecols=["t", "i", "q"])
    table = table[table["i"] != 0]
    table["t"] = pd.to_datetime(table["t"], format="%m.%d.%Y-%H:%M:%S")
    return table.pivot(index="t", columns="i", values="q")[START:], ends


def percent(value, reference):
    return round(100 * (value / reference - 1), 2)


def compare(new, reference):
    """Differences of two hourly series, % of the reference."""
    winter = new.index.month.isin(WINTER)
    row = {"all": percent(new.sum(), reference.sum()),
           "nov_mar": percent(new[winter].sum(), reference[winter].sum())}
    for year in sorted(set(new.index.year)):
        row[str(year)] = percent(new[str(year)].sum(),
                                 reference[str(year)].sum())
    a, b = (q.resample("D").sum() for q in (new, reference))
    row["nse_daily"] = round(
        float(1 - ((a - b)**2).sum() / ((b - b.mean())**2).sum()), 4)
    row["low_flow_day"] = percent(a.quantile(0.05), b.quantile(0.05))
    row["highest_1pct_hours"] = percent(new[new >= new.quantile(0.99)].sum(),
                                        reference[reference >= reference
                                                  .quantile(0.99)].sum())
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", type=Path, help="folder for the tables")
    options = parser.parse_args()
    prepare()
    networks = [set_up(name) for name in RUNS]
    with ThreadPoolExecutor(4) as pool:
        for row, error in zip(networks, pool.map(run, RUNS)):
            row["mass_error_mm"] = error
    series = {name: flows(name) for name in RUNS}
    outlet = {name: q[ends].sum(axis=1) for name, (q, ends) in series.items()}
    bias = [{"run": a, "reference": b, **compare(outlet[a], outlet[b])}
            for a, b in PAIRS]
    reaches = [{"run": name, "reach": reach,
                **compare(series[name][0][reach],
                          series["old_soil"][0][reach])}
               for name in ("old", "old_bank")
               for reach in series["old_soil"][0]]
    water = [standing_water(name) for name in RUNS]
    for name, rows in (("networks", networks), ("flow_bias", bias),
                       ("flow_bias_reaches", reaches),
                       ("standing_water", water)):
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if options.write:
            options.write.mkdir(parents=True, exist_ok=True)
            with open(options.write / f"{name}.csv", "w", newline="") as out:
                writer = csv.DictWriter(out, rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())
