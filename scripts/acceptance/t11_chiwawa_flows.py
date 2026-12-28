"""Chiwawa flows with the package's networks against PNNL's (T09, T11).

    export CHI_WORK=~/chiwawa_ef5
    bash scripts/diagnostics/chiwawa_ef5/setup.sh       # once
    python scripts/acceptance/t11_chiwawa_flows.py [--write FOLDER]

One year of PNNL's Chiwawa case (1970-10-01 to 1971-10-01) with PNNL's own
network and with four of this package: both routing engines, each with two
cut depths, 0.95 x soil depth and the bank height. Only the three stream
files and Channel.State change; everything else is PNNL's.

Every network runs the year twice. The first pass starts from PNNL's initial
state, which is the benchmark of T11. The second starts from the state that
the first wrote at its end, and shows how much of a difference comes from
PNNL's state. Runs that are there already are not repeated, so --again starts
afresh. Ten runs, the five networks side by side: about eight minutes on four
cores.

Compared as AGENTS.md asks: without the first five days, for the year and for
November to March, at the outlet and at three interior reaches of PNNL's
network, each matched by cell overlap. A month is the month of the time
stamp, as in scripts/diagnostics/chiwawa_ef5/score_runs.py.

Tables, with --write:

networks.csv               the four networks
flow_bias.csv              first pass against the run on PNNL's network
                           (the table of T11)
flow_bias_passes.csv       both passes, each against the run on PNNL's
                           network of the same pass; the difference of
                           November to March also in percent of that run's
                           volume of the year
flow_bias_monthly.csv      the same for each month
cut_depth_rules.csv        the bank height against 0.95 x soil depth on the
                           same network
initial_state.csv          the second pass against the first on each network,
                           and what November to March carries of the year
water_balance.csv          DHSVM's Mass.Final.Balance of the ten runs, in mm
                           over the basin: the water stored at the start and
                           at the end, and the mass error
standing_water.csv         the water on the ground at the start and the end
                           of each run, and the part of the basin from which
                           DHSVM's own flow directions lead to no channel
                           cell (casewright.dhsvm.directions)
cut_depth_placeholder.csv  no run of this script: the placeholder cut depth
                           of the earlier pipeline against 0.95 x soil depth
                           on the same network, from flow_bias.csv of the
                           record of 2026-12-25

Exit status 1 if a run with 0.95 x soil depth is outside the limits of T11
in either pass: 5% at the outlet and at the 259 and 113 km2 points, 10% at
30 km2.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

from common import (BASELINE, CASE, CELL, CHI, DHSVM,  # noqa: E402
                    INTERIOR, KM2, NCOLS, NROWS, RECORD, START_TAG, WADER,
                    WORK, add_save, grid as pnnl_grid, map_cells,
                    set_entries, streamflow)
from t08_outlets import chiwawa  # noqa: E402

from casewright.basin import derive_basin, outlet_problems  # noqa: E402
from casewright.channels import (REGIONS, bank_cut_depths,  # noqa: E402
                                 cut_depths, reach_slopes)
from casewright.dhsvm.directions import (dhsvm_targets,  # noqa: E402
                                         stranded)
from casewright.dhsvm.streams import write_streams  # noqa: E402
from casewright.network import build_network  # noqa: E402
from casewright.routing import (ENGINES, downstream_cell,  # noqa: E402
                                route)

OUT = WORK / "casewright"
GEOMETRY = REGIONS["pacific_mountain_system"]
CUTS = {"soil": cut_depths, "bank": bank_cut_depths}
INITIAL_DEPTH = 0.05        # m of water in the channels, as in states.py
END, END_TAG = "10/01/1971-00", "10.01.1971.00.00.00"
RUNS = {1: "cw", 2: "cw2"}  # pass: its run folders are <this>_<network>
SKIP = 40                   # five days of 3-hour steps
WINTER = ("11", "12", "01", "02", "03")
LIMITS = {"outlet": 5, "p250": 5, "p110": 5, "p30": 10}
BALANCE = {"Initial Storage": "initial_storage_mm",    # Mass.Final.Balance
           "Final Storage": "final_storage_mm", "Final SWQ": "final_snow_mm",
           "Final Soil Moisture": "final_soil_moisture_mm",
           "Final Surface": "final_surface_mm", "ET": "et_mm",
           "ChannelInt": "to_channels_mm", "Mass Error (mm)": "mass_error_mm"}
DEEP = 0.1                  # m of water on a cell


def match(network):
    """The reach along each interior reach of PNNL's network: the one with
    the most of its cells within one cell, and at least half of them."""
    reference = map_cells(CHI / "input" / "stream.map.dat")
    cells = {reach: part[["row", "col"]].to_numpy() for reach, part
             in network.channel_cells.groupby("reach_id")}
    found = {}
    for segment, name in INTERIOR.items():
        ref = np.array(reference[segment])
        near = {reach: int((np.abs(ref[:, None] - own[None]).max(-1).min(1)
                            <= 1).sum()) for reach, own in cells.items()}
        best = max(near, key=near.get)
        if near[best] < len(ref) / 2 or best in found:
            raise SystemExit(f"no reach matches {name}")
        found[best] = name
    return found


def package_network(engine, dem, grid, mask, threshold):
    """This package's network on PNNL's grid: the routing, the network with
    the properties of its reaches, and its reaches along the interior
    reaches of PNNL's network, {reach: name}."""
    flow = route(dem, grid, threshold, engine)
    basin = derive_basin(flow, mask, grid)
    # PNNL's mask stays, so channel cells outside it would get no water
    network = build_network(flow, basin.mask & mask, dem, grid, ("dem",))
    broken = outlet_problems(network.outlets, flow.filled, mask,
                             mask.sum() * KM2 * 1e6)
    if broken or len(network.outlets) != 1:
        raise SystemExit(f"{engine}: {broken or 'several outlets'}")
    reaches = network.reaches
    reaches["slope"] = reach_slopes(
        network, dem, lambda r, c: downstream_cell(flow.direction, r, c),
        1e-4)
    reaches["width"] = GEOMETRY.width_at(reaches.drainage_area)
    reaches["bank_height"] = GEOMETRY.depth_at(reaches.drainage_area)
    reaches["manning_n"] = 0.045
    return flow, network, match(network)


def networks():
    """Write the stream files of the four variants; describe them."""
    dem, grid, mask, threshold = chiwawa(CHI / "input")
    soil = pnnl_grid("soild.bin", "<f4")
    lines = []
    for engine in ENGINES:
        flow, network, points = package_network(engine, dem, grid, mask,
                                                threshold)
        reaches = network.reaches
        area = reaches.set_index("reach_id").drainage_area / 1e6
        for cut, rule in CUTS.items():
            network.channel_cells["cut_depth"] = rule(network, soil)
            name = f"{engine}_{cut}"
            limited = write_streams(network, soil, KM2 * 1e6, OUT / name,
                                    save=points)
            if limited:         # the record is for channels as they are
                raise SystemExit(f"{name}: {limited[0]}")
            write_input(name, network)
            depth = network.channel_cells.cut_depth
            outlet = network.outlets.iloc[0]
            lines.append({
                "variant": name, "engine": flow.engine,
                "reaches": len(reaches),
                "channel_cells": len(network.channel_cells),
                "outlet_row": int(outlet.row),
                "outlet_col": int(outlet.col),
                "outlet_km2": f"{outlet.drainage_area / 1e6:.1f}",
                **{f"{p}_km2": f"{area[r]:.1f}" for r, p in points.items()},
                "cut_depth_min_m": f"{depth.min():.2f}",
                "cut_depth_median_m": f"{depth.median():.2f}",
                "cut_depth_max_m": f"{depth.max():.2f}",
                "bank_height_min_m": f"{reaches.bank_height.min():.2f}",
                "bank_height_max_m": f"{reaches.bank_height.max():.2f}",
                "slope_min": f"{reaches.slope.min():.5f}",
                "slope_median": f"{reaches.slope.median():.5f}",
                "slopes_at_floor": int((reaches.slope <= 1e-4).sum())})
            print(lines[-1])
    return lines


def write_input(name, network):
    """PNNL's INPUT file with other stream files and channel storage."""
    folder = OUT / name
    state = folder / "state"
    shutil.rmtree(state, ignore_errors=True)
    state.mkdir()
    for item in (CHI / "modelstate").glob("*.State.*.bin"):
        (state / item.name).symlink_to(item)
    (state / f"Channel.State.{START_TAG}").write_text("".join(
        f"{r.reach_id} {r.width * r.length * INITIAL_DEPTH:.6f}\n"
        for r in network.reaches.itertuples()))
    (folder / "INPUT").write_text(state_at_end(set_entries(
        BASELINE.read_text(), {
            "Stream Map File": folder / "stream.map.dat",
            "Stream Network File": folder / "stream.network.dat",
            "Stream Class File": folder / "stream.class.dat",
            "Initial State Directory": f"{state}/"})))


def write_reference():
    folder = OUT / "ref"
    folder.mkdir(parents=True, exist_ok=True)
    add_save(CHI / "input" / "stream.network.dat",
             folder / "stream.network.dat", INTERIOR)
    (folder / "INPUT").write_text(state_at_end(set_entries(
        BASELINE.read_text(), {
            "Stream Network File": folder / "stream.network.dat"})))


def state_at_end(text):
    """An INPUT file's text that also has DHSVM write its state at the end
    of the year. PNNL's file writes none."""
    key = re.search(r"(?m)^State Date +1(?= *=)", text)
    if not key:
        raise SystemExit("no entry 'State Date 1' in the INPUT file")
    return set_entries(text, {"Number of Model States": 1,
                              key.group(0): END})


def flow_file(name, year):
    return (CASE / "run" / f"{RUNS[year]}_{name}" / "output"
            / "Streamflow.Only")


def end_state(name):
    """The state files that the first pass of a network wrote at its end:
    channels, interception, snow and soil."""
    return sorted(flow_file(name, 1).parent.glob(f"*.State.{END_TAG}*"))


def write_second_input(name):
    """INPUT.pass2: the same year, started from the end of the first pass."""
    folder = OUT / name
    state = folder / "state2"
    shutil.rmtree(state, ignore_errors=True)
    state.mkdir()
    for item in end_state(name):
        shutil.copy(item, state / item.name.replace(END_TAG, START_TAG))
    (folder / "INPUT.pass2").write_text(set_entries(
        (folder / "INPUT").read_text(),
        {"Initial State Directory": f"{state}/"}))


def run(name, year, end=END):
    done = subprocess.run(
        [sys.executable, str(WADER / "cases" / "chiwawa" / "run.py"),
         "--case", str(CASE), "--dhsvm", str(DHSVM), "--input",
         str(OUT / name / ("INPUT" if year == 1 else "INPUT.pass2")),
         "--name", f"{RUNS[year]}_{name}", "--end", end],
        capture_output=True, text=True)
    lines = [x for x in done.stderr.splitlines() if x.strip()]
    return done.returncode, lines[-1] if lines else ""


def both_passes(name, again):
    """Run a network's year from PNNL's state and then from its own. A run
    that is there is kept, unless the pass before it was run anew."""
    said = []
    for year in RUNS:
        made = flow_file(name, year)
        there = made.is_file() and len(end_state(name)) == 4
        if year == 2:
            if len(end_state(name)) != 4:
                raise SystemExit(f"{name}: the first pass wrote no state")
            write_second_input(name)
            there = there and (made.stat().st_mtime
                               > flow_file(name, 1).stat().st_mtime)
        if again or not there:
            code, text = run(name, year)
            said.append(f"pass {year}: {text}")
            if code:
                raise SystemExit(f"{name}, {said[-1]}: DHSVM failed")
            again = True
    return said


def flows(variants):
    """The time stamps, the steps that count, and {(pass, network, point):
    m3 per step}."""
    stamps, flow = None, {}
    for year in RUNS:
        for name in ["ref", *variants]:
            own_stamps, own = streamflow(f"{RUNS[year]}_{name}")
            stamps = stamps or own_stamps
            if own_stamps != stamps:
                raise SystemExit(f"{name}, pass {year}: other time steps "
                                 "than the reference")
            outlet = "Chiwawa" if name == "ref" else "outlet_1"
            for point in LIMITS:
                flow[year, name, point] = own[
                    outlet if point == "outlet" else point]
    used = np.arange(len(stamps)) >= SKIP
    winter = used & np.array([s[:2] in WINTER for s in stamps])
    month = np.array([f"{s[6:10]}-{s[:2]}" for s in stamps])
    months = {m: used & (month == m) for m in sorted(set(month[used]))
              if (used & (month == m)).sum() > 50}
    return flow, used, winter, months


def pct(b, a, steps):
    """Difference in flow volume over the steps, in percent of a."""
    return 100 * (b[steps].sum() / a[steps].sum() - 1)


def fixed(value, digits=2):
    """A number for a table; a rounded zero has no sign."""
    return f"{round(value, digits) + 0.0:.{digits}f}"


def of_year(b, a, used, winter):
    """The difference of November to March in percent of a's whole year."""
    return fixed(100 * (b[winter] - a[winter]).sum() / a[used].sum(), 3)


def show(lines):
    for line in lines:
        print(", ".join(f"{k} {v}" for k, v in line.items()))
    return lines


def score(variants, flow, used, winter):
    """Each network against PNNL's, in the same pass."""
    lines = []
    for year in RUNS:
        for name in variants:
            for point, limit in LIMITS.items():
                a, b = flow[year, "ref", point], flow[year, name, point]
                yearly, cold = pct(b, a, used), pct(b, a, winter)
                nse = 1 - (((b - a)[used] ** 2).sum()
                           / ((a[used] - a[used].mean()) ** 2).sum())
                within = max(abs(yearly), abs(cold)) <= limit
                lines.append({
                    "pass": year, "variant": name, "point": point,
                    "year_pct": fixed(yearly),
                    "nov_mar_pct": fixed(cold),
                    "nov_mar_of_year_pct": of_year(b, a, used, winter),
                    "nse": fixed(nse, 3), "limit_pct": limit,
                    "within": "yes" if within else "no"})
    return show(lines)


def monthly(variants, flow, months):
    """As score, for each month."""
    lines = []
    for year in RUNS:
        for name in variants:
            for point in LIMITS:
                a, b = flow[year, "ref", point], flow[year, name, point]
                lines.append({
                    "pass": year, "variant": name, "point": point,
                    **{m: fixed(pct(b, a, steps))
                       for m, steps in months.items()}})
    return show(lines)


def rules(flow, used, winter):
    """The bank height against 0.95 x soil depth, network and pass the
    same."""
    lines = []
    for year in RUNS:
        for engine in ENGINES:
            for point in LIMITS:
                a, b = (flow[year, f"{engine}_{cut}", point]
                        for cut in ("soil", "bank"))
                lines.append({
                    "pass": year, "engine": engine, "point": point,
                    "year_pct": fixed(pct(b, a, used)),
                    "nov_mar_pct": fixed(pct(b, a, winter)),
                    "nov_mar_of_year_pct": of_year(b, a, used, winter)})
    return show(lines)


def initial_state(names, flow, used, winter):
    """The second pass against the first on the same network."""
    lines = []
    for name in names:
        for point in LIMITS:
            a, b = flow[1, name, point], flow[2, name, point]
            lines.append({
                "network": name, "point": point,
                "year_pct": fixed(pct(b, a, used)),
                "nov_mar_pct": fixed(pct(b, a, winter)),
                **{f"nov_mar_share_pass{year}_pct":
                   fixed(100 * x[winter].sum() / x[used].sum())
                   for year, x in ((1, a), (2, b))}})
    return show(lines)


def water_balance(names):
    """The storage and the mass error of each run, as DHSVM prints them."""
    lines = []
    for year in RUNS:
        for name in names:
            path = flow_file(name, year).parent / "Mass.Final.Balance"
            line = {"pass": year, "network": name}
            for key, column in BALANCE.items():
                found = re.search(rf"(?m)^\s*{re.escape(key)}\s*\.+\s+(\S+)$",
                                  path.read_text())
                if not found:
                    raise SystemExit(f"no line {key!r} in {path}")
                line[column] = found.group(1)
            lines.append(line)
    return show(lines)


def surface_water(path):
    """The water on the ground in a soil state file, m: its last map (source:
    StoreModelState.c:451-465)."""
    return np.fromfile(path, "<f4").reshape(-1, NROWS, NCOLS)[-1]


def standing_water(names):
    """The water on the ground at the start and the end of each run, and
    where DHSVM cannot take it to a channel. DHSVM's directions are followed
    on PNNL's DEM and mask, which all runs use. `stranded` is the part of
    the basin from which they lead to no channel cell of the network; the
    water of those cells ends in loops, where it stays."""
    dem, mask = pnnl_grid("dem.bin", "<f4"), pnnl_grid("mask.bin", "u1") > 0
    targets = dhsvm_targets(dem, mask, CELL)
    level = mask.ravel() & (dem.ravel()[targets] >= dem.ravel())
    print(f"DHSVM's directions: {level.sum()} of {mask.sum()} cells of the "
          "mask give their water to a cell that is not lower")
    lines = []
    for year in RUNS:
        for name in names:
            folder = CHI / "input" if name == "ref" else OUT / name
            channels = np.zeros(mask.shape, bool)
            for cells in map_cells(folder / "stream.map.dat").values():
                channels[tuple(zip(*cells))] = True
            place, loop = stranded(targets, channels, mask)
            lost = place > 0
            state = CHI / "modelstate" if year == 1 else OUT / name / "state2"
            water = [np.where(mask, surface_water(path), 0) for path in (
                state / f"Soil.State.{START_TAG}.bin",
                flow_file(name, year).parent / f"Soil.State.{END_TAG}.bin")]
            lines.append({
                "pass": year, "network": name,
                **{f"surface_{when}_mm": fixed(1000 * w.sum() / mask.sum(), 3)
                   for when, w in zip(("start", "end"), water)},
                "in_loops_pct": fixed(100 * water[1][loop].sum()
                                      / water[1].sum(), 1),
                "cells_above_0.1m": int((water[1] > DEEP).sum()),
                "deepest_m": fixed(water[1].max(), 1),
                "stranded_cells": int(lost.sum()),
                "stranded_km2": fixed(lost.sum() * KM2),
                "stranded_pct": fixed(100 * lost.sum() / mask.sum()),
                "loops": int(place.max()),
                "loop_cells": int(loop.sum())})
    return show(lines)


def placeholder():
    """The network `outlet` of the record of 2026-12-25 has the placeholder
    cut depth of the earlier pipeline, 0.03 to 0.10 m, and `cut` is the same
    network with 0.95 x soil depth. The record gives both against the run on
    PNNL's network, to two decimals; this is the first against the second."""
    with open(RECORD / "flow_bias.csv") as f:
        was = {(r["variant"], r["point"]): r for r in csv.DictReader(f)}
    lines = []
    for point in LIMITS:
        line = {"point": point}
        for column in ("year_pct", "nov_mar_pct"):
            shallow, deep = (float(was[v, point][column])
                             for v in ("outlet", "cut"))
            line.update({
                f"outlet_{column}": fixed(shallow),
                f"cut_{column}": fixed(deep),
                f"outlet_against_cut_{column}":
                    fixed(100 * ((100 + shallow) / (100 + deep) - 1))})
        lines.append(line)
    return show(lines)


def write(path, lines):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, list(lines[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    parser.add_argument("--again", action="store_true",
                        help="run DHSVM again where a run is there")
    args = parser.parse_args()
    described = networks()
    write_reference()
    variants = [line["variant"] for line in described]
    names = ["ref", *variants]
    with ThreadPoolExecutor(len(names)) as pool:
        for name, said in zip(names, pool.map(
                lambda n: both_passes(n, args.again), names)):
            for text in said:
                print(f"[{name}] {text}", flush=True)
    flow, used, winter, months = flows(variants)
    scores = score(variants, flow, used, winter)
    first = [{k: v for k, v in s.items()
              if k not in ("pass", "nov_mar_of_year_pct")}
             for s in scores if s["pass"] == 1]
    tables = {
        "networks": described, "flow_bias": first,
        "flow_bias_passes": scores,
        "flow_bias_monthly": monthly(variants, flow, months),
        "cut_depth_rules": rules(flow, used, winter),
        "initial_state": initial_state(names, flow, used, winter),
        "water_balance": water_balance(names),
        "standing_water": standing_water(names),
        "cut_depth_placeholder": placeholder()}
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        for name, lines in tables.items():
            write(args.write / f"{name}.csv", lines)
    raise SystemExit(any(s["within"] == "no" for s in scores
                         if s["variant"].endswith("_soil")))


if __name__ == "__main__":
    main()
