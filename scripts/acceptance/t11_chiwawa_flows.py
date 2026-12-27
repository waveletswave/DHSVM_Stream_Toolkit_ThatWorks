"""Chiwawa flows with the package's networks against PNNL's (T09, T11).

    export CHI_WORK=~/chiwawa_ef5
    bash scripts/diagnostics/chiwawa_ef5/setup.sh       # once
    python scripts/acceptance/t11_chiwawa_flows.py [--write FOLDER]

One year of PNNL's Chiwawa case (1970-10-01 to 1971-10-01) with PNNL's own
network and with four of this package: both routing engines, each with two
cut depths, 0.95 x soil depth and the bank height. Only the three stream
files and Channel.State change; everything else is PNNL's. Runs that are
there already are not repeated, so --again starts afresh. Five runs of 4 to 5
minutes, four at a time.

Compared as AGENTS.md asks: without the first five days, for the year and for
November to March, at the outlet and at three interior reaches of PNNL's
network, each matched by cell overlap.

Exit status 1 if a run with 0.95 x soil depth is outside the limits of T11:
5% at the outlet and at the 259 and 113 km2 points, 10% at 30 km2.
"""

import argparse
import csv
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))

from common import (BASELINE, CASE, CHI, DHSVM, INTERIOR, KM2,  # noqa: E402
                    START_TAG, WADER, WORK, add_save, grid as pnnl_grid,
                    map_cells, set_entries, streamflow)
from t08_outlets import chiwawa  # noqa: E402

from casewright.basin import derive_basin, outlet_problems  # noqa: E402
from casewright.channels import (REGIONS, bank_cut_depths,  # noqa: E402
                                 cut_depths, reach_slopes)
from casewright.dhsvm.streams import write_streams  # noqa: E402
from casewright.network import build_network  # noqa: E402
from casewright.routing import (ENGINES, downstream_cell,  # noqa: E402
                                route)

OUT = WORK / "casewright"
GEOMETRY = REGIONS["pacific_mountain_system"]
CUTS = {"soil": cut_depths, "bank": bank_cut_depths}
INITIAL_DEPTH = 0.05        # m of water in the channels, as in states.py
SKIP = 40                   # five days of 3-hour steps
WINTER = ("11", "12", "01", "02", "03")
LIMITS = {"outlet": 5, "p250": 5, "p110": 5, "p30": 10}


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
    (folder / "INPUT").write_text(set_entries(BASELINE.read_text(), {
        "Stream Map File": folder / "stream.map.dat",
        "Stream Network File": folder / "stream.network.dat",
        "Stream Class File": folder / "stream.class.dat",
        "Initial State Directory": f"{state}/"}))


def write_reference():
    folder = OUT / "ref"
    folder.mkdir(parents=True, exist_ok=True)
    add_save(CHI / "input" / "stream.network.dat",
             folder / "stream.network.dat", INTERIOR)
    (folder / "INPUT").write_text(set_entries(BASELINE.read_text(), {
        "Stream Network File": folder / "stream.network.dat"}))


def run(name):
    done = subprocess.run(
        [sys.executable, str(WADER / "cases" / "chiwawa" / "run.py"),
         "--case", str(CASE), "--dhsvm", str(DHSVM), "--input",
         str(OUT / name / "INPUT"), "--name", f"cw_{name}", "--end",
         "10/01/1971-00"], capture_output=True, text=True)
    lines = [x for x in done.stderr.splitlines() if x.strip()]
    return done.returncode, lines[-1] if lines else ""


def score(variants):
    stamps, ref = streamflow("cw_ref")
    used = np.arange(len(stamps)) >= SKIP
    winter = used & np.array([s[:2] in WINTER for s in stamps])
    lines = []
    for name in variants:
        own_stamps, own = streamflow(f"cw_{name}")
        if own_stamps != stamps:
            raise SystemExit(f"{name}: other time steps than the reference")
        for point, limit in LIMITS.items():
            a = ref["Chiwawa" if point == "outlet" else point]
            b = own["outlet_1" if point == "outlet" else point]
            year, cold = (100 * (b[s].sum() / a[s].sum() - 1)
                          for s in (used, winter))
            nse = 1 - (((b - a)[used] ** 2).sum()
                       / ((a[used] - a[used].mean()) ** 2).sum())
            within = max(abs(year), abs(cold)) <= limit
            lines.append(dict(
                variant=name, point=point, year_pct=f"{year:.2f}",
                nov_mar_pct=f"{cold:.2f}", nse=f"{nse:.3f}",
                limit_pct=limit, within="yes" if within else "no"))
            print(", ".join(f"{k} {v}" for k, v in lines[-1].items()))
    return lines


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
    todo = [n for n in ["ref", *variants] if args.again or not (
        CASE / "run" / f"cw_{n}" / "output" / "Streamflow.Only").is_file()]
    with ThreadPoolExecutor(4) as pool:
        for name, (code, text) in zip(todo, pool.map(run, todo)):
            print(f"[{name}] {text}", flush=True)
            if code:
                raise SystemExit(f"{name}: DHSVM failed")
    scores = score(variants)
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        write(args.write / "networks.csv", described)
        write(args.write / "flow_bias.csv", scores)
    raise SystemExit(any(s["within"] == "no" for s in scores
                         if s["variant"].endswith("_soil")))


if __name__ == "__main__":
    main()
