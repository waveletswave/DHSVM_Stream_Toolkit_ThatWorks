# =====================================================================
# check_class_codes.py  -  soil and vegetation class 0 outside the basin
#
# bins.py writes class 0 in soil.bin and veg.bin outside the basin. DHSVM
# numbers classes from 1 and looks up VType[Veg - 1] and SType[Soil - 1]
# for every cell of the grid, inside the basin or not
# (InitTerrainMaps.c:318-323, 664-682). Five one-month runs:
#
#   pnnl            PNNL's case as distributed
#   pnnl_veg0       the same, vegetation class 0 outside the basin
#   pnnl_soil0      the same, soil class 0 outside the basin
#   toolkit         every raster, state and stream file from the pipeline
#   toolkit_class1  the same, class 1 outside the basin
#
# A run that completes is compared byte for byte with pnnl.
#
# Output: $CHI_WORK/results/class_codes.csv
#
# Run after build_networks.py:  python check_class_codes.py
# =====================================================================
import csv
import json
import re
import shutil

import numpy as np

from common import BASELINE, CASE, CHI, INPUTS, NCOLS, NROWS, RESULTS, WORK, grid, set_entries
from run_dhsvm import run

STEP_SECONDS = 10800


def with_outside(source, name, value, mask):
    """A copy of a class map (1 byte per cell) with one value outside."""
    data = np.fromfile(source, "u1").reshape(NROWS, NCOLS).copy()
    data[~mask] = value
    path = INPUTS / name
    data.tofile(path)
    return path


def toolkit_case(soil, veg):
    """INPUT entries that take everything the pipeline writes."""
    out = WORK / "asis"
    state = WORK / "state" / "toolkit"
    shutil.rmtree(state, ignore_errors=True)
    state.mkdir(parents=True)
    for item in (out / "modelstate").iterdir():
        shutil.copy(item, state / item.name.replace("01.01.2016", "10.01.1970"))
    maps, streams = out / "DHSVM_input_binaries", out / "DHSVM_input_streams"
    return {"DEM File": maps / "dem.bin", "Basin Mask File": maps / "mask.bin",
            "Soil Map File": soil, "Soil Depth File": maps / "soildepth.bin",
            "Vegetation Map File": veg, "Stream Map File": streams / "stream.map.dat",
            "Stream Network File": streams / "stream.network.dat",
            "Stream Class File": streams / "stream.class.dat",
            "Initial State Directory": f"{state}/"}


def same_output(a, b):
    """Do two runs have byte-identical output files?"""
    first, second = (CASE / "run" / name / "output" for name in (a, b))
    files = sorted(p.name for p in first.iterdir())
    return files == sorted(p.name for p in second.iterdir()) and all(
        (first / n).read_bytes() == (second / n).read_bytes() for n in files)


def main():
    mask = grid("mask.bin", "u1") > 0
    maps = WORK / "asis" / "DHSVM_input_binaries"
    cases = {
        "pnnl": {},
        "pnnl_veg0": {"Vegetation Map File":
                      with_outside(CHI / "input" / "veg.bin", "veg0.bin", 0, mask)},
        "pnnl_soil0": {"Soil Map File":
                       with_outside(CHI / "input" / "soil.bin", "soil0.bin", 0, mask)},
        "toolkit": toolkit_case(maps / "soil.bin", maps / "veg.bin"),
        "toolkit_class1": toolkit_case(with_outside(maps / "soil.bin", "soil1.bin", 1, mask),
                                       with_outside(maps / "veg.bin", "veg1.bin", 1, mask)),
    }
    lines = []
    for name, entries in cases.items():
        path = INPUTS / f"INPUT.{name}"
        path.write_text(set_entries(BASELINE.read_text(), entries))
        code, _ = run(name, path, "11/01/1970-00")
        folder = CASE / "run" / name
        summary = json.loads((folder / "summary.json").read_text())
        log = (folder / "dhsvm.stdout.log").read_text(errors="replace")
        line = dict(case=name, dhsvm_exit=summary["exit_code"], completed=code == 0,
                    mean_outflow_m3s="", same_as_pnnl="", message="")
        if code == 0:
            line["mean_outflow_m3s"] = round(
                sum(summary["mean_flow_m3_per_step"].values()) / STEP_SECONDS, 2)
            line["same_as_pnnl"] = same_output("pnnl", name) if name != "pnnl" else ""
        else:
            said = [t for t in log.splitlines() if re.search("annot|rror|range", t)]
            line["message"] = (said or log.splitlines()[-1:] or [""])[-1].strip()[:120]
        lines.append(line)
        print(line, flush=True)
    with open(RESULTS / "class_codes.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(lines[0]))
        writer.writeheader()
        writer.writerows(lines)


if __name__ == "__main__":
    main()
