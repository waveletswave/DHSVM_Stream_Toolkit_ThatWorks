"""What DHSVM makes of a soil that is too dry under the root zones in the state
that a run starts from.

    export CB_MET=/path/to/met_file.txt       # as for t12_soil.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5
    python scripts/acceptance/soil_state.py [--write FOLDER]

DHSVM changes a soil state when it reads it (InitModelState.c:318-337 at
e6f333d). For the layer under the root zones the source compares the moisture
with a field capacity and raises it to that. But it reads the place after the
last layer of the soil class, and nothing is ever written there: it holds the 0
of calloc (InitTerrainMaps.c:332-333, 396-397). So a number below 0 has to
become 0, and every other one has to stay.

The state that PNNL's Chiwawa example starts from shows it, because this layer
holds less than no water in some of its cells. The year of the example runs
from that state and from three others that differ in this layer alone:

- what is below 0 set to 0: DHSVM has to write the same output files, byte for
  byte;
- what is below 0 set to field capacity: it has to write others;
- all that is below field capacity set to it: what the water that is missing
  there is worth.

Flows are compared without the first five days, for the year and for November
to March, at the outlet and at three interior reaches. The water that a run
starts with and the water that reaches its channels in the year are the
`Initial Storage` and the `ChannelInt` that DHSVM prints at its end. Two more
tables say what the state holds, the moisture of each layer and the water on
the ground, and the moisture that the run from it has after the year.

At last the package writes the input of the example from this state, as
`casewright build` does, and has to tell how many cells hold less than no
water, less than field capacity under the root zones and more than their pores
hold, and how much is missing under the root zones. The cells are counted here
in the file; the water is what DHSVM starts with in the third run beyond the
example.

Four runs of DHSVM, side by side, about 4 minutes. Exit status 1 if the first
of the three does not give the same files, if the second does, or if the
package says something else of the state.
"""

import argparse
import re
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import t12_soil as t12  # noqa: E402
import t16_input_set as t16  # noqa: E402

AS_IT_IS = "as it is"
SAME = "below 0 set to 0"
RAISED = "below 0 set to field capacity"
FULL = "below field capacity set to it"
RUNS = {SAME: "zero", RAISED: "raised", FULL: "full"}


class Present(t16.Chiwawa):
    """The example as the package writes it, from the example's own state."""

    task = "state"


class State:
    """The soil state of the example, map by map (GetVarAttr of 501, 505,
    511, 510 and 512, InitModelState.c:308-397)."""

    def __init__(self, basin):
        outputs, soil = (t12.entries(basin.text, name)
                         for name in ("OUTPUT", "SOILS"))
        self.folder = (basin.folder_of("reference")
                       / outputs["Initial State Directory"])
        self.name = f"Soil.State.{basin.start_tag}.bin"
        self.mask = basin.mask
        self.cell = abs(basin.grid.transform.a * basin.grid.transform.e)
        self.maps = self.read(self.folder / self.name)
        self.layers = int(soil["Number of Soil Layers 1"])
        # 4-byte numbers, as DHSVM holds them; the last layer's, which count
        # for the soil under it too (WaterTableDepth.c:76-77)
        self.capacity, self.porosity, self.wilting = (
            np.float32(soil[f"{key} 1"].split()[-1])
            for key in ("Field Capacity", "Porosity", "Wilting Point"))
        if len(self.maps) != 2 * self.layers + 4:
            raise SystemExit(f"{self.name}: {len(self.maps)} maps")
        self.deep = self.maps[self.layers]

    def read(self, path):
        return np.fromfile(path, "<f4").reshape(-1, *self.mask.shape)

    def moisture_rows(self, state, maps):
        rows = []
        for i, layer in enumerate(maps[:self.layers + 1], start=1):
            held = layer[self.mask]
            rows.append({
                "state": state,
                "layer": (i if i <= self.layers else "under the root zones"),
                "least": round(float(held.min()), 3),
                "most": round(float(held.max()), 3),
                "cells": held.size,
                "below_0": int((held < 0).sum()),
                "below_wilting_point": int((held < self.wilting).sum()),
                "below_field_capacity": int((held < self.capacity).sum()),
                "above_porosity": int((held > self.porosity).sum())})
        return rows

    def ground_row(self):
        """The water on the ground, the last map, and in how few cells
        99.9% of it are."""
        depth = np.sort(self.maps[-1][self.mask].astype(float))[::-1]
        most = np.searchsorted(depth.cumsum(), 0.999 * depth.sum()) + 1
        return {"mean_mm": round(1000 * depth.mean(), 1),
                "million_m3": round(depth.sum() * self.cell / 1e6, 1),
                "cells_with_99_9_pct": int(most),
                "deepest_m": round(depth[0], 1)}

    def changed(self, how):
        """The cells whose number is changed, and the new one."""
        below = self.capacity if how == FULL else 0
        return (self.mask & (self.deep < below),
                0. if how == SAME else self.capacity)

    def write(self, how, folder):
        shutil.copytree(self.folder, folder)
        maps = self.maps.copy()
        where, value = self.changed(how)
        maps[self.layers][where] = value
        maps.tofile(folder / self.name)


def run(basin, state, how):
    """The mass error, mm, of the year from the state as it is or changed."""
    if how == AS_IT_IS:
        return basin.run_reference()
    folder = basin.folder / RUNS[how]
    shutil.rmtree(folder, ignore_errors=True)
    state.write(how, folder)
    return basin.run(RUNS[how], t12.set_entry(
        basin.text, "OUTPUT", "Initial State Directory", f"{folder}/"))


def printed_mm(folder, name):
    """A number of the balance that DHSVM prints, mean of the basin."""
    said = (folder / "dhsvm.stderr.log").read_text()
    return float(re.search(rf"{name} \.+\s+(\S+)", said)[1])


def run_rows(basin, state, errors):
    def more(run, name):
        return round(printed_mm(basin.folder_of(run), name)
                     - printed_mm(basin.folder_of("reference"), name), 1)
    rows = []
    for how, error in errors.items():
        name = RUNS.get(how, "reference")
        files = t12.same_output(basin, new=name)
        rows.append({
            "under_the_root_zones": how,
            "cells_changed": (int(state.changed(how)[0].sum())
                              if how in RUNS else 0),
            "more_water_mm": more(name, "Initial Storage"),
            "more_into_channels_mm": more(name, "ChannelInt"),
            "output_files": len(files),
            "not_the_same": sum(row["same"] == "no" for row in files),
            "mass_error_mm": error})
    return rows


def flow_rows(basin):
    present = basin.flow("reference")
    return [{"under_the_root_zones": how, "point": point,
             **t12.change(flow[point], present[point])}
            for how, name in RUNS.items()
            for flow in [basin.flow(name)] for point in flow]


def said_rows(state, made):
    """What the package has to say of the state, with the numbers of this
    script, and whether it does."""
    notes = "\n".join(t16.present_case(Present())[-1])
    held = state.maps[:state.layers + 1, state.mask]
    missing = {row["under_the_root_zones"]: row["more_water_mm"]
               for row in made}[FULL]
    rows = []
    for cells, has in (
            (held < 0, "less than no water in the soil, down to "
                       f"{held.min():.4g} m3/m3"),
            (held[-1:] < state.capacity, "less water than field capacity in "
             f"the soil below the layers, {missing:.3g} mm over the basin"),
            (held > state.porosity,
             "more water in a soil layer than its pores hold")):
        text = (f"in {cells.any(axis=0).sum()} of the {held.shape[1]} cells "
                f"of the basin the given state has {has}")
        rows.append({"note": text, "said": "yes" if text in notes else "no"})
    return rows


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    basin = t12.Chiwawa()
    basin.task, basin.folder = "state", basin.folder.with_name("state")
    state, runs = State(basin), (AS_IT_IS, *RUNS)
    with ThreadPoolExecutor(4) as pool:
        errors = dict(zip(runs, pool.map(
            lambda how: run(basin, state, how), runs)))
    made = run_rows(basin, state, errors)
    end = state.read(basin.folder_of("reference") / "output"
                     / f"Soil.State.{basin.state_tag}.bin")
    said = said_rows(state, made)
    for name, rows in {"moisture": [
                           *state.moisture_rows("given", state.maps),
                           *state.moisture_rows("after the year", end)],
                       "water_on_the_ground": [state.ground_row()],
                       "runs": made,
                       "flow_change": flow_rows(basin),
                       "said_by_the_build": said}.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            t12.write(args.write / f"{name}.csv", rows)
    other = {row["under_the_root_zones"]: row["not_the_same"]
             for row in made}
    good = not other[SAME] and other[RAISED]
    print("\n" + ("DHSVM sets what is below 0 to 0 and does not raise it to "
                  "field capacity" if good else "not as the source says"))
    told = all(row["said"] == "yes" for row in said)
    print("the package " + ("tells" if told else "does not tell")
          + " what is wrong in the state")
    return 0 if good and told else 1


if __name__ == "__main__":
    sys.exit(main())
