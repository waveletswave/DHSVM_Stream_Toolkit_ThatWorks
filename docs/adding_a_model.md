# Adding a model

`casewright` makes one case of a basin and writes it out for each model in the
form that this model reads. It has two models, DHSVM and EF5/CREST. This page
shows how to put in another one. It is for people who write Python and know
the model. Read [`AGENTS.md`](../AGENTS.md) first; its rules hold here too.

The example is **the bucket**, a model made up for this page. Every cell of
the basin holds some water. Rain fills it, and what does not fit runs off at
once. The code below is complete: a test (`tests/test_docs.py`) puts it into a
copy of the package, builds a case with it and lets the bucket run.

1. [How the parts fit together](#1-how-the-parts-fit-together)
2. [Before you write code](#2-before-you-write-code)
3. [What the case holds](#3-what-the-case-holds)
4. [Put the model in](#4-put-the-model-in)
5. [Let the model run](#5-let-the-model-run)
6. [What goes wrong without a word](#6-what-goes-wrong-without-a-word)
7. [What is left to do](#7-what-is-left-to-do)

## 1. How the parts fit together

```text
configuration ──> terrain, channels, soil, vegetation, weather
                          │
                          ▼
                   standard case ──> dhsvm/  ──> the folder output/dhsvm
                                └──> ef5/    ──> the folder output/ef5
                                └──> bucket/ ──> the folder output/bucket
```

The left part knows no model. The standard case is what it makes, in memory
and in `output/standard_case`. An *adapter* is the code for one model: a
package in `src/casewright/` with a function that takes the case and writes a
folder from which the model runs. A new model is a new adapter, a few lines in
`config.py`, `cli.py` and `template.yaml`, and its tests. The rest of the
package stays as it is.

- An adapter reads the case and writes into its own folder. It never changes
  the terrain, the soil or the weather, and reads nothing that another adapter
  wrote.
- What the model needs and the case does not have stops the build, with the
  name of the setting. It is never filled in without a word.
- What nobody can know for the user has no default. What the adapter derives
  from the case it says, and that it is not calibrated.
- Whatever turns out to be missing in the case for every model belongs in the
  case. The evapotranspiration of short grass came in this way
  (`evapotranspiration.py`), because EF5 takes it ready-made.

## 2. Before you write code

1. **Fix the version.** Name the repository and the commit that you write for,
   as `MADE_FOR` in `ef5/__init__.py` does, and look at its licence. The table
   in AGENTS.md says from which programs code may be taken. From one under the
   GPL it may not; such a model can still be run.
2. **Make the smallest case by hand and let the model run.** A slope of a few
   cells and one rain are enough. Add up the water: what falls has to be in
   the soil, in the air or at the outlet. EF5 is in two repositories. With
   the program of one of them, between 4% and 122% of the rain came to the
   outlet in four small cases; with that of the other, which this package
   writes for, all of it (`docs/audit/chiwawa_ef5_2026_12_25.md`).
3. **Break that case on purpose**, one file after the other: take a file away,
   shift a grid by a cell, give another unit, leave a cell without a value.
   Write down where the model stops and where it goes on. Each place where it
   goes on becomes a check in the adapter, and a proposal for a rule of
   [wader](https://github.com/waveletswave/wader), which looks at the finished
   input a second time and shares no code with this package.
4. **Read in the source** how the model takes directions, times, units and
   rows, and note the file and the line. Section 6 lists what to look for.
5. **Open an issue** with the inputs, the outputs, the evidence and the
   numbers that have to come out, and wait for the maintainer.

## 3. What the case holds

| in the case | what it is |
|---|---|
| `case.grid` | rows from north to south, columns from west to east; `west` and `north` are the outer edges of the first cell, `dx` and `dy` its size in m; `centres(row, col)` gives x and y |
| `case.fields[name].values` | a raster on this grid |
| `basin_mask` | 1 in the basin, 0 outside |
| `elevation` | m, the DEM of the user or of 3DEP as it is, nothing filled; NaN where it has no data |
| `flow_direction` | ESRI codes: 1 east, 2 south-east, 4 south and so on to 128 north-east; 0 where the water goes to no other cell, 255 without data. The outlet keeps the code of the next cell, which is outside the basin; `case.network.outlets` says where it is |
| `drainage_area` | m2, with the cell itself |
| `soil_class`, `vegetation_class` | the number of the class, from 1 on: class i is `case.soil.classes[i - 1]` or `case.vegetation.classes[i - 1]` |
| `soil_depth` | m |
| `case.soil.layers` | thickness of the soil layers in m, from the surface down |
| `case.network` | tables: `reaches`, `channel_cells` from the upper end of a reach to the lower, `outlets` |
| `case.forcing.values[name]` | the weather, (time, station) or (time, y, x), a number for each interval: means, and the precipitation as a sum in mm |
| `case.forcing.start`, `.step` | UTC, where the first interval begins, and how long each is |

`VARIABLES`, `TABLES`, `SOIL_VALUES`, `VEGETATION_VALUES` and `FORCING_VALUES`
in `standard_case.py` are the full list, with units. A case that was built can
be opened to look around:

```console
>>> from casewright.standard_case import read_case
>>> case = read_case("output/standard_case")
>>> case.fields["elevation"].values[case.fields["basin_mask"].values == 1].mean()
```

## 4. Put the model in

A box with `-` and `+` is a change in a file: the lines with `-` go, those
with `+` come, and the others show the place. The other boxes are new files.

### The settings, `config.py`

The user switches a model on by its settings under `models`. The bucket has
one, what a cell holds in mm. It is a number, or `derived` from the soil.

```diff src/casewright/config.py
-MODELS = ("dhsvm", "ef5")
+MODELS = ("dhsvm", "ef5", "bucket")
```
```diff src/casewright/config.py
 @dataclass(frozen=True)
+class BucketOptions:
+    """What the bucket needs besides the case."""
+
+    capacity: float | None      # mm in every cell; None: from the soil
+    start: GivenStates | None = None    # None: it starts empty
+
+
+@dataclass(frozen=True)
 class Expected:
```
```diff src/casewright/config.py
     ef5: Ef5Options | None = None
+    bucket: BucketOptions | None = None
```
```diff src/casewright/config.py
     values["ef5"] = check.ef5(data, values)
+    values["bucket"] = check.bucket(data)
```

Every model has a field `start`, because `validate` looks for the folder of
the first state of each. The method that reads the settings follows that of
EF5. It collects every problem and goes on, so that one run of `validate`
shows all of them. It refuses a key that it does not know, and it asks for the
other sections that these settings need.

```diff src/casewright/config.py
+    def bucket(self, data):
+        """The settings of the bucket; None if there are none or they are
+        not usable."""
+        models, key = data.get("models"), "models.bucket"
+        section = models.get("bucket") if isinstance(models, dict) else None
+        if section is None:
+            return None
+        if not isinstance(section, dict):
+            self.problem(key, "must be a mapping with capacity_mm; got "
+                              f"{section!r}")
+            return None
+        before = len(self.problems)
+        self.known_keys(f"{key}.", section, ("capacity_mm",))
+        capacity = None
+        if section.get("capacity_mm") != DERIVED:
+            capacity = self.positive(section, f"{key}.capacity_mm")
+        elif data.get("soil") is None:
+            self.problem(f"{key}.capacity_mm", "cannot be derived without "
+                                               "the section soil")
+        if data.get("forcing") is None:
+            self.problem(key, "the input files of the bucket need the "
+                              "section forcing")
+        return None if len(self.problems) > before \
+            else BucketOptions(capacity)
+
     def ef5_lapse_rate(self, section, key):
```

### The writer, `bucket/input_set.py`

`write_input_set` gets the case, the settings, the period and an empty folder.
It writes all that the model reads and returns the notes for the user, one
text for each line. The folder is a draft: the build moves it to its place
when everything is written, so an exception leaves nothing behind.

```python src/casewright/bucket/__init__.py
"""Input files for the bucket, the example of docs/adding_a_model.md."""

MADE_FOR = "bucket.py in docs/adding_a_model.md"
```
```python src/casewright/bucket/input_set.py
"""Everything that the bucket needs to run a case:

run.txt         names the two others and the size of a cell in m
capacity.asc    what every cell of the basin can hold, m
rain.txt        the rain on the basin in every step, m, with the time in UTC
                at which the step begins

The bucket takes the first row of a grid for the northern one, and any cell
that is not -9999 for one of the basin.
"""

import numpy as np

from casewright.ef5.forcing import cold_share, on_the_basin

RUN, CAPACITY, RAIN = "run.txt", "capacity.asc", "rain.txt"
OUTSIDE = -9999
FREEZING = 0.0          # degC
AT_ONCE = 1000          # intervals of the weather that are in memory


class BucketError(Exception):
    """The bucket could not run this case."""


def write_input_set(case, options, period, folder):
    """Write all that the bucket needs to run ``case`` over ``period`` into
    ``folder``, which is there and empty; return notes for the user.
    ``options`` is a config.BucketOptions."""
    capacity, how = _capacity(case, options)
    _write_grid(case, folder / CAPACITY, capacity / 1000)
    _write_rain(case, period, folder / RAIN)
    (folder / RUN).write_text(f"capacity {CAPACITY}\nrain {RAIN}\n"
                              f"cell_m {case.grid.dx}\n", encoding="utf-8")
    _look_again(case, period, folder)
    return [f"the bucket's capacity, not calibrated: {capacity.min():.4g} to "
            f"{capacity.max():.4g} mm, {how}",
            "note: the bucket knows no snow, so all precipitation is rain; "
            f"{100 * cold_share(case, FREEZING):.1f}% of it falls at "
            f"{FREEZING:g} degC or below"]


def _capacity(case, options):
    """What the cells of the basin hold, mm, and where that is from."""
    classes = case.fields["soil_class"].values if case.soil else None
    inside = case.fields["basin_mask"].values == 1
    if options.capacity is not None:
        return np.full(inside.sum(), options.capacity), "configuration"
    layers = np.array(case.soil.layers)
    each = np.array([1000 * layers @ (
        np.array(soil.values["field_capacity"])
        - np.array(soil.values["wilting_point"]))
        for soil in case.soil.classes])
    return each[classes[inside].astype(int) - 1], (
        "derived: (field capacity - wilting point) x thickness of the soil "
        "layers")


def _write_grid(case, path, values):
    """Write ``values``, one for each cell of the basin, as an ESRI ASCII
    grid. Its corner is the lower left one."""
    grid, inside = case.grid, case.fields["basin_mask"].values == 1
    whole = np.full(grid.shape, float(OUTSIDE))
    whole[inside] = values
    np.savetxt(path, whole, fmt="%.6g", comments="", header="\n".join((
        f"ncols {grid.cols}", f"nrows {grid.rows}",
        f"xllcorner {grid.west}",
        f"yllcorner {grid.north - grid.rows * grid.dy}",
        f"cellsize {grid.dx}", f"NODATA_value {OUTSIDE}")))


def _write_rain(case, period, path):
    """Write the mean rain on the basin. An interval of the weather can be
    shorter than a step of the model."""
    rain = case.forcing.values["precipitation"]
    mean = np.concatenate([
        on_the_basin(case, rain[i:i + AT_ONCE]).mean(axis=1)
        for i in range(0, len(rain), AT_ONCE)])
    each = period.timestep // case.forcing.step
    with open(path, "w", encoding="utf-8") as f:
        for i, fell in enumerate(mean.reshape(-1, each).sum(axis=1) / 1000):
            begins = period.start + i * period.timestep
            f.write(f"{begins:%Y-%m-%dT%H:%M} {fell:.9f}\n")


def _look_again(case, period, folder):
    """Read what was written as the bucket reads it."""
    held = np.loadtxt(folder / CAPACITY, skiprows=6)
    steps = len((folder / RAIN).read_text(encoding="utf-8").splitlines())
    if ((held != OUTSIDE) != (case.fields["basin_mask"].values == 1)).any():
        raise BucketError(f"{CAPACITY} has other cells than the basin")
    if steps != period.steps:
        raise BucketError(f"{RAIN} has {steps} steps, not {period.steps}")
```

Two habits of the writers in this package are in it. The adapter says what the
model cannot do on this case, here that it knows no snow. And it reads its
files again as the model does before it lets go of them. `ef5/check.py` does
the second in earnest: EF5 takes a grid that is missing for one without rain
and goes on.

The weather comes for the stations or cells of its source. `on_the_basin`
gives every cell of the basin what `forcing.interpolation` says. It stands in
the adapter of EF5, because EF5 was the first model that needed it. All cells
at all times are a large table, so take a part of the time at once. A model
that reads stations, as DHSVM does, gets the places as they are
(`case.forcing.points`).

### The command, `cli.py`

```diff src/casewright/cli.py
 from casewright.basin import BasinError, OutletError
+from casewright.bucket import input_set as bucket
 from casewright.checksums import lines_of
```
```diff src/casewright/cli.py
-            f"start EF5 in that folder: ef5 {ef5.CONTROL} > {LOG}")}
+            f"start EF5 in that folder: ef5 {ef5.CONTROL} > {LOG}"),
+    "bucket": (bucket.write_input_set, "start the bucket in that folder: "
+               f"python bucket.py {bucket.RUN}")}
```
```diff src/casewright/cli.py
-            DhsvmFileError, EF5Error, RasterioIOError,
+            DhsvmFileError, EF5Error, bucket.BucketError, RasterioIOError,
```
```diff src/casewright/cli.py
     if options is None:
         return "no settings: no input files are written"
+    if name == "bucket":
+        return "a capacity from the soil" if options.capacity is None \
+            else f"{options.capacity:g} mm"
```

With the first two, `build` writes the folder and says how to start the model.
The third lets an error of the adapter end the build with a message in place
of a traceback. The fourth is what `validate` says of the settings. Without it
a model that is not DHSVM is described as if it were EF5, and `validate` ends
with a traceback.

A look at the case that has to come before the writing, because it can stop
the build or because all models share its result, goes into `_build`. DHSVM's
search for water that reaches no channel and EF5's evapotranspiration are
there.

### The example configuration, `template.yaml`

`casewright init` writes this file, and it is where users learn what a setting
means. Give the unit, what the number does in the model, and where it comes
from. A model that is not switched on stands there as a comment.

```diff src/casewright/template.yaml
+  # The bucket of docs/adding_a_model.md. Take the "# " away in front of
+  # these lines:
+  # bucket:
+  #   capacity_mm: derived    # mm, what a cell of the basin holds; or a
+  #                           # number for all of them. Not calibrated
+
 # Optional: what `casewright report <this file>` takes besides the case. It
```

### The tests

One case that has to pass and one that has to fail, without the network and
without the model. `camp_branch` in `tests/test_dhsvm_input.py` makes a small
configuration with a soil and one day of weather.

```python tests/test_bucket.py
"""The input of the bucket."""

import numpy as np
import pytest
from test_config import problems
from test_dhsvm_input import camp_branch, complete
from test_forcing import FORCING, table, weather

from casewright.cli import main
from casewright.standard_case import read_case

RAINY = {"precipitation": np.where(np.arange(24) == 6, 40.0, 0.5)}


def built(folder, settings):
    path = camp_branch(folder, models={"bucket": settings}, forcing=FORCING)
    table(folder / "valley.txt", weather(24, **RAINY))
    assert main(["validate", str(path)]) == 0
    assert main(["build", str(path)]) == 0
    return folder / "out"


def test_the_files_hold_the_case(tmp_path):
    out = built(tmp_path, {"capacity_mm": "derived"})
    case = read_case(out / "standard_case")
    inside = case.fields["basin_mask"].values == 1
    held = np.loadtxt(out / "bucket" / "capacity.asc", skiprows=6)
    assert ((held != -9999) == inside).all()
    soil = case.soil.classes[0].values
    assert held[inside] == pytest.approx(np.dot(case.soil.layers, np.subtract(
        soil["field_capacity"], soil["wilting_point"])))
    lines = (out / "bucket" / "rain.txt").read_text().splitlines()
    assert lines[6] == "2016-06-01T06:00 0.040000000" and len(lines) == 24
    assert sum(float(line.split()[1]) for line in lines) \
        == pytest.approx(RAINY["precipitation"].sum() / 1000)


@pytest.mark.parametrize("settings, sections, said", [
    ({"capacity_mm": 0}, {}, "models.bucket.capacity_mm: must be a positive"),
    ({"capacity_mm": "derived"}, {"soil": None},
     "models.bucket.capacity_mm: cannot be derived without the section soil"),
    ({"capacity_mm": 50}, {"forcing": None}, "need the section forcing"),
    ({"capacity": 50}, {}, "models.bucket.capacity: unknown key")])
def test_settings_that_cannot_work(tmp_path, settings, sections, said):
    data = complete(models={"bucket": settings}, **sections)
    assert any(said in problem for problem in problems(data, tmp_path))
```

## 5. Let the model run

Unit tests do not show that the model reads the files as they are meant. So
every adapter here has a script in `scripts/acceptance/` that builds a real
case, starts the model and adds up the water. This is the bucket:

```python bucket.py
"""The bucket: rain fills the cells of a basin, what does not fit runs off.

    python bucket.py run.txt
"""

import sys

import numpy as np

with open(sys.argv[1]) as f:
    run = dict(line.split() for line in f)
capacity = np.loadtxt(run["capacity"], skiprows=6)
capacity = capacity[capacity != -9999]
rain = np.loadtxt(run["rain"], usecols=1)
water, over = np.zeros(capacity.size), []
for fell in rain:
    water += fell
    over.append(np.maximum(water - capacity, 0))
    water -= over[-1]
cell = float(run["cell_m"]) ** 2
np.savetxt("flow.txt", [part.sum() * cell for part in over], fmt="%.6f")
print(f"rain {rain.sum() * capacity.size * cell:.3f} m3, "
      f"flow {np.sum(over) * cell:.3f} m3, "
      f"left in the cells {water.sum() * cell:.3f} m3")
```

Start it in the folder that `build` wrote. For the case of the tests with
`capacity_mm: 30` it says

```text
rain 174598.504 m3, flow 72890.637 m3, left in the cells 101707.866 m3
```

and the last two add up to the first, but for the last digit. The scripts of
EF5 show what comes after the water balance. `t20_ef5.py` has a second program
that works out from the files what the model should make of them, a run in two
halves beside one in one piece, and a list of mistakes that are made on
purpose. `t20_against_dhsvm.py` puts the flow beside that of DHSVM from the
same case. That is no test of which model is right. It finds what is wrong by
a factor.

## 6. What goes wrong without a word

A model that gets wrong input often runs all the same. These are the
conventions that two programs seldom share. The last two columns say what the
models that are here do. The first lines of the files in `dhsvm/` and `ef5/`
give the places in their source.

| look for | in the case | DHSVM | EF5 |
|---|---|---|---|
| rows | the first is the northern one | the same | the same |
| corner or middle | the outer edge of the first cell | the north and the west edge of the grid | the lower left corner of an ASCII grid |
| flow directions | ESRI codes | reads none, takes its own from the DEM | ESRI codes, if the control file says so |
| flats and hollows of the DEM | kept; the directions lead across them | water stays there | the directions lead across them |
| time of an interval | its start, and the length | the start of a step, on the clock of a meridian | the end of a step, in UTC |
| precipitation | mm in the interval | m in the step | mm/h |
| form of a raster | an array | a file without a header, row after row | an ASCII grid, or a GeoTIFF of one band of 4-byte floats in strips; any other GeoTIFF is a missing file to it |
| no data | NaN, or outside the basin | the mask says what counts | the number that the file names; a grid of rain that is missing is a step without rain |

`docs/plan/PLAN.md`, section 2.2, has the codes of the directions in GRASS,
EF5, ESRI and PCRaster. wflow takes those of PCRaster.

## 7. What is left to do

- **The report** knows DHSVM and EF5 only. With the bucket in a case it says
  nothing about its run, and where a file of the bucket was changed after the
  build it ends with a traceback. Put the name of the new model into `MODELS`
  in `report/look.py`, a function that reads its folder and returns a `Run`
  into `report/runs.py`, and what has to be looked at into
  `report/checks.py`. `look.py`, `outcome.py`, `origin.py`, `figures.py`,
  `page.py` and `whole.py` each have a place where the two models are named.
- **`PLANNED_MODELS`** in `config.py`, if the model stands there, as
  `wflow_sbm` does.
- **Rules in wader** for what section 2 found.
- **The documents:** the settings and the warnings of the model in the README,
  its place in `docs/plan/PLAN.md` and `TASKS.md`, a record of the runs under
  `docs/audit/`, and a line in `PROVENANCE.md` for every file that is adapted
  from elsewhere.
- **The help text** of `casewright build` in `cli.py`.
- **Two tests that know the models.** In `tests/test_dhsvm_input.py`,
  `test_models_as_a_list_or_as_a_mapping` has a message with their names: add
  the new one. In `tests/test_docs.py`, `test_the_model_of_the_page_works` puts
  the changes of this page into a copy of the package, and it fails once the
  package has them, or has other lines there: write into the boxes of this page
  what these lines are now.

Before you ask for a review:

- [ ] The repository, the commit and the licence of the model are named.
- [ ] Every statement about the model has a file and a line, or a run.
- [ ] What the model needs and the case lacks stops the build with the name of
      the setting.
- [ ] No number of the user has a default that the build does not name.
- [ ] The adapter reads its files again as the model does.
- [ ] A real case ran, and the water adds up.
- [ ] A second build of the same configuration writes the same files.
- [ ] `python -m pytest` and `python -m pycodestyle src tests` pass, and no
      test needs the network.
