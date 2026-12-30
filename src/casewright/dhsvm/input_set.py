"""The folder from which DHSVM runs a case: its input file and every file
that this names.

INPUT       the input file
input/      dem.bin (4-byte floats, m), mask.bin (bytes, 1 in the basin and
            0 outside), soil_class.bin, soil_depth.bin, vegetation_class.bin
            and the three stream files
forcing/    a file for each station (forcing.py)
state/      the state at the start (states.py)
output/     empty; DHSVM writes here and does not make the folder itself

INPUT names the others from the folder that holds it, and DHSVM is started
there, as `DHSVM INPUT`. So the folder can be moved, and its place does not
count for the room that DHSVM has for a path: 80 characters for the folder of
its output (InitDump.c:70, 97) and 85 for that of the state
(InitModelState.c:77-80, settings.h:94, at e6f333d).

What DHSVM does with what is written here (source):

- The DEM is the original one, and gives the flow directions (directions.py).
  Outside the mask it is not used (SlopeAspect.c:264-267), so a cell without
  elevation may lie there, and -9999 stands in it. DHSVM has one size for
  both sides of a cell (InitConstants.c:485-488).
- A step has the time of its start. The run goes from the step at `Model
  Start` to the one at `Model End`, both included (MainDHSVM.c:266-267), so
  `Model End` is one step before the end of the period.
- It stops unless a day is a whole number of steps and one of them starts at
  midnight on its own clock (Calendar.c:403-414), which is the standard time
  of `Time Zone Meridian` (CalcSolar.c:66-76). config.py tests that.
- It writes a map and a state after the step that has their date
  (MainDHSVM.c:395-399). So a map with the date of a step holds the values
  at the end of that step. A state would be one step ahead of the date in its
  name, and a run that starts from it would do that step again. Only the
  state at the end of the period has the right name: DHSVM looks for that
  date once more after the last step (MainDHSVM.c:403-405). This is the one
  `State Date` that is written.
- With that last look it writes the last step once more to Aggregated.Values
  and to the file of each pixel, under the date of the end of the period.
  These have a line more than there are steps, and a sum over all of them
  counts that step twice.
- It passes over a pixel outside the basin with a message (InitDump.c:
  560-563), and keeps a file open for each pixel as for each station.
"""

from datetime import timedelta
from pathlib import Path

import numpy as np
import pyproj
from rasterio.crs import CRS
from rasterio.warp import transform

from casewright import __version__
from casewright.dhsvm import DhsvmFileError
from casewright.dhsvm import forcing as stations
from casewright.dhsvm import soil as soils
from casewright.dhsvm import vegetation as plants
from casewright.dhsvm.entries import COMMENT, MAX_LINE, check_lines, numbers
from casewright.dhsvm.settings import (CHIWAWA_MAP, CONSTANTS, GRADIENTS,
                                       INTERPOLATIONS, MAP_VARIABLES, OPTIONS,
                                       OUTSIDE_BASIN, PROFILE_TOP,
                                       SNOW_LAI_MULTIPLIER, canopy_problems,
                                       constant_problems, layer_count,
                                       of_chiwawa, tallest, time_step_hours)
from casewright.dhsvm.states import (copy_states, state_stamp,
                                     write_cold_start)
from casewright.dhsvm.streams import write_streams
from casewright.forcing import clock_name
from casewright.standard_case import (OVERSTORY_VALUES, SOIL_VALUES,
                                      VEGETATION_VALUES)

INPUT = "INPUT"
MAPS, FORCING_FOLDER, STATE, OUTPUT = "input", "forcing", "state", "output"
DEM, MASK, SOIL_CLASS, SOIL_DEPTH, VEGETATION_CLASS = (
    "dem.bin", "mask.bin", "soil_class.bin", "soil_depth.bin",
    "vegetation_class.bin")
NO_ELEVATION = -9999
REMARKS = 46                    # the column in which a remark starts
HOURS_OF_MERIDIAN = 1 / 15      # of the clock, for each degree east

# The units of the values of a class, by DHSVM's key for them.
UNITS = {
    **{key: SOIL_VALUES[name][0] for key, name in soils.KEYS if name},
    **{key: OVERSTORY_VALUES[name][0] for key, name in plants.OVERSTORY_KEYS},
    **{key: VEGETATION_VALUES[name][0] for key, name in plants.LAYER_KEYS},
    "Monthly Light Extinction": OVERSTORY_VALUES["light_extinction"][0],
    "Overstory Monthly LAI": VEGETATION_VALUES["lai"][0],
    "Understory Monthly LAI": VEGETATION_VALUES["lai"][0],
    "Root Zone Depths": "m",
}


def input_lines(case, options, period):
    """The lines of DHSVM's input file for ``case`` and ``period``, with the
    settings ``options`` (config.DhsvmOptions)."""
    _check(case, options)
    clock = _clock(options)
    name = clock_name(clock)
    lines = [
        f"# Input of DHSVM for the case {case.name}, written by casewright "
        f"{__version__}.",
        "# Start DHSVM in the folder of this file, from which it names the "
        "others:",
        "#   DHSVM INPUT",
        f"# Times are on the clock of DHSVM, {name}. A step has the time of "
        "its start."]
    for section, entries in (
            ("OPTIONS", _options(case, options)),
            ("AREA", _area(case, options)),
            ("TIME", _time(period, clock)),
            ("CONSTANTS", _constants(options)),
            ("TERRAIN", (("DEM File", f"{MAPS}/{DEM}", "m, 4-byte floats"),
                         ("Basin Mask File", f"{MAPS}/{MASK}", "bytes"))),
            ("ROUTING", (
                ("Stream Class File", f"{MAPS}/stream.class.dat", ""),
                ("Stream Network File", f"{MAPS}/stream.network.dat", ""),
                ("Stream Map File", f"{MAPS}/stream.map.dat", ""))),
            ("METEOROLOGY", stations.station_entries(case, FORCING_FOLDER)),
            ("SOILS", (("Soil Map File", f"{MAPS}/{SOIL_CLASS}", "bytes"),
                       ("Soil Depth File", f"{MAPS}/{SOIL_DEPTH}",
                        "m, 4-byte floats"),
                       *soils.soil_entries(case.soil))),
            ("VEGETATION", (
                ("Vegetation Map File", f"{MAPS}/{VEGETATION_CLASS}",
                 "bytes"),
                *plants.vegetation_entries(case.vegetation, case.soil))),
            ("OUTPUT", _output(case, options, period, clock))):
        lines += ["", f"[{section}]", *map(_line, entries)]
    return lines


def write_input_set(case, options, period, folder):
    """Write all that DHSVM needs to run ``case`` over ``period`` into
    ``folder``, which is there and empty; return notes for the user."""
    folder = Path(folder)
    lines = input_lines(case, options, period)
    clock = _clock(options)
    start = period.start + clock
    maps, state = folder / MAPS, folder / STATE
    for part in (maps, state, folder / OUTPUT):
        part.mkdir()
    _write_terrain(case, maps)
    soils.write_soil_map(case, maps / SOIL_CLASS)
    soils.write_soil_depth_map(case, maps / SOIL_DEPTH)
    plants.write_vegetation_map(case, maps / VEGETATION_CLASS)
    reaches = case.network.reaches
    save = None if options.streamflow == "outlets" else {
        int(reach): f"reach_{reach}" for reach in reaches.reach_id[
            reaches.downstream_id != 0]}
    notes = write_streams(
        case.network, case.fields["soil_depth"].values,
        case.grid.dx * case.grid.dy, maps, save)
    stations.write_station_files(case, folder / FORCING_FOLDER, period,
                                 clock / timedelta(hours=1))
    notes = [
        f"clock of DHSVM: {clock_name(clock)}, the standard time of the "
        f"meridian {options.meridian:g}. Model Start {_date(start)}, Model "
        f"End {_date(period.end + clock - period.timestep)}, where the last "
        "step begins",
        *notes, *stations.notes(case), *plants.notes(case.vegetation),
        *_height_notes(case, options),
        _constants_note(case, options.constants)]
    if options.start is None:
        write_cold_start(case, state, start)
        notes.append(
            "cold start: the soil holds its field capacity, and there is "
            "neither snow nor water on the canopy. The flow shows that for "
            "months, 7 on Chiwawa and 13 on Camp Branch; let the run start a "
            "year or more before the time that you want to look at")
    else:
        stamp = options.start.stamp or state_stamp(start)
        notes.append(f"start from the state of {stamp} in "
                     f"{options.start.folder}")
        notes += copy_states(case, options.start.folder, stamp, state, start)
    (folder / INPUT).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return notes


def _check(case, options):
    """Stop at a case that DHSVM cannot run with these settings."""
    missing = [what for what, there in (
        ("channel network", case.network), ("soil", case.soil),
        ("soil depth", case.fields.get("soil_depth")),
        ("vegetation", case.vegetation), ("forcing", case.forcing))
        if there is None]
    if missing:
        raise DhsvmFileError("the case has no " + " and no ".join(missing)
                             + "; DHSVM needs it")
    grid = case.grid
    if np.float32(grid.dx) != np.float32(grid.dy):
        raise DhsvmFileError(
            f"DHSVM needs square cells (InitConstants.c:485-488); those of "
            f"this case are {grid.dx:g} by {grid.dy:g} m")
    # again, with the classes of the case: a burn makes some of its own
    for name, text in (constant_problems(options.constants)
                       + canopy_problems(case.vegetation.classes,
                                         options.constants)):
        raise DhsvmFileError(f"models.dhsvm.constants.{name}: {text}")
    points = len(case.forcing.points(grid.crs).names)
    files = points + len(options.pixels)
    if files > stations.MAX_STATIONS:
        raise DhsvmFileError(
            f"DHSVM keeps a file open for each of {points:,} stations and "
            f"{len(options.pixels):,} pixels, {files:,} in all; "
            f"{stations.MAX_STATIONS:,} is the most that is written")


def _clock(options):
    """How far the clock of DHSVM is ahead of UTC."""
    return timedelta(hours=options.meridian * HOURS_OF_MERIDIAN)


def _date(moment):
    return f"{moment:%m/%d/%Y-%H:%M}"


def _line(entry):
    """A line of the file. An entry is (key, value, remark), or a line of one
    of the class tables, which gets its unit as the remark. A remark is left
    out where it would make the line too long for DHSVM."""
    if isinstance(entry, str):
        line, key = entry, entry.partition(" = ")[0].rpartition(" ")[0]
        remark = UNITS.get(key, "1")
        remark = "" if remark == "1" else remark
    else:
        key, value, remark = entry
        line = f"{key} = {value}"
        check_lines([line], key, DhsvmFileError)
    whole = f"{line:<{REMARKS - 1}} {COMMENT} {remark}"
    return whole if remark and len(whole.encode()) <= MAX_LINE else line


def _options(case, options):
    given = {
        "Gradient": (GRADIENTS[options.gradient], "of the water in the soil"),
        "Interpolation": (INTERPOLATIONS[case.forcing.interpolation],
                          "between the stations"),
        "Variable Light Transmittance": (
            str(options.variable_light).upper(),
            "light through a canopy by its height and the sun"
            if options.variable_light else "light through a canopy by its "
            "leaf area")}
    return [*OPTIONS, *((key, *item) for key, item in given.items())]


def _area(case, options):
    grid = case.grid
    rows, cols = np.nonzero(case.fields["basin_mask"].values == 1)
    x, y = (float(v.mean()) for v in grid.centres(rows, cols))
    (longitude,), (latitude,) = transform(grid.crs, "EPSG:4326", [x], [y])
    zone = pyproj.CRS.from_wkt(grid.crs.to_wkt()).utm_zone
    return (
        ("Coordinate System", "UTM" if zone else "USER_DEFINED",
         grid.crs.to_string()),
        ("Extreme North", *numbers(grid.north), "m, the edge of the grid"),
        ("Extreme West", *numbers(grid.west), "m, the edge of the grid"),
        ("Center Latitude", f"{latitude:.6f}", "degrees, of the basin"),
        ("Center Longitude", f"{longitude:.6f}", "degrees, of the basin"),
        ("Time Zone Meridian", *numbers(options.meridian),
         f"degrees; {clock_name(_clock(options))}"),
        ("Number of Rows", str(grid.rows), ""),
        ("Number of Columns", str(grid.cols), ""),
        ("Grid Spacing", *numbers(grid.dy), "m"))


def _time(period, clock):
    return (
        ("Time Step", time_step_hours(period.timestep), "hours"),
        ("Model Start", _date(period.start + clock),
         "where the first step begins"),
        ("Model End", _date(period.end + clock - period.timestep),
         "where the last step begins"))


def _constants(options):
    given = [(item.key, *numbers(options.constants[name]),
              ", ".join(text for text in (
                  "" if item.units == "1" else item.units, item.meaning)
                  if text))
             for name, item in CONSTANTS.items()]
    return [*given,
            ("Snow LAI Multiplier", *numbers(SNOW_LAI_MULTIPLIER),
             "DHSVM asks for it and does not use it"),
            ("Outside Basin Value", str(OUTSIDE_BASIN), "in the mask")]


def _output(case, options, period, clock):
    """The section [OUTPUT]."""
    entries = [
        ("Output Directory", f"{OUTPUT}/", ""),
        ("Initial State Directory", f"{STATE}/", ""),
        ("Number of Output Pixels", str(len(options.pixels)), "")]
    for i, pixel in enumerate(options.pixels, start=1):
        x, y = _pixel_centre(case, pixel)
        entries += [(f"Name {i}", pixel.name, f"{OUTPUT}/Pixel.{pixel.name}"),
                    (f"North Coordinate {i}", *numbers(y),
                     "m, the centre of its cell"),
                    (f"East Coordinate {i}", *numbers(x), "")]
    entries.append(("Number of Model States",
                    str(int(options.state_at_end)), ""))
    if options.state_at_end:
        entries.append(("State Date 1", _date(period.end + clock),
                        "the end of the period"))
    entries.append(("Number of Map Variables", str(len(options.maps)), ""))
    for i, item in enumerate(options.maps, start=1):
        variable = MAP_VARIABLES[item.variable]
        entries.append((f"Map Variable {i}", str(variable.number),
                        f"{item.variable}, {variable.units}"))
        layers = layer_count(variable, case.vegetation.classes,
                             len(case.soil.layers))
        if layers:
            if not 1 <= item.layer <= layers:
                raise DhsvmFileError(
                    f"the map of {item.variable} asks for layer {item.layer}"
                    f", and the case has {layers}")
            entries.append((f"Map Layer {i}", str(item.layer),
                            variable.layers))
        entries.append((f"Number of Maps {i}", str(len(item.times)), ""))
        entries += [(f"Map Date {j} {i}", _date(time + clock
                                                - period.timestep),
                     "the values at the end of this step")
                    for j, time in enumerate(item.times, start=1)]
    return [*entries, ("Number of Image Variables", "0", ""),
            ("Number of Graphics", "0", "")]


def _pixel_centre(case, pixel):
    """x and y of the centre of the cell that holds a pixel, which has to be
    one of the basin."""
    grid = case.grid
    row = int(np.floor((grid.north - pixel.y) / grid.dy))
    col = int(np.floor((pixel.x - grid.west) / grid.dx))
    if not (0 <= row < grid.rows and 0 <= col < grid.cols
            and case.fields["basin_mask"].values[row, col] == 1):
        raise DhsvmFileError(
            f"pixel {pixel.name}, x {pixel.x:.1f} y {pixel.y:.1f}, lies "
            "outside the basin, and DHSVM would pass over it "
            "(InitDump.c:560-563)")
    x, y = grid.centres(row, col)
    return float(x), float(y)


def _write_terrain(case, folder):
    """Write the DEM and the mask of the basin."""
    inside = case.fields["basin_mask"].values == 1
    height = case.fields["elevation"].values.astype("<f4")
    empty = ~np.isfinite(height)
    if (empty & inside).any():
        raise DhsvmFileError(f"{int((empty & inside).sum())} cells of the "
                             "basin have no elevation")
    np.where(empty, np.float32(NO_ELEVATION), height).astype("<f4").tofile(
        folder / DEM)
    np.where(inside, 1, OUTSIDE_BASIN).astype("uint8").tofile(folder / MASK)


def at_the_example(case):
    """Whether the middle of the basin lies on the map of PNNL's Chiwawa
    example."""
    code, (west, south, east, north) = CHIWAWA_MAP
    x, y = case.grid.middle(case.fields["basin_mask"].values == 1,
                            CRS.from_epsg(code))
    return west <= x <= east and south <= y <= north


def _constants_note(case, constants):
    """That nobody has calibrated the constants for this basin."""
    there = of_chiwawa(constants)
    return (f"note: DHSVM gets the {len(constants)} numbers of "
            "models.dhsvm.constants for the whole basin, and this package "
            "calibrates none of them. " + (
                f"{len(there)} are those of PNNL's Chiwawa example, "
                + ("on whose map this basin lies" if at_the_example(case)
                   else "another basin") + f": {', '.join(there)}"
                if there else
                "None is that of PNNL's Chiwawa example"))


def _height_notes(case, options):
    """What the reference height means for the wind of the forcing and over
    the trees."""
    key = "models.dhsvm.constants.reference_height"
    height = options.constants["reference_height"]
    measured = case.forcing.settings.get("wind_height_m")
    found = []
    if measured is None:
        found.append(
            f"note: DHSVM takes the wind of the forcing as that {height:g} m "
            f"above ground ({key}). At which height it was measured is not "
            "known; forcing.wind_height_m can say so")
    elif measured != height:
        found.append(
            f"note: the wind was measured {measured:g} m above ground, and "
            f"DHSVM takes it as that {height:g} m above ground ({key}). It is "
            "not converted")
    top, name = tallest(case.vegetation.classes, (plants.OVERSTORY,))
    if height < PROFILE_TOP * float(top):
        found.append(
            f"note: {key}, {height:g} m, lies in the layer just above the "
            f"trees of {name}. DHSVM's profile of the wind is a logarithm "
            f"from {PROFILE_TOP * float(top):.3g} m on, {PROFILE_TOP:g} times "
            "their height (CalcAerodynamic.c:124, 131-137)")
    return found
