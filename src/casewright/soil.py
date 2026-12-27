"""The soil of a standard case: a class for every cell, and the class table.

Where the class of a cell comes from, ``soil.map`` in the configuration:

    uniform   one class for the whole grid
    file      a raster of class numbers on any grid; a cell takes the class
              at its centre

Every layer of a cell has the class of the cell. A class for each layer is
left for later and is refused.

The class table has the values that standard_case.SOIL_VALUES names, each
with its source. They come from three places, the first that has the value:

1. the configuration: ``soil.classes`` for one class, ``soil.every_class``
   for all of them;
2. for the twelve USDA texture classes, the table COSBY below;
3. for the eight values that no texture table gives, PNNL's Chiwawa example
   (EVERY_CLASS below), the same for every class.

Neither 2 nor 3 is calibrated for a basin, and `casewright build` says which
of them a case uses. The flow depends on them: with the sandy loam of 2 in
place of the values of the cases, DHSVM gave 21 to 30% less flow from
November to March on Chiwawa and 11% more on Camp Branch
(docs/audit/soil_2026_12_27.md).

COSBY holds four columns of the table of the Noah land surface model as WRF
distributes it: run/SOILPARM.TBL, section STAS, rows 1 to 12, at e209f84
(v4.8.1).
WRF is in the public domain; its notice is in LICENSES/WRF.txt. The rows are
reported to be the class means of

    Cosby, B.J., Hornberger, G.M., Clapp, R.B., Ginn, T.R. (1984): A
    statistical exploration of the relationships of soil moisture
    characteristics to the physical properties of soils. Water Resources
    Research 20(6), 682-690, doi:10.1029/WR020i006p00682.

They were not compared with the paper here. The paper has no class silt, so
that row stands on WRF's table alone.

Field capacity and wilting point are not columns of that table that mean the
same in DHSVM. They are computed from the retention curve the table belongs
to, water content = porosity x (suction at saturation / suction)^(1/b), at
33 and 1500 kPa. That curve has no residual water content, and neither has
DHSVM's drainage law (UnsaturatedFlow.c:166-174 at e6f333d).

The texture classes are those of the Soil Survey Manual (Soil Science
Division Staff, 2017, USDA Handbook 18, chapter 3, "Texture classes").
"""

import math
import re

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject, transform
from rasterio.windows import Window

from casewright.standard_case import (MAX_SOIL_CLASSES, SOIL_VALUES, Field,
                                      Soil, SoilClass, Source, file_source,
                                      soil_class_problems)

# In the order of WRF's table.
TEXTURES = ("sand", "loamy_sand", "sandy_loam", "silt_loam", "silt", "loam",
            "sandy_clay_loam", "silty_clay_loam", "clay_loam", "sandy_clay",
            "silty_clay", "clay")

# b (BB), porosity (MAXSMC), suction at saturation in m (SATPSI) and
# saturated conductivity in m/s (SATDK).
COSBY = {
    "sand": (2.79, 0.339, 0.069, 4.66e-5),
    "loamy_sand": (4.26, 0.421, 0.036, 1.41e-5),
    "sandy_loam": (4.74, 0.434, 0.141, 5.23e-6),
    "silt_loam": (5.33, 0.476, 0.759, 2.81e-6),
    "silt": (3.86, 0.484, 0.955, 2.18e-6),
    "loam": (5.25, 0.439, 0.355, 3.38e-6),
    "sandy_clay_loam": (6.77, 0.404, 0.135, 4.45e-6),
    "silty_clay_loam": (8.72, 0.464, 0.617, 2.03e-6),
    "clay_loam": (8.17, 0.465, 0.263, 2.45e-6),
    "sandy_clay": (10.73, 0.406, 0.098, 7.22e-6),
    "silty_clay": (10.39, 0.468, 0.324, 1.34e-6),
    "clay": (11.55, 0.468, 0.468, 9.74e-7),
}
WRF_TABLE = "WRF run/SOILPARM.TBL (STAS)"
COSBY_SOURCE = f"Cosby et al. (1984), as in {WRF_TABLE}"
SILT_SOURCE = f"{WRF_TABLE}; Cosby et al. (1984) have no class silt"
UNCALIBRATED = "not calibrated"

# Suction at field capacity and at the wilting point, m of water: 33 and
# 1500 kPa over 1000 kg/m3 x 9.80665 m/s2.
FIELD_CAPACITY_HEAD = 33e3 / (1000 * 9.80665)
WILTING_POINT_HEAD = 1500e3 / (1000 * 9.80665)
PARTICLE_DENSITY = 2650.0   # kg/m3, quartz; for mineral soil

# The values that texture does not give: PNNL's Chiwawa example,
# TestCase/Chiwawa/INPUT.Chiwawa.Baseline at e6f333d. The thermal
# conductivity there has a value for each of three layers.
EVERY_CLASS = {
    "lateral_conductivity": 1.848e-4,
    "exponential_decrease": 2.0,
    "depth_threshold": 0.5,
    "maximum_infiltration": 6.0e-5,
    "capillary_drive": 0.07,
    "surface_albedo": 0.1,
    "thermal_conductivity": (7.114, 6.923, 7.0),
    "thermal_capacity": 1.4e6,
}
EVERY_CLASS_SOURCE = ("PNNL's Chiwawa example (INPUT.Chiwawa.Baseline), the "
                      f"same for every class; {UNCALIBRATED}")
TEXTURE_VALUES = tuple(name for name in SOIL_VALUES
                       if name not in EVERY_CLASS)

SUM_TOLERANCE = 1.0     # percent that sand, silt and clay may miss 100 by
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
# The order in which a cell without a class looks at its neighbours, as
# (row step, column step): north, east, south, west, then the corners.
_NEIGHBOURS = ((-1, 0), (0, 1), (1, 0), (0, -1),
               (-1, 1), (1, 1), (1, -1), (-1, -1))


class SoilError(Exception):
    """The soil of a case cannot be made; the message says why."""


# ----------------------------- texture ---------------------------------
def texture_classes(sand, silt, clay):
    """USDA texture class of sand, silt and clay in percent by weight.

    Returns numbers from 1, the positions in TEXTURES, in the shape of the
    arguments. The three must add up to 100 within SUM_TOLERANCE; they are
    scaled to 100 before the limits are applied. A limit is met as the manual
    words it: "40 percent or more clay" includes 40.
    """
    sand, silt, clay = np.broadcast_arrays(
        *(np.asarray(v, dtype="float64") for v in (sand, silt, clay)))
    total = sand + silt + clay
    wrong = ~(np.isfinite(total) & (sand >= 0) & (silt >= 0) & (clay >= 0)
              & (np.abs(total - 100) <= SUM_TOLERANCE))
    if wrong.any():
        raise ValueError(
            f"{int(wrong.sum())} of {wrong.size} sets of sand, silt and "
            f"clay are not percentages that add up to 100 within "
            f"{SUM_TOLERANCE:g}"
            + (f"; the sums run from {np.nanmin(total):g} to "
               f"{np.nanmax(total):g}" if np.isfinite(total).any() else ""))
    sand, silt, clay = (np.where(total == 100, v, 100 * v / total)
                        for v in (sand, silt, clay))
    rules = {
        "sand": silt + 1.5 * clay < 15,
        "loamy_sand": (silt + 1.5 * clay >= 15) & (silt + 2 * clay < 30),
        "sandy_loam": ((clay >= 7) & (clay < 20) & (sand > 52)
                       & (silt + 2 * clay >= 30))
        | ((clay < 7) & (silt < 50) & (silt + 2 * clay >= 30)),
        "loam": (clay >= 7) & (clay < 27) & (silt >= 28) & (silt < 50)
        & (sand <= 52),
        "silt_loam": ((silt >= 50) & (clay >= 12) & (clay < 27))
        | ((silt >= 50) & (silt < 80) & (clay < 12)),
        "silt": (silt >= 80) & (clay < 12),
        "sandy_clay_loam": (clay >= 20) & (clay < 35) & (silt < 28)
        & (sand > 45),
        "clay_loam": (clay >= 27) & (clay < 40) & (sand > 20) & (sand <= 45),
        "silty_clay_loam": (clay >= 27) & (clay < 40) & (sand <= 20),
        "sandy_clay": (clay >= 35) & (sand > 45),
        "silty_clay": (clay >= 40) & (silt >= 40),
        "clay": (clay >= 40) & (sand <= 45) & (silt < 40),
    }
    found = np.zeros(total.shape, dtype="uint8")
    claimed = np.zeros(total.shape, dtype="uint8")
    for number, name in enumerate(TEXTURES, start=1):
        found[rules[name]] = number
        claimed += rules[name]
    if (claimed != 1).any():    # the rules leave no gap and do not overlap
        raise AssertionError("the texture rules do not give one class to "
                             f"{int((claimed != 1).sum())} sets")
    return found


def texture_class(sand, silt, clay):
    """The name of the texture class of one set of percentages."""
    return TEXTURES[int(texture_classes(sand, silt, clay)) - 1]


# ----------------------------- the table -------------------------------
def texture_values(name):
    """Values and sources of a texture class, one number for each value."""
    b, porosity, suction, conductivity = COSBY[name]
    table = SILT_SOURCE if name == "silt" else COSBY_SOURCE

    def content(head):
        return round(porosity * (suction / head) ** (1 / b), 3)
    curve = (f"porosity x (SATPSI / {{:.5g}} m)^(1/BB), the water content "
             f"at {{}} kPa, from {table}")
    values = {
        "porosity": porosity,
        "pore_size_distribution": round(1 / b, 4),
        "bubbling_pressure": suction,
        "field_capacity": content(FIELD_CAPACITY_HEAD),
        "wilting_point": content(WILTING_POINT_HEAD),
        "bulk_density": float(round(PARTICLE_DENSITY * (1 - porosity))),
        "vertical_conductivity": conductivity,
    }
    sources = {
        "porosity": f"MAXSMC, {table}",
        "pore_size_distribution": f"1 / BB, {table}",
        "bubbling_pressure": f"SATPSI, {table}",
        "field_capacity": curve.format(FIELD_CAPACITY_HEAD, 33),
        "wilting_point": curve.format(WILTING_POINT_HEAD, 1500),
        "bulk_density": f"{PARTICLE_DENSITY:g} kg m-3 x (1 - porosity), for "
                        "mineral soil",
        "vertical_conductivity": f"SATDK, {table}",
    }
    return values, {k: f"{v}; {UNCALIBRATED}" for k, v in sources.items()}


def build_classes(names, layers, every_class=None, classes=None,
                  prefix="soil"):
    """Make the classes ``names`` for ``layers`` soil layers.

    ``names`` maps the name of each class to the key of the configuration
    that asked for it. ``every_class`` holds values of the configuration for
    all classes, ``classes`` those for single classes, by name; both may
    carry the text ``source``. Returns (classes, problems); a problem is
    (key, text), and with a problem there are no classes.
    """
    problems = []
    given_all = _given(every_class, f"{prefix}.every_class", layers,
                       problems)
    classes = classes if isinstance(classes, dict) else {}
    for name in classes:
        if name not in names:
            problems.append((
                f"{prefix}.classes.{name}", "is not a class of this case, "
                "which has " + ", ".join(names)))
    made = []
    for name, asked in names.items():
        if not isinstance(name, str) or not _NAME.fullmatch(name):
            problems.append((asked, 'a class name may hold only letters, '
                             f'digits, "-" and "_"; got {name!r}'))
            continue
        key = f"{prefix}.classes.{name}"
        own = _given(classes.get(name), key, layers, problems)
        if name in COSBY:
            values, sources = texture_values(name)
        elif name in classes:
            values, sources = {}, {}
        else:
            problems.append((asked, f"{name!r} is not a texture class ("
                             + ", ".join(TEXTURES) + f") and has no values "
                             f"under {prefix}.classes"))
            continue
        for value, number in EVERY_CLASS.items():
            if value in given_all[0] or value in own[0]:
                continue
            if isinstance(number, tuple) and len(number) != layers:
                problems.append((
                    f"{prefix}.every_class.{value}", "is missing: the "
                    f"default has a value for each of {len(number)} layers, "
                    f"and this case has {layers}"))
                continue
            values[value] = number
            sources[value] = EVERY_CLASS_SOURCE
        for part in (given_all, own):
            values.update(part[0])
            sources.update(part[1])
        missing = [v for v in SOIL_VALUES if v not in values]
        if any(v in TEXTURE_VALUES for v in missing):
            problems.append((key, "is not a texture class and needs every "
                             "value that texture gives; " + ", ".join(
                                 v for v in missing if v in TEXTURE_VALUES)
                             + " are missing"))
        if missing:     # of the others, as reported above
            continue
        item = SoilClass(name, {
            v: [values[v]] * layers if SOIL_VALUES[v][1] and not isinstance(
                values[v], (list, tuple)) else values[v]
            for v in SOIL_VALUES}, sources)
        found = soil_class_problems(item, layers)
        problems += [(f"{key}.{value}", text) for value, text in found]
        if not found:
            made.append(item)
    if len(names) > MAX_SOIL_CLASSES:
        problems.append((prefix, f"{len(names)} classes; there may be "
                                 f"{MAX_SOIL_CLASSES}"))
    return (() if problems else tuple(made)), list(dict.fromkeys(problems))


def _given(section, key, layers, problems):
    """Values and sources that a part of the configuration gives."""
    values, sources = {}, {}
    if section is None:
        return values, sources
    if not isinstance(section, dict):
        problems.append((key, "must be a mapping of values"))
        return values, sources
    source = section.get("source", "configuration")
    if not isinstance(source, str) or not source.strip():
        problems.append((f"{key}.source", f"must be text, got {source!r}"))
        source = "configuration"
    for name, value in section.items():
        if name == "source":
            continue
        if name not in SOIL_VALUES:
            problems.append((f"{key}.{name}", "unknown key; expected one of "
                             + ", ".join(SOIL_VALUES) + ", source"))
            continue
        layered = SOIL_VALUES[name][1]
        numbers = value if isinstance(value, list) else [value]
        if not numbers or not all(_is_number(v) for v in numbers):
            problems.append((f"{key}.{name}", "must be a number"
                             + (", or a list with a number for each layer"
                                if layered else "") + f"; got {value!r}"))
        elif isinstance(value, list) and not layered:
            problems.append((f"{key}.{name}", "is one number for the whole "
                             f"soil, not a list; got {value!r}"))
        elif isinstance(value, list) and len(value) != layers:
            problems.append((f"{key}.{name}", f"has {len(value)} values for "
                             f"{layers} layers"))
        else:
            values[name] = value
            sources[name] = source
    return values, sources


def _is_number(value):
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(value))


def uncalibrated(classes):
    """The values of each class that come from a table, {class: [names]}."""
    return {item.name: found for item in classes
            if (found := [name for name in SOIL_VALUES
                          if item.sources[name].endswith(UNCALIBRATED)])}


def uncalibrated_notes(classes):
    """A line for each class that says which of its values are defaults."""
    notes = []
    for name, values in uncalibrated(classes).items():
        others = [value for value in SOIL_VALUES if value not in values]
        if not others:
            said = f"all {len(values)} values are defaults"
        elif len(others) < len(values):
            said = "all values but " + ", ".join(others) + " are defaults"
        elif len(values) == 1:
            said = f"{values[0]} is a default"
        else:
            said = ", ".join(values) + " are defaults"
        notes.append(f"note: soil class {name}: {said} of the package, not "
                     "calibrated for this basin")
    return notes


# ----------------------------- the map ---------------------------------
def read_numbers(path, grid, error=SoilError, one_band="A class for each "
                 "layer is not supported yet; give a raster with one band"):
    """The numbers of a raster at the cell centres of ``grid``; NaN where it
    has none. A raster that cannot be used raises ``error``."""
    with rasterio.open(path) as src:
        if src.crs is None:
            raise error(f"{path}: names no coordinate system")
        if src.count != 1:
            raise error(f"{path}: holds {src.count} bands. {one_band}")
        return on_grid(src, grid, Resampling.nearest)


def on_grid(src, grid, resampling):
    """The numbers of an open raster on ``grid``; NaN where it has none.

    Only the part of the raster under the grid is read, and two cells around
    it. A file may hold a whole country, which would not fit in memory.
    """
    out = np.full(grid.shape, np.nan)
    # the corners of the cells along the edge of the grid, as rows and
    # columns of the raster
    x = grid.west + grid.dx * np.arange(grid.cols + 1)
    y = grid.north - grid.dy * np.arange(grid.rows + 1)
    x, y = map(np.array, transform(
        grid.crs, src.crs, np.r_[x, x, 0 * y + x[0], 0 * y + x[-1]],
        np.r_[0 * x + y[0], 0 * x + y[-1], y, y]))
    to = ~src.transform
    edge = np.array([to.d * x + to.e * y + to.f, to.a * x + to.b * y + to.c])
    first, last = np.zeros(2, dtype=int), np.array(src.shape)
    if np.isfinite(edge).all():     # else the whole raster, to be safe
        first, last = (np.clip(limit, 0, src.shape).astype(int) for limit in (
            np.floor(edge.min(axis=1)) - 2, np.ceil(edge.max(axis=1)) + 2))
    if (first >= last).any():
        return out
    window = Window.from_slices(*zip(first.tolist(), last.tolist()))
    values = src.read(1, window=window, masked=True).astype(
        "float64").filled(np.nan)
    values[~np.isfinite(values)] = np.nan
    reproject(values, out, src_transform=src.window_transform(window),
              src_crs=src.crs, src_nodata=np.nan,
              dst_transform=grid.transform, dst_crs=grid.crs,
              dst_nodata=np.nan, resampling=resampling)
    return out


def nearest_with_a_value(has):
    """For every cell, the place of the nearest cell where ``has`` is true,
    as a position in the flattened grid; None if there is no such cell.

    Near is counted in steps to any of the eight neighbours: the cells next
    to a value are served first, then the cells next to those. Where several
    neighbours have a value, the first of north, east, south, west and then
    the four corners gives its own.
    """
    has = np.asarray(has, dtype=bool)
    if not has.any():
        return None
    rows, cols = has.shape
    place = np.where(has, np.arange(has.size).reshape(has.shape), -1)
    while (place < 0).any():
        known = np.pad(place, 1, constant_values=-1)
        for row, col in _NEIGHBOURS:
            near = known[1 + row:1 + row + rows, 1 + col:1 + col + cols]
            take = (place < 0) & (near >= 0)
            place[take] = near[take]
    return place


def fill_from_nearest(classes, error=SoilError, what="soil"):
    """Give every cell with class 0 the class of the nearest cell that has
    one; see nearest_with_a_value for what is near."""
    classes = np.asarray(classes)
    place = nearest_with_a_value(classes != 0)
    if place is None:
        raise error(f"no cell has a {what} class")
    return classes.ravel()[place]


def add_soil(case, options):
    """Give ``case`` its soil from the checked options of the configuration
    (config.SoilOptions); return notes for the user."""
    mask = case.fields["basin_mask"].values == 1
    names = [item.name for item in options.classes]
    filled = (0, 0)
    if options.map == "uniform":
        classes = np.ones(case.grid.shape, dtype="uint8")
        case.sources["soil"] = Source(
            "the configuration: one class for the whole grid", "", "")
        method = f"{names[0]} in every cell"
        notes = [f"soil: {method}"]
    else:
        classes, filled = classes_from_file(options, case.grid, mask)
        case.sources["soil"] = file_source(options.path, options.described)
        method = ("the class at the centre of each cell; cells without one "
                  "take that of the nearest cell that has one")
        share = np.bincount(classes[mask], minlength=len(names) + 1)[1:]
        notes = [f"soil: {len(names)} classes from {options.path.name}; of "
                 "the basin " + ", ".join(
                     f"{name} {count / mask.sum():.1%}" for count, name
                     in sorted(zip(share, names), reverse=True) if count)]
        if any(filled):
            notes.append(
                f"note: {filled[0]} cells outside the basin and {filled[1]} "
                "inside it have no class in the file and took the class of "
                "the nearest cell that has one")
    case.fields["soil_class"] = Field(classes, ("soil",), method)
    case.soil = Soil(options.layers, options.classes, filled)
    notes[0] += "; layers " + ", ".join(f"{v:g}" for v in options.layers) \
        + " m"
    notes += uncalibrated_notes(options.classes)
    return notes


def classes_from_file(options, grid, mask, error=SoilError, section="soil",
                      **reading):
    """The class of every cell from the raster of class numbers that the
    options of ``section`` name, and how many cells had none: outside the
    basin, and inside it. ``reading`` goes to read_numbers."""
    numbers = read_numbers(options.path, grid, error, **reading)
    has = np.isfinite(numbers)
    if not has.any():
        raise error(f"{options.path}: no cell of the grid has a class; "
                    "does the raster cover the basin?")
    unknown = sorted(set(np.unique(numbers[has]).tolist())
                     - set(options.numbers))
    if unknown:
        raise error(
            f"{options.path}: {section}.numbers does not say what "
            + ", ".join(f"{v:g}" for v in unknown[:10])
            + (" and others" if len(unknown) > 10 else "")
            + f" mean; {int(np.isin(numbers, unknown).sum())} cells of the "
            "grid hold them. Is the value for missing data declared in the "
            "file?")
    classes = np.zeros(grid.shape, dtype="uint8")
    for number, index in options.numbers.items():
        classes[numbers == number] = index
    filled = (int((~has & ~mask).sum()), int((~has & mask).sum()))
    if filled[1] and options.missing_in_basin == "stop":
        raise error(
            f"{options.path}: {filled[1]} cells of the basin, "
            f"{filled[1] / mask.sum():.1%} of it, have no class. Set "
            f"{section}.missing_in_basin to nearest to give them the class "
            "of the nearest cell that has one")
    return fill_from_nearest(classes, error, section), filled
