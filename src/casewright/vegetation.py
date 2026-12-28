"""The vegetation of a standard case: a class for every cell, the class
table, and burn severity laid over the classes.

Where the class of a cell comes from, ``vegetation.map`` in the
configuration:

    uniform   one class for the whole grid
    file      a raster of class numbers on any grid; a cell takes the class
              at its centre
    nlcd      Annual NLCD of the U.S. Geological Survey for a year, which is
              fetched (nlcd.py); a cell takes the class at its centre

A class has an overstory, an understory, both or neither; ``canopy`` in its
entry under ``vegetation.classes`` says which. A layer it has needs the
values that standard_case.layer_values names, each with its source. They
come from three places, the first that has the value:

1. the configuration: ``vegetation.classes`` for one class,
   ``vegetation.every_class`` for all of them;
2. for the classes of Annual NLCD the table of nlcd.py, which also says
   which canopy layers a class has;
3. for the values that say how a canopy passes light, wind and snow and how
   its stomata close, PNNL's Chiwawa example (EVERY_CLASS below), the same
   for every class.

For a class of any other map, what says which vegetation it is has no
default: how much of the cell the overstory covers, how tall a layer is and
how much of an overstory is trunk, the leaf area and the albedo through the
year, the least resistance of the stomata, and where the roots are.

The values of 2 and 3 are not calibrated for a basin, and `casewright build`
says which of them a case uses.

Burn severity, ``vegetation.burn``: a raster of a burn severity index on any
grid, and burn classes, each with the severity from which it holds and what
it changes in a vegetation class. A cell of the basin takes the mean of the
raster over its area (mean_burn_severity) and with it a burn class, or none
below the lowest. A vegetation class that a burn class falls on gives a new
class, named after both, with the changes of the burn class laid over its
values. The package has no burn classes of its own: the limits depend on the
index and on the sensor, and what a burn leaves of a canopy on the stand.
The same change serves every vegetation class a burn class falls on. Where
only some of these have the canopy layer that it changes, the others keep
what they have, and a note names them; where none has it, that is an error.

The classes are those the earlier scripts of this repository made for Camp
Branch (qgis_CA/rdnbr_to_veg_bs.py, make_2class_veg_map.py and
make_4class_veg_map.py), with one difference: a mean that is exactly a limit
belongs to the class above it in every case; rdnbr_to_veg_bs.py kept a mean
of exactly 541 in the class below.
"""

import math
import re
from dataclasses import dataclass, replace

import numpy as np
import rasterio
from rasterio.warp import Resampling

from casewright import nlcd
from casewright.soil import (basin_shares, classes_from_file, count_of,
                             on_grid, percent)
from casewright.standard_case import (CANOPY_LAYERS, MAX_VEGETATION_CLASSES,
                                      MONTHLY, MONTHS, ONE,
                                      OVERSTORY_VALUES, ROOTS, Burn, Field,
                                      Source, Vegetation, VegetationClass,
                                      file_source, layer_values, outside,
                                      vegetation_class_problems)

# The values that have a default: PNNL's Chiwawa example,
# TestCase/Chiwawa/INPUT.Chiwawa.Baseline at e6f333d, where the class has
# both layers. A monthly value there is the same in every month.
EVERY_CLASS = {
    "overstory": {
        "wind_attenuation": 2.0,
        "radiation_attenuation": 1.5,
        "diffuse_transmittance": 0.2,
        "light_extinction": 0.065,
        "canopy_view_adjustment": 1.0,
        "snow_interception_capacity": 0.02,
        "mass_release_drip_ratio": 0.4,
        "snow_interception_efficiency": 0.6,
        "maximum_resistance": 5000.0,
        "moisture_threshold": 0.3,
        "vapour_pressure_deficit": 4000.0,
        "rpc": 10.0,
    },
    "understory": {
        "maximum_resistance": 3000.0,
        "moisture_threshold": 0.1,
        "vapour_pressure_deficit": 4000.0,
        "rpc": 10.0,
    },
}
UNCALIBRATED = "not calibrated"
EVERY_CLASS_SOURCE = ("PNNL's Chiwawa example (INPUT.Chiwawa.Baseline), the "
                      f"same for every class; {UNCALIBRATED}")
CONFIGURATION = "configuration"

_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
_LAYERS = " and ".join(CANOPY_LAYERS)


class VegetationError(Exception):
    """The vegetation of a case cannot be made; the message says why."""


# ----------------------------- the table -------------------------------
def build_classes(names, soil_layers, every_class=None, classes=None,
                  prefix="vegetation", table=None):
    """Make the classes ``names`` for a soil of ``soil_layers`` layers.

    ``names`` maps the name of each class to the key of the configuration
    that asked for it. ``classes`` holds the entry of each class, by name:
    ``canopy``, the values of each layer it has, and the text ``source``.
    ``every_class`` holds values of the layers for all classes. ``table`` has
    what the package gives for a class, as {canopy layer: {value: (number or
    numbers, source)}}: its canopy is that of the class unless the entry
    names another, and its values count where the configuration has none.
    Returns (classes, problems); a problem is (key, text), and with a problem
    there are no classes.
    """
    problems = []
    for_all = _for_all(every_class, f"{prefix}.every_class", soil_layers,
                       problems)
    if classes is not None and not isinstance(classes, dict):
        problems.append((f"{prefix}.classes", "must be a mapping of class "
                         f"names to their values; got {classes!r}"))
        return (), problems
    classes, table = classes or {}, table or {}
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
        if name not in classes and name not in table:
            problems.append((asked, f"{name!r} has no values under "
                             f"{prefix}.classes: every class needs its "
                             "canopy and the values of its layers there"))
            continue
        before = len(problems)
        item = _class(name, classes.get(name, {}), key, soil_layers, for_all,
                      table.get(name), problems)
        if len(problems) == before:
            made.append(item)
    if len(names) > MAX_VEGETATION_CLASSES:
        problems.append((prefix, f"{len(names)} classes; there may be "
                                 f"{MAX_VEGETATION_CLASSES}"))
    return (() if problems else tuple(made)), list(dict.fromkeys(problems))


def _class(name, section, key, soil_layers, for_all, table, problems):
    """One class from its entry in the configuration and from what the
    package has for it, or None; None with a problem."""
    if not isinstance(section, dict):
        problems.append((key, "must be a mapping with canopy and the values "
                         f"of its layers; got {section!r}"))
        return None
    known = ("source", "canopy", *CANOPY_LAYERS)
    for entry in section:
        if entry not in known:
            problems.append((f"{key}.{entry}", "unknown key; expected one "
                             "of " + ", ".join(known)))
    source = _source(section, key, problems, CONFIGURATION)
    if table is not None and "canopy" not in section:
        canopy = tuple(table)
    else:
        canopy = _canopy(section.get("canopy"), f"{key}.canopy", problems,
                         "is missing: name the canopy layers the class has, "
                         f"of {_LAYERS}; [] for a class without canopy")
    if canopy is None:
        return None
    values, sources = {}, {}
    for layer in CANOPY_LAYERS:
        if layer not in canopy:
            if layer in section:
                problems.append((f"{key}.{layer}", "has values, and " + (
                    "the canopy of the class is " + " and ".join(canopy)
                    if canopy else "the class has no canopy")))
            continue
        own = _given(section.get(layer), f"{key}.{layer}", layer,
                     soil_layers, problems, source)
        found, origin = {}, {}
        for value, number in EVERY_CLASS[layer].items():
            found[value] = ([number] * MONTHS if layer_values(layer)[
                value][1] == MONTHLY else number)
            origin[value] = EVERY_CLASS_SOURCE
        for value, (number, text) in (table or {}).get(layer, {}).items():
            found[value], origin[value] = number, text
        for part in (for_all[layer], own):
            found.update(part[0])
            origin.update(part[1])
        refused = for_all[layer][2] | own[2]
        missing = [value for value in layer_values(layer)
                   if value not in found and value not in refused]
        if missing:
            problems.append((f"{key}.{layer}", ", ".join(missing) + (
                " is missing; it has" if len(missing) == 1
                else " are missing; they have") + " no default"))
        elif not refused:
            values[layer] = {v: found[v] for v in layer_values(layer)}
            sources[layer] = {v: origin[v] for v in layer_values(layer)}
    if set(values) != set(canopy):
        return None
    item = VegetationClass(name, canopy, values, sources)
    problems += [(f"{key}.{place}", text) for place, text
                 in vegetation_class_problems(item, soil_layers)]
    return item


def _for_all(section, key, soil_layers, problems):
    """What ``every_class`` gives for each layer: values, sources, and the
    names of the values that were refused."""
    found = {layer: ({}, {}, set()) for layer in CANOPY_LAYERS}
    if section is None:
        return found
    if not isinstance(section, dict):
        problems.append((key, f"must be a mapping with {_LAYERS}, the values "
                         f"of each for all classes; got {section!r}"))
        return found
    known = ("source", *CANOPY_LAYERS)
    for entry in section:
        if entry not in known:
            problems.append((f"{key}.{entry}", "unknown key; expected one "
                             "of " + ", ".join(known)))
    source = _source(section, key, problems, CONFIGURATION)
    for layer in CANOPY_LAYERS:
        found[layer] = _given(section.get(layer), f"{key}.{layer}", layer,
                              soil_layers, problems, source)
    return found


def _source(section, key, problems, default):
    source = section.get("source", default)
    if not isinstance(source, str) or not source.strip():
        problems.append((f"{key}.source", f"must be text, got {source!r}"))
        return default
    return source


def _canopy(given, key, problems, missing):
    """The canopy layers that a list of the configuration names, the upper
    one first; None with a problem."""
    if given is None:
        problems.append((key, missing))
        return None
    if not isinstance(given, list) or len(set(map(str, given))) != len(
            given) or any(layer not in CANOPY_LAYERS for layer in given):
        problems.append((key, f"must be a list of {_LAYERS}, each at most "
                         f"once; got {given!r}"))
        return None
    return tuple(layer for layer in CANOPY_LAYERS if layer in given)


def _given(section, key, layer, soil_layers, problems, source):
    """The values of one canopy layer that a part of the configuration
    gives: (values, sources, names of the values that were refused). A
    monthly value comes back as twelve numbers."""
    values, sources, refused = {}, {}, set()
    if section is None:
        return values, sources, refused
    known = layer_values(layer)
    if not isinstance(section, dict):
        problems.append((key, "must be a mapping of values"))
        return values, sources, set(known)
    source = _source(section, key, problems, source)
    for name, value in section.items():
        if name == "source":
            continue
        if name not in known:
            problems.append((f"{key}.{name}", (
                f"only an overstory has this value; the {layer} covers the "
                "whole cell" if name == "cover" else "only an overstory has "
                "this value") if name in OVERSTORY_VALUES else
                "unknown key; expected one of " + ", ".join(known)
                + ", source"))
            continue
        units, shape, low, high = known[name]
        numbers = value if isinstance(value, list) else [value]
        said = None
        if shape == ROOTS and (not isinstance(value, list)
                               or len(value) != soil_layers):
            said = ("must be a list with the share of the roots in each of "
                    f"the {soil_layers} soil layers, from the surface down; "
                    f"got {value!r}")
        elif not numbers or not all(_is_number(v) for v in numbers):
            said = "must be a number" + (
                ", or a list with a number for each month" if shape
                == MONTHLY else "") + f"; got {value!r}"
        elif shape == ONE and isinstance(value, list):
            said = f"is one number, not a list; got {value!r}"
        elif shape == MONTHLY and len(numbers) not in (1, MONTHS):
            said = (f"has {len(numbers)} values; give one number for all "
                    "months, or twelve from January on")
        else:
            wrong = [v for v in numbers if not low <= v <= high]
            if wrong:
                said = outside(wrong[0], units, low, high)
        if said:
            problems.append((f"{key}.{name}", said))
            refused.add(name)
            continue
        if shape == MONTHLY:
            value = [float(v) for v in numbers] * (MONTHS // len(numbers))
        values[name] = value
        sources[name] = source
    return values, sources, refused


def _is_number(value):
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(value))


def uncalibrated(classes):
    """The values of each class that are defaults of the package:
    {class: {layer: [names]}}."""
    found = {}
    for item in classes:
        layers = {
            layer: names for layer in item.canopy
            if (names := [name for name, text in item.sources[layer].items()
                          if text.endswith(UNCALIBRATED)])}
        if layers:
            found[item.name] = layers
    return found


def uncalibrated_notes(classes):
    """Lines that say which values of the classes are defaults: one for all
    classes that have no other value, and one for each of the others."""
    whole, notes = [], []
    for name, layers in uncalibrated(classes).items():
        item, = (item for item in classes if item.name == name)
        if all(len(layers.get(layer, ())) == len(item.values[layer])
               for layer in item.canopy):
            whole.append(name)
            continue
        notes.append(f"note: vegetation class {name}: defaults of the "
                     "package, not calibrated for this basin: " + "; ".join(
                         f"{layer} " + ", ".join(names)
                         for layer, names in layers.items()))
    if whole:
        notes.insert(0, "note: vegetation class" + (
            "es " if len(whole) > 1 else " ") + ", ".join(whole)
            + ": every value is a default of the package, not calibrated for "
            "this basin")
    return notes


# ----------------------------- burn classes ----------------------------
@dataclass(frozen=True)
class BurnClass:
    """A class of burn severity, and what it changes in a vegetation class
    it falls on."""

    name: str
    lowest: float       # the burn severity from which the class holds
    without: tuple      # the canopy layers it takes away
    values: dict        # {layer: {value: number or numbers}} it replaces
    sources: dict       # {layer: {value: text}}

    def described(self):
        """What the configuration gave, as it goes into the manifest."""
        return {"name": self.name, "from": self.lowest,
                "without": list(self.without), "values": self.values,
                "sources": self.sources}


def burn_classes_from(section, soil_layers,
                      prefix="vegetation.burn.classes"):
    """The burn classes of the configuration, the least severe first, and
    what is wrong with the section as (key, text)."""
    problems, made = [], []
    if not isinstance(section, dict) or not section:
        return (), [(prefix, "must name the burn classes and what each "
                     "changes, such as {high: {from: 541, change: {without: "
                     f"[understory]}}}}}}; got {section!r}")]
    for name, item in section.items():
        key = f"{prefix}.{name}"
        if not isinstance(name, str) or not _NAME.fullmatch(name):
            problems.append((key, 'a class name may hold only letters, '
                             f'digits, "-" and "_"; got {name!r}'))
            continue
        if not isinstance(item, dict):
            problems.append((key, "must be a mapping with from and change; "
                             f"got {item!r}"))
            continue
        before = len(problems)
        for entry in item:
            if entry not in ("from", "change"):
                problems.append((f"{key}.{entry}", "unknown key; expected "
                                 "one of from, change"))
        lowest = item.get("from")
        if lowest is None:
            problems.append((f"{key}.from", "is missing"))
        elif not _is_number(lowest):
            problems.append((f"{key}.from", "must be a number: the burn "
                             "severity from which the class holds; got "
                             f"{lowest!r}"))
        change = _change(item.get("change"), f"{key}.change", soil_layers,
                         problems)
        if len(problems) == before:
            made.append(BurnClass(name, float(lowest), *change))
    made.sort(key=lambda item: item.lowest)
    for lower, upper in zip(made, made[1:]):
        if lower.lowest == upper.lowest:
            problems.append((prefix, f"{lower.name} and {upper.name} both "
                             "start at a burn severity of "
                             f"{lower.lowest:g}"))
    return (() if problems else tuple(made)), problems


def _change(section, key, soil_layers, problems):
    """What a burn class changes: (layers taken away, values, sources)."""
    if not isinstance(section, dict) or not section:
        problems.append((key, "is missing: say what the class changes, "
                         "with without: [layers] and the values of "
                         f"{_LAYERS} that it replaces"))
        return (), {}, {}
    known = ("source", "without", *CANOPY_LAYERS)
    for entry in section:
        if entry not in known:
            problems.append((f"{key}.{entry}", "unknown key; expected one "
                             "of " + ", ".join(known)))
    source = _source(section, key, problems, CONFIGURATION)
    without = _canopy(section.get("without", []), f"{key}.without",
                      problems, "") or ()
    values, sources = {}, {}
    for layer in CANOPY_LAYERS:
        if layer not in section:
            continue
        if layer in without:
            problems.append((f"{key}.{layer}", f"gives values for the "
                             f"{layer}, which the class takes away"))
            continue
        found, origin, refused = _given(section[layer], f"{key}.{layer}",
                                        layer, soil_layers, problems, source)
        if not found and not refused:
            problems.append((f"{key}.{layer}", "names no value"))
        values[layer], sources[layer] = found, origin
    if not without and not any(layer in section for layer in CANOPY_LAYERS):
        problems.append((key, "changes nothing: give without: [layers] or "
                         f"values of {_LAYERS}"))
    return without, values, sources


def burned(base, burn, soil_layers):
    """The vegetation class ``base`` after the burn class ``burn``, and what
    is wrong with it as a list of texts."""
    canopy = tuple(layer for layer in base.canopy
                   if layer not in burn.without)
    problems = [f"has no {layer} to change" for layer in burn.values
                if layer not in base.canopy]
    values, sources = {}, {}
    for layer in canopy:
        values[layer] = {**base.values[layer], **burn.values.get(layer, {})}
        sources[layer] = {**base.sources[layer], **{
            name: f"burn class {burn.name}: {text}"
            for name, text in burn.sources.get(layer, {}).items()}}
    item = VegetationClass(f"{base.name}_{burn.name}", canopy, values,
                           sources)
    if not problems:
        problems = [f"{place}: {text}" for place, text
                    in vegetation_class_problems(item, soil_layers)]
    return item, problems


def burned_name_problems(names, burn_classes):
    """Names that a class would get after a burn and that a class of the map
    has already, as texts."""
    return [f"{base}_{burn.name} is a class of the map, and the name of "
            f"{base} after the burn class {burn.name}"
            for burn in burn_classes for base in names
            if f"{base}_{burn.name}" in names]


def mean_burn_severity(path, grid):
    """The mean of a burn severity raster over each cell of ``grid``; NaN
    where the raster has no value under the cell.

    The mean is taken over the raster cells under a grid cell that have a
    value, each with the area it shares with the cell as its weight (GDAL's
    resampling "average"). A grid cell that the raster covers in part takes
    the mean of that part.
    """
    with rasterio.open(path) as src:
        if src.crs is None:
            raise VegetationError(f"{path}: names no coordinate system")
        if src.count != 1:
            raise VegetationError(f"{path}: holds {src.count} bands; burn "
                                  "severity is one band")
        return on_grid(src, grid, Resampling.average)


# ----------------------------- the map ---------------------------------
def add_vegetation(case, options, period=None, cache=None):
    """Give ``case`` its vegetation from the checked options of the
    configuration (config.VegetationOptions); return notes for the user.
    With the ``period`` of the configuration, a map of a later day than its
    start gets a note. ``cache`` is the folder that keeps what is fetched."""
    if case.soil is None:
        raise VegetationError("the vegetation needs the soil of the case: "
                              "the roots of a class are given for each soil "
                              "layer")
    layers = len(case.soil.layers)
    for item in options.classes:
        for layer in item.canopy:
            made_for = len(item.values[layer]["root_fraction"])
            if made_for != layers:
                raise VegetationError(
                    f"the vegetation classes were made for {made_for} soil "
                    f"layers, and the case has {layers}")
    mask = case.fields["basin_mask"].values == 1
    filled = (0, 0)
    if options.map == "uniform":
        classes = np.ones(case.grid.shape, dtype="uint8")
        source = Source("the configuration: one class for the whole grid",
                        "", "")
        method = f"{options.classes[0].name} in every cell"
        notes = [f"vegetation: {method}"]
    else:
        if options.map == "nlcd":
            found = nlcd.land_cover(case.grid, options.year, cache)
            source, name = found.source, "Annual NLCD"
            described = (f"{name}, the land cover of {options.year}, fetched "
                         f"on {source.retrieved} and kept in {cache}")
            options = replace(options, path=found.path, numbers={
                number: i for i, number in enumerate(nlcd.CLASSES, start=1)})
        else:
            source = file_source(options.path, options.described)
            name, described = "the file", options.path.name
        classes, filled = classes_from_file(
            options, case.grid, mask, VegetationError, "vegetation",
            one_band="A map of vegetation classes has one band")
        if options.map == "nlcd":
            classes, options = _those_that_occur(classes, options)
        method = ("the class at the centre of each cell; cells without one "
                  "take that of the nearest cell that has one")
        notes = [f"vegetation: {count_of(options.classes)} from {described}; "
                 + basin_shares(classes, mask, options.classes)]
        if any(filled):
            notes.append(
                f"note: {filled[0]} cells outside the basin and {filled[1]} "
                f"inside it have no vegetation class in {name} and took the "
                "class of the nearest cell that has one")
        if options.map == "nlcd":
            notes += _land_cover_notes(classes, mask, options)
    if options.map != "nlcd":
        notes[0] += f"; the map of {options.date}"
    computed = [options.classes[i - 1] for i in np.unique(classes[mask])]
    table, record, sources, origin = options.classes, None, {}, ("vegetation",)
    if options.burn is not None:
        classes, table, record, said = _lay_burn(options, classes, mask,
                                                 case.grid, layers)
        sources["burn"] = file_source(options.burn.path,
                                      options.burn.described)
        origin += ("burn",)
        method += ("; in the basin, the burn class of the mean burn "
                   "severity over the cell on top")
        notes += said
    # nothing of the case is touched before all of it can be made
    case.sources["vegetation"] = source
    case.sources.update(sources)
    case.fields["vegetation_class"] = Field(classes, origin, method)
    case.vegetation = Vegetation(options.date, table, filled, record)
    notes += uncalibrated_notes(computed) + _threshold_notes(case, mask)
    if period is not None and options.date > f"{period.start:%Y-%m-%d}":
        notes.append(f"note: the vegetation map is of {options.date}, after "
                     "the start of the period; the whole period runs with "
                     "it")
    return notes


def _those_that_occur(classes, options):
    """The map ``classes`` and the options without the classes that no cell
    of the grid has."""
    there = np.unique(classes)
    return (np.searchsorted(there, classes) + 1).astype("uint8"), replace(
        options, classes=tuple(options.classes[i - 1] for i in there))


def _land_cover_notes(numbers, mask, options):
    """What the user should know about the classes of a land cover map."""
    share = dict(zip(
        (item.name for item in options.classes),
        np.bincount(numbers[mask], minlength=len(options.classes) + 1)[1:]
        / mask.sum()))
    notes = []
    built = sum(part for name, part in share.items()
                if name.startswith("developed"))
    if built:
        notes.append(f"note: developed land is {percent(built)} of the "
                     "basin. The case does not hold its sealed surfaces: rain "
                     "goes into the soil there as elsewhere")
    wet = [f"{name} ({percent(share[name])} of the basin)"
           for name in ("open_water", "ice_snow") if share.get(name)]
    if wet:
        notes.append("note: " + " and ".join(wet) + (
            " count" if len(wet) > 1 else " counts")
            + " as ground without vegetation")
    unused = [name for name in options.own if name not in share]
    if unused:
        notes.append("note: vegetation.classes gives values for "
                     + ", ".join(unused) + ", and no cell of the grid has "
                     "such a class")
    return notes


def _threshold_notes(case, mask):
    """A line for each canopy layer whose moisture threshold is not above
    the wilting point of a soil it has roots in, in a cell of the basin."""
    pairs = np.unique(np.stack([
        case.fields[name].values[mask]
        for name in ("vegetation_class", "soil_class")]), axis=1)
    found = {}
    for number, item in enumerate(case.vegetation.classes, start=1):
        soils = [case.soil.classes[i - 1] for i in pairs[1][
            pairs[0] == number]]
        for layer in item.canopy:
            values = item.values[layer]
            limit = values["moisture_threshold"]
            driest = {soil.name: max(
                point for point, share in zip(soil.values["wilting_point"],
                                              values["root_fraction"])
                if share > 0) for soil in soils}
            dry = tuple(f"{name} ({point:.3g})"
                        for name, point in driest.items() if limit <= point)
            if dry:
                found.setdefault((layer, limit, dry), []).append(item.name)
    return [f"note: {layer} of {', '.join(names)}: its moisture threshold, "
            f"{limit:g}, is not above the wilting point of {', '.join(dry)}. "
            "There the stomata stay open until the soil is at its wilting "
            "point, and close at once"
            for (layer, limit, dry), names in found.items()]


def _lay_burn(options, classes, mask, grid, soil_layers):
    """Lay the burn classes on the vegetation classes of the basin: the new
    class of every cell, the class table, the record and notes."""
    burn = options.burn
    severity = mean_burn_severity(burn.path, grid)
    known = np.isfinite(severity) & mask
    if not known.any():
        raise VegetationError(f"{burn.path}: no cell of the basin has a "
                              "burn severity; does the raster cover the "
                              "basin?")
    index = np.zeros(grid.shape, dtype="int64")
    for number, item in enumerate(burn.classes, start=1):
        index[known & (severity >= item.lowest)] = number
    table = list(options.classes)
    after = classes.copy()
    problems, said = [], []
    for number, item in enumerate(burn.classes, start=1):
        under = [(base, cells) for base_number, base
                 in enumerate(options.classes, start=1)
                 if (cells := (index == number) & (classes == base_number)
                     ).any()]
        # a change of a canopy layer has to reach a class that has it; in
        # the others it does nothing, and the user is told
        idle = {layer: [(base.name, int(cells.sum())) for base, cells in under
                        if layer not in base.canopy] for layer in item.values}
        idle = {layer: found for layer, found in idle.items()
                if 0 < len(found) < len(under)}
        said += [
            f"note: burn class {item.name} changes the {layer}, and "
            + ", ".join(f"{name} ({count} cells)" for name, count in found)
            + (" has none" if len(found) == 1 else " have none")
            + " that it could change" for layer, found in idle.items()]
        for base, cells in under:
            fits = replace(item, values={
                layer: values for layer, values in item.values.items()
                if layer in base.canopy or layer not in idle})
            made, found = burned(base, fits, soil_layers)
            problems += [
                f"burn class {item.name} falls on {int(cells.sum())} cells "
                f"of {base.name}, which {text}" if text.startswith("has no")
                else f"burn class {item.name} on {base.name}: {text}"
                for text in found]
            table.append(made)
            if len(table) <= MAX_VEGETATION_CLASSES:
                after[cells] = len(table)
    if len(table) > MAX_VEGETATION_CLASSES:
        problems.append(f"the burn classes make {len(table)} vegetation "
                        f"classes; there may be {MAX_VEGETATION_CLASSES}")
    if problems:
        raise VegetationError(
            f"{burn.path}: " + "; ".join(problems) + ". A burn class makes "
            "the same change in every vegetation class it falls on; give "
            "a change that fits them")
    counts = np.bincount(after[mask], minlength=len(table) + 1)[1:]
    missing = int((mask & ~known).sum())
    inside = severity[known]
    record = Burn(
        settings={"classes": [item.described() for item in burn.classes],
                  "cell": "the mean of the raster over the cell"},
        basin={"cells": {item.name: int(count)
                         for item, count in zip(table, counts)},
               "cells_without_burn_severity": missing,
               "burn_severity": {"least": float(inside.min()),
                                 "mean": float(inside.mean()),
                                 "greatest": float(inside.max())}})
    # the range shows a number that stands for "no value" and that the
    # raster does not declare as such
    notes = [f"burn: the mean of {burn.path.name} over each cell of the "
             f"basin, {inside.min():.6g} to {inside.max():.6g}; "
             + ", ".join(
                 f"{item.name} {count}" + (" cells" if not place else "")
                 for place, (item, count) in enumerate(zip(table, counts)))]
    notes += said
    if missing:
        notes.append(f"note: {missing} cells of the basin have no burn "
                     "severity and count as not burned")
    unused = [item.name for number, item in enumerate(burn.classes, start=1)
              if not (index == number).any()]
    if unused:
        notes.append("note: burn class" + ("es " if len(unused) > 1 else " ")
                     + ", ".join(unused) + ": no cell of the basin has a "
                     "burn severity in " + ("their ranges" if len(unused) > 1
                                            else "its range"))
    return after, tuple(table), record, notes
