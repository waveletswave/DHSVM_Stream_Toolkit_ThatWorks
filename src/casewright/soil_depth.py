"""The depth of the soil in every cell, and with it the cut depth of the
channels.

Where the depth of a cell comes from, ``soil.depth.map`` in the
configuration:

    formula   from the slope, the drainage area and the elevation of the
              cell
    file      a raster of depths in m on any grid; a cell takes the value at
              its centre
    uniform   one depth for the whole grid

The formula and its numbers are adapted from
CreateStreamNetwork_PythonV/soildepthscript.py of
https://github.com/pnnl/DHSVM-PNNL (lines 41-52 and 67-78 at e6f333d).
Copyright Battelle Memorial Institute 2020, BSD 2-clause licence; the text
is in LICENSES/DHSVM-PNNL.txt.

    depth = least + (greatest - least)
            x [ w_slope x (1 - (slope / max_slope)^p_slope)
              + w_area  x (area / max_area)^p_area
              + w_elev  x (1 - (elevation / max_elev)^p_elev) ]

Slope, area and elevation count up to their maxima and no further, and the
weights add up to 1, so every depth lies between the least and the greatest:
shallow soil on steep and on high ground, deep soil where much area drains.
It is a rule of thumb: the script names no measurements behind the formula
or behind its numbers, which are the defaults here. The least and the
greatest depth have no default, here or there (createstreamnetwork.py:43-44).

What differs from the script:

- The slope is Horn's on the DEM of the case, in degrees:

      Horn, B.K.P. (1981): Hill shading and the reflectance map.
      Proceedings of the IEEE 69(1), 14-47, doi:10.1109/PROC.1981.11918.

  The script calls the Slope tool of ArcGIS, whose help gives the same
  3 x 3 differences (reported, ArcGIS 10.2, "How Slope works"). A neighbour
  without elevation, beyond the edge of the DEM or in a hole of it, counts
  as high as the cell itself, as that help says the tool does. The slope
  then comes out too gentle where the terrain goes on; where the missing
  neighbour lies beyond a divide the rule was the best of four that were
  tried on Chiwawa and Camp Branch (docs/audit/soil_depth_2026_12_27.md).
  The cells it was used for are counted and reported.
- The area is the drainage area in km2. The script takes a count of cells
  with a largest count of 100,000, which means another area on every grid,
  so the largest area has no default here and must be given as soon as the
  term has a weight. PNNL's weight for it is 0.
- An elevation below 0 counts as 0. The script would raise a negative
  number to a power.
- Weights that do not add up to 1 are refused. The script prints a line and
  writes no map.

What DHSVM does with the depth (source, at e6f333d):

- It reads a depth for every cell of the grid (InitTerrainMaps.c:249-272)
  and uses those of the basin.
- It stops at the first basin cell whose soil is not deeper than the root
  zones of its vegetation class (CheckOut.c:139-146). A depth that is no
  number passes that test, so the standard case refuses one.
- A channel cell drains its soil down to the cut depth. A cut depth below
  the soil is replaced by 0.95 x the soil depth with a line of text
  (channel_grid.c:297-301).
"""

import math
from dataclasses import dataclass, replace

import numpy as np

from casewright.channels import bank_cut_depths, cut_depths
from casewright.soil import SoilError, nearest_with_a_value, read_numbers
from casewright.standard_case import (MAX_SOIL_DEPTH, Field, Parameter,
                                      SoilDepth, Source, file_source)
from casewright.terrain import HIGHEST, LOWEST

SCRIPT = "PNNL's soildepthscript.py"
SUM_TOLERANCE = 1e-6        # that the three weights may miss 1 by
CUT_DEPTHS = ("soil_depth", "bank_height")


class SoilDepthError(SoilError):
    """The soil depth of a case cannot be made; the message says why."""


@dataclass(frozen=True)
class Term:
    """One term of the formula: its weight, the value at which it ends, and
    the power."""

    weight: float
    maximum: float | None
    power: float


# soildepthscript.py:41-52. Its largest source area, 100,000 cells, is not
# taken over; see the head of this file.
SLOPE = Term(0.7, 30.0, 0.25)           # the maximum in degrees
DRAINAGE_AREA = Term(0.0, None, 1.0)    # in km2
ELEVATION = Term(0.3, 1500.0, 0.75)     # in m
# The terms as the configuration names them: (name, key of the maximum,
# unit of the maximum, default).
TERMS = (("slope", "max_degrees", "degrees", SLOPE),
         ("drainage_area", "max_km2", "km2", DRAINAGE_AREA),
         ("elevation", "max_m", "m", ELEVATION))


@dataclass(frozen=True)
class Formula:
    """The numbers of the formula; depths in m."""

    least: float
    greatest: float
    slope: Term = SLOPE
    drainage_area: Term = DRAINAGE_AREA
    elevation: Term = ELEVATION

    def settings(self):
        """The numbers under the keys of the configuration."""
        return {"least_m": self.least, "greatest_m": self.greatest, **{
            name: {"weight": term.weight, key: term.maximum,
                   "power": term.power}
            for name, key, _, _ in TERMS
            for term in [getattr(self, name)]}}


# ----------------------------- the slope -------------------------------
def horn_slope(elevation, dx, dy):
    """Slope in degrees by Horn's formula, and the cells that lack a
    neighbour.

    ``elevation`` has rows from north to south and NaN where there is none;
    ``dx`` and ``dy`` are the cell sizes in its unit. With the cells around
    a cell e named

        a b c
        d e f
        g h i

    dz/dx = ((c + 2f + i) - (a + 2d + g)) / (8 dx),
    dz/dy = ((g + 2h + i) - (a + 2b + c)) / (8 dy),
    slope = atan(sqrt(dz/dx^2 + dz/dy^2)).

    A neighbour without elevation takes that of e. The second array is true
    for the cells that have an elevation and at least one such neighbour.
    Cells without elevation have no slope.
    """
    if not (dx > 0 and dy > 0 and math.isfinite(dx) and math.isfinite(dy)):
        raise ValueError(f"the cell size must be above 0, got {dx} by {dy}")
    z = np.asarray(elevation, dtype="float64")
    rows, cols = z.shape
    around = np.pad(z, 1, constant_values=np.nan)
    lacking = np.zeros(z.shape, dtype=bool)

    def at(row, col):
        near = around[1 + row:1 + row + rows, 1 + col:1 + col + cols]
        none = np.isnan(near)
        lacking[none] = True
        return np.where(none, z, near)
    a, b, c = at(-1, -1), at(-1, 0), at(-1, 1)
    d, f = at(0, -1), at(0, 1)
    g, h, i = at(1, -1), at(1, 0), at(1, 1)
    east = ((c + 2 * f + i) - (a + 2 * d + g)) / (8 * dx)
    south = ((g + 2 * h + i) - (a + 2 * b + c)) / (8 * dy)
    slope = np.degrees(np.arctan(np.hypot(east, south)))
    there = ~np.isnan(z)
    # the formula does not hold the cell itself: a hole would get the slope
    # of the cells around it
    return np.where(there, slope, np.nan), lacking & there


# ----------------------------- the formula -----------------------------
def terrain_depth(formula, slope, elevation, area=None):
    """Soil depth in m by the formula, and where each term has ended.

    ``slope`` is in degrees, ``elevation`` in m and ``area``, the drainage
    area, in km2. A term without weight is not computed, and its values are
    not looked at. The second value says for each of the other terms which
    cells are at or above its maximum. A cell without one of the values has
    no depth.
    """
    share = np.zeros(np.shape(elevation))
    ended = {}
    for name, values, falls in (("slope", slope, True),
                                ("drainage_area", area, False),
                                ("elevation", elevation, True)):
        term = getattr(formula, name)
        if not term.weight:
            continue
        if values is None:
            raise SoilDepthError(f"soil depth: the formula needs the "
                                 f"{name.replace('_', ' ')}: its term has "
                                 "a weight")
        values = np.asarray(values, dtype="float64")
        with np.errstate(invalid="ignore"):
            ended[name] = values >= term.maximum
            part = (np.clip(values, 0.0, term.maximum)
                    / term.maximum) ** term.power
        share = share + term.weight * (1 - part if falls else part)
    depth = formula.least + (formula.greatest - formula.least) * share
    # the last decimals of the sum may reach beyond the two ends
    return np.clip(depth, formula.least, formula.greatest), ended


def formula_from(section, prefix="soil.depth"):
    """The formula of a ``soil.depth`` section of the configuration.

    Returns (formula, problems); a problem is (key, text), and with a
    problem there is no formula.
    """
    problems = []

    def positive(mapping, key, where, needed=True):
        value = mapping.get(key)
        if value is None:
            if needed:
                problems.append((where, "is missing"))
            return None
        if not _is_number(value) or value <= 0:
            problems.append((where, f"must be a positive number, got "
                                    f"{value!r}"))
            return None
        return float(value)
    least = positive(section, "least_m", f"{prefix}.least_m")
    greatest = positive(section, "greatest_m", f"{prefix}.greatest_m")
    if None not in (least, greatest):
        if greatest > MAX_SOIL_DEPTH:
            problems.append((f"{prefix}.greatest_m", too_deep(greatest)))
        elif greatest <= least:
            problems.append((
                f"{prefix}.greatest_m", f"must be above least_m, {least:g} "
                "m; for one depth everywhere use map: uniform"))
    terms = {}
    for name, key, _, default in TERMS:
        given = section.get(name)
        where = f"{prefix}.{name}"
        known = ("weight", key, "power")
        if given is None:
            terms[name] = default
            continue
        if not isinstance(given, dict):
            problems.append((where, "must be a mapping with any of "
                             + ", ".join(known) + f"; got {given!r}"))
            continue
        before = len(problems)
        for other in given:
            if other not in known:
                problems.append((f"{where}.{other}", "unknown key; expected "
                                 "one of " + ", ".join(known)))
        weight = given.get("weight", default.weight)
        if not _is_number(weight) or not 0 <= weight <= 1:
            problems.append((f"{where}.weight", "must be a number from 0 to "
                             f"1, got {weight!r}"))
        maximum = default.maximum if given.get(key) is None \
            else positive(given, key, f"{where}.{key}")
        power = default.power if given.get("power") is None \
            else positive(given, "power", f"{where}.power")
        if len(problems) == before:
            terms[name] = Term(float(weight), maximum, power)
    if len(terms) == len(TERMS):
        weights = [terms[name].weight for name, *_ in TERMS]
        if abs(sum(weights) - 1) > SUM_TOLERANCE:
            problems.append((prefix, (
                "the weights of slope, drainage_area and elevation must add "
                "up to 1; {:g}, {:g} and {:g} add up to {:g}").format(
                    *weights, sum(weights))))
        for name, key, _, _ in TERMS:
            if terms[name].weight and terms[name].maximum is None:
                problems.append((
                    f"{prefix}.{name}.{key}", "is missing. The term has a "
                    "weight, and its largest area has no default: the "
                    f"number of {SCRIPT} is a count of cells"))
    if problems:
        return None, problems
    return Formula(least, greatest, **terms), []


def too_deep(depth):
    return (f"{depth:g} m is deeper than {MAX_SOIL_DEPTH:g} m; is it in "
            "metres?")


def _is_number(value):
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(value))


def _share(count, of):
    """A share of the cells for a message; a few cells of many are not
    0.0%."""
    share = count / of
    return "less than 0.1%" if 0 < share < 0.0005 else f"{share:.1%}"


# ----------------------------- the case --------------------------------
def add_soil_depth(case, options):
    """Give ``case`` the depth of its soil from the checked options of the
    configuration (config.SoilDepthOptions); return notes for the user.

    The case must have its soil: the depth is compared with the layers. A
    case that cannot get its depth stays as it was.
    """
    if case.soil is None:
        raise SoilDepthError("soil depth: the case has no soil; the depth "
                             "of the soil is compared with its layers")
    mask = case.fields["basin_mask"].values == 1
    make = {"formula": _from_formula, "file": _from_file,
            "uniform": _uniform}[options.map]
    depth, field, described, source, notes = make(case, options, mask)
    depth = depth.astype("float32")
    # as the case stores them: the depth in 4 bytes, the layers in 8
    inside = depth[mask].astype("float64")
    total = sum(case.soil.layers)
    shallow = inside[inside <= total]
    if shallow.size:
        raise SoilDepthError(
            f"soil depth: {shallow.size} cells of the basin "
            f"({_share(shallow.size, inside.size)}) have soil that is not "
            f"deeper than the soil layers, which add up to {total:g} m; the "
            f"shallowest has {shallow.min():g} m. A model has no room there "
            "for the soil below the layers, and DHSVM stops. Give deeper "
            "soil or thinner layers")
    if options.map != "uniform":
        notes[0] += (f"; in the basin {inside.min():.2f} to "
                     f"{inside.max():.2f} m, median {np.median(inside):.2f} "
                     "m")
    if source is not None:
        case.sources["soil_depth"] = source
    case.fields["soil_depth"] = Field(depth, *field)
    case.soil = replace(case.soil, depth=described)
    return notes


def _from_formula(case, options, mask):
    formula, grid = options.formula, case.grid
    elevation = case.fields["elevation"].values.astype("float64")
    with np.errstate(invalid="ignore"):
        wrong = elevation[(elevation < LOWEST) | (elevation > HIGHEST)]
    if wrong.size:      # a neighbour of a basin cell may be one of them
        raise SoilDepthError(
            f"soil depth: {wrong.size} cells have elevations from "
            f"{wrong.min():g} to {wrong.max():g}, which cannot be metres. "
            "Does the DEM declare its value for missing data, and is its "
            "unit the metre?")
    slope, lacking = horn_slope(elevation, grid.dx, grid.dy)
    area, sources = None, case.fields["elevation"].sources
    if formula.drainage_area.weight:
        if "drainage_area" not in case.fields:
            raise SoilDepthError(
                "soil depth: the case has no drainage area, and its term of "
                "the formula has a weight")
        area = case.fields["drainage_area"].values / 1e6
        sources += tuple(name for name in case.fields["drainage_area"].sources
                         if name not in sources)
    depth, ended = terrain_depth(formula, slope, elevation, area)
    has = np.isfinite(depth)
    if (mask & ~has).any():
        raise SoilDepthError(
            f"soil depth: {int((mask & ~has).sum())} cells of the basin "
            "have no elevation or no drainage area")
    filled = (int((~has).sum()), 0)
    if filled[0]:
        depth = depth.ravel()[nearest_with_a_value(has)]
    counted = {
        "share_at_the_maximum": {name: float(where[mask].mean())
                                 for name, where in ended.items()},
        "cells_with_a_neighbour_without_elevation": int(
            (lacking & mask).sum()) if formula.slope.weight else 0,
        "cells_below_sea_level": int((elevation[mask] < 0).sum())
        if formula.elevation.weight else 0}
    notes = [f"soil depth: PNNL's formula with {formula.least:g} to "
             f"{formula.greatest:g} m"]
    shares = [f"{counted['share_at_the_maximum'][name]:.1%} "
              + ("are " if not i else "")
              + f"at or above {getattr(formula, name).maximum:g} {unit}"
              for i, (name, unit) in enumerate(
                  (name, unit) for name, _, unit, _ in TERMS
                  if name in ended)]
    notes.append("soil depth: of the basin cells "
                 + (", ".join(shares[:-1]) + " and " if shares[1:] else "")
                 + shares[-1] + (", where the terms of the formula end"
                                 if shares[1:] else
                                 ", where that term of the formula ends"))
    lack = counted["cells_with_a_neighbour_without_elevation"]
    if lack:
        notes.append(
            f"note: {lack} cells of the basin ({_share(lack, mask.sum())}) "
            "have a neighbour without elevation. Their slope is computed as "
            "if that neighbour were as high as the cell, which is too "
            "gentle where the terrain goes on. A DEM that reaches beyond "
            "the basin on every side has none")
    if counted["cells_below_sea_level"]:
        notes.append(
            f"note: {counted['cells_below_sea_level']} cells of the basin "
            "lie below sea level; their elevation counts as 0 m in the "
            "formula")
    if filled[0]:
        notes.append(
            f"note: {filled[0]} cells outside the basin have no elevation "
            "and took the soil depth of the nearest cell that has one")
    method = (f"{SCRIPT}: least + (greatest - least) x the weighted terms "
              "of slope, drainage area and elevation; slope by Horn's "
              "formula on the elevation of the case, a neighbour without "
              "elevation counted as high as the cell; cells without "
              "elevation from the nearest cell")
    return (depth, (sources, method),
            SoilDepth("formula", formula.settings(), counted, filled), None,
            notes)


def _from_file(case, options, mask):
    path = options.path
    depth = read_numbers(path, case.grid, SoilDepthError,
                         "Give a raster with one band: the depth of the "
                         "soil in m")
    has = np.isfinite(depth)
    if not has.any():
        raise SoilDepthError(f"{path}: no cell of the grid has a depth; "
                             "does the raster cover the basin?")
    wrong = depth[has & ((depth <= 0) | (depth > MAX_SOIL_DEPTH))]
    if wrong.size:
        raise SoilDepthError(
            f"{path}: {wrong.size} cells of the grid hold depths from "
            f"{wrong.min():g} to {wrong.max():g} m. A depth is above 0 and "
            f"at most {MAX_SOIL_DEPTH:g} m. Is the value for missing data "
            "declared in the file, and is its unit the metre?")
    filled = (int((~has & ~mask).sum()), int((~has & mask).sum()))
    if filled[1] and options.missing_in_basin == "stop":
        raise SoilDepthError(
            f"{path}: {filled[1]} cells of the basin, "
            f"{_share(filled[1], mask.sum())} of it, have no depth. Set "
            "soil.depth.missing_in_basin to nearest to give them the depth "
            "of the nearest cell that has one")
    notes = [f"soil depth: from {path.name}"]
    if any(filled):
        depth = depth.ravel()[nearest_with_a_value(has)]
        notes.append(
            f"note: {filled[0]} cells outside the basin and {filled[1]} "
            "inside it have no depth in the file and took that of the "
            "nearest cell that has one")
    method = ("the depth at the centre of each cell; cells without one take "
              "that of the nearest cell that has one")
    return (depth, (("soil_depth",), method),
            SoilDepth("file", {}, {}, filled),
            file_source(path, options.described), notes)


def _uniform(case, options, mask):
    depth = np.full(case.grid.shape, options.depth)
    return (depth, (("soil_depth",), f"{options.depth:g} m in every cell"),
            SoilDepth("uniform", {"depth_m": options.depth}, {}),
            Source("the configuration: one depth for the whole grid", "",
                   ""),
            [f"soil depth: {options.depth:g} m in every cell"])


# ----------------------------- the cut depth ---------------------------
def add_cut_depths(case, channels):
    """Give every channel cell of ``case`` its cut depth from the soil depth
    of the case; return notes for the user.

    ``channels`` are the checked options of the configuration
    (config.Channels): ``cut_depth`` is "soil_depth", for ``cut_fraction``
    of the soil depth of the cell, or "bank_height", for the bank height of
    the reach where that is less.
    """
    if "soil_depth" not in case.fields:
        raise SoilDepthError("cut depth: the case has no soil depth, and a "
                             "cut depth is a part of it")
    network = case.network
    if network is None:
        return []
    depth = case.fields["soil_depth"].values
    fraction = channels.cut_fraction
    cells = network.channel_cells
    limit = cut_depths(network, depth, fraction)
    if channels.cut_depth == "soil_depth":
        cut = limit
        said = f"{fraction:g} x soil depth in"
        more = ""
    else:
        cut = bank_cut_depths(network, depth, fraction)
        said = (f"the bank height of the reach, at most {fraction:g} x soil "
                "depth, in")
        more = f"; the limit holds in {int((cut == limit).sum())} of them"
    cells["cut_depth"] = cut
    case.parameters["channels.cut_depth"] = Parameter(
        channels.cut_depth, "", "configuration")
    case.parameters["channels.cut_depth_fraction"] = Parameter(
        fraction, "1", "configuration")
    return [f"cut depth: {said} {len(cells)} channel cells, {cut.min():.2f} "
            f"to {cut.max():.2f} m{more}"]
