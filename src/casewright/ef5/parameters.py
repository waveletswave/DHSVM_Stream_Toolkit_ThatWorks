"""EF5's parameters from the case, a raster, or a number.

What DERIVED takes from the case:

wm      (field capacity - wilting point) x thickness, over the soil layers.
        EF5's authors take the available water capacity from soil maps
        (Flamig, Vergara and Gourley, 2020, doi:10.5194/gmd-13-4943-2020)
b       1 / pore size distribution, the mean over the layers. They take the
        exponent of Cosby et al. (1984) for the texture; for sandy loam both
        are 4.74
fc      the vertical conductivity of the layers, one below the other. They
        take the permeability of soil maps
alpha   Manning's equation in a channel that is wide for its depth: the area
        of the water is w^0.4 (n / S^0.5)^0.6 Q^0.6, with the width w, the
        roughness n and the slope S of the reach
beta    0.6, from the same equation
alpha0  the same on a hillside: the depth is (n / S^0.5)^0.6 q^0.6, with the
        slope of the cell and an overland roughness from the configuration
under   so much that interflow moves as Darcy's equation says, K S / d. K is
        the lateral conductivity, the mean over the depth of the soil as it
        falls with depth in DHSVM (`Exponential Decrease`), S the slope of the
        cell, and d the porosity less the field capacity, what can drain

The slope of a cell is the drop to the cell that it drains to over the
distance, from the original DEM, and at least 1 m for a cell. That is the
least drop of EF5, which cuts the elevations to whole metres before that
(BasicGrids.cpp:940-1076 at ac5b513). ``under`` takes this into account, for
EF5 multiplies it with the root of its own slope (KinematicRoute.cpp:518-526).

The first three follow the method of EF5's authors with the soil of the case.
The others do not: their grids belong to cells of 1 km and steps of 5 minutes.
These come from the channels, slopes and conductivities that DHSVM gets too.

EF5 takes a parameter as a number times a grid (CRESTModel.cpp:313-327), and
reads 0 in a grid as 0.01. A 0 in a raster of the user is written as NOUGHT.
"""

from dataclasses import dataclass

import numpy as np

from casewright.ef5.settings import DERIVED, PARAMETERS
from casewright.ef5.terrain import EF5Error
from casewright.soil import read_numbers
from casewright.standard_case import ESRI_STEPS

NOUGHT = 1e-9
LEAST_DROP = 1.0                # m, between two cells
UNUSED = 1.0                    # alpha of a cell without a channel
NO_CHANNEL = 1e9                # TH of such a cell: more cells than there are
CHANNEL = 0.5                   # and of the others: fewer than any cell has


@dataclass(frozen=True)
class Made:
    """A parameter as EF5 takes it: a number, times a grid if there is one."""

    number: float
    grid: np.ndarray | None     # one value for each cell of the basin
    how: str                    # where it comes from


def make_parameters(case, options):
    """The parameters of ``options`` (config.Ef5Options) for ``case``, and
    the two that are not the user's, {EF5's key: Made} in EF5's order."""
    made = {}
    for name in PARAMETERS:
        value = options.parameters.get(name)
        if value is None:       # iwu, where the run starts from states
            made[name.upper()] = Made(0, None, "not used by this run")
        elif value == DERIVED:
            made[name.upper()] = _derived(case, name, options)
        elif isinstance(value, (int, float)):
            made[name.upper()] = Made(value, None, "configuration")
        else:
            made[name.upper()] = _from_raster(case, name, value)
        if name == "leaki":
            made["TH"] = Made(1, np.where(
                _channel_cells(case) >= 0, CHANNEL, NO_CHANNEL),
                "the channel cells of the network")
            made["ISU"] = Made(0, None, "no interflow at the start")
    return made


def cell_slopes(case):
    """The slope of every cell of the basin."""
    return _slopes(case, case.fields["elevation"].values.astype("float64"))


def ef5_slopes(case):
    """The slope that EF5 will take for every cell of the basin."""
    read = np.round(case.fields["elevation"].values.astype("float64"), 3)
    return _slopes(case, np.trunc(read))


def _slopes(case, elevation):
    grid, mask = case.grid, _mask(case)
    codes = case.fields["flow_direction"].values
    drop = np.full(mask.shape, LEAST_DROP)
    length = np.full(mask.shape, grid.dy)
    padded = np.pad(np.where(mask, elevation, np.nan), 1,
                    constant_values=np.nan)
    for code, (dr, dc) in ESRI_STEPS.items():
        there = codes == code
        down = padded[1 + dr:1 + dr + grid.rows, 1 + dc:1 + dc + grid.cols]
        # water that leaves the basin falls by the least drop over the side
        # of a cell
        there &= ~np.isnan(down)
        drop[there] = np.maximum((elevation - down)[there], LEAST_DROP)
        length[there] = np.hypot(dr * grid.dy, dc * grid.dx)
    return (drop / length)[mask]


def _mask(case):
    return case.fields["basin_mask"].values == 1


def _derived(case, name, options):
    makers = {"wm": _water_capacity, "b": _exponent, "fc": _conductivity,
              "under": _interflow, "alpha": _channel_area}
    if name == "beta":
        return Made(0.6, None, "Manning's equation")
    if name == "alpha0":
        grid, how = _overland(case, options.roughness)
    else:
        grid, how = makers[name](case)
    problem = _outside(PARAMETERS[name], grid)
    if problem:
        raise EF5Error(f"{name}: derived from the case, it is {problem}. "
                       "Give a number or a raster in its place")
    return Made(1, grid, f"derived: {how}")


def _outside(item, values):
    """What is wrong with the values of a parameter in the basin, or None."""
    low, high = float(np.min(values)), float(np.max(values))
    if low >= item.lowest and high <= item.highest:
        return None
    return f"from {low:g} to {high:g}, and {item.span()} is possible"


# ----------------------------- the soil --------------------------------
def _by_soil(case, value):
    """``value(class, thickness)`` for the soil class of every cell."""
    if case.soil is None or "soil_class" not in case.fields:
        raise EF5Error("the case has no soil to derive a parameter from")
    layers = np.array(case.soil.layers)
    values = [value({k: np.array(v) for k, v in item.values.items()}, layers)
              for item in case.soil.classes]
    return np.array(values, dtype="float64")[
        case.fields["soil_class"].values[_mask(case)].astype(int) - 1]


def _water_capacity(case):
    return _by_soil(case, lambda soil, layers: 1000 * (
        (soil["field_capacity"] - soil["wilting_point"]) * layers).sum()), \
        "(field capacity - wilting point) x thickness of the soil layers"


def _exponent(case):
    return _by_soil(case, lambda soil, layers: (
        layers / soil["pore_size_distribution"]).sum() / layers.sum()), \
        "1 / pore size distribution, the mean of the soil layers"


def _conductivity(case):
    return _by_soil(case, lambda soil, layers: 3.6e6 * layers.sum() / (
        layers / soil["vertical_conductivity"]).sum()), \
        "vertical conductivity of the soil layers, one below the other"


def _interflow(case):
    def of_class(name):
        return _by_soil(case, lambda soil, layers: soil[name])
    surface, falls = (of_class(name) for name in (
        "lateral_conductivity", "exponential_decrease"))
    if "soil_depth" not in case.fields:
        raise EF5Error("the case has no soil depth to derive under from")
    depth = case.fields["soil_depth"].values[_mask(case)].astype("float64")
    # the mean of exp(-f z) from the surface to the lower end; 1 for f = 0
    way = falls * depth
    mean = np.where(way > 0, -np.expm1(-way) / np.where(way > 0, way, 1), 1)

    def drains(soil, layers):
        return soil["porosity"] - soil["field_capacity"]
    layers = np.array(case.soil.layers)
    each = _by_soil(case, drains)               # (cell, layer)
    if (each <= 0).any():
        names = [item.name for item in case.soil.classes if (
            np.array(item.values["porosity"])
            <= np.array(item.values["field_capacity"])).any()]
        raise EF5Error(
            "under: cannot be derived where the porosity is not above the "
            f"field capacity: {', '.join(names)}. No water drains there")
    # what lies below the last layer is like that one
    share = (each * layers).sum(axis=1) \
        + each[:, -1] * (depth - layers.sum())
    speed = surface * mean * cell_slopes(case) / (share / depth)
    return speed / np.sqrt(ef5_slopes(case)), (
        "lateral conductivity, the mean over the soil depth, x slope / "
        "(porosity - field capacity)")


# ----------------------- the channels and the ground -------------------
def _channel_cells(case):
    """For every cell of the basin the row of its reach in the table of the
    reaches, or -1."""
    network = case.network
    if network is None:
        raise EF5Error("the case has no channel network")
    place = np.full(case.grid.shape, -1)
    cells = network.channel_cells
    of_reach = {reach: i for i, reach in enumerate(network.reaches.reach_id)}
    place[cells.row, cells.col] = cells.reach_id.map(of_reach)
    return place[_mask(case)]


def _channel_area(case):
    place = _channel_cells(case)
    reaches = case.network.reaches
    lacks = [name for name in ("slope", "width", "manning_n")
             if name not in reaches]
    if lacks:
        raise EF5Error("alpha: the reaches of the case have no "
                       + ", ".join(lacks))
    slope, width, rough = (reaches[name].to_numpy("float64") for name in (
        "slope", "width", "manning_n"))
    of_reach = width ** 0.4 * (rough / np.sqrt(slope)) ** 0.6
    return np.where(place >= 0, of_reach[place], UNUSED), (
        "Manning's equation with the width, the roughness and the slope of "
        "the reach")


def _overland(case, roughness):
    slope = cell_slopes(case)
    if not isinstance(roughness, dict):
        return (roughness / np.sqrt(slope)) ** 0.6, _with(f"{roughness:g}")
    if case.vegetation is None:
        raise EF5Error("overland_manning_n: the case has no vegetation "
                       "classes; give one number")
    names = [item.name for item in case.vegetation.classes]
    classes = case.fields["vegetation_class"].values[_mask(case)].astype(int)
    found = [names[i - 1] for i in np.unique(classes)]
    lacks = [name for name in found if name not in roughness]
    unknown = [name for name in roughness if name not in names]
    if lacks or unknown:
        raise EF5Error("overland_manning_n: " + "; ".join(
            [f"no number for {', '.join(lacks)}"] * bool(lacks)
            + [f"no vegetation class {', '.join(unknown)}"] * bool(unknown))
            + ". The classes of the basin are " + ", ".join(found))
    of_class = np.array([roughness.get(name, np.nan) for name in names])
    return (of_class[classes - 1] / np.sqrt(slope)) ** 0.6, _with(
        ", ".join(f"{roughness[name]:g} for {name}" for name in found))


def _with(rough):
    return ("Manning's equation with the slope of the cell and the overland "
            f"roughness {rough}")


# ----------------------------- a raster --------------------------------
def _from_raster(case, name, raster):
    mask, item = _mask(case), PARAMETERS[name]
    values = read_numbers(raster.path, case.grid, EF5Error,
                          "Give a raster with one band")[mask]
    lost = int(np.isnan(values).sum())
    if lost:
        raise EF5Error(f"{name}: {raster.path} has no value in {lost} "
                       f"cell{'' if lost == 1 else 's'} of the basin")
    problem = _outside(item, values * raster.factor)
    if problem:
        raise EF5Error(
            f"{name}: {raster.path} gives values {problem}"
            + ("" if raster.factor == 1 else
               f", with the factor {raster.factor:g}"))
    title = raster.described[0]
    return Made(
        # EF5 divides IM by 100 where it is a number, and not a grid of it
        raster.factor / (100 if name == "im" else 1),
        np.where(values == 0, NOUGHT, values),
        raster.path.name + (f", {title}" if title else ""))
