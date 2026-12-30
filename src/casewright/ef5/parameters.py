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
under,  so that interflow moves as fast as Darcy's equation says, K S / d. K
leaki   is the lateral conductivity, the mean over the depth of the soil as it
        falls with depth in DHSVM (`Exponential Decrease`), S the slope of the
        cell, and d the porosity less the field capacity, what can drain. That
        is the speed in a soil full of water. EF5 has one for a cell, and
        DHSVM a lower one where the water stands deeper.
        The two belong together, and to the time step of the run

The slope of a cell is the drop to the cell that it drains to over the
distance, from the original DEM. Where that one is not lower, on a flat or in
a pit, it is the drop to the first cell on the way of the water that is, over
the length of that way. The way ends in the first channel cell, and there the
height is that of the bed: the elevation less the cut depth. Where that bed is
not lower either, it goes on along the channel to the first one that is. Where
the water leaves the basin before, it is 1 m over that way, for EF5 takes 1 m
where it knows no more.

On gentle hillsides of a known shape such a slope was better than one least
slope for all these cells (Pan et al., 2004, doi:10.1029/2004WR003069). They
fill the pits of a DEM first. This does not, so a pit has another slope here
than with them, and which is better was not tested.

It needs no number, but it makes a jump. A cell that falls by 1 mm has 1 mm
for its drop, and a level one that of the way down to the next lower cell or
to the bed of a channel, which can be a thousand times as much. That is little
where few cells fall by less than some centimetres. In a flat basin it is not,
and there ``under``, ``leaki`` and ``alpha0`` want rasters of the user or a
calibration.

EF5 has a slope of its own. It cuts the elevations to whole metres and takes
1 m for each drop that is less (BasicGrids.cpp:940-1076 at ac5b513). That
would make the interflow of a gentle hillside too fast. But EF5 only multiplies
``under`` with the root of it (KinematicRoute.cpp:518-526), and ``under`` is
divided by the same here.

In every step EF5 lets the share ``leaki`` of the interflow leave a cell and
follows it at the speed of ``under`` until the step is over. What has not come
to the next cell by then stays behind, but not beside a channel: there all
that has left is in the channel after one step, however slow it is
(KinematicRoute.cpp:541-592). With 1 for ``leaki`` the cells along a channel
would have no interflow store at all. So ``leaki`` is the share that Darcy's
speed brings to the next cell in a step, and ``under`` is what takes a step
from cell to cell. Only water that is faster than that has its own speed in
``under``, and all of it leaves.

The store of the interflow has no upper limit in EF5, and what leaves it is a
share of what is there. So where much land drains through a cell with a gentle
slope, more can be in it than the soil has room for: 23% of the cells of
Chiwawa after a year. In DHSVM such water comes to the surface
(UnsaturatedFlow.c:222-241 at e6f333d). overfull() counts these cells before a
run.

The first three follow the method of EF5's authors with the soil of the case.
The others do not: their grids belong to cells of 1 km and steps of 5 minutes.
These come from the channels, slopes and conductivities that DHSVM gets too.

EF5 takes a parameter as a number times a grid (CRESTModel.cpp:313-327), and
reads 0 in a grid as 0.01. A 0 in a raster of the user is written as NOUGHT.
"""

from dataclasses import dataclass

import numpy as np

from casewright.ef5.settings import DERIVED, PARAMETERS, parameters_of
from casewright.ef5.terrain import EF5Error
from casewright.soil import read_numbers
from casewright.standard_case import ESRI_STEPS

NOUGHT = 1e-9
LEAST_DROP = 1.0                # m, of EF5 between two cells
# So many steps the interflow takes to the next cell. With less than one, EF5
# goes on from there for the rest of the step and, where the cell after that
# is a channel, puts all of it there. The difference is above that of its
# 4-byte floats.
CROSSING = 1.001
UNUSED = 1.0                    # alpha of a cell without a channel
NO_CHANNEL = 1e9                # TH of such a cell: more cells than there are
CHANNEL = 0.5                   # and of the others: fewer than any cell has


@dataclass(frozen=True)
class Made:
    """A parameter as EF5 takes it: a number, times a grid if there is one."""

    number: float
    grid: np.ndarray | None     # one value for each cell of the basin
    how: str                    # where it comes from

    @property
    def values(self):
        """What it is in every cell, or the one number of all."""
        return self.number * np.asarray(1 if self.grid is None else self.grid)


def make_parameters(case, options, step):
    """The parameters of ``options`` (config.Ef5Options) for ``case`` and a
    run with the time step ``step``, and the two that are not the user's,
    {EF5's key: Made} in EF5's order."""
    made = {}
    for name in parameters_of(options.has_snow):
        value = options.parameters.get(name)
        if value is None:       # iwu, where the run starts from states
            made[name.upper()] = Made(0, None, "not used by this run")
        elif value == DERIVED:
            made[name.upper()] = _derived(case, name, options, step)
        elif isinstance(value, (int, float)):
            made[name.upper()] = Made(value, None, "configuration")
        else:
            made[name.upper()] = _from_raster(case, name, value)
        if name == "leaki":
            made["TH"] = Made(1, np.where(
                _channel_cells(case) >= 0, CHANNEL, NO_CHANNEL),
                "the channel cells of the network")
            made["ISU"] = Made(0, None, "no interflow at the start")
    if options.has_snow and (made["MFMIN"].values
                             > made["MFMAX"].values).any():
        raise EF5Error("mfmin is above mfmax in the basin. They are the melt "
                       "factors of December 21, the least of the year, and "
                       "of June 21, the greatest")
    return made


def cell_slopes(case):
    """The slope of every cell of the basin: down to the next cell, and where
    that one is not lower, to the first cell on the way of the water that is.
    In a channel cell on that way it is the bed that counts."""
    after, length = _next_cells(case)
    height, bottom = _elevation(case), _bottoms(case)
    at, way = after.copy(), length.copy()
    end = np.where(height[at] < height, height[at], bottom[at])
    while (on := (at >= 0) & (end >= height)).any():
        way[on] += length[at[on]]
        at[on] = after[at[on]]
        end[on] = bottom[at[on]]
    slope = np.where(at < 0, LEAST_DROP, height - end) / way
    lost = int(np.isnan(slope).sum())
    if lost:
        raise EF5Error(
            f"alpha0, under and leaki: the way down from {lost} level "
            f"cell{'' if lost == 1 else 's'} ends at the bed of a channel, "
            "and the case has no cut depth. Give soil.depth, or numbers or "
            "rasters in the place of derived")
    return slope


def _bottoms(case):
    """The elevation of every cell of the basin, and that of the bed in the
    channel cells: not a number where the case has no cut depth."""
    height = case.fields["elevation"].values.astype("float64")
    cells = case.network.channel_cells
    height[cells.row, cells.col] -= cells.get("cut_depth", np.nan)
    return height[_mask(case)]


def ef5_slopes(case):
    """The slope that EF5 will take for every cell of the basin."""
    after, length = _next_cells(case)
    height = np.trunc(np.round(_elevation(case), 3))
    drop = np.where(after < 0, LEAST_DROP, height - height[after])
    return np.maximum(drop, LEAST_DROP) / length


def _elevation(case):
    return case.fields["elevation"].values[_mask(case)].astype("float64")


def _next_cells(case):
    """For every cell of the basin the place among them of the one that it
    drains to, -1 where that is none of them, and the distance, m."""
    grid, mask = case.grid, _mask(case)
    codes = case.fields["flow_direction"].values
    place = np.full(mask.shape, -1)
    place[mask] = np.arange(mask.sum())
    padded = np.pad(place, 1, constant_values=-1)
    after, length = np.full(mask.shape, -1), np.full(mask.shape, grid.dy)
    for code, (dr, dc) in ESRI_STEPS.items():
        down = padded[1 + dr:1 + dr + grid.rows, 1 + dc:1 + dc + grid.cols]
        there = (codes == code) & (down >= 0)
        after[there] = down[there]
        length[there] = np.hypot(dr * grid.dy, dc * grid.dx)
    return after[mask], length[mask]


def _mask(case):
    return case.fields["basin_mask"].values == 1


def _derived(case, name, options, step):
    makers = {"wm": _water_capacity, "b": _exponent, "fc": _conductivity,
              "alpha": _channel_area}
    if name == "beta":
        return Made(0.6, None, "derived: Manning's equation")
    if name == "alpha0":
        grid, how = _overland(case, options.roughness)
    elif name in ("under", "leaki"):
        grid, how = _interflow(case, step)[name]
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


def _interflow(case, step):
    """What makes the interflow move as Darcy's equation says, {parameter:
    (value of every cell, how)}."""
    speed = _darcy(case)
    _, length = _next_cells(case)
    quick = length / (CROSSING * step.total_seconds())      # a cell in a step
    slowest, fastest = (f"{86400 * v:.3g}" for v in (speed.min(),
                                                     speed.max()))
    return {
        "under": (np.maximum(speed, quick) / np.sqrt(ef5_slopes(case)), (
            "with leaki, Darcy's speed: the lateral conductivity, the mean "
            "over the soil depth, x slope / (porosity - field capacity), "
            f"{slowest} to {fastest} m a day")),
        "leaki": (np.minimum(speed / quick, 1), (
            "the share that this speed brings to the next cell in a step of "
            f"{step}"))}


def _darcy(case):
    """The speed of the interflow in every cell, m/s."""
    def of_class(name):
        return _by_soil(case, lambda soil, layers: soil[name])
    surface, falls = (of_class(name) for name in (
        "lateral_conductivity", "exponential_decrease"))
    if "soil_depth" not in case.fields:
        raise EF5Error("the case has no soil depth to derive under and leaki "
                       "from")
    each, depth = _drains(case), _depth(case)
    # the mean of exp(-f z) from the surface to the lower end; 1 for f = 0
    way = falls * depth
    mean = np.where(way > 0, -np.expm1(-way) / np.where(way > 0, way, 1), 1)
    if (each <= 0).any():
        names = [item.name for item in case.soil.classes if (
            np.array(item.values["porosity"])
            <= np.array(item.values["field_capacity"])).any()]
        raise EF5Error(
            "under and leaki: cannot be derived where the porosity is not "
            f"above the field capacity: {', '.join(names)}. No water drains "
            "there")
    return surface * mean * cell_slopes(case) / (_room(case) / depth)


def _depth(case):
    return case.fields["soil_depth"].values[_mask(case)].astype("float64")


def _drains(case):
    """The share of the soil that can drain, as (cell, layer)."""
    return _by_soil(case, lambda soil, layers: (
        soil["porosity"] - soil["field_capacity"]))


def _room(case):
    """How much water the soil of every cell has room for above its field
    capacity, m."""
    each, layers = _drains(case), np.array(case.soil.layers)
    # what lies below the last layer is like that one
    return (each * layers).sum(axis=1) \
        + each[:, -1] * (_depth(case) - layers.sum())


def overfull(case, made, step, rain):
    """In how many cells of the basin EF5 would have more interflow than the
    soil has room for, if ``rain``, mm/h, fell for ever and all of it became
    interflow. ``made`` comes from make_parameters() for runs with the time
    step ``step``. None if the case does not say what its soil holds."""
    if case.soil is None or not {"soil_class", "soil_depth"} <= set(
            case.fields):
        return None
    seconds, hillside = step.total_seconds(), _channel_cells(case) < 0
    after, length = _next_cells(case)
    into_a_channel = (after >= 0) & ~hillside[after]
    way = made["UNDER"].values * np.sqrt(ef5_slopes(case)) * seconds / length
    leaves = made["LEAKI"].values * np.where(into_a_channel, 1,
                                             np.minimum(way, 1))
    cells = case.fields["drainage_area"].values[_mask(case)] / (
        case.grid.dx * case.grid.dy)
    comes = rain / 3.6e6 * seconds * cells              # m in a step
    return int((hillside & (comes > leaves * _room(case))).sum())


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
