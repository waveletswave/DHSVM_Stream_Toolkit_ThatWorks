"""The standard case: one data set that every model adapter reads.

A case is a folder that no model is assumed in:

    terrain.nc      rasters on the grid of the case (NetCDF-4, CF names)
    network.gpkg    reaches, channel cells and outlets
    forcing.nc      the weather, by station or by the cells of a grid of its
                    own (NetCDF-4, CF names)
    manifest.json   sources, licenses, parameters, what the checks for a
                    model counted, the soil classes and how they and the soil
                    depth were made, the vegetation classes, how the forcing
                    was read, versions, checksums

VARIABLES, TABLES, SOIL_VALUES, VEGETATION_VALUES and FORCING_VALUES list
what may be in it, with units and types. A case is checked when it is written
and again when it is read: an unknown name, a wrong shape or type, or a file
that changed since it was written stops with a message that names it.

Values live in memory as they are on disk, so a case is the same after
writing and reading. The geometry of the network is made from its cell table
when the file is written, for use in a GIS; it is not read back. The
vegetation classes have a time axis in the file, which holds one day in this
version; in memory they are the map of that day.
"""

import hashlib
import json
import os
import platform
import shutil
import tempfile
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field
from datetime import date, datetime, timedelta, timezone
from importlib.metadata import version
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import rasterio
from rasterio.crs import CRS
from rasterio.warp import transform
from shapely.geometry import LineString, Point

from forktail.commit import of_the_code
from forktail.grid import (REGULAR, SAME_RESOLUTION, RegularGrid,
                           check_discretization, check_routing_resolution)

FORMAT_VERSION = 2
MANIFEST = "manifest.json"
# What a build writes into its folder besides the input of the models: the
# standard case, and for the report what it said, the configuration that it
# read and the checksums of that input (checksums.py).
CASE, SAID, READ, SUMS = ("standard_case", "build.txt", "build.yaml",
                          "build.sha256")
TERRAIN = "terrain.nc"
NETWORK = "network.gpkg"
FORCING = "forcing.nc"

# Flow direction, ESRI codes: clockwise from east, as (row step, col step).
ESRI_STEPS = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1),
              16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}
NO_FLOW = 0             # a cell that passes its water to no other cell
NO_DIRECTION = 255      # a cell without data


@dataclass(frozen=True)
class Variable:
    """What a raster variable is; ``fill`` marks cells without data."""

    dtype: str
    units: str
    long_name: str
    fill: float | None = None
    standard_name: str | None = None


VARIABLES = {
    "basin_mask": Variable("uint8", "1", "1 inside the basin, 0 outside"),
    "elevation": Variable("float32", "m", "elevation, as in the source DEM",
                          np.nan, "surface_altitude"),
    "elevation_routing": Variable(
        "float32", "m", "elevation used for the flow directions only",
        np.nan),
    "flow_direction": Variable(
        "uint8", "1", "direction of flow, ESRI codes; 0 is no direction",
        NO_DIRECTION),
    "drainage_area": Variable(
        "float64", "m2", "area that drains through the cell, itself included",
        np.nan),
    "soil_class": Variable(
        "uint8", "1", "soil class: 1 is the first class of the soil table"),
    "sand": Variable(
        "float32", "%", "sand, share of the mineral soil by mass", np.nan),
    "silt": Variable(
        "float32", "%", "silt, share of the mineral soil by mass", np.nan),
    "clay": Variable(
        "float32", "%", "clay, share of the mineral soil by mass", np.nan),
    "soil_depth": Variable(
        "float32", "m", "depth of the soil, from the surface to its lower "
        "end", np.nan),
    "vegetation_class": Variable(
        "uint8", "1", "vegetation class: 1 is the first class of the "
        "vegetation table"),
}
REQUIRED = ("basin_mask", "elevation")
# Variables with a time axis in the file, and the name of that axis.
TIMED = {"vegetation_class": "vegetation_time"}
EPOCH = date(1970, 1, 1)
# What a texture class is made from. The three add up to 100, and may miss
# it by this much.
FRACTIONS = ("sand", "silt", "clay")
FRACTIONS_TOLERANCE = 1.0   # percent
MAX_SOIL_CLASSES = 255      # one byte for a cell
MAX_VEGETATION_CLASSES = 255
# Deeper soil than this is taken for a depth in another unit, such as cm.
MAX_SOIL_DEPTH = 100.0      # m
SOIL_DEPTH_MAPS = ("formula", "file", "uniform")

# Column: (type, units). Columns in OPTIONAL may be left out of a table.
TABLES = {
    "reaches": {
        "reach_id": ("int64", "1"),
        "downstream_id": ("int64", "1"),        # 0: the reach is an outlet
        "routing_order": ("int64", "1"),        # upstream reaches first
        "length": ("float64", "m"),
        "drainage_area": ("float64", "m2"),     # at the downstream end
        "slope": ("float64", "m m-1"),
        "width": ("float64", "m"),
        "bank_height": ("float64", "m"),
        "manning_n": ("float64", "s m-1/3"),
    },
    "channel_cells": {
        "reach_id": ("int64", "1"),
        "sequence": ("int64", "1"),             # 0 at the upstream end
        "row": ("int64", "1"),
        "col": ("int64", "1"),
        "length": ("float64", "m"),
        "azimuth": ("float64", "degree"),       # clockwise from north
        "cut_depth": ("float64", "m"),
    },
    "outlets": {
        "reach_id": ("int64", "1"),
        "row": ("int64", "1"),
        "col": ("int64", "1"),
        "elevation": ("float64", "m"),
        "drainage_area": ("float64", "m2"),
    },
}
OPTIONAL = {"reaches": ("slope", "width", "bank_height", "manning_n"),
            "channel_cells": ("cut_depth",), "outlets": ()}

# Value of a soil class: (units, one for each layer, lowest, highest). The
# limits are wide: they catch another unit, such as g/cm3 or mm/h, and values
# a model cannot compute with, not unusual soils.
SOIL_VALUES = {
    "porosity": ("m3 m-3", True, 0.001, 0.999),
    "field_capacity": ("m3 m-3", True, 0.0001, 0.999),
    "wilting_point": ("m3 m-3", True, 0.0001, 0.999),
    "pore_size_distribution": ("1", True, 0.01, 5.0),
    "bubbling_pressure": ("m", True, 0.0001, 5.0),
    "bulk_density": ("kg m-3", True, 100.0, 2700.0),
    "vertical_conductivity": ("m s-1", True, 1e-12, 0.1),
    "thermal_conductivity": ("W m-1 K-1", True, 0.01, 20.0),
    "thermal_capacity": ("J m-3 K-1", True, 1e4, 1e7),
    # at the surface; it falls with depth z as exp(-exponential_decrease z)
    "lateral_conductivity": ("m s-1", False, 1e-12, 0.1),
    "exponential_decrease": ("m-1", False, 0.0, 100.0),
    # below this depth the lateral flow falls in a straight line to nothing
    # at the bottom of the soil
    "depth_threshold": ("m", False, 0.0, 1000.0),
    "maximum_infiltration": ("m s-1", False, 1e-12, 0.1),
    "capillary_drive": ("m", False, 0.0, 10.0),
    "surface_albedo": ("1", False, 0.0, 1.0),
}

# The canopy layers a vegetation class may have, the upper one first.
CANOPY_LAYERS = ("overstory", "understory")
# How many numbers a value of a canopy layer has: one, one for each month
# from January on, or one for each soil layer from the surface down.
ONE, MONTHLY, ROOTS = "one", "monthly", "roots"
MONTHS = 12
# Value of a canopy layer: (units, how many numbers, lowest, highest). The
# limits are wide, as those of SOIL_VALUES are.
VEGETATION_VALUES = {
    "height": ("m", ONE, 0.01, 150.0),
    "lai": ("m2 m-2", MONTHLY, 0.0, 20.0),          # one-sided leaf area
    "albedo": ("1", MONTHLY, 0.0, 1.0),
    # of the stomata, with all the light and water they can use
    "minimum_resistance": ("s m-1", ONE, 0.1, 1e5),
    "maximum_resistance": ("s m-1", ONE, 0.1, 1e6),
    # soil moisture below which the stomata begin to close
    "moisture_threshold": ("m3 m-3", ONE, 0.0001, 0.999),
    # vapor pressure deficit at which they are closed
    "vapor_pressure_deficit": ("Pa", ONE, 100.0, 1e5),
    # visible light at which their resistance is twice the minimum
    "rpc": ("W m-2", ONE, 0.001, 1e4),
    # share of the roots in each soil layer; the shares add up to 1
    "root_fraction": ("1", ROOTS, 0.0, 1.0),
}
# Values that only an overstory has. The understory of a class covers the
# whole cell.
OVERSTORY_VALUES = {
    "cover": ("1", ONE, 0.001, 1.0),        # share of the cell under it
    # share of its height that is trunk, below the crown
    "trunk_space": ("1", ONE, 0.0, 0.999),
    # how fast the wind falls off inside the canopy (exponent)
    "wind_attenuation": ("1", ONE, 0.001, 100.0),
    # of the direct beam, for each unit of leaf area (exponent)
    "radiation_attenuation": ("1", ONE, 0.0, 100.0),
    # share of the diffuse light that passes the canopy
    "diffuse_transmittance": ("1", ONE, 0.0, 1.0),
    # of the direct beam, for each meter of its way through the canopy
    "light_extinction": ("m-1", MONTHLY, 0.0, 100.0),
    # sky that the canopy hides, as a multiple of the cover
    "canopy_view_adjustment": ("1", ONE, 0.0, 100.0),
    "snow_interception_capacity": ("m", ONE, 0.0, 1.0),  # water equivalent
    # of the snow that leaves the canopy: mass release over meltwater drip
    "mass_release_drip_ratio": ("1", ONE, 0.0, 100.0),
    "snow_interception_efficiency": ("1", ONE, 0.0, 1.0),
}
# The root shares of a layer may miss 1 by this much: three decimals.
ROOT_SUM_TOLERANCE = 0.001


@dataclass(frozen=True)
class ForcingVariable:
    """What a variable of the forcing is. Its number for an interval is
    ``how`` over the interval, the mean or the sum. The limits are wide, as
    those of SOIL_VALUES are; that of a sum is for an hour."""

    dtype: str
    units: str
    lowest: float
    highest: float
    how: str
    standard_name: str | None = None
    long_name: str | None = None


# Precipitation has 8 bytes: it changes its unit on the way to a model, and
# the numbers of a table shall come out as they went in.
FORCING_VALUES = {
    "air_temperature": ForcingVariable(
        "float32", "degC", -90.0, 60.0, "mean", "air_temperature"),
    "wind_speed": ForcingVariable(
        "float32", "m s-1", 0.0, 100.0, "mean", "wind_speed"),
    "relative_humidity": ForcingVariable(
        "float32", "%", 0.0, 100.0, "mean", "relative_humidity"),
    # from the whole sky on level ground
    "shortwave": ForcingVariable(
        "float32", "W m-2", 0.0, 1380.0, "mean",
        "surface_downwelling_shortwave_flux_in_air"),
    "longwave": ForcingVariable(
        "float32", "W m-2", 50.0, 700.0, "mean",
        "surface_downwelling_longwave_flux_in_air"),
    # rain and snow, as water
    "precipitation": ForcingVariable(
        "float64", "mm", 0.0, 400.0, "sum",
        "lwe_thickness_of_precipitation_amount"),
}
# What a case has besides if one of its models needs it: made from the six at
# their places (evapotranspiration.py).
COMPUTED_VALUES = {
    "reference_evapotranspiration": ForcingVariable(
        "float32", "mm", 0.0, 5.0, "sum",
        long_name="evapotranspiration of short grass that never lacks water"),
}
FORCING_FORMS = ("stations", "grid")
# How the series of the places are spread over the basin.
INTERPOLATIONS = ("nearest", "inverse_distance")
GROUND = (-500.0, 9000.0)       # m, elevations of a station or a cell


def forcing_limits(name, step):
    """The lowest and the highest number of a forcing variable for an
    interval of length ``step``."""
    known = {**FORCING_VALUES, **COMPUTED_VALUES}[name]
    hours = max(1.0, step.total_seconds() / 3600) if known.how == "sum" \
        else 1.0
    return known.lowest, known.highest * hours


def layer_values(layer):
    """The values a canopy layer has: {name: (units, how many, lowest,
    highest)}."""
    if layer == CANOPY_LAYERS[0]:
        return {**OVERSTORY_VALUES, **VEGETATION_VALUES}
    return VEGETATION_VALUES


class CaseError(Exception):
    """A case that cannot be written or read; the message says why."""


@dataclass(frozen=True)
class Source:
    """Where data come from. ``retrieved`` is an ISO date, and ``sha256`` the
    checksum of what was read. ``files`` names the files on a server that the
    data are a part of, each with the checksum that the server gives for it,
    such as ``md5:...``."""

    title: str
    version: str
    license: str
    url: str = ""
    retrieved: str = ""
    sha256: str = ""
    files: dict = field(default_factory=dict)


def _plain(value):
    if isinstance(value, np.generic):
        value = value.item()
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float) and np.isfinite(value):
        return value
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, dict) and all(isinstance(k, str) for k in value):
        return {k: _plain(v) for k, v in value.items()}
    raise CaseError(f"parameter value {value!r}: must be text, a finite "
                    "number, or lists and dictionaries of them with text as "
                    "keys")


@dataclass(frozen=True)
class Parameter:
    """A value that was chosen, with the reason for it.

    The value must come back from JSON as it went in: numpy numbers become
    Python's, tuples become lists, and anything else that JSON cannot hold
    is refused.
    """

    value: object
    units: str
    reason: str

    def __post_init__(self):
        object.__setattr__(self, "value", _plain(self.value))


@dataclass(frozen=True)
class Check:
    """What a check for a model counted in the case. ``what`` says in words
    what was looked for, ``found`` holds the numbers by name, zeros too, and
    ``units`` their units. They come back from JSON as they went in, as the
    value of a Parameter does.
    """

    what: str
    units: dict
    found: dict

    def __post_init__(self):
        for name in ("units", "found"):
            object.__setattr__(self, name, _plain(dict(getattr(self, name))))


@dataclass(frozen=True)
class Field:
    """Values of one raster variable, the names of their sources, and what
    was done to them."""

    values: np.ndarray
    sources: tuple
    method: str = "as in the source"


@dataclass(frozen=True)
class Network:
    """The channel network as three tables; see TABLES for the columns."""

    reaches: pd.DataFrame
    channel_cells: pd.DataFrame
    outlets: pd.DataFrame
    sources: tuple
    method: str


@dataclass(frozen=True)
class SoilClass:
    """A class of the soil table.

    ``values`` holds every name of SOIL_VALUES: a number, or a number for
    each layer where SOIL_VALUES says so. ``sources`` says for each name
    where the value comes from.
    """

    name: str
    values: dict
    sources: dict

    def __post_init__(self):
        # as they come back from JSON, so that a case reads as it was written
        object.__setattr__(self, "values", {
            k: [float(x) for x in v] if isinstance(v, (list, tuple))
            else float(v) for k, v in self.values.items()})
        object.__setattr__(self, "sources", dict(self.sources))


@dataclass(frozen=True)
class SoilDepth:
    """How the variable ``soil_depth`` of a case was made.

    ``map`` is one of SOIL_DEPTH_MAPS. ``settings`` holds what the
    configuration gave for it, and ``basin`` what was counted in the basin
    while it was made; both come back from JSON as they went in. ``filled``
    counts the cells that had no depth and took that of the nearest cell
    that had one: outside the basin, and inside it.
    """

    map: str
    settings: dict
    basin: dict
    filled: tuple = (0, 0)

    def __post_init__(self):
        for name in ("settings", "basin"):
            object.__setattr__(self, name, _plain(dict(getattr(self, name))))
        object.__setattr__(self, "filled", tuple(int(v)
                                                 for v in self.filled))


@dataclass(frozen=True)
class SoilTexture:
    """How the soil classes of a case were made from sand, silt and clay.

    The three are the variables ``sand``, ``silt`` and ``clay``, and every
    cell has the class that belongs to them. ``settings`` says how they were
    read from their source, and ``counted`` where it had no values; both come
    back from JSON as they went in.
    """

    settings: dict
    counted: dict

    def __post_init__(self):
        for name in ("settings", "counted"):
            object.__setattr__(self, name, _plain(dict(getattr(self, name))))


@dataclass(frozen=True)
class Soil:
    """The soil of a case: its layers, its classes and its depth.

    Every cell has one class, the variable ``soil_class``, for all of its
    layers; class i there is ``classes[i - 1]``. ``filled`` counts the cells
    that had no class in the source and took that of the nearest cell that
    had one: outside the basin, and inside it. ``texture`` is None unless the
    classes were made from sand, silt and clay.

    The layers are the upper part of the soil. What lies below them reaches
    down to the depth of the soil, the variable ``soil_depth``, which
    ``depth`` describes; both are missing in a case that has no depth yet.
    """

    layers: tuple       # thickness of each layer from the surface down, m
    classes: tuple
    filled: tuple = (0, 0)
    depth: SoilDepth | None = None
    texture: SoilTexture | None = None

    def __post_init__(self):
        object.__setattr__(self, "layers", tuple(float(v)
                                                 for v in self.layers))
        object.__setattr__(self, "classes", tuple(self.classes))
        object.__setattr__(self, "filled", tuple(int(v)
                                                 for v in self.filled))


@dataclass(frozen=True)
class VegetationClass:
    """A class of the vegetation table.

    ``canopy`` names the layers the class has, of CANOPY_LAYERS: both, one
    or none. ``values[layer]`` holds every name of layer_values(layer): a
    number, twelve numbers from January on, or a number for each soil layer,
    as the tables say. ``sources[layer][name]`` says where each comes from.
    """

    name: str
    canopy: tuple
    values: dict
    sources: dict

    def __post_init__(self):
        # as they come back from JSON, so that a case reads as it was written
        object.__setattr__(self, "canopy", tuple(self.canopy))
        object.__setattr__(self, "values", {
            layer: {k: [float(x) for x in v] if isinstance(v, (list, tuple))
                    else float(v) for k, v in dict(values).items()}
            for layer, values in dict(self.values).items()})
        object.__setattr__(self, "sources", {
            layer: dict(sources)
            for layer, sources in dict(self.sources).items()})


@dataclass(frozen=True)
class Burn:
    """How burn severity changed the vegetation classes of a case.

    ``settings`` holds what the configuration gave for it, and ``basin``
    what was counted in the basin; both come back from JSON as they went in.
    """

    settings: dict
    basin: dict

    def __post_init__(self):
        for name in ("settings", "basin"):
            object.__setattr__(self, name, _plain(dict(getattr(self, name))))


@dataclass(frozen=True)
class Vegetation:
    """The vegetation of a case: its classes, and the day they stand for.

    Every cell has one class, the variable ``vegetation_class``; class i
    there is ``classes[i - 1]``. ``date`` is the day from which the map
    holds, as text such as 2016-01-01. A case has one map in this version.
    ``filled`` counts the cells that had no class in the source and took
    that of the nearest cell that had one: outside the basin, and inside it.
    ``burn`` is None where no burn severity was laid on the classes.
    """

    date: str
    classes: tuple
    filled: tuple = (0, 0)
    burn: Burn | None = None

    def __post_init__(self):
        object.__setattr__(self, "classes", tuple(self.classes))
        object.__setattr__(self, "filled", tuple(int(v)
                                                 for v in self.filled))


@dataclass(frozen=True)
class Points:
    """Places in the coordinates of a case, with a series each."""

    names: tuple
    x: np.ndarray           # m
    y: np.ndarray
    elevation: np.ndarray   # m, of the place that the series is made for
    values: dict            # {name of FORCING_VALUES: (time, place)}


@dataclass(frozen=True)
class Forcing:
    """The weather of a case, for intervals of equal length that follow each
    other without a gap.

    ``form`` is "stations" or "grid". ``values`` has every name of
    FORCING_VALUES, and may have those of COMPUTED_VALUES, as (time, station)
    or (time, y, x). A station has a name,
    a position in the coordinate system of the case and an elevation. A grid
    has a coordinate system of its own; ``x`` and ``y`` are the centers of
    its columns and rows, and ``needed`` marks the cells that serve the
    basin. The other cells have no values.

    ``interpolation`` is one of INTERPOLATIONS. ``settings`` holds what the
    configuration gave, and ``record`` what was counted while the forcing was
    read; both come back from JSON as they went in.
    """

    form: str
    start: datetime         # UTC, where the first interval begins
    step: timedelta         # the length of every interval
    values: dict
    elevation: np.ndarray   # m, (station,) or (y, x); as in the source
    x: np.ndarray
    y: np.ndarray
    interpolation: str
    sources: tuple
    names: tuple = ()               # of the stations
    crs: CRS | None = None          # of the grid
    needed: np.ndarray | None = None        # (y, x)
    settings: dict = field(default_factory=dict)
    record: dict = field(default_factory=dict)

    def __post_init__(self):
        for name in ("settings", "record"):
            object.__setattr__(self, name, _plain(dict(getattr(self, name))))
        for name in ("names", "sources"):
            value = getattr(self, name)
            object.__setattr__(self, name, value if isinstance(value, str)
                               else tuple(value))

    def points(self, crs):
        """The places that serve the basin, in the coordinate system ``crs``
        of the case: every station, or every needed cell of the grid."""
        if self.form == FORCING_FORMS[0]:
            return Points(self.names, self.x, self.y, self.elevation,
                          self.values)
        rows, cols = np.nonzero(self.needed)
        x, y = transform(self.crs, crs, self.x[cols], self.y[rows])
        return Points(
            tuple(f"cell_{row}_{col}" for row, col in zip(rows, cols)),
            np.array(x, "float64"), np.array(y, "float64"),
            self.elevation[rows, cols],
            {name: v[:, rows, cols] for name, v in self.values.items()})


@dataclass
class StandardCase:
    """A case in memory."""

    name: str
    grid: RegularGrid
    fields: dict
    sources: dict
    network: Network | None = None
    parameters: dict = field(default_factory=dict)
    software: dict = field(default_factory=dict)    # programs outside Python
    soil: Soil | None = None
    vegetation: Vegetation | None = None
    forcing: Forcing | None = None
    checks: dict = field(default_factory=dict)      # those made, by name

    def problems(self):
        """Return everything that makes this case unusable."""
        found = [f"{name}: variable is missing" for name in REQUIRED
                 if name not in self.fields]
        for name, item in self.fields.items():
            found += _field_problems(name, item, self.grid)
            found += self._source_problems(name, item)
        found += [f"sources: {name!r} may not be empty or hold spaces"
                  for name in self.sources if len(name.split()) != 1]
        found += _soil_problems(self.soil, self.fields.get("soil_class"))
        found += _texture_problems(self.soil, self.fields)
        found += _soil_depth_problems(self.soil, self.fields)
        found += _vegetation_problems(self.vegetation, self.soil,
                                      self.fields.get("vegetation_class"))
        if not found:
            inside = self.fields["basin_mask"].values == 1
            if not inside.any():
                found.append("basin_mask: no cell is inside the basin")
            for name, item in self.fields.items():
                found += _basin_problems(name, item.values[inside])
        if self.forcing is not None:
            found += self._source_problems("forcing", self.forcing)
            found += [f"forcing: {text}"
                      for text in _forcing_problems(self.forcing)]
        if self.network is not None:
            found += self._source_problems("network", self.network)
            mask = self.fields.get("basin_mask")
            usable = mask is not None and mask.values.shape == self.grid.shape
            found += _network_problems(self.network, self.grid,
                                       mask.values == 1 if usable else None)
        return found

    def _source_problems(self, name, item):
        if isinstance(item.sources, str) or not item.sources:
            return [f"{name}: must name its sources in a tuple"]
        return [f"{name}: source {source!r} is not described"
                for source in item.sources if source not in self.sources]


# ----------------------------- checks ----------------------------------
def _field_problems(name, item, grid):
    known = VARIABLES.get(name)
    if known is None:
        return [f"{name}: unknown variable; expected one of "
                + ", ".join(VARIABLES)]
    values = item.values
    if values.shape != grid.shape:
        return [f"{name}: shape {values.shape} is not the grid's "
                f"{grid.shape}"]
    if values.dtype != known.dtype:
        return [f"{name}: type {values.dtype}, expected {known.dtype}"]
    if values.dtype.kind == "f" and np.isinf(values).any():
        return [f"{name}: holds infinite values"]
    if name == "basin_mask" and (values > 1).any():
        return ["basin_mask: values other than 0 and 1"]
    if name == "flow_direction":
        codes = set(np.unique(values).tolist())
        wrong = codes - set(ESRI_STEPS) - {NO_FLOW, NO_DIRECTION}
        if wrong:
            return [f"flow_direction: {sorted(wrong)} are not ESRI codes"]
    return []


def _basin_problems(name, values):
    """What is wrong with the cells inside the basin."""
    if values.dtype.kind == "f" and np.isnan(values).any():
        return [f"{name}: {int(np.isnan(values).sum())} cells inside the "
                "basin have no data"]
    if name == "flow_direction" and (values == NO_DIRECTION).any():
        return [f"flow_direction: {int((values == NO_DIRECTION).sum())} "
                "cells inside the basin have no data"]
    if name == "drainage_area" and (values <= 0).any():
        return ["drainage_area: must be above 0 inside the basin"]
    return []


def soil_class_problems(item, layers):
    """What is wrong with one class of the soil table, as (name of the
    value, text). ``layers`` is the number of soil layers."""
    found = []
    for name in set(item.values) | set(item.sources):
        if name not in SOIL_VALUES:
            found.append((name, "unknown value; expected one of "
                          + ", ".join(SOIL_VALUES)))
    for name, (units, layered, low, high) in SOIL_VALUES.items():
        if name not in item.values:
            found.append((name, "is missing"))
            continue
        source = item.sources.get(name)
        if not isinstance(source, str) or not source.strip():
            found.append((name, "has no source"))
        value = item.values[name]
        if isinstance(value, list) != layered:
            found.append((name, "must be one number for each layer"
                          if layered else "must be one number"))
            continue
        numbers = value if layered else [value]
        if layered and len(numbers) != layers:
            found.append((name, f"has {len(numbers)} values for {layers} "
                                "layers"))
            continue
        wrong = [v for v in numbers if not low <= v <= high]   # NaN too
        if wrong:
            found.append((name, f"{wrong[0]:g} {units} is outside {low:g} "
                                f"to {high:g}; is it in another unit?"))
    if found:
        return found
    # A model divides by the differences: at porosity = field capacity DHSVM
    # computes 0/0 for the water table (WaterTableDepth.c:128, 137 at
    # e6f333d), though it accepts the table (InitTables.c:233-236).
    rows = list(zip(*(item.values[k] for k in (
        "porosity", "field_capacity", "wilting_point"))))
    for i, (porosity, capacity, _) in enumerate(rows, start=1):
        if not porosity > capacity:
            found.append(("porosity", f"{porosity:g} must be above the field "
                          f"capacity, {capacity:g}, in layer {i}"))
            break
    for i, (_, capacity, wilting) in enumerate(rows, start=1):
        if not capacity >= wilting:
            found.append(("field_capacity", f"{capacity:g} must be at least "
                          f"the wilting point, {wilting:g}, in layer {i}"))
            break
    return found


def _soil_problems(soil, classes):
    if soil is None and classes is None:
        return []
    if soil is None or classes is None:
        return ["soil: the soil table and the variable soil_class come "
                "together"]
    found = []
    layers = soil.layers
    if not layers or not all(np.isfinite(v) and v > 0 for v in layers):
        found.append(f"soil: layers must be thicker than 0 m, got {layers}")
    count = len(soil.classes)
    if not 1 <= count <= MAX_SOIL_CLASSES:
        found.append(f"soil: {count} classes; there may be 1 to "
                     f"{MAX_SOIL_CLASSES}")
    names = [item.name for item in soil.classes]
    if len(set(names)) != count or not all(
            isinstance(n, str) and len(n.split()) == 1 for n in names):
        found.append("soil: every class needs a name of its own, without "
                     f"spaces; got {names}")
    for item in soil.classes:
        found += [f"soil class {item.name}: {name}: {text}"
                  for name, text in soil_class_problems(item, len(layers))]
    if len(soil.filled) != 2 or min(soil.filled) < 0:
        found.append(f"soil: filled must be two counts, got {soil.filled}")
    values = classes.values
    if values.dtype == "uint8" and count and (
            (values < 1) | (values > count)).any():
        wrong = int(((values < 1) | (values > count)).sum())
        found.append(f"soil_class: {wrong} cells have a class that is not "
                     f"in the table, which has classes 1 to {count}")
    return found


def _texture_problems(soil, fields):
    """What is wrong with sand, silt and clay: a case has all three or none,
    and in every cell of the grid they add up to 100."""
    there = [fields[name] for name in FRACTIONS if name in fields]
    described = soil is not None and soil.texture is not None
    if not there and not described:
        return []
    if len(there) != len(FRACTIONS) or not described:
        return ["sand, silt and clay and their description in the soil come "
                "together"]
    values = [item.values for item in there]
    if any(v.dtype != "float32" or v.shape != values[0].shape
           for v in values):
        return []               # reported with the variables
    values = np.array(values, dtype="float64")
    # no number counts as wrong
    wrong = int((~((values >= 0).all(axis=0) & (
        abs(values.sum(axis=0) - 100) <= FRACTIONS_TOLERANCE))).sum())
    if wrong:
        return [f"soil: {wrong} cells of the grid have no percentages of "
                "sand, silt and clay that add up to 100"]
    return []


def _soil_depth_problems(soil, fields):
    """What is wrong with the soil depth: every cell of the grid has one,
    and in the basin the soil is deeper than its layers."""
    item = fields.get("soil_depth")
    described = None if soil is None else soil.depth
    if item is None and described is None:
        return []
    if soil is None:
        return ["soil_depth: the soil depth comes with the soil table"]
    if item is None or described is None:
        return ["soil: the variable soil_depth and its description in the "
                "soil come together"]
    found = []
    if described.map not in SOIL_DEPTH_MAPS:
        found.append(f"soil: the soil depth is made from {described.map!r}; "
                     "expected one of " + ", ".join(SOIL_DEPTH_MAPS))
    if len(described.filled) != 2 or min(described.filled) < 0:
        found.append("soil: the cells filled for the soil depth must be two "
                     f"counts, got {described.filled}")
    values = item.values
    mask = fields.get("basin_mask")
    if values.dtype != "float32" or mask is None \
            or values.shape != mask.values.shape:
        return found            # reported with the variables
    none = int((~(values > 0)).sum())       # no number counts as none
    if none:
        found.append(f"soil_depth: {none} cells of the grid have no depth "
                     "above 0 m")
    deep = int((values > MAX_SOIL_DEPTH).sum())
    if deep:
        found.append(f"soil_depth: {deep} cells are deeper than "
                     f"{MAX_SOIL_DEPTH:g} m; is the depth in meters?")
    # as they are stored: the depth in 4 bytes against the layers in 8
    inside = values[mask.values == 1].astype("float64")
    total = sum(soil.layers)
    shallow = inside[(inside > 0) & (inside <= total)]
    if shallow.size:
        found.append(
            f"soil_depth: {shallow.size} cells of the basin are not deeper "
            f"than the soil layers, which add up to {total:g} m; the "
            f"shallowest has {shallow.min():g} m")
    return found


def vegetation_class_problems(item, soil_layers):
    """What is wrong with one class of the vegetation table, as (place,
    text); a place is a layer and a value, such as ``overstory.lai``.
    ``soil_layers`` is the number of soil layers."""
    canopy = item.canopy
    if any(layer not in CANOPY_LAYERS for layer in canopy) or list(canopy) \
            != [layer for layer in CANOPY_LAYERS if layer in canopy]:
        return [("canopy", "must name the layers the class has, of "
                 + " and ".join(CANOPY_LAYERS) + f", each once; got "
                 f"{list(canopy)}")]
    found = []
    for layer in CANOPY_LAYERS:
        if (layer in item.values or layer in item.sources) \
                and layer not in canopy:
            found.append((layer, "has values, and the class has no "
                          + layer))
    for layer in set(item.values) | set(item.sources):
        if layer not in CANOPY_LAYERS:
            found.append((layer, "unknown layer; expected one of "
                          + ", ".join(CANOPY_LAYERS)))
    for layer in canopy:
        found += [(f"{layer}.{name}", text) for name, text
                  in _layer_problems(layer, item.values.get(layer, {}),
                                     item.sources.get(layer, {}),
                                     soil_layers)]
    return found


def _layer_problems(layer, values, sources, soil_layers):
    """What is wrong with the values of one canopy layer of a class."""
    known = layer_values(layer)
    found = [(name, "unknown value; expected one of " + ", ".join(known))
             for name in set(values) | set(sources) if name not in known]
    counts = {ONE: None, MONTHLY: MONTHS, ROOTS: soil_layers}
    for name, (units, shape, low, high) in known.items():
        if name not in values:
            found.append((name, "is missing"))
            continue
        source = sources.get(name)
        if not isinstance(source, str) or not source.strip():
            found.append((name, "has no source"))
        value, count = values[name], counts[shape]
        if isinstance(value, list) != (count is not None):
            found.append((name, "must be one number" if count is None else
                          "must be a number for each month" if shape
                          == MONTHLY else "must be a number for each soil "
                          "layer"))
            continue
        numbers = [value] if count is None else value
        if count is not None and len(numbers) != count:
            found.append((name, f"has {len(numbers)} values for " + (
                f"{count} months" if shape == MONTHLY
                else f"{count} soil layers")))
            continue
        wrong = [v for v in numbers if not low <= v <= high]   # NaN too
        if wrong:
            found.append((name, outside(wrong[0], units, low, high)))
    if found:
        return found
    total = sum(values["root_fraction"])
    if abs(total - 1) > ROOT_SUM_TOLERANCE + 1e-9:
        found.append(("root_fraction", "the shares of the soil layers add "
                      f"up to {total:.6g}, not to 1"))
    if values["minimum_resistance"] > values["maximum_resistance"]:
        found.append((
            "minimum_resistance", f"{values['minimum_resistance']:g} s m-1 "
            "is above the maximum resistance, "
            f"{values['maximum_resistance']:g}"))
    hidden = values.get("cover", 0) * values.get("canopy_view_adjustment", 0)
    if hidden > 1 + 1e-9:
        found.append((
            "canopy_view_adjustment", f"with a cover of {values['cover']:g} "
            f"the canopy would hide {hidden:g} of the sky; the two may "
            "multiply to 1 at most"))
    return found


def outside(value, units, low, high):
    """The text for a value of a class that is outside its limits."""
    plain = units == "1"
    return (f"{value:g}" + ("" if plain else f" {units}") + f" is outside "
            f"{low:g} to {high:g}" + (
                "; is it a percentage?" if plain and high <= 1 < value
                else "" if plain else "; is it in another unit?"))


def _vegetation_problems(vegetation, soil, classes):
    if vegetation is None and classes is None:
        return []
    if vegetation is None or classes is None:
        return ["vegetation: the vegetation table and the variable "
                "vegetation_class come together"]
    if soil is None:
        return ["vegetation: the vegetation comes with the soil: the roots "
                "of a class are given for each soil layer"]
    found = []
    try:
        if date.fromisoformat(vegetation.date).isoformat() \
                != vegetation.date:
            raise ValueError
    except (TypeError, ValueError):
        found.append("vegetation: date must be a day such as 2016-01-01, "
                     f"got {vegetation.date!r}")
    count = len(vegetation.classes)
    if not 1 <= count <= MAX_VEGETATION_CLASSES:
        found.append(f"vegetation: {count} classes; there may be 1 to "
                     f"{MAX_VEGETATION_CLASSES}")
    names = [item.name for item in vegetation.classes]
    if len(set(names)) != count or not all(
            isinstance(n, str) and len(n.split()) == 1 for n in names):
        found.append("vegetation: every class needs a name of its own, "
                     f"without spaces; got {names}")
    for item in vegetation.classes:
        found += [f"vegetation class {item.name}: {place}: {text}"
                  for place, text
                  in vegetation_class_problems(item, len(soil.layers))]
    if len(vegetation.filled) != 2 or min(vegetation.filled) < 0:
        found.append("vegetation: filled must be two counts, got "
                     f"{vegetation.filled}")
    values = classes.values
    if values.dtype == "uint8" and count and (
            (values < 1) | (values > count)).any():
        wrong = int(((values < 1) | (values > count)).sum())
        found.append(f"vegetation_class: {wrong} cells have a class that is "
                     f"not in the table, which has classes 1 to {count}")
    return found


def _variables_of(names):
    """The variables that a forcing has to have, and those of
    COMPUTED_VALUES that are among ``names``."""
    return {**FORCING_VALUES, **{name: known for name, known
                                 in COMPUTED_VALUES.items() if name in names}}


def _forcing_problems(forcing):
    """What is wrong with the forcing."""
    if forcing.form not in FORCING_FORMS:
        return [f"form {forcing.form!r}; expected one of "
                + ", ".join(FORCING_FORMS)]
    stations = forcing.form == FORCING_FORMS[0]
    found = []
    if not isinstance(forcing.start, datetime) \
            or forcing.start.utcoffset() != timedelta(0) \
            or forcing.start.microsecond:
        found.append(f"start must be a time in UTC, got {forcing.start!r}")
    if forcing.step <= timedelta(0) or forcing.step.microseconds:
        found.append("the step must be a whole number of seconds above 0, "
                     f"got {forcing.step}")
    if forcing.interpolation not in INTERPOLATIONS:
        found.append(f"interpolation {forcing.interpolation!r}; expected one "
                     "of " + ", ".join(INTERPOLATIONS))
    if stations:
        shape = (len(forcing.names),)
        if not shape[0] or len(set(forcing.names)) != shape[0] or not all(
                isinstance(n, str) and len(n.split()) == 1
                for n in forcing.names):
            found.append("every station needs a name of its own, without "
                         f"spaces; got {forcing.names}")
        sizes = {"x": shape, "y": shape, "elevation": shape}
    else:
        shape = (len(forcing.y), len(forcing.x))
        sizes = {"x": shape[1:], "y": shape[:1], "elevation": shape,
                 "needed": shape}
        if forcing.crs is None:
            found.append("a grid needs its coordinate system")
    for name, size in sizes.items():
        values = getattr(forcing, name)
        dtype = "bool" if name == "needed" else "float64"
        if values is None or values.dtype != dtype or values.shape != size:
            found.append(f"{name} must hold {dtype} in the shape {size}")
    if found:
        return found
    used = np.s_[:] if stations else forcing.needed
    if not stations and not forcing.needed.any():
        return ["no cell of the grid serves the basin"]
    for name in ("x", "y"):
        if not np.isfinite(getattr(forcing, name)).all():
            found.append(f"{name} holds values that are no numbers")
    low, high = GROUND
    ground = forcing.elevation[used]
    if not ((ground >= low) & (ground <= high)).all():
        found.append(f"elevation: every place needs one from {low:g} to "
                     f"{high:g} m")
    variables = _variables_of(forcing.values)
    found += [f"{name}: unknown variable; expected one of "
              + ", ".join((*FORCING_VALUES, *COMPUTED_VALUES))
              for name in forcing.values if name not in variables]
    counts = {v.shape[0] for v in forcing.values.values() if v.ndim}
    count = max(counts, default=0)
    if not count:
        found.append("holds no interval")
    for name, known in variables.items():
        values = forcing.values.get(name)
        if values is None:
            found.append(f"{name}: variable is missing")
        elif values.dtype != known.dtype:
            found.append(f"{name}: type {values.dtype}, expected "
                         f"{known.dtype}")
        elif values.shape != (count, *shape):
            found.append(f"{name}: shape {values.shape}, expected "
                         f"{(count, *shape)}")
        else:
            low, high = forcing_limits(name, forcing.step)
            values = values[:, used] if not stations else values
            wrong = int((~((values >= low) & (values <= high))).sum())
            if wrong:
                found.append(f"{name}: {wrong} values are missing or outside "
                             f"{low:g} to {high:g} {known.units}")
    return found


def _table_problems(name, table):
    found = []
    columns = TABLES[name]
    for column in table.columns:
        if column not in columns:
            found.append(f"{name}.{column}: unknown column")
    for column, (dtype, _) in columns.items():
        if column not in table.columns:
            if column not in OPTIONAL[name]:
                found.append(f"{name}.{column}: column is missing")
        elif table[column].dtype != dtype:
            found.append(f"{name}.{column}: type {table[column].dtype}, "
                         f"expected {dtype}")
        elif not np.isfinite(table[column].to_numpy()).all():
            found.append(f"{name}.{column}: holds missing values")
    if not len(table):
        found.append(f"{name}: table is empty")
    if not table.index.equals(pd.RangeIndex(len(table))):
        found.append(f"{name}: rows must be numbered from 0")
    return found


def _network_problems(network, grid, mask):
    found = []
    for name in TABLES:
        found += _table_problems(name, getattr(network, name))
    if found:
        return found
    reaches, cells = network.reaches, network.channel_cells
    ids = set(reaches.reach_id)
    if len(ids) != len(reaches) or min(ids) < 1:
        found.append("reaches.reach_id: must be unique and at least 1")
    if not set(reaches.downstream_id) <= ids | {0}:
        found.append("reaches.downstream_id: names a reach that is not there")
    if set(cells.reach_id) != ids:
        found.append("channel_cells.reach_id: does not match the reaches")
    ends = set(reaches.reach_id[reaches.downstream_id == 0])
    if sorted(network.outlets.reach_id) != sorted(ends):
        found.append("outlets.reach_id: must list each reach without a "
                     "downstream reach once")
    for name, table in (("channel_cells", cells),
                        ("outlets", network.outlets)):
        if not (table.row.between(0, grid.rows - 1)
                & table.col.between(0, grid.cols - 1)).all():
            found.append(f"{name}: a cell lies outside the grid")
    if cells.duplicated(["row", "col"]).any():
        found.append("channel_cells: a cell belongs to two reaches")
    # the rest reads the tables together and needs them sound so far
    return found or _order_problems(network, mask)


def _order_problems(network, mask):
    """Checks that hold for every model: water runs down the network, on
    reaches that have a length, and leaves it at the last cell."""
    found = []
    reaches, cells = network.reaches, network.channel_cells
    for name, table in (("reaches", reaches), ("channel_cells", cells)):
        if (table.length <= 0).any():
            found.append(f"{name}.length: must be above 0")
    order = dict(zip(reaches.reach_id, reaches.routing_order))
    wrong = [r for r, down in zip(reaches.reach_id, reaches.downstream_id)
             if down and order[down] <= order[r]]
    if wrong:           # reaches in a circle cannot pass either
        found.append(f"reaches.routing_order: does not rise from reach "
                     f"{wrong[0]} to the one it drains into "
                     f"({len(wrong)} such reaches)")
    steps = cells.sort_values(["reach_id", "sequence"])
    if (steps.sequence != steps.groupby("reach_id").cumcount()).any():
        found.append("channel_cells.sequence: must count from 0 in each "
                     "reach")
    last = steps.groupby("reach_id").last()
    for item in network.outlets.itertuples():
        end = last.loc[item.reach_id]
        if (item.row, item.col) != (end.row, end.col):
            found.append(f"outlets: row {item.row} column {item.col} is not "
                         f"the last cell of reach {item.reach_id}")
    if mask is not None:
        outside = int((~mask[cells.row, cells.col]).sum())
        if outside:
            found.append(f"channel_cells: {outside} cells lie outside the "
                         "basin")
    return found


# ----------------------------- writing ---------------------------------
@contextmanager
def new_folder(folder):
    """Yield a folder to write to, which gets the name ``folder`` at the end:
    all of it is there then, or nothing. An existing one is never touched."""
    folder = Path(folder)
    if folder.exists():
        raise CaseError(f"{folder} exists; it is never overwritten")
    folder.parent.mkdir(parents=True, exist_ok=True)
    draft = Path(tempfile.mkdtemp(prefix=f".{folder.name}-",
                                  dir=folder.parent))
    try:
        draft.chmod(0o755)
        yield draft
        draft.rename(folder)
    except BaseException:
        shutil.rmtree(draft, ignore_errors=True)
        raise


@contextmanager
def new_file(path, replace=False):
    """As new_folder(), for a file. With ``replace`` one that is there gives
    way to the new one when that is complete."""
    path = Path(path)
    if path.exists() and not replace:
        raise CaseError(f"{path} exists; it is never overwritten")
    path.parent.mkdir(parents=True, exist_ok=True)
    handle, name = tempfile.mkstemp(prefix=f".{path.name}-", dir=path.parent)
    os.close(handle)
    draft = Path(name)
    try:
        draft.chmod(0o644)
        yield draft
        draft.rename(path)
    except BaseException:
        draft.unlink(missing_ok=True)
        raise


def write_case(case, folder):
    """Write a case into a new folder. An existing one is never touched."""
    folder = Path(folder)
    problems = case.problems()
    if problems:
        raise CaseError(_listed(f"case {case.name} cannot be written",
                                problems))
    with new_folder(folder) as draft:
        _write_terrain(case, draft / TERRAIN)
        files = [TERRAIN]
        if case.network is not None:
            _write_network(case, draft / NETWORK)
            files.append(NETWORK)
        if case.forcing is not None:
            _write_forcing(case, draft / FORCING)
            files.append(FORCING)
        manifest = _manifest(case, {f: _sha256(draft / f) for f in files})
        (draft / MANIFEST).write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n", encoding="utf-8")
    return folder


def _manifest(case, checksums):
    network = case.network
    return {
        "format_version": FORMAT_VERSION,
        "name": case.name,
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "discretization": REGULAR,
        "routing_resolution": SAME_RESOLUTION,
        "software": {
            "forktail": version("forktail"),
            "forktail_commit": of_the_code(),
            "python": platform.python_version(),
            "gdal": rasterio.__gdal_version__,
            **{p: version(p) for p in ("numpy", "rasterio", "netCDF4",
                                       "geopandas")},
        },
        "other_software": case.software,
        "sources": {k: asdict(v) for k, v in case.sources.items()},
        "parameters": {k: asdict(v) for k, v in case.parameters.items()},
        "checks": {k: asdict(v) for k, v in case.checks.items()},
        "network": None if network is None else {
            "sources": list(network.sources),
            "method": network.method,
            "units": {name: {c: TABLES[name][c][1]
                             for c in getattr(network, name).columns}
                      for name in TABLES},
        },
        "soil": None if case.soil is None else {
            "layers": list(case.soil.layers),
            "units": {"layers": "m",
                      **{k: v[0] for k, v in SOIL_VALUES.items()}},
            "classes": [asdict(item) for item in case.soil.classes],
            "cells_filled_from_the_nearest": _filled(case.soil.filled),
            "texture": None if case.soil.texture is None
            else asdict(case.soil.texture),
            "depth": None if case.soil.depth is None else {
                "map": case.soil.depth.map,
                "units": VARIABLES["soil_depth"].units,
                "settings": case.soil.depth.settings,
                "in_the_basin": case.soil.depth.basin,
                "cells_filled_from_the_nearest": _filled(
                    case.soil.depth.filled),
            },
        },
        "vegetation": None if case.vegetation is None else {
            "date": case.vegetation.date,
            "months": "January first",
            "units": {k: v[0] for k, v
                      in layer_values(CANOPY_LAYERS[0]).items()},
            "classes": [asdict(item) for item in case.vegetation.classes],
            "cells_filled_from_the_nearest": _filled(
                case.vegetation.filled),
            "burn": None if case.vegetation.burn is None else {
                "settings": case.vegetation.burn.settings,
                "in_the_basin": case.vegetation.burn.basin,
            },
        },
        "forcing": None if case.forcing is None else {
            "form": case.forcing.form,
            "clock": "UTC",
            "units": {k: v.units for k, v
                      in _variables_of(case.forcing.values).items()},
            "interpolation": case.forcing.interpolation,
            "sources": list(case.forcing.sources),
            "settings": case.forcing.settings,
            "record": case.forcing.record,
        },
        "files": checksums,
    }


def _filled(counts):
    return dict(zip(("outside_the_basin", "in_the_basin"), counts))


def _write_terrain(case, path):
    grid = case.grid
    with netCDF4.Dataset(path, "w") as nc:
        nc.Conventions = "CF-1.10"
        nc.title = case.name
        nc.createDimension("y", grid.rows)
        nc.createDimension("x", grid.cols)
        x, _ = grid.centers(0, np.arange(grid.cols))
        _, y = grid.centers(np.arange(grid.rows), 0)
        for axis, values in (("x", x), ("y", y)):
            var = nc.createVariable(axis, "f8", (axis,))
            var.units = "m"
            var.standard_name = f"projection_{axis}_coordinate"
            var[:] = values
        crs = nc.createVariable("crs", "i4")
        crs.crs_wkt = grid.crs.to_wkt()
        crs.spatial_ref = crs.crs_wkt           # the name GDAL looks for
        crs.GeoTransform = " ".join(repr(float(v))
                                    for v in grid.transform.to_gdal())
        # the numbers the grid is rebuilt from, without rounding
        crs.grid_origin_and_cell_size = np.array(
            [grid.west, grid.north, grid.dx, grid.dy], dtype="f8")
        if case.vegetation is not None:
            # one day in this version; the axis is there for more
            axis = TIMED["vegetation_class"]
            nc.createDimension(axis, 1)
            var = nc.createVariable(axis, "i4", (axis,))
            var.units = f"days since {EPOCH.isoformat()}"
            var.calendar = "proleptic_gregorian"
            var.standard_name = "time"
            var.long_name = "day from which a vegetation map holds"
            var[:] = [_day_number(case.vegetation.date)]
        for name, item in case.fields.items():
            known = VARIABLES[name]
            axes = ((TIMED[name],) if name in TIMED else ()) + ("y", "x")
            var = nc.createVariable(name, known.dtype, axes, zlib=True,
                                    fill_value=known.fill)
            var.units = known.units
            var.long_name = known.long_name
            if known.standard_name:
                var.standard_name = known.standard_name
            var.grid_mapping = "crs"
            var.sources = " ".join(item.sources)
            var.method = item.method
            var.set_auto_maskandscale(False)
            var[:] = item.values[np.newaxis] if name in TIMED \
                else item.values


def _write_forcing(case, path):
    """The forcing as a file of its own: a series for each station, or for
    each cell of its own grid."""
    forcing = case.forcing
    stations = forcing.form == FORCING_FORMS[0]
    count = len(forcing.values["precipitation"])
    first = int(forcing.start.timestamp())
    step = int(forcing.step.total_seconds())
    with netCDF4.Dataset(path, "w") as nc:
        nc.Conventions = "CF-1.10"
        nc.title = case.name
        nc.createDimension("time", count)
        nc.createDimension("bnds", 2)
        starts = first + step * np.arange(count, dtype="int64")
        time = nc.createVariable("time", "i8", ("time",), zlib=True)
        time.units = "seconds since 1970-01-01 00:00:00"
        time.calendar = "standard"
        time.standard_name = "time"
        time.long_name = "start of the interval, UTC"
        time.bounds = "time_bnds"
        time[:] = starts
        bounds = nc.createVariable("time_bnds", "i8", ("time", "bnds"),
                                   zlib=True)
        bounds[:] = np.stack([starts, starts + step], axis=1)
        crs = nc.createVariable("crs", "i4")
        crs.crs_wkt = (case.grid.crs if stations else forcing.crs).to_wkt()
        crs.spatial_ref = crs.crs_wkt
        places, coordinates = ("y", "x"), "elevation"
        if stations:
            places, coordinates = ("station",), "station_name x y elevation"
            nc.featureType = "timeSeries"
            nc.createDimension("station", len(forcing.names))
            names = nc.createVariable("station_name", str, places)
            names.cf_role = "timeseries_id"
            for i, name in enumerate(forcing.names):
                names[i] = name
        else:
            nc.createDimension("y", len(forcing.y))
            nc.createDimension("x", len(forcing.x))
        degrees = not stations and forcing.crs.is_geographic
        for axis in ("y", "x"):
            var = nc.createVariable(axis, "f8",
                                    places if stations else (axis,))
            var.standard_name = {"y": "latitude", "x": "longitude"}[axis] \
                if degrees else f"projection_{axis}_coordinate"
            var.units = {"y": "degrees_north", "x": "degrees_east"}[axis] \
                if degrees else "m"
            var[:] = getattr(forcing, axis)
        ground = nc.createVariable("elevation", "f8", places,
                                   fill_value=np.nan)
        ground.units = "m"
        ground.standard_name = "surface_altitude"
        ground.long_name = "elevation that the series is made for"
        ground[:] = forcing.elevation
        if not stations:
            needed = nc.createVariable("needed", "u1", places)
            needed.units = "1"
            needed.long_name = "1 where a cell serves the basin"
            needed[:] = forcing.needed
        for name, known in _variables_of(forcing.values).items():
            var = nc.createVariable(name, known.dtype, ("time", *places),
                                    zlib=True, fill_value=np.nan)
            var.units = known.units
            for key in ("standard_name", "long_name"):
                if getattr(known, key) is not None:
                    var.setncattr(key, getattr(known, key))
            var.cell_methods = f"time: {known.how}"
            var.coordinates = coordinates
            var.grid_mapping = "crs"
            var.set_auto_maskandscale(False)
            var[:] = forcing.values[name]


def _day_number(day):
    """A day as text, such as 2016-01-01, as days since EPOCH."""
    return (date.fromisoformat(day) - EPOCH).days


def _write_network(case, path):
    network, grid = case.network, case.grid
    cells = network.channel_cells
    where = {}
    for reach, part in cells.sort_values("sequence").groupby("reach_id"):
        points = list(zip(*grid.centers(part.row, part.col)))
        # the last step ends at the cell of the next reach, or leaves
        last, angle = part.iloc[-1], np.radians(part.iloc[-1].azimuth)
        points.append((points[-1][0] + last.length * np.sin(angle),
                       points[-1][1] + last.length * np.cos(angle)))
        where[reach] = points
    lines = [LineString(where[reach]) for reach in network.reaches.reach_id]
    geometry = {"reaches": lines}
    for name in ("channel_cells", "outlets"):
        table = getattr(network, name)
        geometry[name] = [Point(p) for p in
                          zip(*grid.centers(table.row, table.col))]
    for name in TABLES:
        gpd.GeoDataFrame(getattr(network, name), geometry=geometry[name],
                         crs=grid.crs).to_file(path, layer=name,
                                               driver="GPKG")


# ----------------------------- reading ---------------------------------
def read_case(folder):
    """Read a case and check it; raise CaseError if it is not usable."""
    folder = Path(folder)
    try:
        manifest = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise CaseError(f"{folder / MANIFEST}: cannot be read: {exc}") from exc
    found = manifest.get("format_version")
    if found != FORMAT_VERSION:
        raise CaseError(f"{folder}: format version {found!r}; this version "
                        f"reads {FORMAT_VERSION}. Build the case again")
    # before any file is opened: they may be laid out in another way
    check_discretization(manifest.get("discretization"))
    check_routing_resolution(manifest.get("routing_resolution"))
    for name, checksum in manifest["files"].items():
        path = folder / name
        if not path.is_file():
            raise CaseError(f"{path}: is missing")
        if _sha256(path) != checksum:
            raise CaseError(f"{path}: changed since the case was written")

    grid, fields, days = _read_terrain(folder / TERRAIN)
    vegetation = _read_vegetation(manifest.get("vegetation"))
    if vegetation is not None:
        axis = TIMED["vegetation_class"]
        if days.get(axis) != [_day_number(vegetation.date)]:
            raise CaseError(f"{folder / TERRAIN}: the days of {axis} are "
                            f"not those of the manifest")
    case = StandardCase(
        name=manifest["name"], grid=grid, fields=fields,
        sources={k: Source(**v) for k, v in manifest["sources"].items()},
        network=_read_network(folder / NETWORK, manifest["network"]),
        parameters={k: Parameter(**v)
                    for k, v in manifest["parameters"].items()},
        software=manifest["other_software"],
        soil=_read_soil(manifest.get("soil")), vegetation=vegetation,
        forcing=_read_forcing(folder / FORCING, manifest.get("forcing")),
        # none in a case of before
        checks={k: Check(**v) for k, v in manifest.get("checks",
                                                       {}).items()})
    problems = case.problems()
    if problems:
        raise CaseError(_listed(f"{folder} is not a usable case", problems))
    return case


def _read_terrain(path):
    """The grid, the variables, and the days of each time axis."""
    fields, days = {}, {}
    with netCDF4.Dataset(path) as nc:
        crs = nc["crs"]
        west, north, dx, dy = (float(v) for v in
                               crs.grid_origin_and_cell_size)
        grid = RegularGrid(CRS.from_wkt(crs.crs_wkt), west, north, dx, dy,
                           len(nc.dimensions["y"]), len(nc.dimensions["x"]))
        for name, var in nc.variables.items():
            if name in ("x", "y", "crs"):
                continue
            var.set_auto_maskandscale(False)
            if name in TIMED.values():
                days[name] = [int(v) for v in var[:]]
                continue
            known = VARIABLES.get(name)
            if known is not None and var.units != known.units:
                raise CaseError(f"{path}: {name} is in {var.units}, expected "
                                f"{known.units}")
            values = np.asarray(var[:])
            if name in TIMED:
                if var.dimensions != (TIMED[name], "y", "x") \
                        or values.shape[0] != 1:
                    raise CaseError(
                        f"{path}: {name} has the axes {var.dimensions} with "
                        f"{values.shape[0]} days; this version reads one "
                        f"day on ({TIMED[name]}, y, x)")
                values = values[0]
            fields[name] = Field(values, tuple(var.sources.split()),
                                 var.method)
    return grid, fields, days


def _read_network(path, described):
    if described is None:
        return None
    tables = {name: pd.DataFrame(gpd.read_file(path, layer=name,
                                               ignore_geometry=True))
              for name in TABLES}
    return Network(**tables, sources=tuple(described["sources"]),
                   method=described["method"])


def _read_forcing(path, described):
    if described is None:       # a case without, or one of before
        return None
    try:
        with netCDF4.Dataset(path) as nc:
            nc.set_auto_maskandscale(False)
            bounds = np.asarray(nc["time_bnds"][:])
            start, end = (int(v) for v in bounds[0])
            if (bounds != start + (end - start) * (
                    np.arange(len(bounds))[:, None] + [0, 1])).any():
                raise CaseError(f"{path}: the intervals are not of one "
                                "length, each at the end of the one before")
            stations = described["form"] == FORCING_FORMS[0]
            values = {}
            for name, known in _variables_of(nc.variables).items():
                if nc[name].units != known.units:
                    raise CaseError(f"{path}: {name} is in {nc[name].units}, "
                                    f"expected {known.units}")
                values[name] = np.asarray(nc[name][:])
            return Forcing(
                form=described["form"],
                start=datetime.fromtimestamp(start, timezone.utc),
                step=timedelta(seconds=end - start), values=values,
                elevation=np.asarray(nc["elevation"][:]),
                x=np.asarray(nc["x"][:]), y=np.asarray(nc["y"][:]),
                interpolation=described["interpolation"],
                sources=described["sources"],
                names=[str(v) for v in nc["station_name"][:]] if stations
                else (),
                crs=None if stations else CRS.from_wkt(nc["crs"].crs_wkt),
                needed=None if stations else nc["needed"][:] == 1,
                settings=described["settings"], record=described["record"])
    except (KeyError, IndexError, TypeError, ValueError) as exc:
        raise CaseError(f"{path}: the forcing cannot be read: {exc!r}") \
            from exc


def _read_soil(described):
    if described is None:       # a case with terrain only
        return None

    def counts(item):
        filled = item["cells_filled_from_the_nearest"]
        return filled["outside_the_basin"], filled["in_the_basin"]
    try:
        # none of the two in a case of before
        depth, texture = described.get("depth"), described.get("texture")
        return Soil(
            layers=described["layers"],
            classes=[SoilClass(**item) for item in described["classes"]],
            filled=counts(described),
            texture=texture and SoilTexture(**texture),
            depth=None if depth is None else SoilDepth(
                depth["map"], depth["settings"], depth["in_the_basin"],
                counts(depth)))
    except (KeyError, TypeError, ValueError, CaseError) as exc:
        raise CaseError(f"the soil in the manifest cannot be read: "
                        f"{exc!r}") from exc


def _read_vegetation(described):
    if described is None:       # a case without vegetation, or of before
        return None

    def counts(item):
        filled = item["cells_filled_from_the_nearest"]
        return filled["outside_the_basin"], filled["in_the_basin"]
    try:
        _day_number(described["date"])
        burn = described["burn"]
        return Vegetation(
            date=described["date"],
            classes=[VegetationClass(**item)
                     for item in described["classes"]],
            filled=counts(described),
            burn=None if burn is None else Burn(burn["settings"],
                                                burn["in_the_basin"]))
    except (KeyError, TypeError, ValueError, AttributeError,
            CaseError) as exc:
        raise CaseError(f"the vegetation in the manifest cannot be read: "
                        f"{exc!r}") from exc


def file_source(path, described):
    """The Source of an input file or folder; ``described`` is its title,
    version and license, "" where the configuration does not give one."""
    title, version, license = described
    return Source(title or path.name, version or "not stated",
                  license or "not stated", sha256=checksum(path))


def checksum(path):
    """sha256 of a file, or of the names and contents of a folder."""
    if path.is_dir():
        total = hashlib.sha256()
        for item in sorted(p for p in path.rglob("*") if p.is_file()):
            total.update(f"{item.relative_to(path)}\0{checksum(item)}\n"
                         .encode())
        return total.hexdigest()
    return _sha256(path)


def _sha256(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _listed(head, problems):
    return "\n".join([f"{head}:"] + [f"  - {p}" for p in problems])
