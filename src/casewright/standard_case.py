"""The standard case: one data set that every model adapter reads.

A case is a folder that no model is assumed in:

    terrain.nc      rasters on the grid of the case (NetCDF-4, CF names)
    network.gpkg    reaches, channel cells and outlets
    manifest.json   sources, licences, parameters, what the checks for a
                    model counted, the soil classes and how the soil depth
                    was made, versions, checksums

VARIABLES, TABLES and SOIL_VALUES list what may be in it, with units and
types. A case is checked when it is written and again when it is read: an
unknown name, a wrong shape or type, or a file that changed since it was
written stops with a message that names it.

Values live in memory as they are on disk, so a case is the same after
writing and reading. The geometry of the network is made from its cell table
when the file is written, for use in a GIS; it is not read back.
"""

import hashlib
import json
import platform
import shutil
import tempfile
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd
import rasterio
from rasterio.crs import CRS
from shapely.geometry import LineString, Point

from casewright.grid import (REGULAR, SAME_RESOLUTION, RegularGrid,
                             check_discretization, check_routing_resolution)

FORMAT_VERSION = 1
MANIFEST = "manifest.json"
TERRAIN = "terrain.nc"
NETWORK = "network.gpkg"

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
    "soil_depth": Variable(
        "float32", "m", "depth of the soil, from the surface to its lower "
        "end", np.nan),
}
REQUIRED = ("basin_mask", "elevation")
MAX_SOIL_CLASSES = 255      # one byte for a cell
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


class CaseError(Exception):
    """A case that cannot be written or read; the message says why."""


@dataclass(frozen=True)
class Source:
    """Where data come from. ``retrieved`` is an ISO date."""

    title: str
    version: str
    licence: str
    url: str = ""
    retrieved: str = ""
    sha256: str = ""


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
class Soil:
    """The soil of a case: its layers, its classes and its depth.

    Every cell has one class, the variable ``soil_class``, for all of its
    layers; class i there is ``classes[i - 1]``. ``filled`` counts the cells
    that had no class in the source and took that of the nearest cell that
    had one: outside the basin, and inside it.

    The layers are the upper part of the soil. What lies below them reaches
    down to the depth of the soil, the variable ``soil_depth``, which
    ``depth`` describes; both are missing in a case that has no depth yet.
    """

    layers: tuple       # thickness of each layer from the surface down, m
    classes: tuple
    filled: tuple = (0, 0)
    depth: SoilDepth | None = None

    def __post_init__(self):
        object.__setattr__(self, "layers", tuple(float(v)
                                                 for v in self.layers))
        object.__setattr__(self, "classes", tuple(self.classes))
        object.__setattr__(self, "filled", tuple(int(v)
                                                 for v in self.filled))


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
        found += _soil_depth_problems(self.soil, self.fields)
        if not found:
            inside = self.fields["basin_mask"].values == 1
            if not inside.any():
                found.append("basin_mask: no cell is inside the basin")
            for name, item in self.fields.items():
                found += _basin_problems(name, item.values[inside])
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
                     f"{MAX_SOIL_DEPTH:g} m; is the depth in metres?")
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
def write_case(case, folder):
    """Write a case into a new folder. An existing one is never touched."""
    folder = Path(folder)
    problems = case.problems()
    if problems:
        raise CaseError(_listed(f"case {case.name} cannot be written",
                                problems))
    if folder.exists():
        raise CaseError(f"{folder} exists; a case is never overwritten")
    folder.parent.mkdir(parents=True, exist_ok=True)
    # a complete case or none: build it next to its place, then rename
    draft = Path(tempfile.mkdtemp(prefix=f".{folder.name}-",
                                  dir=folder.parent))
    try:
        draft.chmod(0o755)
        _write_terrain(case, draft / TERRAIN)
        files = [TERRAIN]
        if case.network is not None:
            _write_network(case, draft / NETWORK)
            files.append(NETWORK)
        manifest = _manifest(case, {f: _sha256(draft / f) for f in files})
        (draft / MANIFEST).write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n", encoding="utf-8")
        draft.rename(folder)
    except BaseException:
        shutil.rmtree(draft, ignore_errors=True)
        raise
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
            "casewright": version("casewright"),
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
            "depth": None if case.soil.depth is None else {
                "map": case.soil.depth.map,
                "units": VARIABLES["soil_depth"].units,
                "settings": case.soil.depth.settings,
                "in_the_basin": case.soil.depth.basin,
                "cells_filled_from_the_nearest": _filled(
                    case.soil.depth.filled),
            },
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
        x, _ = grid.centres(0, np.arange(grid.cols))
        _, y = grid.centres(np.arange(grid.rows), 0)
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
        for name, item in case.fields.items():
            known = VARIABLES[name]
            var = nc.createVariable(name, known.dtype, ("y", "x"), zlib=True,
                                    fill_value=known.fill)
            var.units = known.units
            var.long_name = known.long_name
            if known.standard_name:
                var.standard_name = known.standard_name
            var.grid_mapping = "crs"
            var.sources = " ".join(item.sources)
            var.method = item.method
            var.set_auto_maskandscale(False)
            var[:] = item.values


def _write_network(case, path):
    network, grid = case.network, case.grid
    cells = network.channel_cells
    where = {}
    for reach, part in cells.sort_values("sequence").groupby("reach_id"):
        points = list(zip(*grid.centres(part.row, part.col)))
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
                          zip(*grid.centres(table.row, table.col))]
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
                        f"reads {FORMAT_VERSION}")
    # before any file is opened: they may be laid out in another way
    check_discretization(manifest.get("discretization"))
    check_routing_resolution(manifest.get("routing_resolution"))
    for name, checksum in manifest["files"].items():
        path = folder / name
        if not path.is_file():
            raise CaseError(f"{path}: is missing")
        if _sha256(path) != checksum:
            raise CaseError(f"{path}: changed since the case was written")

    grid, fields = _read_terrain(folder / TERRAIN)
    case = StandardCase(
        name=manifest["name"], grid=grid, fields=fields,
        sources={k: Source(**v) for k, v in manifest["sources"].items()},
        network=_read_network(folder / NETWORK, manifest["network"]),
        parameters={k: Parameter(**v)
                    for k, v in manifest["parameters"].items()},
        software=manifest["other_software"],
        soil=_read_soil(manifest.get("soil")),
        # none in a case of before
        checks={k: Check(**v) for k, v in manifest.get("checks",
                                                       {}).items()})
    problems = case.problems()
    if problems:
        raise CaseError(_listed(f"{folder} is not a usable case", problems))
    return case


def _read_terrain(path):
    fields = {}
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
            known = VARIABLES.get(name)
            if known is not None and var.units != known.units:
                raise CaseError(f"{path}: {name} is in {var.units}, expected "
                                f"{known.units}")
            fields[name] = Field(np.asarray(var[:]),
                                 tuple(var.sources.split()), var.method)
    return grid, fields


def _read_network(path, described):
    if described is None:
        return None
    tables = {name: pd.DataFrame(gpd.read_file(path, layer=name,
                                               ignore_geometry=True))
              for name in TABLES}
    return Network(**tables, sources=tuple(described["sources"]),
                   method=described["method"])


def _read_soil(described):
    if described is None:       # a case with terrain only
        return None

    def counts(item):
        filled = item["cells_filled_from_the_nearest"]
        return filled["outside_the_basin"], filled["in_the_basin"]
    try:
        depth = described.get("depth")      # none in a case of before
        return Soil(
            layers=described["layers"],
            classes=[SoilClass(**item) for item in described["classes"]],
            filled=counts(described),
            depth=None if depth is None else SoilDepth(
                depth["map"], depth["settings"], depth["in_the_basin"],
                counts(depth)))
    except (KeyError, TypeError, ValueError, CaseError) as exc:
        raise CaseError(f"the soil in the manifest cannot be read: "
                        f"{exc!r}") from exc


def file_source(path, described):
    """The Source of an input file or folder; ``described`` is its title,
    version and licence, "" where the configuration does not give one."""
    title, version, licence = described
    return Source(title or path.name, version or "not stated",
                  licence or "not stated", sha256=checksum(path))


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
