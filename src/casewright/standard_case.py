"""The standard case: one data set that every model adapter reads.

A case is a folder that no model is assumed in:

    terrain.nc      rasters on the grid of the case (NetCDF-4, CF names)
    network.gpkg    reaches, channel cells and outlets
    manifest.json   sources, licences, parameters, versions, checksums

VARIABLES and TABLES list what may be in it, with units and types. A case is
checked when it is written and again when it is read: an unknown name, a
wrong shape or type, or a file that changed since it was written stops with a
message that names it.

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
}
REQUIRED = ("basin_mask", "elevation")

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

    def problems(self):
        """Return everything that makes this case unusable."""
        found = [f"{name}: variable is missing" for name in REQUIRED
                 if name not in self.fields]
        for name, item in self.fields.items():
            found += _field_problems(name, item, self.grid)
            found += self._source_problems(name, item)
        found += [f"sources: {name!r} may not be empty or hold spaces"
                  for name in self.sources if len(name.split()) != 1]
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
        "network": None if network is None else {
            "sources": list(network.sources),
            "method": network.method,
            "units": {name: {c: TABLES[name][c][1]
                             for c in getattr(network, name).columns}
                      for name in TABLES},
        },
        "files": checksums,
    }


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
        software=manifest["other_software"])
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


def _sha256(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _listed(head, problems):
    return "\n".join([f"{head}:"] + [f"  - {p}" for p in problems])
