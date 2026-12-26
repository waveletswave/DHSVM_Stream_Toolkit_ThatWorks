"""Flow directions, drainage areas and channel cells from a DEM.

Two engines give the same three results on the grid of the DEM:

pyflwdir  fills depressions (Wang and Liu, 2006); directions follow the
          steepest descent on the filled surface. A channel starts where
          the drainage area reaches the threshold. The default: it installs
          with pip.
grass     r.watershed and r.stream.extract, called as a program. Channels
          start where GRASS's multiple-flow accumulation reaches the
          threshold, and the directions are those r.stream.extract followed.

Either way the direction of a cell is an ESRI code, and the drainage area is
summed along those directions by the same code, so areas of the two engines
can be compared.

Route the whole DEM and cut out the basin afterwards (basin.py): at the edge
of a clipped DEM a river that touches the edge is led out of it.
"""

import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pyflwdir
import rasterio

from casewright.standard_case import ESRI_STEPS, NO_DIRECTION, NO_FLOW

ENGINES = ("pyflwdir", "grass")
_PYFLWDIR_NODATA = 247

# GRASS codes run counter-clockwise from north-east; a negative code is the
# same direction for a cell that drains out of the region.
GRASS_TO_ESRI = {1: 128, 2: 64, 3: 32, 4: 16, 5: 8, 6: 4, 7: 2, 8: 1}

_GRASS_SCRIPT = """
set -eu
r.in.gdal input="$1/dem.tif" output=dem --quiet
g.region raster=dem
r.watershed elevation=dem accumulation=acc convergence=5 memory=1000 --quiet
r.stream.extract elevation=dem accumulation=acc threshold="$2" \\
    stream_raster=streams direction=direction memory=1000 --quiet
r.mapcalc "channels = if(isnull(streams), 0, 1)" --quiet
r.mapcalc "codes = if(isnull(direction), 0, direction)" --quiet
r.out.gdal input=codes output="$1/direction.tif" type=Int16 \\
    format=GTiff -c --quiet
r.out.gdal input=channels output="$1/channels.tif" type=Byte \\
    format=GTiff -c --quiet
"""


class RoutingError(Exception):
    """The DEM could not be routed."""


@dataclass(frozen=True)
class Flow:
    """Routing results. ``filled`` is the DEM with its depressions filled:
    the surface pyflwdir's directions follow, and what the outlet rule looks
    at. GRASS does not fill; it routes through depressions."""

    direction: np.ndarray       # uint8, ESRI codes, 0 none, 255 no data
    drainage_area: np.ndarray   # float64, m2, NaN without data
    channels: np.ndarray        # bool
    filled: np.ndarray          # float32, m
    engine: str                 # with its version


def route(elevation, grid, threshold, engine="pyflwdir", grass="grass"):
    """Route a DEM (NaN: no data); ``threshold`` is the drainage area in m2
    at which a channel starts. ``grass`` is the program to call."""
    if elevation.shape != grid.shape:
        raise ValueError(f"DEM shape {elevation.shape} is not the grid's "
                         f"{grid.shape}")
    if not threshold > 0:
        raise ValueError(f"channel threshold must be positive: {threshold}")
    if np.isnan(elevation).all():
        raise RoutingError("the DEM holds no data")
    if engine == "pyflwdir":
        return _route_pyflwdir(elevation, grid, threshold)
    if engine == "grass":
        return _route_grass(elevation, grid, threshold, grass)
    raise ValueError(f"unknown routing engine {engine!r}; expected one of "
                     + ", ".join(ENGINES))


def flow_graph(direction):
    """ESRI directions as a pyflwdir object; stop if they run in a circle."""
    codes = np.where(direction == NO_DIRECTION, _PYFLWDIR_NODATA, direction)
    graph = pyflwdir.from_array(codes.astype("uint8"), ftype="d8")
    cells = np.asarray(graph.upstream_area("cell"))
    reached = int(cells.ravel()[graph.idxs_pit].sum())
    valid = int((direction != NO_DIRECTION).sum())
    if reached != valid:
        raise RoutingError(f"{valid - reached} cells have flow directions "
                           "that run in a circle")
    return graph


def drainage_area(direction, cell_areas):
    """Area upstream of each cell, itself included, in the areas' unit."""
    total = flow_graph(direction).accuflux(cell_areas.astype("float64"))
    return np.where(direction == NO_DIRECTION, np.nan, total)


def to_grass(direction):
    """ESRI directions as GRASS codes, which segments.py reads."""
    out = np.zeros(direction.shape, dtype="int32")
    for code, esri in GRASS_TO_ESRI.items():
        out[direction == esri] = code
    return out


def from_grass(codes, valid):
    """GRASS codes as ESRI directions.

    A cell with a negative code drains out of the region. In a corner of the
    region its number can still point at a cell inside, which would close a
    circle; such a cell gets no direction.
    """
    direction = np.full(codes.shape, NO_FLOW, dtype="uint8")
    for code, esri in GRASS_TO_ESRI.items():
        direction[np.abs(codes) == code] = esri
    direction[~valid] = NO_DIRECTION
    for row, col in np.argwhere((codes < 0) & valid):
        if downstream_cell(direction, row, col) is not None:
            direction[row, col] = NO_FLOW
    return direction


def _fill(elevation):
    return pyflwdir.dem.fill_depressions(elevation.astype("float64"),
                                         nodata=np.nan)


def steepest_descent(filled, direction, grid):
    """Turn each direction to the neighbour with the largest drop per
    distance; where nothing is lower, on filled flats, keep ``direction``.

    pyflwdir points a cell to its lowest neighbour and not to the steepest
    one, which favours diagonals: on Camp Branch the main stem and the last
    tributary then run side by side past the mouth. No circle can arise. A
    new direction always goes down, and the kept ones follow the order in
    which the depressions were filled.
    """
    best = np.zeros(filled.shape)
    out = direction.copy()
    rows, cols = filled.shape
    padded = np.pad(filled, 1, constant_values=np.nan)
    for code, (dr, dc) in ESRI_STEPS.items():
        neighbour = padded[1 + dr:1 + dr + rows, 1 + dc:1 + dc + cols]
        drop = (filled - neighbour) / np.hypot(dr * grid.dy, dc * grid.dx)
        with np.errstate(invalid="ignore"):
            better = drop > best
        out[better] = code
        best[better] = drop[better]
    return out


def _route_pyflwdir(elevation, grid, threshold):
    filled, codes = _fill(elevation)
    direction = np.where(codes == _PYFLWDIR_NODATA, NO_DIRECTION, codes)
    direction = steepest_descent(filled, direction.astype("uint8"), grid)
    area = drainage_area(direction, grid.cell_areas())
    with np.errstate(invalid="ignore"):
        channels = area >= threshold
    return Flow(direction, area, channels, filled.astype("float32"),
                f"pyflwdir {version('pyflwdir')}")


def _route_grass(elevation, grid, threshold, grass):
    program = shutil.which(grass)
    if program is None:
        raise RoutingError(f"GRASS is not installed: no program {grass!r}. "
                           "Install it, or use the engine pyflwdir")
    cell = grid.cell_areas()
    if not np.allclose(cell, cell.flat[0]):
        raise RoutingError("GRASS counts cells and needs equal cell areas")
    valid = ~np.isnan(elevation)
    with tempfile.TemporaryDirectory(prefix="casewright-") as folder:
        folder = Path(folder)
        with rasterio.open(folder / "dem.tif", "w", driver="GTiff",
                           height=grid.rows, width=grid.cols, count=1,
                           dtype="float32", crs=grid.crs, nodata=-9999.0,
                           transform=grid.transform) as dst:
            dst.write(np.where(valid, elevation, -9999.0).astype("float32"),
                      1)
        (folder / "route.sh").write_text(_GRASS_SCRIPT)
        cells = max(1.0, threshold / float(cell.flat[0]))
        done = subprocess.run(
            [program, "-c", str(folder / "dem.tif"), str(folder / "location"),
             "--exec", "bash", str(folder / "route.sh"), str(folder),
             repr(float(cells))], capture_output=True, text=True)
        if done.returncode:
            raise RoutingError(f"GRASS stopped with status {done.returncode}:"
                               f"\n{(done.stdout + done.stderr)[-2000:]}")
        with rasterio.open(folder / "direction.tif") as src:
            codes = src.read(1).astype("int32")
        with rasterio.open(folder / "channels.tif") as src:
            channels = (src.read(1) == 1) & valid
        number = subprocess.run([program, "--config", "version"],
                                capture_output=True, text=True).stdout
    direction = from_grass(codes, valid)
    number = re.search(r"\d+\.\d+\S*", number)
    return Flow(direction, drainage_area(direction, grid.cell_areas()),
                channels, _fill(elevation)[0].astype("float32"),
                f"GRASS {number.group() if number else 'unknown version'}")


def downstream_cell(direction, row, col):
    """The cell that (row, col) drains to, or None at the end."""
    step = ESRI_STEPS.get(int(direction[row, col]))
    if step is None:
        return None
    row, col = row + step[0], col + step[1]
    rows, cols = direction.shape
    if not (0 <= row < rows and 0 <= col < cols):
        return None
    return None if direction[row, col] == NO_DIRECTION else (row, col)
