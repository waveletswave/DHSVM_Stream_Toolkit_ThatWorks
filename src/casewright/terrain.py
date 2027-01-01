"""Terrain and channel network of a standard case, from a configuration."""

from functools import partial
from pathlib import Path
from typing import NamedTuple

import geopandas as gpd
import numpy as np
import rasterio
from pyproj import Proj, Transformer
from rasterio.transform import Affine, array_bounds, from_origin
from rasterio.warp import Resampling, transform_bounds

from casewright import threedep
from casewright.basin import (BasinError, OutletError, derive_basin,
                              describe_outlets, distance_problems, looked_at,
                              outlet_problems, polygon_cells)
from casewright.channels import reach_slopes
from casewright.grid import RegularGrid, warped
from casewright.network import build_network
from casewright.routing import downstream_cell, route
from casewright.standard_case import (Check, Field, Parameter, Source,
                                      StandardCase, file_source)

MARGIN = 1      # cells of terrain kept around the basin in the case
AREA_ERROR = 0.01   # largest error in area from the coordinate system
# Wider than the land surface of the Earth, in m
LOWEST, HIGHEST = -500.0, 9000.0
STEP = 0.1      # m between two tiles of a map that the user is told of
MANY = 4        # tiles that are named one by one
NEWEST = "newest"           # what the case has for no dem.as_of


class InputError(Exception):
    """An input file is there and cannot be used."""


class Dem(NamedTuple):
    """The elevations that a case is made from."""

    path: Path              # a raster, m
    source: Source
    notes: list             # lines to show
    map: threedep.Elevation | None = None       # None: a file of the user
    scale: tuple | None = None          # of its cells: see grid.warped


def elevations(config, say=None):
    """The DEM of a configuration. What the cache folder does not have of the
    map of 3DEP yet is fetched into it, and ``say`` is told if that takes
    long."""
    if config.dem_path is not None:
        return Dem(config.dem_path, file_source(config.dem_path,
                                                config.dem_source), [])
    west, south, east, north = gpd.GeoSeries(read_polygon(
        config.basin_polygon, config.crs)).total_bounds
    more = config.dem_margin
    found = threedep.elevation(
        (west - more, south - more, east + more, north + more), config.crs,
        config.cache_dir, config.dem_as_of, say)
    days = found.days
    tiles = f"{len(days)} tiles of {found.source.version}" \
        if len(days) > MANY else "tile " * (len(days) == 1) + ", ".join(
            f"{tile} of {day}" for tile, day in days.items())
    again = "" if config.dem_as_of else (
        f"; as_of: {max(days.values())} in the section dem gives the same "
        "map again")
    notes = [f"dem: 3DEP of USGS, 1/3 arc-second, {tiles}; fetched on "
             f"{found.source.retrieved} and kept in {config.cache_dir}{again}"]
    scale = _scale((west + east) / 2, (south + north) / 2, config)
    if min(scale) > 1:
        wide, high = (part * config.resolution for part in scale)
        notes.append(
            f"note: a cell of that map is {wide:.1f} m wide and {high:.1f} m "
            f"high here. Cells of {config.resolution:g} m are interpolated "
            "and show no more of the land")
    return Dem(found.path, found.source, notes, found, scale)


def _scale(x, y, config):
    """How many cells of the grid one of the map of 3DEP is wide and high at
    the middle of the basin. What of the map is read depends on the margin,
    and the terrain of the basin must not."""
    move = Transformer.from_crs(config.crs, threedep.MAP_CRS, always_xy=True)
    lon, lat = move.transform(x, y)
    step = 1 / threedep.PER_DEGREE
    xs, ys = move.transform([lon, lon + step, lon], [lat, lat, lat + step],
                            direction="INVERSE")
    return tuple(round(float(np.hypot(xs[i] - xs[0], ys[i] - ys[0]))
                       / config.resolution, 4) for i in (1, 2))


def read_dem(path, crs, resolution, scale=None):
    """Return (elevation, grid, method) in the wanted coordinate system.

    A DEM that has the coordinate system and cell size already is taken as
    it is, on its own cells. Any other is resampled to cells whose edges are
    multiples of the cell size, by bilinear interpolation (which averages
    when the new cells are larger; ``scale`` is that of ``warped``). Cells
    without data are NaN. A raster stored from south to north is turned.
    """
    with rasterio.open(path) as src:
        if src.crs is None:
            raise InputError(f"{path}: names no coordinate system")
        values = src.read(1, masked=True).astype(
            "float32", copy=False).filled(np.nan)
        t = src.transform
        if t.b or t.d or t.a <= 0:
            raise InputError(f"{path}: the raster is rotated or mirrored; "
                             "warp it to a north-up raster first")
        turned = ""
        if t.e > 0:
            values = values[::-1].copy()
            t = Affine(t.a, 0, t.c, 0, -t.e, t.f + t.e * src.height)
            turned = ", turned north up"
        if src.crs == crs and np.allclose(src.res, resolution, rtol=1e-4):
            return (values, RegularGrid.from_transform(crs, t, src.shape),
                    "as in the source" + turned)
        west, south, east, north = transform_bounds(
            src.crs, crs, *array_bounds(*src.shape, t), densify_pts=99)
        west, north = (np.floor(west / resolution) * resolution,
                       np.ceil(north / resolution) * resolution)
        shape = (int(np.ceil((north - south) / resolution)),
                 int(np.ceil((east - west) / resolution)))
        transform = from_origin(west, north, resolution, resolution)
        out = warped(values, t, src.crs, shape, transform, crs,
                     Resampling.bilinear, np.nan, scale)
    return (out, RegularGrid.from_transform(crs, transform, shape),
            f"resampled to {resolution:g} m, bilinear{turned}")


def read_polygon(path, crs):
    """Geometries of the basin polygon in the coordinate system ``crs``."""
    table = gpd.read_file(path)
    if table.crs is None:
        raise InputError(f"{path}: names no coordinate system")
    if table.empty or not table.geom_type.isin(("Polygon",
                                                "MultiPolygon")).all():
        raise InputError(f"{path}: must hold polygons only")
    return list(table.to_crs(crs).geometry)


def check_elevations(dem, inside, path):
    """Stop at elevations in the basin that cannot be metres."""
    values = dem[inside]
    wrong = values[(values < LOWEST) | (values > HIGHEST)]
    if wrong.size:
        raise InputError(
            f"{path}: {wrong.size} cells of the basin have elevations from "
            f"{wrong.min():g} to {wrong.max():g}, which cannot be metres. "
            "Does the file declare its value for missing data, and is its "
            "unit the metre?")


def check_covered(dem, inside):
    """Stop where the map of 3DEP has no elevation in the polygon. The basin
    would end there."""
    empty = int(np.isnan(dem[inside]).sum())
    if empty:
        raise InputError(
            f"3DEP has no elevation in {empty:,} of the {inside.sum():,} "
            "cells of the polygon: they lie in another country or in the "
            f"sea. {threedep.OWN}")


def between_tiles(found, mask, grid, name="basin",
                  then="Look at the channels there"):
    """What is known of the lines where two tiles of 3DEP meet in the basin:
    how far the two are apart, as a Check, and a note where that may be a step
    in the terrain. Where no basin is found ``mask`` is the polygon, and the
    note has another ``name`` for it and ends in other words."""
    lon, lat, higher = found.beside.T
    x, y = Transformer.from_crs(threedep.MAP_CRS, grid.crs, always_xy=True
                                ).transform(lon, lat)
    rows, cols = (np.floor(v).astype(int) for v in (
        (grid.north - y) / grid.dy, (x - grid.west) / grid.dx))
    there = (rows >= 0) & (rows < grid.rows) & (cols >= 0) & (cols
                                                              < grid.cols)
    there[there] = mask[rows[there], cols[there]]
    apart = np.abs(higher[there])
    median = float(np.median(apart)) if apart.size else 0.0
    largest = float(apart.max(initial=0))
    notes = []
    if largest > STEP:
        at = apart.argmax()
        notes.append(
            f"note: two tiles of the elevation map meet in the {name}, and "
            f"they are not of the same terrain: in {apart.size:,} cells that "
            f"both have they differ by {median:.2f} m in the median and "
            f"{largest:.2f} m at most, at x {x[there][at]:.1f} y "
            f"{y[there][at]:.1f}. There may be a step in the terrain along "
            f"that line. {then}")
    return Check(
        "how far two tiles of the elevation map are apart in the basin, in "
        "the cells that both have",
        {"cells": "cells of the map", "median": "m", "largest": "m"},
        {"cells": apart.size, "median": median, "largest": largest}), notes


def check_true_to_area(geometries, crs):
    """Stop if areas on the grid are not areas on the ground.

    The models take the area of a cell from its size, so a coordinate system
    that stretches the basin gives wrong volumes without a message.
    """
    centre = gpd.GeoSeries(geometries, crs=crs).union_all().centroid
    lon, lat = Transformer.from_crs(crs, 4326, always_xy=True).transform(
        centre.x, centre.y)
    # projection factors are for a point given in the system's own datum
    scale = Proj(crs).get_factors(lon, lat).areal_scale
    if not abs(scale - 1) <= AREA_ERROR:
        raise InputError(
            f"grid.crs: {crs.to_string()} is not true to area at the basin: "
            f"areas come out {scale:.3f} times as large as on the ground. "
            "Use the UTM zone of the basin or an equal-area system")


def terrain_case(config, crop=True, grass="grass", say=None):
    """Build the case and return (case, notes); notes are lines to show.

    The whole DEM is routed. ``crop`` then cuts the case to the basin with
    MARGIN cells around it, as far as the DEM reaches. ``say`` gets each line
    as soon as it is known, so a build that stops here has named its map; then
    ``notes`` is empty.
    """
    options, notes = config.routing, []

    def tell(*lines):
        notes.extend(lines) if say is None else say(*lines)
    polygon = read_polygon(config.basin_polygon, config.crs)
    check_true_to_area(polygon, config.crs)
    found = elevations(config, say)
    tell(*found.notes)
    dem, grid, dem_method = read_dem(found.path, config.crs,
                                     config.resolution, found.scale)
    inside = polygon_cells(polygon, grid)
    check_elevations(dem, inside, found.path)
    if found.map is not None:
        check_covered(dem, inside)
    flow = route(dem, grid, options.channel_area, options.engine, grass)
    tell(f"routing: {flow.engine}")
    try:
        basin = derive_basin(flow, inside, grid, options.min_overlap)
    except BasinError:
        if found.map is not None:
            tell(*between_tiles(found.map, inside, grid, "polygon",
                                "Such a step can lead a river another way"
                                )[1])
        raise
    check_elevations(dem, basin.mask, found.path)
    tell(f"basin: {basin.mask.sum()} cells, {basin.area / 1e6:.2f} km2; the "
         f"polygon has {basin.polygon_area / 1e6:.2f} km2, overlap "
         f"{basin.overlap:.1%}")
    network = build_network(flow, basin.mask, dem, grid, ("dem",),
                            config.channels.shortest_reach)
    problems = outlet_problems(network.outlets, flow.filled, basin.mask,
                               basin.area, options.other_outlets_limit)
    problems += distance_problems(basin.outlet, inside, flow.filled,
                                  options.max_outlet_distance)
    stops = problems and options.on_outlet_problem == "stop"
    outlets = describe_outlets(network.outlets, grid)
    tell(f"network: {len(network.reaches)} reaches, "
         f"{len(network.channel_cells)} channel cells",
         *([] if stops else outlets),       # the error names them
         *_add_channel_properties(network, flow, dem, config.channels))

    checks = looked_at(basin, network.outlets, inside, flow.filled)
    parameters = _parameters(options, config.channels)
    if basin.touches_edge:
        tell("note: the basin touches the edge of the DEM; its boundary "
             "there is the edge and not a divide" + (
                 "" if found.map is None else ". With a larger dem.margin_m "
                 "the map reaches farther, unless 3DEP ends there"))
    if found.map is not None:
        checks["dem.tiles"], more = between_tiles(found.map, basin.mask, grid)
        tell(*more)
        parameters |= _of_3dep(config)
    if stops:
        raise OutletError("\n".join(
            ["the channel network breaks the outlet rule:"]
            + [f"  - {p}" for p in problems + outlets]
            + ["set routing.on_outlet_problem to report to go on anyway"]))
    tell(*(f"outlet rule broken, allowed: {p}" for p in problems))

    fields = {
        "basin_mask": Field(basin.mask.astype("uint8"), ("basin", "dem"),
                            "every cell upstream of the outlet; the polygon "
                            "picks the outlet"),
        "elevation": Field(dem, ("dem",), dem_method),
        "flow_direction": Field(flow.direction, ("dem",), flow.engine),
        "drainage_area": Field(flow.drainage_area, ("dem",),
                               "cell areas summed along the flow directions "
                               "on the whole DEM"),
    }
    if options.engine == "pyflwdir":        # GRASS does not route on it
        fields["elevation_routing"] = Field(
            flow.filled, ("dem",), f"depressions filled, {flow.engine}")
    case = StandardCase(
        name=config.name, grid=grid, fields=fields, network=network,
        sources={"dem": found.source,
                 "basin": file_source(config.basin_polygon,
                                      config.basin_source)},
        parameters=parameters, software={"routing": flow.engine},
        checks=checks)
    return (_crop(case) if crop else case), notes


def _add_channel_properties(network, flow, dem, options):
    """Add slope, width, bank height and Manning's n to the reaches."""
    reaches = network.reaches
    reaches["slope"] = reach_slopes(
        network, dem, partial(downstream_cell, flow.direction),
        options.min_slope)
    area = reaches.drainage_area.to_numpy()
    reaches["width"] = options.geometry.width_at(area)
    reaches["bank_height"] = options.geometry.depth_at(area)
    reaches["manning_n"] = options.manning_n
    low, high = (1e6 * v for v in options.geometry.areas)
    flat = int((reaches.slope == options.min_slope).sum())
    notes = [f"channels: bank height {reaches.bank_height.min():.2f} to "
             f"{reaches.bank_height.max():.2f} m, slope "
             f"{reaches.slope.min():.5f} to {reaches.slope.max():.5f}"]
    if flat:
        notes.append(f"note: {flat} reaches do not descend in the DEM and "
                     f"get the smallest slope, {options.min_slope:g}")
    beyond = [f"{number} drain {what}" for number, what in (
        (int((area < low).sum()), "less"), (int((area > high).sum()), "more"))
        if number]
    if beyond:
        notes.append(f"note: of the {len(area)} reaches "
                     f"{' and '.join(beyond)} than the streams that were "
                     "measured for the hydraulic geometry, "
                     f"{low / 1e6:g} to {high / 1e6:g} km2; their size is "
                     "extrapolated")
    return notes


def _parameters(options, channels):
    chosen = "configuration"
    return {
        "routing.engine": Parameter(options.engine, "", chosen),
        "routing.channel_area_m2": Parameter(options.channel_area, "m2",
                                             chosen),
        "routing.min_overlap": Parameter(options.min_overlap, "1", chosen),
        "routing.other_outlets_limit": Parameter(
            options.other_outlets_limit, "1", chosen),
        "routing.max_outlet_distance": Parameter(
            options.max_outlet_distance, "cells", chosen),
        "routing.on_outlet_problem": Parameter(options.on_outlet_problem, "",
                                               chosen),
        "channels.hydraulic_geometry": Parameter(
            {"region": channels.region,
             "width": list(channels.geometry.width),
             "depth": list(channels.geometry.depth)},
            "m, drainage area in km2", channels.geometry.source),
        "channels.manning_n": Parameter(channels.manning_n, "s m-1/3",
                                        chosen),
        "channels.min_slope": Parameter(channels.min_slope, "m m-1", chosen),
        "channels.shortest_reach_m": Parameter(channels.shortest_reach, "m",
                                               chosen),
    }


def _of_3dep(config):
    chosen = "configuration"
    return {"dem.map": Parameter("3dep", "", chosen),
            "dem.as_of": Parameter(config.dem_as_of or NEWEST, "", chosen),
            "dem.margin_m": Parameter(config.dem_margin, "m", chosen)}


def _crop(case):
    """Cut a case to its basin and MARGIN cells around it."""
    grid = case.grid
    rows, cols = np.nonzero(case.fields["basin_mask"].values)
    top, left = (max(0, int(v.min()) - MARGIN) for v in (rows, cols))
    bottom = min(grid.rows, int(rows.max()) + 1 + MARGIN)
    right = min(grid.cols, int(cols.max()) + 1 + MARGIN)
    case.grid = RegularGrid(grid.crs, grid.west + left * grid.dx,
                            grid.north - top * grid.dy, grid.dx, grid.dy,
                            bottom - top, right - left)
    case.fields = {
        name: Field(item.values[top:bottom, left:right].copy(), item.sources,
                    item.method) for name, item in case.fields.items()}
    for table in (case.network.channel_cells, case.network.outlets):
        table["row"] -= top
        table["col"] -= left
    return case
