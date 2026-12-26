"""Terrain and channel network of a standard case, from a configuration."""

import hashlib
from functools import partial

import geopandas as gpd
import numpy as np
import rasterio
from pyproj import Proj, Transformer
from rasterio.transform import Affine, array_bounds, from_origin
from rasterio.warp import Resampling, reproject, transform_bounds

from casewright.basin import (OutletError, derive_basin, describe_outlets,
                              distance_problems, outlet_problems,
                              polygon_cells)
from casewright.channels import reach_slopes
from casewright.grid import RegularGrid
from casewright.network import build_network
from casewright.routing import downstream_cell, route
from casewright.standard_case import Field, Parameter, Source, StandardCase

MARGIN = 1      # cells of terrain kept around the basin in the case
AREA_ERROR = 0.01   # largest error in area from the coordinate system
# Wider than the land surface of the Earth, in m
LOWEST, HIGHEST = -500.0, 9000.0


class InputError(Exception):
    """An input file is there and cannot be used."""


def read_dem(path, crs, resolution):
    """Return (elevation, grid, method) in the wanted coordinate system.

    A DEM that has the coordinate system and cell size already is taken as
    it is, on its own cells. Any other is resampled to cells whose edges are
    multiples of the cell size, by bilinear interpolation (which averages
    when the new cells are larger). Cells without data are NaN. A raster
    stored from south to north is turned.
    """
    with rasterio.open(path) as src:
        if src.crs is None:
            raise InputError(f"{path}: names no coordinate system")
        values = src.read(1, masked=True).astype("float32").filled(np.nan)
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
        out = np.full(shape, np.nan, dtype="float32")
        reproject(values, out, src_transform=t, src_crs=src.crs,
                  src_nodata=np.nan, dst_transform=transform, dst_crs=crs,
                  dst_nodata=np.nan, resampling=Resampling.bilinear,
                  tolerance=0)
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


def terrain_case(config, crop=True, grass="grass"):
    """Build the case and return (case, notes); notes are lines to show.

    The whole DEM is routed. ``crop`` then cuts the case to the basin with
    MARGIN cells around it, as far as the DEM reaches.
    """
    options = config.routing
    polygon = read_polygon(config.basin_polygon, config.crs)
    check_true_to_area(polygon, config.crs)
    dem, grid, dem_method = read_dem(config.dem_path, config.crs,
                                     config.resolution)
    inside = polygon_cells(polygon, grid)
    check_elevations(dem, inside, config.dem_path)
    flow = route(dem, grid, options.channel_area, options.engine, grass)
    basin = derive_basin(flow, inside, grid, options.min_overlap)
    check_elevations(dem, basin.mask, config.dem_path)
    network = build_network(flow, basin.mask, dem, grid, ("dem",),
                            config.channels.shortest_reach)
    note = _add_channel_properties(network, flow, dem, config.channels)

    problems = outlet_problems(network.outlets, flow.filled, basin.mask,
                               basin.area, options.other_outlets_limit)
    problems += distance_problems(basin.outlet, inside, flow.filled,
                                  options.max_outlet_distance)
    notes = [f"routing: {flow.engine}",
             f"basin: {basin.mask.sum()} cells, {basin.area / 1e6:.2f} km2; "
             f"the polygon has {basin.polygon_area / 1e6:.2f} km2, overlap "
             f"{basin.overlap:.1%}",
             f"network: {len(network.reaches)} reaches, "
             f"{len(network.channel_cells)} channel cells",
             *describe_outlets(network.outlets, grid)]
    notes += note
    if basin.touches_edge:
        notes.append("note: the basin touches the edge of the DEM; its "
                     "boundary there is the edge and not a divide")
    if problems and options.on_outlet_problem == "stop":
        raise OutletError("\n".join(
            ["the channel network breaks the outlet rule:"]
            + [f"  - {p}" for p in
               problems + describe_outlets(network.outlets, grid)]
            + ["set routing.on_outlet_problem to report to go on anyway"]))
    notes += [f"outlet rule broken, allowed: {p}" for p in problems]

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
        sources={"dem": _source(config.dem_path, config.dem_source),
                 "basin": _source(config.basin_polygon,
                                  config.basin_source)},
        parameters=_parameters(options, config.channels),
        software={"routing": flow.engine})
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
    outside = int(((area < low) | (area > high)).sum())
    flat = int((reaches.slope == options.min_slope).sum())
    notes = [f"channels: bank height {reaches.bank_height.min():.2f} to "
             f"{reaches.bank_height.max():.2f} m, slope "
             f"{reaches.slope.min():.5f} to {reaches.slope.max():.5f}"]
    if flat:
        notes.append(f"note: {flat} reaches do not descend in the DEM and "
                     f"get the smallest slope, {options.min_slope:g}")
    if outside:
        notes.append(f"note: {outside} reaches drain less or more than the "
                     f"data behind the hydraulic geometry ({low / 1e6:g} to "
                     f"{high / 1e6:g} km2); their size is extrapolated")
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


def _source(path, described):
    title, version, licence = described
    return Source(title or path.name, version or "not stated",
                  licence or "not stated", sha256=_checksum(path))


def _checksum(path):
    """sha256 of a file, or of the names and contents of a folder."""
    if path.is_dir():
        total = hashlib.sha256()
        for item in sorted(p for p in path.rglob("*") if p.is_file()):
            total.update(f"{item.relative_to(path)}\0{_checksum(item)}\n"
                         .encode())
        return total.hexdigest()
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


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
