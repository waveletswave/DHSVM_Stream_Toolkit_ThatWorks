# =====================================================================
# build_networks.py  -  four Toolkit networks on the PNNL Chiwawa grid
#
# Each variant changes one thing in the one before it:
#
#   asis       standalone_CA/pipeline as it is in the repository
#   outlet     flow routing on the whole DEM, clipped to the basin after
#   cut        cut depth in stream.map.dat = 0.95 x PNNL soil depth
#   pyflwdir   pyflwdir instead of GRASS for the routing
#
# No pipeline file is edited. The variants replace the four routing
# rasters (flow_acc, flow_dir, stream_raster, stream_dir) in a copy of
# the pipeline's output folder and run its later stages again; the cut
# depth is changed in the finished stream.map.dat.
#
# For every variant the script writes an INPUT file that takes only the
# three stream files and Channel.State from the Toolkit and everything
# else from PNNL's Chiwawa case, with a SAVE record at three interior
# points, and the same for PNNL's own network (ref).
#
# terrain.csv also gives the cut depth that 0.95 x soil depth would mean
# on Camp Branch.
#
# Output: $CHI_WORK/{gis,ref,asis,outlet,pyflwdir,inputs,state} and
#         $CHI_WORK/results/{networks,terrain}.csv
#
# Run:  python build_networks.py
# =====================================================================
import csv
import os
import shutil
import subprocess
import sys

import geopandas as gpd
import numpy as np
import pyflwdir
import rasterio
from rasterio.features import shapes
from rasterio.transform import from_origin
from shapely.geometry import shape

from common import (BASELINE, CA_FIXTURE, CELL, CHI, EPSG, ESRI_TO_GRASS, INPUTS, INTERIOR,
                    KM2, NCOLS, NORTH, NROWS, PIPELINE, RESULTS, SOURCE_AREA_M2, SOURCE_CELLS,
                    START_TAG, WEST, WORK, add_save, grid, map_cells, map_columns, recode,
                    set_cut_depth, set_entries)

NODATA = -9999.0
GRASS = os.environ.get("DHSVM_GRASS_SHIM", "/usr/bin/grass")
TRANSFORM = from_origin(WEST, NORTH, CELL, CELL)
ROUTING = ("flow_acc", "flow_dir", "stream_raster", "stream_dir")
LATER_STAGES = ("segments_from_raster.py", "channelclass_standalone.py", "network_files.py",
                "states.py")
STREAMS = "DHSVM_input_streams"


# ----------------------------- inputs of the pipeline -----------------
def write_gis(dem, mask):
    """PNNL's dem.bin and mask.bin as the pipeline's inputs: the whole DEM,
    the basin polygon, and the clipped DEM as the reference footprint."""
    for folder in ("gis", "ref"):
        shutil.rmtree(WORK / folder, ignore_errors=True)
        (WORK / folder).mkdir(parents=True)
    profile = dict(driver="GTiff", height=NROWS, width=NCOLS, count=1, dtype="float32",
                   crs=f"EPSG:{EPSG}", transform=TRANSFORM, nodata=NODATA)
    with rasterio.open(WORK / "gis" / "src.tif", "w", **profile) as dst:
        dst.write(dem, 1)
    with rasterio.open(WORK / "ref" / "elev_clipped.tif", "w", **profile) as dst:
        dst.write(np.where(mask, dem, NODATA).astype("float32"), 1)
    polygons = [shape(s) for s, _ in shapes(mask.astype("uint8"), mask=mask,
                                            transform=TRANSFORM, connectivity=4)]
    gpd.GeoDataFrame(geometry=polygons, crs=f"EPSG:{EPSG}").to_file(WORK / "gis" / "basin.shp")


def stage(command, out):
    """Run one command of the pipeline with its paths set for this case."""
    env = dict(os.environ, DHSVM_INPUTS=str(WORK / "gis"), DHSVM_REF=str(WORK / "ref"),
               DHSVM_OUT=str(out), DHSVM_GRASS_SHIM=GRASS, DHSVM_EPSG=str(EPSG),
               DHSVM_SRC_DEM="src.tif", DHSVM_WATERSHED="basin.shp", DHSVM_CASE="CHI",
               DHSVM_RUN_OUT=str(WORK / "unused"), PYTHONDONTWRITEBYTECODE="1",
               DHSVM_STREAM_SOURCE_AREA_M2=str(SOURCE_AREA_M2))
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    done = subprocess.run(command, cwd=PIPELINE, env=env, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def must(command, out):
    code, text = stage(command, out)
    if code:
        raise SystemExit(f"{command} failed with status {code}\n{text[-3000:]}")
    return text


# ----------------------------- variants --------------------------------
def build_asis():
    """The pipeline end to end. It stops in slope.py when there is no QGIS
    slope to compare with, so the first run is expected to fail; a copy of
    the pipeline's own slope then stands in for the reference."""
    out = WORK / "asis"
    shutil.rmtree(out, ignore_errors=True)
    code, text = stage(["bash", "run_pipeline.sh"], out)
    last = [line for line in text.splitlines() if "Error" in line][-1:]
    print(f"[asis] first run, no reference slope: status {code}: {' '.join(last)[:150]}")
    if code == 0:
        raise SystemExit("[asis] expected the pipeline to stop in slope.py")
    shutil.copy(out / "slope_filled.tif", WORK / "ref" / "stream_slope_filled.tif")
    must(["bash", "run_pipeline.sh"], out)
    return out


def rebuild(name, rasters, mask):
    """Copy the asis folder, put other routing rasters in, clipped to the
    basin, and run the later stages of the pipeline on them."""
    out = WORK / name
    shutil.rmtree(out, ignore_errors=True)
    shutil.copytree(WORK / "asis", out)
    for stem in ("streamfile_attr", "segments", "stream_cells"):
        for old in out.glob(stem + "*"):
            old.unlink()
    for raster in ROUTING:
        with rasterio.open(WORK / "asis" / f"{raster}.tif") as src:
            profile = src.profile
        empty = profile["nodata"] if profile["nodata"] is not None else 0
        data = np.where(mask, rasters[raster], empty).astype(profile["dtype"])
        with rasterio.open(out / f"{raster}.tif", "w", **profile) as dst:
            dst.write(data, 1)
    for script in LATER_STAGES:
        must([sys.executable, script], out)
    return out


def grass_whole_dem():
    """The pipeline's own GRASS step, on the DEM before clipping."""
    out = WORK / "grass_whole_dem"
    must(["bash", "run_hydrology_grass.sh", str(WORK / "gis" / "src.tif"), str(out), GRASS,
          str(SOURCE_CELLS)], out)
    return {name: rasterio.open(out / f"{name}.tif").read(1) for name in ROUTING}


def pyflwdir_whole_dem(dem):
    """pyflwdir on the DEM before clipping, written with GRASS codes and
    the 65535 NoData of the pipeline's stream raster."""
    flow = pyflwdir.from_dem(data=dem.astype("float64"), nodata=NODATA, transform=TRANSFORM,
                             latlon=False)
    area = np.asarray(flow.upstream_area("cell")).astype("float64")
    codes = recode(flow.to_array("d8"), ESRI_TO_GRASS)
    streams = np.where(area >= SOURCE_CELLS, 1, 65535)
    return dict(flow_acc=area, flow_dir=codes, stream_raster=streams, stream_dir=codes)


# ----------------------------- interior points and INPUT files --------
def match_interior(cells, reference):
    """The segment of a network that lies along each interior reach: the one
    with the most reference cells within one cell of it."""
    found = {}
    for ref_segment, name in INTERIOR.items():
        ref = np.array(reference[ref_segment])
        score = []
        for segment, own in cells.items():
            gap = np.abs(ref[:, None, :] - np.array(own)[None, :, :]).max(-1).min(1)
            score.append((int((gap <= 1).sum()), segment))
        found[max(score)[1]] = name
    return found


def write_input(tag, network, stream_map, stream_class, channel_state):
    """The INPUT file of one variant: PNNL's, with other stream files."""
    state = WORK / "state" / tag
    shutil.rmtree(state, ignore_errors=True)
    state.mkdir(parents=True)
    if len(str(state)) + 1 > 85:
        raise SystemExit(f"{state}/ is too long: DHSVM holds a state file name in 128 "
                         "characters (InitModelState.c:57); set a shorter CHI_WORK")
    for item in (CHI / "modelstate").glob("*.State.*.bin"):
        (state / item.name).symlink_to(item)
    shutil.copy(channel_state, state / f"Channel.State.{START_TAG}")
    text = set_entries(BASELINE.read_text(), {
        "Stream Map File": stream_map, "Stream Network File": network,
        "Stream Class File": stream_class, "Initial State Directory": f"{state}/"})
    (INPUTS / f"INPUT.{tag}").write_text(text)


# ----------------------------- summary ---------------------------------
def describe(tag, columns, segments, dem, interior):
    """One line of networks.csv."""
    _, _, length, cut = columns
    outlets = sorted((s for s in segments if s["is_outlet"] == "1"),
                     key=lambda s: -float(s["meanmsq_m2"]))
    main = outlets[0]
    row, col = int(main["tail_row"]), int(main["tail_col"])
    area = {int(s["segid"]): float(s["meanmsq_m2"]) / 1e6 for s in segments}
    ratio = [float(s["slope_tan"]) * float(s["length_m"]) /
             (float(s["z_head"]) - float(s["z_tail"])) for s in segments
             if float(s["meanmsq_m2"]) > 5e7 and int(s["ncells"]) >= 5
             and float(s["z_head"]) > float(s["z_tail"])]
    line = {
        "variant": tag, "segments": len(segments), "map_records": len(length),
        "outlets": len(outlets), "main_outlet_row": row, "main_outlet_col": col,
        "main_outlet_z_m": round(float(dem[row, col]), 2),
        "main_outlet_km2": round(float(main["meanmsq_m2"]) / 1e6, 1),
        "other_outlets_km2": round(sum(float(s["meanmsq_m2"]) for s in outlets[1:]) / 1e6, 1),
        "cut_depth_min_m": round(float(cut.min()), 2),
        "cut_depth_max_m": round(float(cut.max()), 2),
        "slope_over_drop_slope": round(float(np.median(ratio)), 1), "slope_reaches": len(ratio),
    }
    for segment, name in interior.items():
        line[f"{name}_segment"] = segment
        line[f"{name}_km2"] = round(area[segment], 1)
    return line


def write_table(path, lines):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(lines[0]))
        writer.writeheader()
        writer.writerows(lines)


def terrain_table(dem, mask):
    """Soil depth of the pipeline against PNNL's, and how much of the basin
    lies beyond the two caps in soildepth.py (1500 m, 30 degrees)."""
    own = np.fromfile(WORK / "asis" / "DHSVM_input_binaries" / "soildepth.bin",
                      "<f4").reshape(NROWS, NCOLS)[mask]
    pnnl = grid("soild.bin", "<f4")[mask]
    slope = rasterio.open(WORK / "asis" / "slope_filled.tif").read(1)[mask]
    low = np.argwhere(mask & (dem == dem[mask].min()))
    return [dict(item=item, value=value) for item, value in (
        ("basin cells", int(mask.sum())), ("basin area km2", round(mask.sum() * KM2, 2)),
        ("lowest elevation m", round(float(dem[mask].min()), 2)),
        ("cells at the lowest elevation", len(low)),
        ("share above 1500 m %", round(100 * float((dem[mask] > 1500).mean()), 1)),
        ("share steeper than 30 deg (GRASS slope) %", round(100 * float((slope > 30).mean()), 1)),
        ("Toolkit soil depth, median m", round(float(np.median(own)), 2)),
        ("Toolkit soil depth, min m", round(float(own.min()), 2)),
        ("Toolkit soil depth, max m", round(float(own.max()), 2)),
        ("PNNL soil depth, median m", round(float(np.median(pnnl)), 2)),
        ("PNNL soil depth, min m", round(float(pnnl.min()), 2)),
        ("PNNL soil depth, max m", round(float(pnnl.max()), 2)))]


def camp_branch_cut_depth():
    """0.95 x soil depth on the channel cells of the Camp Branch fixture, with
    the soil depth from the pipeline's own function."""
    out = WORK / "camp_branch"
    out.mkdir(exist_ok=True)
    files = [str(p) for p in (CA_FIXTURE / "elev_clipped.tif", CA_FIXTURE / "slope_filled.tif",
                              CA_FIXTURE / "flow_acc.tif", out / "soildepth.bin",
                              out / "soildepth.tif")]
    must([sys.executable, "-c",
          f"import soildepth; soildepth.generate_soildepth(*{files!r})"], out)
    depth = rasterio.open(out / "soildepth.tif").read(1)
    row, col, _, now = map_columns(CA_FIXTURE / "expected" / "stream.map.dat")
    rule = 0.95 * depth[row, col]
    return [dict(item=f"Camp Branch cut depth, {name} m", value=round(float(value), 2))
            for name, value in (("now, max", now.max()), ("0.95 x soil depth, min", rule.min()),
                                ("0.95 x soil depth, median", np.median(rule)),
                                ("0.95 x soil depth, max", rule.max()))]


def main():
    for folder in (INPUTS, RESULTS):
        folder.mkdir(parents=True, exist_ok=True)
    dem, mask = grid("dem.bin", "<f4"), grid("mask.bin", "u1") > 0
    cut = 0.95 * grid("soild.bin", "<f4")
    write_gis(dem, mask)

    build_asis()
    rebuild("outlet", grass_whole_dem(), mask)
    rebuild("pyflwdir", pyflwdir_whole_dem(dem), mask)

    reference = map_cells(CHI / "input" / "stream.map.dat")
    add_save(CHI / "input" / "stream.network.dat", INPUTS / "ref.network.dat", INTERIOR)
    write_input("ref", INPUTS / "ref.network.dat", CHI / "input" / "stream.map.dat",
                CHI / "input" / "stream.class.dat", CHI / "modelstate" /
                f"Channel.State.{START_TAG}")

    lines = []
    for tag, folder, deep in (("asis", "asis", False), ("outlet", "outlet", False),
                              ("cut", "outlet", True), ("pyflwdir", "pyflwdir", True)):
        streams = WORK / folder / STREAMS
        stream_map = streams / "stream.map.dat"
        cells = map_cells(stream_map)
        interior = match_interior(cells, reference)
        if deep:
            stream_map = INPUTS / f"{tag}.map.dat"
            set_cut_depth(streams / "stream.map.dat", stream_map, cut)
        add_save(streams / "stream.network.dat", INPUTS / f"{tag}.network.dat", interior)
        write_input(tag, INPUTS / f"{tag}.network.dat", stream_map, streams / "stream.class.dat",
                    WORK / folder / "modelstate" / "Channel.State.01.01.2016.00.00.00")
        with open(WORK / folder / "segments.csv") as f:
            segments = list(csv.DictReader(f))
        lines.append(describe(tag, map_columns(stream_map), segments, dem, interior))
        shown = {k: v for k, v in lines[-1].items() if k != "variant"}
        print(f"[{tag}] " + ", ".join(f"{k} {v}" for k, v in shown.items()))
    write_table(RESULTS / "networks.csv", lines)
    terrain = terrain_table(dem, mask) + camp_branch_cut_depth()
    write_table(RESULTS / "terrain.csv", terrain)
    for line in terrain:
        print(f"[terrain] {line['item']}: {line['value']}")


if __name__ == "__main__":
    main()
