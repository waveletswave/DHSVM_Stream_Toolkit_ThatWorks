# =====================================================================
# ef5_uniform_rain.py  -  can EF5 route on the UTM grids DHSVM uses?
#
# Ten millimetres of rain fall on an impervious basin in one hour; EF5
# (CREST, kinematic wave, 15-minute steps, ten days) must deliver that
# volume at the outlet, and every basin cell must drain to it. D8 comes
# from pyflwdir on the clipped DEM; the DEM, direction and accumulation
# grids are written as ArcInfo ASCII.
#
# EF5 documents two values of PROJ, GEOGRAPHIC and LAEA. With LAEA it
# takes cell lengths and areas from the cell size alone, so a UTM grid
# works as long as the gauge is given by column and row (CELLX, CELLY)
# and PET is supplied.
#
#   chiwawa_esri      Chiwawa 90 m, ESRI codes (ESRIDDM=true)
#   chiwawa_own       the same with EF5's own codes (ESRIDDM=false)
#   chiwawa_grass     GRASS codes passed off as EF5's own: wrong on purpose
#   chiwawa_norain    the rain file is missing: wrong on purpose
#   camp_branch_esri  Camp Branch 28 m (the pipeline's test fixture)
#
# The control file follows tests/mass_balance/basin_test.py of
# chrimerss/EF5 (public domain).
#
# Output: $CHI_WORK/results/ef5_uniform_rain.csv
#
# Run after build_networks.py:  python ef5_uniform_rain.py
# =====================================================================
import csv
import re
import shutil
import subprocess

import numpy as np
import pyflwdir
import rasterio

from common import CA_FIXTURE, EF5, ESRI_TO_EF5, ESRI_TO_GRASS, OFFSET, RESULTS, WORK, recode

NODATA = -9999
RAIN_MM = 10.0
STEP_S = 900

CONTROL = """[Basic]
DEM={d}/dem.asc
DDM={d}/ddm.asc
FAM={d}/fam.asc
PROJ=LAEA
ESRIDDM={esri}
SELFFAM=true
[PrecipForcing P]
TYPE=ASC
UNIT=mm/h
FREQ=1h
LOC={d}/precip
NAME=P_YYYYMMDDHH.asc
[PETForcing PET]
TYPE=ASC
UNIT=mm/h
FREQ=1m
LOC={d}/pet
NAME=PET_MM.asc
[Gauge out]
cellx={col}
celly={row}
outputts=true
[Basin B]
gauge=out
[CrestParamSet PC]
gauge=out
wm=10
b=0.5
im=100
ke=0
fc=1000
iwu=100
[KWParamSet R]
gauge=out
under=10
leaki=0.1
th=50
isu=0
alpha=2.0
beta=0.6
alpha0=0.1
[Task T]
STYLE=SIMU
MODEL=CREST
ROUTING=KW
BASIN=B
PRECIP=P
PET=PET
OUTPUT={d}/
PARAM_SET=PC
ROUTING_PARAM_SET=R
TIMESTEP=15u
TIME_BEGIN=202306010000
TIME_END=202306110000
[Execute]
TASK=T
"""


class Basin:
    """A clipped DEM with its D8 directions (ESRI codes), accumulation in
    cells, and outlet cell."""

    def __init__(self, path):
        with rasterio.open(path) as src:
            self.dem = src.read(1).astype("float64")
            self.transform, nodata = src.transform, src.nodata
        self.mask = self.dem != nodata
        self.cell = self.transform.a
        flow = pyflwdir.from_dem(data=self.dem, nodata=nodata, transform=self.transform,
                                 latlon=False, outlets="min")
        self.d8 = flow.to_array("d8").astype(int)
        self.area = np.asarray(flow.upstream_area("cell")).astype("float64")
        pits = [divmod(int(i), self.mask.shape[1]) for i in flow.idxs_pit]
        self.outlet = max(pits, key=lambda p: self.area[p])
        # EF5 needs a direction in the outlet cell: point it out of the basin
        row, col = self.outlet
        self.d8[row, col] = next(k for k, (r, c) in OFFSET.items()
                                 if not self.inside(row + r, col + c))

    def inside(self, row, col):
        rows, cols = self.mask.shape
        return 0 <= row < rows and 0 <= col < cols and bool(self.mask[row, col])

    def write(self, path, data, fmt):
        """ArcInfo ASCII, NoData outside the basin."""
        rows, cols = self.mask.shape
        with open(path, "w") as f:
            f.write(f"ncols {cols}\nnrows {rows}\nxllcorner {self.transform.c:.6f}\n"
                    f"yllcorner {self.transform.f - self.cell * rows:.6f}\n"
                    f"cellsize {self.cell:.10f}\nNODATA_value {NODATA}\n")
            np.savetxt(f, np.where(self.mask, data, NODATA), fmt=fmt)


def simulate(name, basin, codes, esri, rain=True):
    """Write one EF5 case, run it, and return its line of the table."""
    d = WORK / "ef5" / name
    shutil.rmtree(d, ignore_errors=True)
    for folder in ("precip", "pet"):
        (d / folder).mkdir(parents=True)
    basin.write(d / "dem.asc", basin.dem, "%.2f")
    basin.write(d / "ddm.asc", codes, "%d")
    basin.write(d / "fam.asc", basin.area, "%d")
    if rain:
        np_rain = np.full(basin.mask.shape, RAIN_MM)
        basin.write(d / "precip" / "P_2023060101.asc", np_rain, "%g")
    for month in (6, 7):
        basin.write(d / "pet" / f"PET_{month:02d}.asc", np.zeros(basin.mask.shape), "%d")
    row, col = basin.outlet
    (d / "control.txt").write_text(CONTROL.format(d=d, esri=str(esri).lower(), row=row, col=col))
    with open(d / "log", "w") as log:
        code = subprocess.run([str(EF5), str(d / "control.txt")], stdout=log,
                              stderr=subprocess.STDOUT).returncode
    text = (d / "log").read_text(errors="replace")
    walked = re.search(r"Walked (\d+) \(out of (\d+)\)", text)
    with open(d / "ts.out.crest.csv") as f:
        flow = [float(r[1]) for r in list(csv.reader(f))[1:]]
    cells = int(basin.mask.sum())
    volume = RAIN_MM / 1000 * cells * basin.cell ** 2
    line = dict(case=name, exit=code, basin_cells=cells,
                cells_to_outlet=walked.group(1) if walked else "",
                outlet_volume_over_rain=f"{sum(flow) * STEP_S / volume:.4f}",
                peak_m3s=f"{max(flow):.1f}",
                missing_rain_messages=text.count("Missing precip file"))
    print(line, flush=True)
    return line


def main():
    if not EF5.is_file():
        raise SystemExit(f"no EF5 executable at {EF5}; run setup.sh or set EF5_BIN")
    chiwawa = Basin(WORK / "ref" / "elev_clipped.tif")
    camp_branch = Basin(CA_FIXTURE / "elev_clipped.tif")
    lines = [
        simulate("chiwawa_esri", chiwawa, chiwawa.d8, True),
        simulate("chiwawa_own", chiwawa, recode(chiwawa.d8, ESRI_TO_EF5), False),
        simulate("chiwawa_grass", chiwawa, recode(chiwawa.d8, ESRI_TO_GRASS), False),
        simulate("chiwawa_norain", chiwawa, chiwawa.d8, True, rain=False),
        simulate("camp_branch_esri", camp_branch, camp_branch.d8, True),
    ]
    RESULTS.mkdir(parents=True, exist_ok=True)
    with open(RESULTS / "ef5_uniform_rain.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(lines[0]))
        writer.writeheader()
        writer.writerows(lines)


if __name__ == "__main__":
    main()
