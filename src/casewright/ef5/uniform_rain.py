"""A test of EF5's terrain files: does the rain of the basin arrive?

Uniform rain falls for one hour on an impervious basin, and EF5 (CREST with
kinematic wave routing) must bring its volume to the outlet. The control file
follows tests/mass_balance/basin_test.py of chrimerss/EF5 (public domain).
"""

import csv
import os
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from casewright.ef5.check import run_ef5
from casewright.ef5.terrain import NODATA, write_ascii, write_terrain

STEP = 900              # s
BEGIN = datetime(2023, 6, 1)

CONTROL = """[Basic]
DEM={d}/dem.asc
DDM={d}/ddm.asc
FAM={d}/fam.asc
PROJ=LAEA
ESRIDDM=true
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
FREQ=1d
LOC={d}/pet
NAME=PET_YYYYMMDD.asc
[Gauge outlet]
CELLX={col}
CELLY={row}
OUTPUTTS=true
[Basin B]
GAUGE=outlet
[CrestParamSet C]
GAUGE=outlet
WM=10
B=0.5
IM=100
KE=0
FC=1000
IWU=100
[KWParamSet R]
GAUGE=outlet
UNDER=10
LEAKI=0.1
TH=50
ISU=0
ALPHA=2.0
BETA=0.6
ALPHA0=0.1
[Task T]
STYLE=SIMU
MODEL=CREST
ROUTING=KW
BASIN=B
PRECIP=P
PET=PET
OUTPUT={d}/
PARAM_SET=C
ROUTING_PARAM_SET=R
TIMESTEP=15u
TIME_BEGIN={begin:%Y%m%d%H%M}
TIME_END={end:%Y%m%d%H%M}
[Execute]
TASK=T
"""


def write_uniform_rain(case, folder, rain=10.0, days=10):
    """Write the test into ``folder``: ``rain`` mm in the first hour of
    ``days`` days. Every forcing file is there, the dry ones as links to one
    grid of zeros. Returns the control file."""
    folder = Path(folder).resolve()
    row, col = write_terrain(case, folder)
    mask = case.fields["basin_mask"].values == 1
    end = BEGIN + timedelta(days=days)
    for name in ("precip", "pet"):
        (folder / name).mkdir()
    write_ascii(folder / "zeros.asc", np.where(mask, 0, NODATA), case.grid,
                "%d")
    write_ascii(folder / "precip" / f"P_{BEGIN:%Y%m%d}01.asc",
                np.where(mask, rain, NODATA), case.grid, "%g")
    for hour in range(2, days * 24 + 1):
        time = BEGIN + timedelta(hours=hour)
        os.symlink(folder / "zeros.asc",
                   folder / "precip" / f"P_{time:%Y%m%d%H}.asc")
    for day in range(1, days + 1):
        time = BEGIN + timedelta(days=day)
        os.symlink(folder / "zeros.asc",
                   folder / "pet" / f"PET_{time:%Y%m%d}.asc")
    control = folder / "control.txt"
    control.write_text(CONTROL.format(d=folder, row=row, col=col,
                                      begin=BEGIN, end=end))
    return control


def run_uniform_rain(program, case, folder, rain=10.0, days=10):
    """Write and run the test; return the outlet volume over the rain."""
    control = write_uniform_rain(case, folder, rain, days)
    run_ef5(program, control)
    with open(control.parent / "ts.outlet.crest.csv") as f:
        flow = [float(line[1]) for line in list(csv.reader(f))[1:]]
    cells = int((case.fields["basin_mask"].values == 1).sum())
    volume = rain / 1000 * cells * case.grid.dx * case.grid.dy
    return sum(flow) * STEP / volume
