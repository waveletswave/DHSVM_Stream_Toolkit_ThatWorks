# =====================================================================
# common.py  -  shared by the Chiwawa and EF5 scripts of this folder
#
# Where things are, the model grid, the D8 codes, and the readers and
# writers for the DHSVM text files. Everything the scripts create goes to
# one work folder outside the repository.
#
#   CHI_WORK      work folder                  (default ~/chiwawa_ef5)
#   WADER_DIR     wader checkout               (default $CHI_WORK/wader)
#   WADER_CACHE   DHSVM build and case cache   (default $CHI_WORK/cache)
#   EF5_BIN       EF5 executable               (default $CHI_WORK/ef5_fork/bin/ef5)
# =====================================================================
import os
import re
from pathlib import Path

import numpy as np

TOOLKIT = Path(__file__).resolve().parents[3]
PIPELINE = TOOLKIT / "standalone_CA" / "pipeline"
CA_FIXTURE = TOOLKIT / "standalone_CA" / "tests" / "fixtures" / "CA_28m"
RECORD = TOOLKIT / "docs" / "audit" / "chiwawa_ef5_2026_12_25"

WORK = Path(os.environ.get("CHI_WORK", Path.home() / "chiwawa_ef5")).resolve()
WADER = Path(os.environ.get("WADER_DIR", WORK / "wader")).resolve()
CACHE = Path(os.environ.get("WADER_CACHE", WORK / "cache")).resolve()
EF5 = Path(os.environ.get("EF5_BIN", WORK / "ef5_fork" / "bin" / "ef5")).resolve()

CASE = CACHE / "cases" / "chiwawa-e6f333d"          # layout of wader's fetch.py
CHI = CASE / "TestCase" / "Chiwawa"
BASELINE = CHI / "INPUT.Chiwawa.Baseline"
DHSVM = CACHE / "dhsvm" / "e6f333d" / "bin" / "DHSVM"
INPUTS = WORK / "inputs"                            # the INPUT files the scripts write
RESULTS = WORK / "results"

# The PNNL Chiwawa grid: [AREA] and [TIME] of its INPUT file, UTM zone 10N.
NROWS, NCOLS, CELL = 425, 300, 90.0
WEST, NORTH, EPSG = 651368.575710976, 5338622.09046602, 32610
KM2 = CELL * CELL / 1e6
START_TAG = "10.01.1970.00.00.00"                   # Model Start in state file names

# Channel initiation: 0.405 km2 = 50 cells, the support area of the runs.
SOURCE_AREA_M2 = 405000.0
SOURCE_CELLS = 50

# D8 codes. OFFSET maps an ESRI code to (row step, column step).
OFFSET = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1),
          16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}
ESRI_TO_GRASS = {1: 8, 2: 7, 4: 6, 8: 5, 16: 4, 32: 3, 64: 2, 128: 1}
ESRI_TO_EF5 = {1: 1, 128: 2, 64: 3, 32: 4, 16: 5, 8: 6, 4: 7, 2: 8}

# Interior points: reaches of the PNNL network whose drainage area hardly
# changes along the reach, about 259, 113 and 30 km2.
INTERIOR = {338: "p250", 148: "p110", 199: "p30"}


def recode(d8, table, fill=0):
    """ESRI direction codes rewritten with another code table."""
    out = np.full(d8.shape, fill, dtype=np.int32)
    for esri, code in table.items():
        out[d8 == esri] = code
    return out


def grid(name, dtype):
    """One of the PNNL Chiwawa binaries, row 0 in the north."""
    return np.fromfile(CHI / "input" / name, dtype).reshape(NROWS, NCOLS)


def records(path):
    """The data lines of a DHSVM table, split into fields."""
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if fields and fields[0].isdigit():
            yield line, fields


def map_cells(path):
    """stream.map.dat as {segment: [(row, col), ...]}."""
    cells = {}
    for _, f in records(path):
        cells.setdefault(int(f[2]), []).append((int(f[1]), int(f[0])))
    return cells


def map_columns(path):
    """Row, column, length and cut depth of every stream.map.dat record."""
    rec = [(int(f[1]), int(f[0]), float(f[3]), float(f[4])) for _, f in records(path)]
    row, col, length, cut = (np.array(c) for c in zip(*rec))
    return row, col, length, cut


def set_cut_depth(src, dst, depth):
    """Copy a stream.map.dat with the cut depth column replaced by
    depth[row, col]; the other columns are kept."""
    out = []
    for line in Path(src).read_text().splitlines():
        f = line.split()
        if f and f[0].isdigit():
            cut = float(depth[int(f[1]), int(f[0])])
            line = (f"{f[0]:>6}{f[1]:>6}{f[2]:>6}{float(f[3]):11.4f}{cut:10.4f}"
                    f"{float(f[5]):10.4f}{f[6]:>11}")
        out.append(line)
    Path(dst).write_text("\n".join(out) + "\n")


def add_save(src, dst, names):
    """Copy a stream.network.dat with SAVE "<name>" added to the segments in
    names ({segment: name}); a segment that has a SAVE field keeps its own."""
    out = []
    for line in Path(src).read_text().splitlines():
        f = line.split()
        if f and f[0].isdigit() and int(f[0]) in names and "SAVE" not in line:
            line = f'{line.rstrip()}   SAVE "{names[int(f[0])]}"'
        out.append(line)
    Path(dst).write_text("\n".join(out) + "\n")


def set_entries(text, entries):
    """An INPUT file's text with the given entries replaced; each key must
    occur, and only its first occurrence is changed (DHSVM uses that one)."""
    for key, value in entries.items():
        found = re.search(rf"(?m)^{re.escape(key)}\s*=\s*([^#\n]*)", text)
        if not found:
            raise SystemExit(f"no entry {key!r} in the INPUT file")
        text = f"{text[:found.start(1)]}{value}   {text[found.end(1):]}"
    return text


def streamflow(run):
    """Streamflow.Only of a run: the time stamps, and {name: m3 per step}."""
    path = CASE / "run" / run / "output" / "Streamflow.Only"
    lines = path.read_text().splitlines()
    names = [n.strip('"') for n in lines[0].split()[1:]]
    stamps, rows = [], []
    for line in lines[1:]:
        f = line.split()
        if len(f) == len(names) + 1:
            stamps.append(f[0])
            rows.append([float(v) for v in f[1:]])
    return stamps, dict(zip(names, np.array(rows).T))
