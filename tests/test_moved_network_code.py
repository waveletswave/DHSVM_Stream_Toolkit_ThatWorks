"""The network code moved from standalone_CA gives the audited files.

The five rasters and the expected files are the Camp Branch regression
fixture of the standalone pipeline; its README says where they come from.
"""

import csv
import os
import subprocess
import sys
from pathlib import Path

import pytest

from casewright import segments
from casewright.dhsvm import channel_classes, stream_files

FIXTURE = (Path(__file__).resolve().parents[1] / "standalone_CA" / "tests"
           / "fixtures" / "CA_28m")


@pytest.fixture(scope="module")
def out(tmp_path_factory):
    out = tmp_path_factory.mktemp("camp_branch")
    dem, stream = FIXTURE / "elev_clipped.tif", FIXTURE / "stream_raster.tif"
    segments.run(dem, FIXTURE / "slope_filled.tif", FIXTURE / "flow_acc.tif",
                 stream, FIXTURE / "stream_dir.tif", out / "segments.shp",
                 out / "segments.csv", out / "stream_cells.csv", 32617)
    channel_classes.channelclassfun(out / "segments.shp", out)
    stream_files.run(out / "segments.shp", out / "stream_cells.csv", dem,
                     stream, out)
    return out


@pytest.mark.parametrize("name", ["stream.class.dat", "stream.map.dat",
                                  "stream.network.dat"])
def test_stream_files_are_byte_identical(name, out):
    assert ((out / name).read_bytes()
            == (FIXTURE / "expected" / name).read_bytes())


@pytest.mark.parametrize("name", ["segments.csv", "stream_cells.csv"])
def test_tables_agree_value_by_value(name, out):
    with open(out / name) as a, open(FIXTURE / "expected" / name) as b:
        got, expected = list(csv.DictReader(a)), list(csv.DictReader(b))
    assert len(got) == len(expected)
    for g, e in zip(got, expected):
        assert g.keys() == e.keys()
        assert [float(v) for v in g.values()] == pytest.approx(
            [float(v) for v in e.values()], rel=1e-9, abs=1e-9, nan_ok=True)


def test_import_reads_no_settings_and_writes_nothing(tmp_path):
    """The old modules took their paths from DHSVM_* variables and created
    the output folder when they were imported."""
    env = dict(os.environ, DHSVM_OUT=str(tmp_path / "made"),
               DHSVM_EPSG="not a number")
    subprocess.run(
        [sys.executable, "-c", "import casewright.segments, "
         "casewright.dhsvm.channel_classes, casewright.dhsvm.stream_files"],
        cwd=tmp_path, env=env, check=True)
    assert not list(tmp_path.iterdir())
