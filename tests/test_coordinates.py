"""PROJ fetches nothing from the network, whatever the environment says.

It can take corrections of coordinates from cdn.proj.org, and conda turns
that on wherever its package proj is installed. A case would then depend on
whether that address can be reached.
"""

import os
import subprocess
import sys

import pytest

# PROJ has a grid for the way from NAD83, the system of the maps, to WGS 84.
# Without it the two are the same, here at Cane Creek.
PLACES = """
import pyproj
from rasterio.warp import transform
for system in ("EPSG:4269", "EPSG:4326"):
    (x,), (y,) = transform(system, "EPSG:32617", [-79.2], [36.0])
    print(x, y, *pyproj.Transformer.from_crs(
        system, "EPSG:32617", always_xy=True).transform(-79.2, 36.0))
"""


def places(*lines):
    # nothing listens at this address, because a test uses no network
    return subprocess.run(
        [sys.executable, "-c", "\n".join(lines) + PLACES], text=True,
        capture_output=True, env={
            **os.environ, "PROJ_NETWORK": "ON",
            "PROJ_NETWORK_ENDPOINT": "http://127.0.0.1:9"})


@pytest.mark.parametrize("before", ["", "import pyproj",
                                    "import rasterio.warp"])
def test_no_grid_is_fetched(before):
    ran = places(before, "import forktail")
    assert ran.returncode == 0, ran.stderr
    nad83, wgs84 = ran.stdout.splitlines()
    assert nad83 == wgs84


def test_without_forktail_it_is():
    """or the test above would show nothing"""
    assert "us_noaa_nchpgn.tif" in places().stderr
