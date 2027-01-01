"""The two cases that the figures show, made from public data.

Chiwawa River in Washington is built whole, in cells of 90 m and for two
months of 2012. Its boundary is the outline of the basin mask of PNNL's
example for DHSVM, which is fetched here. Of Cane Creek in North Carolina, the
basin of section 7 of docs/quick_start.md, the figures need only the terrain.
"""

import shutil
import sys
import urllib.request
from pathlib import Path

import geopandas as gpd
import numpy as np
import yaml
from rasterio.features import shapes
from rasterio.transform import from_origin
from shapely.geometry import shape

from forktail.cli import main
from forktail.config import load_config, template_text

ROOT = Path(__file__).resolve().parents[2]
MASK = ("https://raw.githubusercontent.com/pnnl/DHSVM-PNNL/e6f333d/"
        "TestCase/Chiwawa/input/mask.bin")      # 425 rows of 300 cells
# what differs from the example of `forktail init`
CASES = {
    "chiwawa": {
        "case": {"name": "chiwawa", "cache_dir": "../cache"},
        "basin": {"polygon": "basin.gpkg"},
        "grid": {"crs": "EPSG:32610", "resolution": 90},
        "dem": {"as_of": "2025-08-13"},
        "routing": {"channel_area_m2": 405000, "max_stranded_share": 0.03},
        "channels": {"hydraulic_geometry": "pacific_mountain_system"},
        "soil": {"missing_in_basin": "nearest"},
        "vegetation": {"year": 2012},
        "period": {"start": "2012-10-01T08:00", "end": "2012-12-01T08:00"},
        "models": {"dhsvm": {"time_zone_meridian": -120}}},
    "cane_creek": {
        "case": {"name": "cane_creek", "cache_dir": "../cache"},
        "basin": {"polygon": "basin.geojson"},
        "grid": {"crs": "EPSG:32617", "resolution": 30},
        "dem": {"as_of": "2024-06-11"},
        "routing": {"channel_area_m2": 100000},
        "channels": {"hydraulic_geometry": "appalachian_highlands"},
        "soil": {"missing_in_basin": "nearest"},
        "vegetation": {"year": 2019},
        "period": {"start": "2019-10-01T05:00", "end": "2019-11-01T05:00"},
        "models": {"dhsvm": {"time_zone_meridian": -75}}}}


def changed(data, changes):
    """``data`` with the values of ``changes``, section by section."""
    return data | {key: changed(data[key], value) if isinstance(value, dict)
                   else value for key, value in changes.items()}


def boundary(name, path):
    """Write the boundary of a case to ``path``."""
    if name == "cane_creek":
        shutil.copy(ROOT / "docs" / "examples" / "cane_creek.geojson", path)
        return
    with urllib.request.urlopen(MASK) as answer:
        mask = np.frombuffer(answer.read(), "u1").reshape(425, 300)
    where = from_origin(651368.575710976, 5338622.09046602, 90, 90)
    gpd.GeoSeries([shape(part) for part, _ in shapes(
        (mask > 0).astype("u1"), mask > 0, transform=where)],
        crs="EPSG:32610").to_file(path)


def configuration(folder, name):
    """The configuration of a case in ``folder``, and its boundary; both are
    written the first time."""
    there = folder / name
    path = there / "forktail.yaml"
    if not path.exists():
        there.mkdir(parents=True, exist_ok=True)
        data = changed(yaml.safe_load(template_text()), CASES[name])
        boundary(name, there / data["basin"]["polygon"])
        path.write_text(yaml.safe_dump(data, sort_keys=False))
    return load_config(path)


def built(folder, name):
    """The same of a case that is built, which needs the network once."""
    config = configuration(folder, name)
    if not config.output_dir.exists() and main(
            ["build", str(folder / name / "forktail.yaml")]):
        sys.exit(f"{name} is not built")
    return config
