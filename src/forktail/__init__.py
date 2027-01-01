"""Forktail: input cases for distributed hydrological models.

One configuration file describes a basin, a grid and a period. From it the
package will build a model-neutral standard case, and an adapter per model
(DHSVM and EF5/CREST first) will write that case in the model's own format.
"""

import os
from importlib.metadata import metadata, version

import pyproj

# PROJ may fetch no corrections of coordinates from cdn.proj.org: a case would
# depend on whether that address can be reached. conda turns it on wherever
# its package proj is installed. pyproj has read the variable by now.
os.environ["PROJ_NETWORK"] = "OFF"
pyproj.network.set_network_enabled(False)

__version__ = version("forktail")
ADDRESS = dict(line.split(", ", 1) for line in metadata("forktail").get_all(
    "Project-URL"))["Repository"]
