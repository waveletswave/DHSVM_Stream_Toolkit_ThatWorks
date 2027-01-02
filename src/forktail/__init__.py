"""Forktail: complete input for distributed hydrologic models.

One configuration file describes a basin, a grid and a period. From it the
package builds a model-independent standard case, and the adapter of a model
(DHSVM, EF5/CREST) writes the input of that model from the case.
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
