"""Forktail: input cases for distributed hydrological models.

One configuration file describes a basin, a grid and a period. From it the
package will build a model-neutral standard case, and an adapter per model
(DHSVM and EF5/CREST first) will write that case in the model's own format.
"""

from importlib.metadata import metadata, version

__version__ = version("forktail")
ADDRESS = dict(line.split(", ", 1) for line in metadata("forktail").get_all(
    "Project-URL"))["Repository"]
