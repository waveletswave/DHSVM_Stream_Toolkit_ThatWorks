"""casewright: input cases for distributed hydrological models.

One configuration file describes a basin, a grid and a period. From it the
package will build a model-neutral standard case, and an adapter per model
(DHSVM and EF5/CREST first) will write that case in the model's own format.
"""

from importlib.metadata import version

__version__ = version("casewright")
