"""EF5's parameters for CREST and for kinematic wave routing.

Each is a number for the whole basin, a raster of the user, or DERIVED: made
from the soil, the channels and the vegetation of the case (parameters.py).
None of them is calibrated, and a published set does not fit without a look:

- Here a channel carries Q m3/s on the area ``alpha`` Q ^ ``beta`` in m2, and
  a hillside q m2/s at the depth ``alpha0`` q ^ 0.6 in m (KinematicRoute.cpp:
  277-300, 348-406 at ac5b513). EF5's manual and Flamig et al. (2020) write
  Q = alpha A ^ beta. In steady rain the water in the model is that of the
  first (docs/audit/ef5_input_set_2026_12_28.md).
- The routing parameters belong to a cell size, as Flamig et al. say of
  theirs, which are for 1 km.
- ``fc`` is not the field capacity. It is the rate, mm/h, at which the runoff
  of a wet soil goes to the interflow; what is more stays on the ground
  (CRESTModel.cpp:218-232).
- Interflow moves ``leaki`` x ``under`` x the root of the slope, in m/s, where
  EF5 takes the slope from elevations in whole metres and at least 1 m for a
  cell (KinematicRoute.cpp:518-592, BasicGrids.cpp:940-1076). But a cell that
  drains into a channel gives it the share ``leaki`` in every step, however
  small ``under`` is (lines 541-592). On Camp Branch 8 to 15% of the cells do.

EF5 changes a value that it cannot use without a word, such as a ``b`` below
0 to 1 (CRESTModel.cpp:338-371, KinematicRoute.cpp:467-493). The limits here
keep a value away from there, and catch another unit.

Two more are not the user's. ``TH`` makes the channels: a cell is one where
more cells drain through it than that, so a grid makes them those of the
network. ``ISU``, the interflow at the start, holds the amount in mm divided
by the seconds of a step, whatever its name says; it is always 0.
"""

from dataclasses import dataclass

DERIVED = "derived"
CREST, ROUTING = "CrestParamSet", "KWParamSet"      # sections of EF5


@dataclass(frozen=True)
class Parameter:
    """A parameter of EF5, and what it may be."""

    section: str
    units: str
    meaning: str
    lowest: float
    highest: float
    derivable: bool = False     # may be DERIVED
    raster: bool = True         # may be a raster

    def problem(self, value):
        """What is wrong with ``value``, or None."""
        if self.lowest <= value <= self.highest:
            return None
        return f"must be from {self.span()}, got {value:g}"

    def span(self):
        units = "" if self.units == "1" else f" {self.units}"
        return f"{self.lowest:g} to {self.highest:g}{units}"


# Two that make one equation: derived together or given together.
PAIRS = (("under", "leaki"), ("alpha", "beta"))

PARAMETERS = {
    "wm": Parameter(CREST, "mm", "the most water that plants can take from "
                    "the soil", 1, 5000, derivable=True),
    "b": Parameter(CREST, "1", "exponent of the infiltration curve", 0, 50,
                   derivable=True),
    "im": Parameter(CREST, "%", "share that is impervious", 0, 100),
    "ke": Parameter(CREST, "1", "times the reference evapotranspiration",
                    0, 5),
    "fc": Parameter(CREST, "mm h-1", "the most runoff that becomes interflow",
                    0.001, 1e6, derivable=True),
    "iwu": Parameter(CREST, "%", "water in the soil at the start, of wm",
                     0, 100, raster=False),
    "under": Parameter(ROUTING, "m s-1", "speed of the interflow on a slope "
                       "of 1", 1e-12, 1000, derivable=True),
    "leaki": Parameter(ROUTING, "1", "share of the interflow that moves in a "
                       "step", 0, 1, derivable=True),
    "alpha": Parameter(ROUTING, "m2 (m3 s-1)-beta", "area of the water in a "
                       "channel at 1 m3/s", 0.001, 1000, derivable=True),
    "beta": Parameter(ROUTING, "1", "exponent of that area", 0.1, 2,
                      derivable=True),
    "alpha0": Parameter(ROUTING, "m (m2 s-1)-0.6", "depth of the water on "
                        "the ground at 1 m2/s", 0.001, 1000, derivable=True),
}
