"""EF5's parameters for CREST, for kinematic wave routing and for Snow-17.

Each is a number for the whole basin, a raster of the user, or DERIVED: made
from the soil, the channels and the vegetation of the case (parameters.py).
Those of Snow-17 are never DERIVED, and a run without snow has none of them.
None of all is calibrated, and a published set does not fit without a look:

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
- The melt factor of Snow-17 (Anderson, 2006) goes from ``mfmin`` on December
  21 to ``mfmax`` on June 21. In EF5 a parenthesis of its seasonal factor
  stands in the wrong place, and it goes from 0.01 in January to 0.31 in
  December (Snow17Model.cpp:143-148): what melts the snow is ``mfmin``.
- By Anderson (2006) snow gets colder by ``nmf`` when the melt factor is
  ``mfmax``. In EF5 that holds for steps of 6 h alone. Of a shorter one it
  takes the share in 6 h twice, once within the melt factor (lines 145-148,
  204-208): in steps of 3 h it is half as fast, in steps of 1 h a sixth.
- EF5's Snow-17 has no ``PXTEMP``: below 1 degC all precipitation is snow
  (lines 137, 156-159). It has no melt from the ground, no patchy snow and no
  water on its way through the snow either.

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
# sections of EF5
CREST, ROUTING, SNOW17 = "CrestParamSet", "KWParamSet", "Snow17ParamSet"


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


A_DEGREE = "mm degC-1 (6 h)-1"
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
    "uadj": Parameter(SNOW17, "mm hPa-1 (6 h)-1", "wind in the melt while it "
                      "rains", 0, 2),
    "mbase": Parameter(SNOW17, "degC", "no melt below this temperature", 0,
                       10),
    "mfmax": Parameter(SNOW17, A_DEGREE, "melt factor of June 21", 0.01, 20),
    "mfmin": Parameter(SNOW17, A_DEGREE, "melt factor of December 21", 0,
                       20),
    "tipm": Parameter(SNOW17, "1", "weight of the last 6 h in the temperature "
                      "of the snow", 0, 1),
    "nmf": Parameter(SNOW17, A_DEGREE, "how fast snow gets colder, at most", 0,
                     50),
    "plwhc": Parameter(SNOW17, "1", "liquid water that the snow holds, of its "
                       "ice", 0, 0.4),
    "scf": Parameter(SNOW17, "1", "times the snowfall", 0.1, 5),
}


def parameters_of(snow):
    """The parameters that a run has, by name, with or without ``snow``."""
    return {name: item for name, item in PARAMETERS.items()
            if snow or item.section != SNOW17}
