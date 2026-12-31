"""What DHSVM's input file says besides the case: its options, its constants
and the maps that it can write.

OPTIONS       the same for every case, because the other files of this
              package are made for them
CONSTANTS     numbers for the whole basin. The configuration gives all of
              them: they depend on the basin or on the forcing, and PNNL's
              examples hold some that were fitted
MAP_VARIABLES what a map can hold that DHSVM fills with these options

What DHSVM does with them (source, at e6f333d):

- It stops with status 51 where an option or a constant is missing. It has a
  value of its own for five of them only: `Precipitation Separation`, `Snow
  Statistics`, `Routing Neighbors`, `Max Surface Snow Layer Depth` and
  `Fresh Snow Albedo` (InitConstants.c:100-102, 127, 600).
- `Reference Height` is the height above ground at which the wind of the
  forcing blows. Over trees of the height H the wind is a logarithm of
  (height - 0.63 H) / (0.13 H) above 1.185 H, and a line from there down to
  H (CalcAerodynamic.c:113-114, 124, 131-137). Where the reference height is
  not above 0.76 H that logarithm is not above 0, and wind and resistance
  are infinite, below 0 or no number. DHSVM goes on with them and ends with
  status 0 (docs/audit/vegetation_2026_12_27.md). Without trees the same
  holds for the height of the understory (lines 97-98, 102-103).
  canopy_problems() is stricter and asks for a height above the top of the
  tallest canopy; between that and 1.185 H the note of input_set.py says
  where the profile was made for.
- `Ground Roughness` is a length in the logarithm of the wind over ground
  without an understory (lines 92, 117), and `Snow Roughness` one over snow
  (lines 106-107, 176-198). DHSVM stops with status 48 where the trunk space
  of an overstory without understory ends below the first (lines 125-128).
- Precipitation is snow at or below `Rain Threshold`, rain at or above `Snow
  Threshold`, and shared between the two in between
  (MakeLocalMetData.c:287-301). A `Rain Threshold` above the other one is
  never looked at.
- Between a station and a cell the temperature changes by `Temperature Lapse
  Rate` times the difference in elevation, and precipitation by the factor 1
  + `Precipitation Lapse Rate` times it, never below 0 (LapseT.c:35-82).
- A canopy layer holds leaf area index x cover x `Rain LAI Multiplier` of
  rain, m (InitNewMonth.c:124). Snow on it up to `Min Intercepted Snow` can
  only melt, more can slide off (MassRelease.c:47-72). Snow holds `Snow
  Water Capacity` of its ice as water, on the ground and on the canopy
  (SnowMelt.c:264, 311; SnowInterception.c:171).
- The snow has two layers, of which the upper one takes up to `Max Surface
  Snow Layer Depth` of water (SnowMelt.c:116-138).
- The albedo of snow of the age d, in days, is `Fresh Snow Albedo` x lambda
  ^ (d ^ 0.58) with `Albedo Accumulation Lambda` while its surface is below 0
  degC, and with `Albedo Melting Lambda` and the power 0.46 otherwise. It
  does not fall below the two minima. The age stops at 365 steps, not days
  (CalcSnowAlbedo.c:43-61; MakeLocalMetData.c:333-336).
- `Snow LAI Multiplier` is read, and used nowhere (InitConstants.c:542). The
  number of PNNL's example is written.
- `Outside Basin Value` marks the cells outside in the mask; 0 is a
  condition of directions.py.
- `Time Step` is read in hours as a 4-byte float and multiplied with 3600,
  and the seconds behind the point are dropped (InitConstants.c:513-523). A
  third of an hour as 0.333333 would be 1199 s; see time_step_hours.
- With `Gradient = TOPOGRAPHY` the water in the soil flows as the ground
  falls, with WATERTABLE as the water table does (RouteSubSurface.c:167-181).
  The water on the ground follows the ground in both.
- With `Variable Light Transmittance = TRUE` the direct light that passes an
  overstory depends on its height and on the sun (`Monthly Light
  Extinction`), with FALSE on its leaf area (`Radiation Attenuation`)
  (RadiationBalance.c:126-137).

The options that are always the same:

- `Shading = FALSE`: terrain shading (slope, aspect and shadows, one number
  for all three, MakeLocalMetData.c:174-208) needs maps for every month and
  every step of the day, which this package does not make yet. Without them
  every cell gets the sunlight of flat, open ground.
- `Outside = TRUE`, `Gridded Met data = FALSE`, and the six options on which
  the columns of a station file depend: forcing.py.
- `Canopy radiation attenuation mode = FIXED`: vegetation.py.
- `Routing Neighbors = 8`: directions.py.
- `Infiltration = STATIC`: water enters the soil at `Maximum Infiltration` at
  most. DYNAMIC computes a rate from `Capillary Drive` (soil.py).

Maps that are left out, because their numbers do not say what their name
does: 104, which no code fills; 302, which with `Variable Light Transmittance
= TRUE` is not the sum of what the canopy and the ground take up
(RadiationBalance.c:326); 303, which holds a net radiation under the name of
the direct beam; 401 to 403, 413 and 414, whose numbers DHSVM does not write
as the 4-byte floats of the other maps; 412, which needs `Snow Statistics`
(MainDHSVM.c:390); and 505 to 507, 509 and 510, which are 0 with `Sensible
Heat Flux = FALSE` (SensibleHeatFlux.c:139-158).
"""

from dataclasses import dataclass

import numpy as np

from casewright.dhsvm.entries import numbers
from casewright.dhsvm.vegetation import OVERSTORY, UNDERSTORY

GRADIENTS = {"topography": "TOPOGRAPHY", "watertable": "WATERTABLE"}
INTERPOLATIONS = {"nearest": "NEAREST", "inverse_distance": "INVDIST"}

# (key, value, remark)
OPTIONS = (
    ("Format", "BIN", "maps are plain numbers, row by row from the north"),
    ("Extent", "BASIN", ""),
    ("Flow Routing", "NETWORK", "through the channels of ROUTING below"),
    ("Routing Neighbors", "8", ""),
    ("Infiltration", "STATIC", "up to Maximum Infiltration of the soil"),
    ("Sensible Heat Flux", "FALSE", ""),
    ("Canopy radiation attenuation mode", "FIXED", ""),
    ("Canopy Gapping", "FALSE", ""),
    ("Snow Sliding", "FALSE", ""),
    ("Snow Statistics", "FALSE", ""),
    ("Shading", "FALSE", "every cell gets the sunlight of flat ground"),
    ("Gridded Met data", "FALSE", "the cells of a grid are stations too"),
    ("Outside", "TRUE", "stations outside the grid count"),
    ("Precipitation Source", "STATION", ""),
    ("Wind Source", "STATION", ""),
    ("Temperature lapse rate", "CONSTANT", ""),
    ("Precipitation lapse rate", "CONSTANT", ""),
    ("Precipitation Separation", "FALSE", "rain and snow by temperature"),
    ("Rhoverride", "FALSE", ""),
    ("Snotel", "FALSE", ""),
    ("PRISM", "FALSE", ""),
    ("MM5", "FALSE", ""),
    ("QPF", "FALSE", ""),
    ("Stream Temperature", "FALSE", ""),
    ("Riparian Shading", "FALSE", ""),
)
OUTSIDE_BASIN = 0
SNOW_LAI_MULTIPLIER = 0.0005

# The wind over a canopy, in heights of the canopy: from here down its
# profile needs a reference height above it, and up to here it is no
# logarithm (CalcAerodynamic.c:113-114, 124).
PROFILE_TOP = 1.5 - 0.5 * 0.63


@dataclass(frozen=True)
class Constant:
    """A number of DHSVM's section [CONSTANTS]."""

    key: str                    # its name in the input file
    units: str
    meaning: str
    low: float                  # what is accepted
    high: float
    above: bool = False         # the lower end is not accepted itself

    def problem(self, value):
        """Why ``value`` is not accepted, or None."""
        if self.low <= value <= self.high and not (
                self.above and value == self.low):
            return None
        unit = "" if self.units == "1" else f" {self.units}"
        limits = (f"above {self.low:g} and at most" if self.above
                  else f"from {self.low:g} to") + f" {self.high:g}{unit}"
        return f"must be {limits}, got {value:g}"


CONSTANTS = {
    "reference_height": Constant(
        "Reference Height", "m", "height of the wind of the forcing", 0, 200,
        above=True),
    "ground_roughness": Constant(
        "Ground Roughness", "m", "roughness length of the ground", 0, 1,
        above=True),
    "snow_roughness": Constant(
        "Snow Roughness", "m", "roughness length of snow", 0, 1, above=True),
    # DHSVM keeps them as MIN_RAIN_TEMP and MAX_SNOW_TEMP (constants.h:74, 77)
    "rain_threshold": Constant(
        "Rain Threshold", "degC", "the lowest with rain, at or below it all "
        "is snow", -10, 10),
    "snow_threshold": Constant(
        "Snow Threshold", "degC", "the highest with snow, at or above it all "
        "is rain", -10, 10),
    "temperature_lapse_rate": Constant(
        "Temperature Lapse Rate", "degC/m", "change with elevation", -0.02,
        0.02),
    "precipitation_lapse_rate": Constant(
        "Precipitation Lapse Rate", "1/m", "share by which it grows with "
        "elevation", -0.01, 0.01),
    "rain_lai_multiplier": Constant(
        "Rain LAI Multiplier", "m", "rain that a unit of leaf area holds", 0,
        0.01, above=True),
    "min_intercepted_snow": Constant(
        "Min Intercepted Snow", "m", "water; less snow on a canopy only "
        "melts", 0, 0.1),
    "snow_water_capacity": Constant(
        "Snow Water Capacity", "1", "share of the ice, as water in snow", 0,
        1),
    "max_surface_snow_layer": Constant(
        "Max Surface Snow Layer Depth", "m", "water in the upper of two "
        "layers of snow", 0, 1, above=True),
    "fresh_snow_albedo": Constant(
        "Fresh Snow Albedo", "1", "", 0, 1, above=True),
    "albedo_accumulation_lambda": Constant(
        "Albedo Accumulation Lambda", "1", "how fast it falls below 0 degC",
        0, 1, above=True),
    "albedo_melting_lambda": Constant(
        "Albedo Melting Lambda", "1", "how fast it falls in melting snow",
        0, 1, above=True),
    "albedo_accumulation_min": Constant(
        "Albedo Accumulation Min", "1", "where it stops", 0, 1),
    "albedo_melting_min": Constant(
        "Albedo Melting Min", "1", "where it stops", 0, 1),
}


# Those of PNNL's Chiwawa example, TestCase/Chiwawa/INPUT.Chiwawa.Baseline at
# e6f333d. It has none for the two that are not here, and there DHSVM takes
# DHSVMS_OWN (InitConstants.c:127, 600).
CHIWAWA = {
    "reference_height": 75, "ground_roughness": 0.01, "snow_roughness": 0.03,
    "rain_threshold": -0.450848, "snow_threshold": 0.455319,
    "temperature_lapse_rate": -0.0065, "precipitation_lapse_rate": 3e-6,
    "rain_lai_multiplier": 0.0001, "min_intercepted_snow": 0.005,
    "snow_water_capacity": 0.06, "albedo_accumulation_lambda": 0.95,
    "albedo_melting_lambda": 0.7, "albedo_accumulation_min": 0.4,
    "albedo_melting_min": 0.3}
DHSVMS_OWN = {"max_surface_snow_layer": 0.125, "fresh_snow_albedo": 0.85}
# What the example has for the numbers that this package writes by itself.
CHIWAWA_FIXED = {"Impervious Fraction": 0, "Snow LAI Multiplier": 0.0005,
                 "Outside Basin Value": 0}
# Its map: EPSG code, and west, south, east and north, m.
CHIWAWA_MAP = 32610, (651368.6, 5300372.1, 678368.6, 5338622.1)


@dataclass(frozen=True)
class MapVariable:
    """Something of which DHSVM can write maps (VarID.c:49-281)."""

    number: int
    units: str
    layers: str = ""            # what a layer of it is; "" for one map


CANOPIES, SOILS = "canopy layer", "soil layer"
CANOPIES_AND_GROUND = "canopy layer, or the ground after the last of them"
MAP_VARIABLES = {
    "Evap.ETot": MapVariable(101, "m in the step"),
    "Evap.EPot": MapVariable(102, "m in the step", CANOPIES_AND_GROUND),
    "Evap.EInt": MapVariable(103, "m in the step", CANOPIES_AND_GROUND),
    "Evap.EAct": MapVariable(105, "m in the step", CANOPIES_AND_GROUND),
    "Precip": MapVariable(201, "m in the step"),
    "Precip.IntRain": MapVariable(202, "m", CANOPIES),
    "Precip.IntSnow": MapVariable(203, "m of water", CANOPIES),
    "SumPrecip": MapVariable(206, "m since the start"),
    "Rad.ISW": MapVariable(301, "W/m2"),
    "Snow.Swq": MapVariable(404, "m of water"),
    "Snow.Melt": MapVariable(405, "m in the step"),
    "Snow.PackWater": MapVariable(406, "m"),
    "Snow.TPack": MapVariable(407, "degC"),
    "Snow.SurfWater": MapVariable(408, "m"),
    "Snow.TSurf": MapVariable(409, "degC"),
    "Snow.ColdContent": MapVariable(410, "J/m2"),
    "Snow.Albedo": MapVariable(411, "1"),
    "Soil.Moist": MapVariable(501, "m3/m3", SOILS),
    "Soil.Perc": MapVariable(502, "m in the step", SOILS),
    "Soil.TableDepth": MapVariable(503, "m below the surface"),
    "Soil.NetFlux": MapVariable(504, "m in the step"),
    "Soil.Qe": MapVariable(508, "W/m2"),
    "SoilMap.IExcess": MapVariable(513, "m"),
}


def layer_count(variable, classes, soil_layers):
    """How many layers the map variable ``variable`` has in a case with these
    vegetation ``classes`` and that many ``soil_layers``; 0 where it has
    none."""
    if not variable.layers:
        return 0
    if variable.layers == SOILS:
        return soil_layers
    return canopy_layers(classes) + (variable.layers == CANOPIES_AND_GROUND)


def canopy_layers(classes):
    """The most canopy layers that one of the vegetation ``classes`` has;
    DHSVM keeps as many for every cell (InitTables.c:374-375)."""
    return max(len(item.canopy) for item in classes)


def of_chiwawa(constants):
    """The names of the ``constants`` that PNNL's Chiwawa example has with the
    same number."""
    return [name for name, value in constants.items()
            if CHIWAWA.get(name) == value]


def constant_problems(constants):
    """Where the constants do not go together, as (name, text)."""
    found = []
    height = constants["reference_height"]
    for name in ("ground_roughness", "snow_roughness"):
        if height <= constants[name]:
            found.append((name, f"must be below reference_height, "
                                f"{height:g} m"))
    if constants["rain_threshold"] > constants["snow_threshold"]:
        found.append((
            "rain_threshold", "must not be above snow_threshold, "
            f"{constants['snow_threshold']:g} degC: DHSVM would not look at "
            "it (MakeLocalMetData.c:288-289)"))
    fresh = constants["fresh_snow_albedo"]
    for name in ("albedo_accumulation_min", "albedo_melting_min"):
        if constants[name] > fresh:
            found.append((name, "must not be above fresh_snow_albedo, "
                                f"{fresh:g}"))
    return found


def tallest(classes, layers=(OVERSTORY, UNDERSTORY)):
    """The height of the tallest of the canopy ``layers`` of the vegetation
    ``classes``, as DHSVM holds it, and the name of its class."""
    heights = [(np.float32(item.values[layer]["height"]), item.name)
               for item in classes for layer in layers
               if layer in item.values]
    return max(heights, default=(np.float32(0), ""),
               key=lambda pair: pair[0])


def canopy_problems(classes, constants):
    """Where DHSVM's wind breaks down over one of the vegetation ``classes``,
    as (name of the constant, text). Compared as the 4-byte floats that
    DHSVM holds."""
    found = []
    height = np.float32(constants["reference_height"])
    top, name = tallest(classes)
    if height <= top:
        found.append((
            "reference_height", f"{height:g} m is not above the tallest "
            f"canopy, {top:g} m in {name}. It is the height at which DHSVM "
            "takes the wind of the forcing, and its wind profile starts "
            "there (CalcAerodynamic.c:102-103, 131-137)"))
    ground = np.float32(constants["ground_roughness"])
    for item in classes:
        over = item.values.get(OVERSTORY)
        if over is None or UNDERSTORY in item.values:
            continue
        space = np.float32(over["trunk_space"]) * np.float32(over["height"])
        if space < ground:
            found.append((
                "ground_roughness", f"{item.name}: the trunk space of the "
                f"overstory ends at {space:g} m, and DHSVM stops where that "
                f"is below the roughness of the ground, {ground:g} m "
                "(CalcAerodynamic.c:116-128)"))
    return found


def time_step_hours(step):
    """The length of a time step in hours, as a text of which DHSVM makes
    the right number of seconds."""
    seconds = step.total_seconds()
    hours = np.float32(seconds / 3600)
    while float(hours) * 3600 < seconds:
        hours = np.nextafter(hours, np.float32(np.inf))
    return numbers(hours)[0]
