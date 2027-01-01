"""Read and check the YAML configuration of a case.

The file is checked as a whole: every problem is collected and reported with
the key it belongs to, so one run is enough to fix a file. Unknown keys are
errors, because a misspelled key would otherwise leave a default in force
without a word. A request the package understands but cannot serve yet is an
error that says so.

A section is added here by the task that adds the code reading it; a key that
nothing reads would promise something the package does not do.
"""

import math
import re
from dataclasses import dataclass
from datetime import date, datetime, timedelta, timezone
from importlib import resources
from pathlib import Path

import yaml
from rasterio.crs import CRS
from rasterio.errors import CRSError

from forktail import aorc, nlcd, nldas2, prism, threedep
from forktail.basin import (MAX_OUTLET_DISTANCE, MIN_OVERLAP,
                            OTHER_OUTLETS_LIMIT)
from forktail.channels import CUT_FRACTION, REGIONS, HydraulicGeometry
from forktail.dhsvm.directions import MAX_STRANDED_SHARE
from forktail.dhsvm.settings import (CONSTANTS, GRADIENTS, MAP_VARIABLES,
                                     canopy_problems, constant_problems,
                                     layer_count)
from forktail.dhsvm.states import STAMP
from forktail.ef5 import states as ef5_states
from forktail.ef5.settings import (DERIVED, PAIRS, PARAMETERS,
                                   parameters_of)
from forktail.downloads import DownloadError
from forktail.forcing import AORC, FETCHED, NLDAS2, clock_name
from forktail.grid import (check_discretization, check_routing_resolution,
                           crs_problem)
from forktail.routing import ENGINES
from forktail.soil import TEXTURES, build_classes
from forktail.soil_depth import CUT_DEPTHS, Formula, formula_from, too_deep
from forktail.standard_case import (FORCING_FORMS, FORCING_VALUES, GROUND,
                                    INTERPOLATIONS, MAX_SOIL_DEPTH,
                                    SOIL_DEPTH_MAPS)
from forktail.units import known_unit, unit_problem
from forktail.vegetation import build_classes as build_vegetation_classes
from forktail.vegetation import burn_classes_from, burned_name_problems

SCHEMA_VERSION = 1
MODELS = ("dhsvm", "ef5")
PLANNED_MODELS = ("wflow_sbm",)
DEM_MAPS = ("3dep", "file")
SOIL_MAPS = ("uniform", "file", "solus100")
VEGETATION_MAPS = ("uniform", "file", "nlcd")
STAMPS = ("start", "end")
CACHE = "cache"             # beside the configuration, for what is fetched
SNOW = NO_SNOW, SNOW17 = "none", "snow17"           # what EF5 does with it
ROUGHEST = 5.0              # s m-1/3, Manning's n of the ground
LEAVE_OUT = 5               # days of a run that a comparison leaves out
FLOW_KINDS = ("model", "gauge")
FLOW_FORMS = ("dhsvm", "table")

_SOURCE = ("source", "version", "license")
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
_RULE = re.compile(r"[A-Z0-9]+(-[A-Z0-9]+)+")       # of wader: DHSVM-NET-014


class ConfigError(Exception):
    """The configuration cannot be used; ``problems`` lists every reason."""

    def __init__(self, source, problems):
        self.source = source
        self.problems = list(problems)
        super().__init__("\n".join([f"{source}:"] +
                                   [f"  - {p}" for p in self.problems]))


@dataclass(frozen=True)
class Period:
    """A simulation period in UTC; ``end`` closes the last time step."""

    start: datetime
    end: datetime
    timestep: timedelta

    @property
    def steps(self):
        return (self.end - self.start) // self.timestep


@dataclass(frozen=True)
class Routing:
    """How the terrain is routed; see routing.py and basin.py."""

    channel_area: float         # m2, drainage area where a channel starts
    engine: str
    min_overlap: float
    other_outlets_limit: float
    max_outlet_distance: float  # cells, from the polygon's lowest place
    on_outlet_problem: str      # "stop" or "report"
    max_stranded_share: float   # of the basin, for DHSVM; dhsvm/directions.py


@dataclass(frozen=True)
class Channels:
    """How channel reaches get their properties; see channels.py."""

    region: str                 # a key of REGIONS, or "configuration"
    geometry: HydraulicGeometry
    manning_n: float
    min_slope: float
    shortest_reach: float       # m; 0 keeps every reach
    # What a channel cell cuts into the soil, where the case has a soil
    # depth: "soil_depth" for ``cut_fraction`` of the soil depth of the
    # cell, "bank_height" for the bank height where that is less.
    cut_depth: str = CUT_DEPTHS[0]
    cut_fraction: float = CUT_FRACTION


@dataclass(frozen=True)
class SoilDepthOptions:
    """Where the soil depth of a cell comes from; see soil_depth.py."""

    map: str                    # "formula", "file" or "uniform"
    formula: Formula | None = None      # for "formula"
    depth: float | None = None          # for "uniform": m, in every cell
    path: Path | None = None    # for "file": the raster of depths in m,
    described: tuple = ("", "", "")     # its title, version and license
    missing_in_basin: str = "stop"      # or "nearest"


@dataclass(frozen=True)
class SoilOptions:
    """Where the soil class of a cell comes from, and the classes; see
    soil.py."""

    map: str                    # of SOIL_MAPS
    layers: tuple               # thickness in m, from the surface down
    # standard_case.SoilClass; class 1 first. For "solus100" every texture
    # class: those that occur are known when the map is there
    classes: tuple
    own: tuple = ()             # those with values under soil.classes
    path: Path | None = None    # for "file": the raster of class numbers,
    described: tuple = ("", "", "")     # its title, version and license,
    numbers: dict | None = None         # {its number: number of the class}
    missing_in_basin: str = "stop"      # or "nearest"
    depth: SoilDepthOptions | None = None   # None: the case gets no depth


@dataclass(frozen=True)
class BurnOptions:
    """Burn severity to lay over the vegetation classes; see
    vegetation.py."""

    path: Path                  # the raster of a burn severity index,
    described: tuple            # its title, version and license
    classes: tuple              # vegetation.BurnClass; least severe first


@dataclass(frozen=True)
class VegetationOptions:
    """Where the vegetation class of a cell comes from, and the classes; see
    vegetation.py."""

    map: str                    # of VEGETATION_MAPS
    date: str                   # the day from which the map holds
    # standard_case.VegetationClass; class 1 first. For "nlcd" every class of
    # the map: those that occur are known when the map is there
    classes: tuple
    own: tuple = ()             # those with values under vegetation.classes
    year: int | None = None     # for "nlcd": the year of the map
    path: Path | None = None    # for "file": the raster of class numbers,
    described: tuple = ("", "", "")     # its title, version and license,
    numbers: dict | None = None         # {its number: number of the class}
    missing_in_basin: str = "stop"      # or "nearest"
    burn: BurnOptions | None = None     # None: no burn is laid on the map


@dataclass(frozen=True)
class Station:
    """A point with a series of the forcing in a text table."""

    name: str
    x: float                    # in the coordinate system of the grid
    y: float
    elevation: float            # m, as the user gives it
    path: Path
    described: tuple = ("", "", "")     # title, version and license


@dataclass(frozen=True)
class ForcingOptions:
    """Where the forcing comes from, and how its files are read; see
    forcing.py."""

    form: str                   # one of FORCING_FORMS, or of FETCHED
    utc_offset: timedelta       # of the clock of the time stamps
    stamp: str                  # one of STAMPS: which end of an interval
    interpolation: str          # one of INTERPOLATIONS
    longest_gap: int            # records, that may be filled; 0: none
    on_clock_problem: str       # "stop" or "report"
    wind_height: float | None   # m above ground, of the wind; None: unknown
    stations: tuple = ()        # for "stations": Station,
    columns: tuple = ()         # and (what, how), as forcing.read_table
    header_lines: int = 0       # takes them
    path: Path | None = None    # for "grid": the NetCDF file,
    described: tuple = ("", "", "")     # its title, version and license,
    crs: CRS | None = None      # None: the file names it,
    variables: dict | None = None   # {name: (name in the file, unit or None
    #                                 for the one in the file)}
    missing_in_basin: str = "stop"  # or "nearest"; not for "stations"
    monthly_precipitation: str = prism.AS_IS    # one of prism.CHOICES


@dataclass(frozen=True)
class GivenStates:
    """The state files of an earlier run of a model, to start from."""

    folder: Path
    stamp: str | None           # the date in their names, as the model
    #                             writes it; None: that of the start of the
    #                             period


@dataclass(frozen=True)
class Pixel:
    """A place in the basin for which DHSVM writes every step."""

    name: str
    x: float                    # in the coordinate system of the grid
    y: float


@dataclass(frozen=True)
class MapOutput:
    """Maps that DHSVM shall write."""

    variable: str               # a key of settings.MAP_VARIABLES
    layer: int | None           # from 1 on; None where it has no layers
    times: tuple                # UTC; each the end of a time step


@dataclass(frozen=True)
class DhsvmOptions:
    """What DHSVM needs besides the case; see dhsvm/settings.py."""

    meridian: float             # degrees east; its clock has the standard
    #                             time of this meridian
    gradient: str               # a key of settings.GRADIENTS
    variable_light: bool        # Variable Light Transmittance
    constants: dict             # {a key of settings.CONSTANTS: number}
    start: GivenStates | None = None    # None: a cold start
    streamflow: str = "outlets"         # or "all": reaches to write
    state_at_end: bool = True
    pixels: tuple = ()          # Pixel
    maps: tuple = ()            # MapOutput


@dataclass(frozen=True)
class Raster:
    """A raster of the user with a parameter of EF5."""

    path: Path
    factor: float = 1.0         # that EF5 multiplies its numbers with
    described: tuple = ("", "", "")     # its title, version and license


@dataclass(frozen=True)
class Ef5Options:
    """What EF5 needs besides the case; see ef5/settings.py."""

    parameters: dict            # {a key of settings.PARAMETERS: number,
    #                             DERIVED or Raster}; without iwu where the
    #                             run starts from given states, and without
    #                             those of Snow-17 where there is no snow
    snow: str = NO_SNOW
    lapse_rate: float | None = None     # degC/m, of the temperature; None
    #                             without snow: EF5 gets no temperature then
    # Manning's n of the ground, for alpha0: a number, or one for each
    # vegetation class by name; None where alpha0 is given
    roughness: float | dict | None = None
    start: GivenStates | None = None    # None: a cold start
    streamflow: str = "outlets"         # or "all": reaches to write
    state_at_end: bool = True

    @property
    def has_snow(self):
        return self.snow == SNOW17


@dataclass(frozen=True)
class Expected:
    """What a rule of wader is known to find in the input of DHSVM."""

    rule: str                   # such as DHSVM-NET-014
    errors: int
    warnings: int
    reason: str                 # why it is accepted
    says: str                   # what wader says of it, in its words


@dataclass(frozen=True)
class Point:
    """A place where the flow is compared with another one."""

    reach: int | None           # of the case; None for its outlet
    column: str                 # of the other flow
    area: float | None = None   # km2, what drains through the place there
    limit: float | None = None  # %, how far the volumes may be apart


@dataclass(frozen=True)
class OtherFlow:
    """A flow that is set beside that of the case."""

    name: str
    kind: str                   # "model" or "gauge"
    form: str                   # "dhsvm", its Streamflow.Only, or "table"
    path: Path
    clock: timedelta            # how far that of the file is ahead of UTC
    points: tuple               # Point
    stamp: str = STAMPS[0]      # what a time stands for, the start of its
    #                             step or the end
    described: tuple = ("", "", "")     # its title, version and license


@dataclass(frozen=True)
class ReportOptions:
    """What `forktail report` takes besides the case; see report/."""

    wader: Path | None = None   # the answer of wader, as JSON
    expected: tuple = ()        # Expected
    leave_out: int = LEAVE_OUT  # days at the start of a comparison
    flows: tuple = ()           # OtherFlow
    preparation: str | None = None      # how the files were made


@dataclass(frozen=True)
class Config:
    """A checked configuration. Paths are absolute."""

    name: str
    output_dir: Path
    cache_dir: Path             # what is fetched is kept here
    basin_polygon: Path
    basin_source: tuple         # title, version, license; "" if not given
    crs: CRS
    resolution: float
    dem_path: Path | None       # None: the map of 3DEP; see threedep.py
    dem_source: tuple           # of a file
    routing: Routing
    channels: Channels
    period: Period
    models: tuple
    # for the map of 3DEP: the day, such as 2026-12-18, up to which its files
    # count, None for all, and how far it reaches beyond the basin, m
    dem_as_of: str | None = None
    dem_margin: float = threedep.MARGIN
    soil: SoilOptions | None = None     # None: the case gets no soil
    vegetation: VegetationOptions | None = None     # None: no vegetation
    forcing: ForcingOptions | None = None       # None: no forcing
    # None: for this model, if it is among the models, the build stops at the
    # standard case
    dhsvm: DhsvmOptions | None = None
    ef5: Ef5Options | None = None
    report: ReportOptions = ReportOptions()


def template_text():
    """Return the commented example configuration."""
    return (resources.files("forktail") / "template.yaml").read_text(
        encoding="utf-8")


def load_config(path, check_files=False):
    """Read a configuration file and return a Config, or raise ConfigError.

    With ``check_files`` the files it names must be there; none is opened.
    """
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise ConfigError(path, [f"cannot read the file: {exc}"]) from exc
    try:
        data = yaml.load(text, Loader=_UniqueKeyLoader)
    except (yaml.YAMLError, ValueError) as exc:
        # ValueError: PyYAML lets an impossible date such as 2015-02-30 out
        raise ConfigError(path, [f"not valid YAML: {exc}"]) from exc
    return parse_config(data, base_dir=path.resolve().parent, source=path,
                        check_files=check_files)


def parse_config(data, base_dir, source="configuration", check_files=False):
    """Check loaded YAML data and return a Config, or raise ConfigError."""
    if not isinstance(data, dict):
        raise ConfigError(source, ["the file must hold a mapping of sections"])
    version = data.get("schema_version")
    if type(version) is not int or version != SCHEMA_VERSION:
        # another version may name its keys differently: stop here
        raise ConfigError(source, [
            f"schema_version: must be {SCHEMA_VERSION}, got {version!r}"])

    check = _Checker(base_dir)
    check.known_keys("", data, ("schema_version", "case", "basin", "grid",
                                "dem", "routing", "channels", "soil",
                                "vegetation", "forcing", "period",
                                "models", "report"))
    case = check.section(data, "case", ("name", "output_dir", "cache_dir"))
    basin = check.section(data, "basin", ("polygon", "huc", *_SOURCE))
    grid = check.section(data, "grid", ("crs", "resolution", "discretization",
                                        "routing_resolution"))
    dem = check.section(data, "dem", ("map", "as_of", "margin_m", "path",
                                      *_SOURCE))
    routing = check.section(data, "routing", (
        "channel_area_m2", "engine", "min_overlap", "other_outlets_limit",
        "max_outlet_distance", "on_outlet_problem", "max_stranded_share"))
    # optional; with every line below it commented out YAML gives None
    channels = {}
    if data.get("channels") is not None:
        channels = check.section(data, "channels", (
            "hydraulic_geometry", "manning_n", "min_slope",
            "shortest_reach_m", "cut_depth", "cut_depth_fraction"))
    period = check.section(data, "period",
                           ("start", "end", "timestep_minutes"))

    if "huc" in basin:
        check.problem("basin.huc", "HUC codes are not supported yet; "
                                   "give basin.polygon")
    check.option(grid, "grid.discretization", check_discretization)
    check.option(grid, "grid.routing_resolution", check_routing_resolution)
    values = dict(
        name=check.name(case, "case.name"),
        output_dir=check.path(case, "case.output_dir"),
        cache_dir=check.path({"cache_dir": CACHE, **case}, "case.cache_dir"),
        basin_polygon=check.path(basin, "basin.polygon"),
        basin_source=check.source(basin, "basin"),
        crs=check.crs(grid, "grid.crs"),
        resolution=check.positive(grid, "grid.resolution"),
        **check.dem(dem),
        routing=Routing(
            channel_area=check.positive(routing, "routing.channel_area_m2"),
            engine=check.choice(routing, "routing.engine", ENGINES),
            min_overlap=check.share(routing, "routing.min_overlap",
                                    MIN_OVERLAP),
            other_outlets_limit=check.share(
                routing, "routing.other_outlets_limit", OTHER_OUTLETS_LIMIT),
            max_outlet_distance=MAX_OUTLET_DISTANCE
            if "max_outlet_distance" not in routing else
            check.positive(routing, "routing.max_outlet_distance"),
            on_outlet_problem=check.choice(
                routing, "routing.on_outlet_problem", ("stop", "report")),
            max_stranded_share=check.share(
                routing, "routing.max_stranded_share", MAX_STRANDED_SHARE)),
        channels=check.channels(channels),
        soil=check.soil(data),
        period=check.period(period),
        models=check.models(data),
    )
    values["vegetation"] = check.vegetation(data, values["period"])
    values["forcing"] = check.forcing(data, values["period"])
    soil = data.get("soil")
    if not isinstance(soil, dict) or soil.get("depth") is None:
        for key in ("cut_depth", "cut_depth_fraction"):
            if key in channels:     # it would be read by nothing
                check.problem(f"channels.{key}", "needs soil.depth: a cut "
                              "depth is a part of the soil depth of its cell")
    values["dhsvm"] = check.dhsvm(data, values)
    values["ef5"] = check.ef5(data, values)
    values["report"] = check.report(data)
    if check_files:
        check.files(values)
    if check.problems:
        raise ConfigError(source, check.problems)
    return Config(**values)


class _UniqueKeyLoader(yaml.SafeLoader):
    """SafeLoader that rejects a repeated key instead of keeping the last,
    and numbers that YAML 1.1 reads in another base than they look: 030 is
    24 there, and 1:30 is 90."""

    def construct_yaml_int(self, node):
        text = node.value.lstrip("+-")
        if ":" in text or (text.startswith("0") and text.strip("0_")
                           and text[1:2].isdigit()):
            raise yaml.constructor.ConstructorError(
                None, None, f"{node.value!r} is not read as a decimal "
                "number; write it without the leading zero or the colon",
                node.start_mark)
        return super().construct_yaml_int(node)

    def construct_mapping(self, node, deep=False):
        seen = set()
        for key_node, _ in node.value:
            key = (key_node.tag, key_node.value)
            if isinstance(key_node, yaml.ScalarNode):
                if key in seen:
                    raise yaml.constructor.ConstructorError(
                        None, None, f"repeated key {key_node.value!r}",
                        key_node.start_mark)
                seen.add(key)
        return super().construct_mapping(node, deep=deep)


_UniqueKeyLoader.add_constructor("tag:yaml.org,2002:int",
                                 _UniqueKeyLoader.construct_yaml_int)
# PyYAML follows YAML 1.1, where a number with an exponent needs a dot and a
# sign in the exponent: 1e-5 and 1.4e6 are text there. They are read as the
# numbers they are.
_UniqueKeyLoader.add_implicit_resolver(
    "tag:yaml.org,2002:float",
    re.compile(r"[-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)[eE][-+]?[0-9]+"),
    list("-+0123456789."))


class _Checker:
    """Collects problems; each method returns the value, or None if bad."""

    def __init__(self, base_dir):
        self.base_dir = Path(base_dir)
        self.problems = []
        self.soil_layers = None     # the checked soil layers, once known

    def problem(self, key, text):
        self.problems.append(f"{key}: {text}")

    def known_keys(self, prefix, mapping, known):
        for key in mapping:
            if key not in known:
                self.problem(f"{prefix}{key}", "unknown key; expected one of "
                                               + ", ".join(known))

    def section(self, data, name, known):
        """Return a section; report it and return {} if it is unusable."""
        value = data.get(name)
        if not isinstance(value, dict):
            self.problem(name, "section is missing" if value is None
                         else "must be a mapping")
            return _Absent()
        self.known_keys(f"{name}.", value, known)
        return value

    def option(self, section, key, check):
        """Report a value that ``check`` refuses; the key may be absent."""
        name = key.rpartition(".")[2]
        if name in section:
            try:
                check(section[name])
            except ValueError as exc:
                self.problem(key, str(exc))

    def _get(self, section, key):
        value = section.get(key.rpartition(".")[2])
        if value is None and not isinstance(section, _Absent):
            self.problem(key, "is missing")
        return value

    def _text(self, section, key):
        value = self._get(section, key)
        if value is None:
            return None
        if not isinstance(value, str) or not value.strip():
            self.problem(key, f"must be text, got {value!r}")
            return None
        return value

    def name(self, section, key):
        value = self._text(section, key)
        if value is not None and not _NAME.fullmatch(value):
            self.problem(key, 'may hold only letters, digits, "-" and "_", '
                              "and must start with a letter or digit; "
                              f"got {value!r}")
            return None
        return value

    def path(self, section, key):
        value = self._text(section, key)
        if value is None:
            return None
        try:
            return (self.base_dir / Path(value).expanduser()).resolve()
        except (RuntimeError, OSError, ValueError) as exc:
            self.problem(key, f"not a usable path: {value!r}: {exc}")
            return None

    def files(self, values):
        """Report inputs that are missing and an output folder that cannot
        be one."""
        dem, polygon = values["dem_path"], values["basin_polygon"]
        if dem and not dem.is_file():
            self.problem("dem.path", f"no such file: {dem}")
        # some vector formats are folders, such as a file geodatabase
        if polygon and not polygon.exists():
            self.problem("basin.polygon", f"no such file: {polygon}")
        soil = values["soil"]
        if soil and soil.path and not soil.path.is_file():
            self.problem("soil.path", f"no such file: {soil.path}")
        depth = soil and soil.depth
        if depth and depth.path and not depth.path.is_file():
            self.problem("soil.depth.path", f"no such file: {depth.path}")
        vegetation = values["vegetation"]
        if vegetation and vegetation.path \
                and not vegetation.path.is_file():
            self.problem("vegetation.path",
                         f"no such file: {vegetation.path}")
        burn = vegetation and vegetation.burn
        if burn and not burn.path.is_file():
            self.problem("vegetation.burn.path",
                         f"no such file: {burn.path}")
        forcing = values["forcing"]
        if forcing:
            files = {f"forcing.stations.{station.name}.path": station.path
                     for station in forcing.stations}
            if forcing.path:
                files["forcing.path"] = forcing.path
            for key, path in files.items():
                if not path.is_file():
                    self.problem(key, f"no such file: {path}")
        for model in MODELS:
            start = values[model] and values[model].start
            if start and not start.folder.is_dir():
                self.problem(f"models.{model}.start.folder",
                             f"no such folder: {start.folder}")
        for name, value in (values["ef5"].parameters.items()
                            if values["ef5"] else ()):
            if isinstance(value, Raster) and not value.path.is_file():
                self.problem(f"models.ef5.parameters.{name}.path",
                             f"no such file: {value.path}")
        output = values["output_dir"]
        if output and output.exists() and not output.is_dir():
            self.problem("case.output_dir", f"is a file: {output}")
        cache = values["cache_dir"]
        if cache and cache.exists() and not cache.is_dir():
            self.problem("case.cache_dir", f"is a file: {cache}")

    def positive(self, section, key):
        value = self._get(section, key)
        if value is None:
            return None
        if (isinstance(value, bool) or not isinstance(value, (int, float))
                or not math.isfinite(value) or value <= 0):
            self.problem(key, f"must be a positive number, got {value!r}")
            return None
        return float(value)

    def share(self, section, key, default):
        """A number from 0 up to, but not including, 1; may be absent."""
        value = section.get(key.rpartition(".")[2], default)
        if (isinstance(value, bool) or not isinstance(value, (int, float))
                or not 0 <= value < 1):
            self.problem(key, "must be a number from 0 to below 1, "
                              f"got {value!r}")
            return None
        return float(value)

    def channels(self, section):
        region = section.get("hydraulic_geometry", "conterminous_us")
        key = "channels.hydraulic_geometry"
        geometry = None
        if isinstance(region, dict):
            pairs = [region.get("width"), region.get("depth")]
            if set(region) == {"width", "depth"} and all(
                    isinstance(p, list) and len(p) == 2 and all(
                        type(v) in (int, float) and math.isfinite(v)
                        for v in p) and p[0] > 0 for p in pairs):
                geometry = HydraulicGeometry(*map(tuple, pairs),
                                             source="configuration")
                region = "configuration"
        elif isinstance(region, str):
            geometry = REGIONS.get(region)
        if geometry is None:
            self.problem(key, "must be one of " + ", ".join(REGIONS)
                              + ", or {width: [a, b], depth: [a, b]} for "
                              f"a x A^b with A in km2; got {region!r}")
        values = dict(manning_n=0.045, min_slope=1e-4)
        for name in values:
            if name in section:
                values[name] = self.positive(section, f"channels.{name}")
        # five decimals are written, and DHSVM refuses a slope of 0
        if values["min_slope"] is not None and values["min_slope"] < 1e-5:
            self.problem("channels.min_slope", "must be at least 0.00001")
        shortest = section.get("shortest_reach_m", 0)
        if shortest != 0:
            shortest = self.positive(section, "channels.shortest_reach_m")
        fraction = section.get("cut_depth_fraction", CUT_FRACTION)
        if (isinstance(fraction, bool)
                or not isinstance(fraction, (int, float))
                or not 0 < fraction <= 1):
            self.problem("channels.cut_depth_fraction", "must be a number "
                         f"above 0 and at most 1, got {fraction!r}")
            fraction = None
        return Channels(
            region, geometry, shortest_reach=shortest,
            cut_depth=self.choice(section, "channels.cut_depth", CUT_DEPTHS),
            cut_fraction=fraction and float(fraction), **values)

    def dem(self, section):
        """Where the elevations come from. A path says enough: it is that of
        a file."""
        kind = section.get("map")
        if kind is None:
            kind = "file" if "path" in section else self._get(section,
                                                              "dem.map")
        elif kind not in DEM_MAPS:
            self.problem("dem.map", "must be one of " + ", ".join(DEM_MAPS)
                         + f", got {kind!r}")
            kind = None
        # keys of the other kind would be read by nothing
        for key in {"3dep": ("path", *_SOURCE),
                    "file": ("as_of", "margin_m")}.get(kind, ()):
            if key in section:
                self.problem(f"dem.{key}", f"is not used with map: {kind}")
        values = dict(dem_path=None, dem_source=self.source(section, "dem"))
        if kind == "file":
            values["dem_path"] = self.path(section, "dem.path")
        elif kind == "3dep":
            if section.get("as_of") is not None:
                values["dem_as_of"] = self.past(section["as_of"],
                                                "dem.as_of")
            if "margin_m" in section:
                values["dem_margin"] = self.positive(section, "dem.margin_m")
        return values

    def past(self, value, key):
        """A day that is not still to come: what a server has by then nobody
        knows."""
        day = self.day(value, key)
        if day and day > datetime.now(timezone.utc).date().isoformat():
            self.problem(key, f"{day} is still to come")
            return None
        return day

    def soil(self, data):
        """The soil section; None if there is none or it is not usable."""
        if data.get("soil") is None:        # optional, as channels is
            return None
        section = self.section(data, "soil", (
            "map", "class", "layers_m", "path", *_SOURCE, "numbers",
            "missing_in_basin", "class_per_layer", "every_class", "classes",
            "depth"))
        before = len(self.problems)
        kind = self._get(section, "soil.map")
        if kind is not None and kind not in SOIL_MAPS:
            self.problem("soil.map", "must be one of " + ", ".join(SOIL_MAPS)
                         + f", got {kind!r}")
            kind = None
        # keys of another kind would be read by nothing
        other = {"uniform": ("path", *_SOURCE, "numbers", "missing_in_basin"),
                 "file": ("class",),
                 "solus100": ("class", "path", *_SOURCE, "numbers")
                 }.get(kind, ())
        for key in other:
            if key in section:
                self.problem(f"soil.{key}", f"is not used with map: {kind}")
        if section.get("class_per_layer", False) is not False:
            self.problem("soil.class_per_layer", "a soil class for each "
                         "layer is not supported yet: every layer of a cell "
                         "has the class of the cell; leave the key out or "
                         "set it to false")
        layers = self._get(section, "soil.layers_m")
        if layers is not None and not (
                isinstance(layers, list) and layers and all(
                    type(v) in (int, float) and math.isfinite(v) and v > 0
                    for v in layers)):
            self.problem("soil.layers_m", "must be a list of thicknesses in "
                         "m, each above 0, from the surface down; got "
                         f"{layers!r}")
            layers = None
        self.soil_layers = layers
        options = dict(map=kind, depth=self.soil_depth(section, layers))
        names = self.class_map(section, "soil", kind, options,
                               "{1: sand, 2: loam}")
        if layers is None or not names:
            return None
        classes, found = build_classes(
            names, len(layers), section.get("every_class"),
            section.get("classes"))
        for key, text in found:
            self.problem(key, text)
        if len(self.problems) > before:
            return None
        return SoilOptions(layers=tuple(float(v) for v in layers),
                           classes=classes,
                           own=tuple(section.get("classes") or ()), **options)

    def class_map(self, section, name, kind, options, example):
        """The classes that a class map of ``kind`` in the section ``name``
        asks for, as {class: the key that asked for it}. For a raster, its
        path and what its numbers mean go into ``options``. Any texture class
        may turn up in SOLUS100, and any class of the map in Annual NLCD."""
        names = {}
        if kind == "uniform":
            only = self._text(section, f"{name}.class")
            names = {} if only is None else {only: f"{name}.class"}
        elif kind == "file":
            options["path"] = self.path(section, f"{name}.path")
            options["described"] = self.source(section, name)
            options["missing_in_basin"] = self.choice(
                section, f"{name}.missing_in_basin", ("stop", "nearest"))
            numbers = self._get(section, f"{name}.numbers")
            if numbers is not None and not (
                    isinstance(numbers, dict) and numbers and all(
                        type(k) is int and isinstance(v, str)
                        for k, v in numbers.items())):
                self.problem(f"{name}.numbers", "must say what the numbers "
                             f"of the raster mean, such as {example}; got "
                             f"{numbers!r}")
            elif numbers is not None:
                for number in sorted(numbers):
                    names.setdefault(numbers[number], f"{name}.numbers")
                order = list(names)
                options["numbers"] = {k: order.index(v) + 1
                                      for k, v in numbers.items()}
        elif kind in ("solus100", "nlcd"):
            options["missing_in_basin"] = self.choice(
                section, f"{name}.missing_in_basin", ("stop", "nearest"))
            names = dict.fromkeys(TEXTURES if kind == "solus100"
                                  else nlcd.CLASSES.values(), f"{name}.map")
        return names

    def vegetation(self, data, period):
        """The vegetation section; None if there is none or it is not
        usable. ``period`` is the checked period, or None."""
        if data.get("vegetation") is None:      # optional, as soil is
            return None
        section = self.section(data, "vegetation", (
            "map", "year", "date", "class", "path", *_SOURCE, "numbers",
            "missing_in_basin", "every_class", "classes", "burn"))
        if isinstance(section, _Absent):
            return None
        before = len(self.problems)
        if data.get("soil") is None:
            self.problem("vegetation", "needs the section soil: the roots "
                         "of a class are given for each layer of "
                         "soil.layers_m")
        kind = self._get(section, "vegetation.map")
        if kind is not None and kind not in VEGETATION_MAPS:
            self.problem("vegetation.map", "must be one of "
                         + ", ".join(VEGETATION_MAPS) + f", got {kind!r}")
            kind = None
        # keys of another kind would be read by nothing
        other = {"uniform": ("year", "path", *_SOURCE, "numbers",
                             "missing_in_basin"),
                 "file": ("year", "class"),
                 "nlcd": ("date", "class", "path", *_SOURCE, "numbers")
                 }.get(kind, ())
        for key in other:
            if key in section:
                self.problem(f"vegetation.{key}",
                             f"is not used with map: {kind}")
        options = dict(map=kind)
        day = section.get("date")
        if kind == "nlcd":
            options["year"] = self.land_cover_year(section)
            day = options["year"] and f"{options['year']}-01-01"
        elif day is None:   # the map holds from the start of the period
            day = period and f"{period.start:%Y-%m-%d}"
        else:
            day = self.day(day, "vegetation.date")
        options["date"] = day
        names = self.class_map(section, "vegetation", kind, options,
                               "{41: forest, 71: grass}")
        layers = self.soil_layers
        options["burn"] = self.burn(section, layers, names)
        if layers is None or not names:
            return None
        classes, found = build_vegetation_classes(
            names, len(layers), section.get("every_class"),
            section.get("classes"),
            table=nlcd.table(layers) if kind == "nlcd" else None)
        for key, text in found:
            self.problem(key, text)
        if len(self.problems) > before or day is None:
            return None
        return VegetationOptions(classes=classes,
                                 own=tuple(section.get("classes") or ()),
                                 **options)

    def land_cover_year(self, section):
        """The year of the land cover map. It has no default: a forest that
        burned or was cut is another class from one year to the next."""
        year = self._get(section, "vegetation.year")
        if year is not None and (type(year) is not int
                                 or not nlcd.FIRST_YEAR <= year <= 9999):
            self.problem("vegetation.year", "must be a year from "
                         f"{nlcd.FIRST_YEAR} on, the first one of Annual "
                         f"NLCD; got {year!r}")
            return None
        return year

    def day(self, value, key):
        """A day as text, such as 2016-01-01; None if it is not one."""
        if isinstance(value, date) and not isinstance(value, datetime):
            return value.isoformat()
        if isinstance(value, str):
            try:
                if date.fromisoformat(value).isoformat() == value:
                    return value
            except ValueError:
                pass
        self.problem(key, f"must be a day such as 2016-01-01, got {value!r}")
        return None

    def burn(self, vegetation, layers, names):
        """The section ``vegetation.burn``; None if there is none or it is
        not usable. ``layers`` are the checked soil layers, or None, and
        ``names`` the classes of the map."""
        section = vegetation.get("burn")
        if section is None:     # optional, also with every line commented
            return None
        if not isinstance(section, dict):
            self.problem("vegetation.burn", "must be a mapping with path "
                                            "and classes")
            return None
        before = len(self.problems)
        self.known_keys("vegetation.burn.", section,
                        ("path", *_SOURCE, "classes"))
        path = self.path(section, "vegetation.burn.path")
        described = self.source(section, "vegetation.burn")
        given = self._get(section, "vegetation.burn.classes")
        if given is None or layers is None:
            return None
        classes, found = burn_classes_from(given, len(layers))
        for key, text in found:
            self.problem(key, text)
        for text in burned_name_problems(names, classes):
            self.problem("vegetation.burn.classes", text)
        if len(self.problems) > before:
            return None
        return BurnOptions(path, described, classes)

    def forcing(self, data, period):
        """The forcing section for a period, which is None if it is not
        usable; None if there is no such section or it is not usable."""
        if data.get("forcing") is None:         # optional, as soil is
            return None
        stations, grid = FORCING_FORMS
        of_files = ("utc_offset_hours", "stamp", "wind_height_m", *_SOURCE)
        keys = {stations: ("stations", "columns", "header_lines", *of_files),
                grid: ("path", "crs", "variables", "elevation",
                       "missing_in_basin", "monthly_precipitation",
                       *of_files),
                **dict.fromkeys(FETCHED, ("missing_in_basin",
                                          "monthly_precipitation"))}
        every = dict.fromkeys(key for names in keys.values() for key in names)
        section = self.section(data, "forcing", (
            "form", *every, "fill_gaps_up_to", "interpolation",
            "on_clock_problem"))
        if isinstance(section, _Absent):
            return None
        before = len(self.problems)
        form = self._get(section, "forcing.form")
        if form in keys:
            for key in every:           # nothing would read the others
                if key in section and key not in keys[form]:
                    self.problem(f"forcing.{key}",
                                 f"is not used with form: {form}")
        elif form is not None:
            self.problem("forcing.form", "must be one of "
                         + ", ".join(keys) + f", got {form!r}")
        options = dict(
            form=form,
            interpolation=self.choice(
                {"interpolation": "inverse_distance" if form == stations
                 else "nearest", **section}, "forcing.interpolation",
                INTERPOLATIONS),
            longest_gap=self.count(section, "forcing.fill_gaps_up_to"),
            on_clock_problem=self.choice(
                section, "forcing.on_clock_problem", ("stop", "report")))
        if form in FETCHED:
            product = {AORC: aorc, NLDAS2: nldas2}[form]
            options.update(utc_offset=timedelta(0), stamp="end",
                           wind_height=product.WIND_HEIGHT)
            try:
                if period is not None:
                    product.moments(period)
            except DownloadError as exc:
                self.problem("period.start", str(exc))
        else:
            options.update(self.file_clock(section))
        if form == stations:
            options.update(
                stations=self.stations(section, options["described"]),
                columns=self.columns(section),
                header_lines=self.count(section, "forcing.header_lines"))
        elif form == grid:
            options.update(
                path=self.path(section, "forcing.path"),
                crs=self.any_crs(section, "forcing.crs"),
                variables=self.grid_variables(section))
        if form != stations:
            options["missing_in_basin"] = self.choice(
                section, "forcing.missing_in_basin", ("stop", "nearest"))
            options["monthly_precipitation"] = self.choice(
                section, "forcing.monthly_precipitation", prism.CHOICES)
        if len(self.problems) > before:
            return None
        return ForcingOptions(**options)

    def file_clock(self, section):
        """What the configuration says of the user's own forcing files."""
        # the first two have no default: the time stamps do not say them
        offset = self.offset(section, "forcing.utc_offset_hours")
        if self._get(section, "forcing.stamp") is not None:
            self.choice(section, "forcing.stamp", STAMPS)
        return dict(
            utc_offset=offset,
            stamp=section.get("stamp"),
            wind_height=None if section.get("wind_height_m") is None
            else self.positive(section, "forcing.wind_height_m"),
            described=self.source(section, "forcing"))

    def offset(self, section, key):
        """How far the clock of a file is ahead of UTC."""
        hours = self._get(section, key)
        if hours is None:
            return None
        if type(hours) not in (int, float) or not -12 <= hours <= 14 \
                or (hours * 60) % 1:
            self.problem(key, "must be the hours that the clock of the time "
                         "stamps is ahead of UTC, from -12 to 14, such as -5 "
                         f"for Eastern Standard Time; got {hours!r}")
            return None
        return timedelta(hours=hours)

    def stations(self, section, described):
        """The stations of the forcing, or None."""
        given = self._get(section, "forcing.stations")
        if given is None:
            return None
        if not isinstance(given, list) or not given or not all(
                isinstance(item, dict) for item in given):
            self.problem("forcing.stations", "must be a list with name, x, "
                         "y, elevation_m and path of each station; got "
                         f"{given!r}")
            return None
        made = []
        for number, item in enumerate(given, start=1):
            name = self.name(item, f"forcing.stations.{number}.name")
            key = f"forcing.stations.{name or number}"
            if name and name in [station.name for station in made]:
                self.problem("forcing.stations", f"{name!r} is there twice")
                continue
            self.known_keys(f"{key}.", item, ("name", "x", "y",
                                              "elevation_m", "path",
                                              *_SOURCE))
            x, y = (self.number(item, f"{key}.{axis}") for axis in "xy")
            if None not in (x, y) and abs(x) <= 360 and abs(y) <= 90:
                self.problem(f"{key}.x", f"{x:g} and {key}.y: {y:g}: are "
                             "they degrees? A position is in the coordinate "
                             "system of grid.crs, in m")
            elevation = self.number(item, f"{key}.elevation_m")
            low, high = GROUND
            if elevation is not None and not low <= elevation <= high:
                self.problem(f"{key}.elevation_m", f"must be from {low:g} to "
                             f"{high:g} m, got {elevation:g}")
            own = self.source(item, key)
            made.append(Station(name, x, y, elevation,
                                self.path(item, f"{key}.path"),
                                own if any(own) else described))
        return tuple(made)

    def columns(self, section):
        """What the columns of a station table hold, as (what, how) for
        forcing.read_table; None if that is not usable."""
        key = "forcing.columns"
        given = self._get(section, key)
        if given is None:
            return None
        example = ("must say what each column holds, such as [{time: "
                   "\"%m/%d/%Y-%H:%M\"}, {air_temperature: degC}, skip]")
        if not isinstance(given, list) or not given:
            self.problem(key, f"{example}; got {given!r}")
            return None
        found = []
        for item in given:
            if item == "skip":
                found.append(("skip", ""))
                continue
            if not isinstance(item, dict) or len(item) != 1 or not all(
                    isinstance(v, str) for pair in item.items()
                    for v in pair):
                self.problem(key, f"{example}; got {item!r}")
                return None
            (what, how), = item.items()
            if what in FORCING_VALUES:
                unit = known_unit(what, how)
                if unit is None:
                    self.problem(key, unit_problem(what, how))
                how = unit
            elif what != "time":
                self.problem(key, f"{what!r} is no variable of the forcing; "
                             "expected time, skip or one of "
                             + ", ".join(FORCING_VALUES))
            found.append((what, how))
        held = [what for what, _ in found]
        if "time" not in held:
            self.problem(key, "no column holds the time")
        else:
            self.time_form(" ".join(how for what, how in found
                                    if what == "time"), key)
        for name in FORCING_VALUES:
            if held.count(name) != 1:
                self.problem(key, ("two columns hold" if name in held
                                   else "no column holds") + f" {name}")
        return tuple(found)

    def time_form(self, form, key):
        """Report a form of the time stamps that does not give one moment."""
        if "%z" in form or "%Z" in form:
            self.problem(key, f"the form of the time, {form!r}, reads a time "
                         "zone. The clock of the stamps is given once, with "
                         "forcing.utc_offset_hours")
            return
        midnight, later = datetime(2003, 11, 25), datetime(2003, 11, 25, 13)
        for moment in (midnight, later):    # days alone are a form too
            try:
                read = datetime.strptime(moment.strftime(form), form)
            except ValueError as exc:
                self.problem(key, f"{form!r} is no form of a time: {exc}")
                return
            if read.date() != moment.date() or (
                    read != moment and read != midnight):
                self.problem(key, f"the form of the time, {form!r}, has no "
                             "year" if read.year != moment.year else
                             f"the form of the time, {form!r}, does not give "
                             "one day and hour")
                return

    def grid_variables(self, section):
        """Where the variables of a grid are in its file, and the elevation
        of its cells, as {name: (name in the file, unit or None)}."""
        given = self._get(section, "forcing.variables")
        if given is not None and not isinstance(given, dict):
            self.problem("forcing.variables", "must say what each variable "
                         "is called in the file, such as {air_temperature: "
                         f"T2D}}; got {given!r}")
            given = None
        found = {}
        for name in (*FORCING_VALUES, "elevation"):
            place, key = section, f"forcing.{name}"
            if name in FORCING_VALUES:
                if given is None:
                    continue
                place, key = given, f"forcing.variables.{name}"
            item = self._get(place, key)
            if isinstance(item, str) and item.strip():
                item = {"name": item}
            if item is None:
                continue
            if not isinstance(item, dict) or "name" not in item or not all(
                    isinstance(v, str) and v.strip() for v in item.values()):
                self.problem(key, "must be a name in the file, or {name: "
                             f"..., units: ...}}; got {item!r}")
                continue
            self.known_keys(f"{key}.", item, ("name", "units"))
            unit = item.get("units")
            if unit is not None and known_unit(name, unit) is None:
                self.problem(key, unit_problem(name, unit))
            found[name] = (item["name"], unit)
        if given is not None:
            self.known_keys("forcing.variables.", given,
                            tuple(FORCING_VALUES))
        return found

    def number(self, section, key):
        """Any finite number."""
        value = self._get(section, key)
        if value is None:
            return None
        if type(value) not in (int, float) or not math.isfinite(value):
            self.problem(key, f"must be a number, got {value!r}")
            return None
        return float(value)

    def count(self, section, key):
        """A whole number from 0 on; 0 when the key is absent."""
        value = section.get(key.rpartition(".")[2], 0)
        if type(value) is not int or value < 0:
            self.problem(key, "must be a whole number, 0 or above; got "
                              f"{value!r}")
        return value

    def any_crs(self, section, key):
        """A coordinate system of any kind; None when the key is absent."""
        if section.get(key.rpartition(".")[2]) is None:
            return None
        value = self._text(section, key)
        try:
            return value and CRS.from_user_input(value)
        except CRSError:
            self.problem(key, f"not a coordinate system: {value!r}")
            return None

    def soil_depth(self, soil, layers):
        """The section ``soil.depth``; None if there is none or it is not
        usable. ``layers`` are the checked soil layers, or None."""
        section = soil.get("depth")
        if section is None:     # optional, also with every line commented
            return None
        if not isinstance(section, dict):
            number = (isinstance(section, (int, float))
                      and not isinstance(section, bool))
            self.problem("soil.depth", "must be a mapping" + (
                "; a depth for every cell is {map: uniform, depth_m: "
                f"{section}}}" if number else " that starts with map: "
                + ", ".join(SOIL_DEPTH_MAPS)))
            return None
        terms = ("least_m", "greatest_m", "slope", "drainage_area",
                 "elevation")
        file = ("path", *_SOURCE, "missing_in_basin")
        self.known_keys("soil.depth.", section,
                        ("map", *terms, *file, "depth_m"))
        before = len(self.problems)
        kind = self._get(section, "soil.depth.map")
        if kind is not None and kind not in SOIL_DEPTH_MAPS:
            self.problem("soil.depth.map", "must be one of "
                         + ", ".join(SOIL_DEPTH_MAPS) + f", got {kind!r}")
        # keys of the other kinds would be read by nothing
        other = {"formula": (*file, "depth_m"), "file": (*terms, "depth_m"),
                 "uniform": (*terms, *file)}.get(kind, ())
        for key in other:
            if key in section:
                self.problem(f"soil.depth.{key}",
                             f"is not used with map: {kind}")
        options = dict(map=kind)
        if kind == "formula":
            options["formula"], found = formula_from(section)
            for key, text in found:
                self.problem(key, text)
        elif kind == "file":
            options["path"] = self.path(section, "soil.depth.path")
            options["described"] = self.source(section, "soil.depth")
            options["missing_in_basin"] = self.choice(
                section, "soil.depth.missing_in_basin", ("stop", "nearest"))
        elif kind == "uniform":
            depth = self.positive(section, "soil.depth.depth_m")
            if depth is not None and depth > MAX_SOIL_DEPTH:
                self.problem("soil.depth.depth_m", too_deep(depth))
            elif None not in (depth, layers) and depth <= sum(layers):
                self.problem(
                    "soil.depth.depth_m", f"{depth:g} m is not deeper than "
                    f"the soil layers, which add up to {sum(layers):g} m")
            options["depth"] = depth
        if kind not in SOIL_DEPTH_MAPS or len(self.problems) > before:
            return None
        return SoilDepthOptions(**options)

    def choice(self, section, key, options):
        """One of ``options``; the first when the key is absent."""
        value = section.get(key.rpartition(".")[2], options[0])
        if value not in options:
            self.problem(key, "must be one of " + ", ".join(options)
                              + f", got {value!r}")
        return value

    def source(self, section, name):
        """Title, version and license of an input; "" where not given."""
        return tuple(
            (self._text(section, f"{name}.{key}") or "") if key in section
            else "" for key in _SOURCE)

    def crs(self, section, key):
        value = self._text(section, key)
        if value is None:
            return None
        try:
            crs = CRS.from_user_input(value)
        except CRSError:
            self.problem(key, f"not a coordinate system: {value!r}")
            return None
        problem = crs_problem(crs)
        if problem:
            self.problem(key, f"{value} {problem}")
            return None
        return crs

    def time(self, section, key):
        value = self._get(section, key)
        if value is None:
            return None
        if isinstance(value, str):
            try:
                value = datetime.fromisoformat(value)
            except ValueError:
                pass
        if isinstance(value, date) and not isinstance(value, datetime):
            value = datetime(value.year, value.month, value.day)
        if not isinstance(value, datetime):
            self.problem(key, "must be a date and time such as "
                              f"2015-10-01T00:00, got {value!r}")
            return None
        if value.tzinfo is None:
            return value.replace(tzinfo=timezone.utc)
        return value

    def period(self, section):
        start = self.time(section, "period.start")
        end = self.time(section, "period.end")
        minutes = self.positive(section, "period.timestep_minutes")
        if minutes is not None and not minutes.is_integer():
            self.problem("period.timestep_minutes",
                         f"must be a whole number, got {minutes!r}")
            minutes = None
        if None in (start, end, minutes):
            return None
        if end <= start:
            self.problem("period.end", "must be later than period.start")
            return None
        try:
            step = timedelta(minutes=minutes)
        except OverflowError:
            self.problem("period.timestep_minutes", f"too large: {minutes:g}")
            return None
        self.start_as_written = start
        start, end = (t.astimezone(timezone.utc) for t in (start, end))
        if (end - start) % step:
            self.problem("period", "start to end is not a whole number of "
                                   f"{minutes:g}-minute steps")
            return None
        return Period(start, end, step)

    def models(self, data):
        """The names of the models: a list of them, or a mapping with the
        settings of each, or with nothing."""
        value = data.get("models")
        if isinstance(value, dict):
            value = list(value)
        if not isinstance(value, list) or not value:
            self.problem("models", "must be a list with at least one of "
                                   + ", ".join(MODELS))
            return None
        for i, model in enumerate(value):
            if model in PLANNED_MODELS:
                self.problem("models", f"{model} is planned but not "
                                       "supported yet")
            elif model not in MODELS:
                self.problem("models", f"unknown model {model!r}; expected "
                                       "one of " + ", ".join(MODELS))
            elif model in value[:i]:
                self.problem("models", f"{model} is listed twice")
        return tuple(value)

    def dhsvm(self, data, values):
        """The settings of DHSVM; None if there are none or they are not
        usable. ``values`` are the checked sections, None where one is not
        usable."""
        models, period = data.get("models"), values["period"]
        settings = models if isinstance(models, dict) else {}
        section, key = settings.get("dhsvm"), "models.dhsvm"
        if section is None:
            if period and "dhsvm" in (values["models"] or ()):
                self.dhsvm_steps(period, self.start_as_written)
            return None
        if not isinstance(section, dict):
            self.problem(key, "must be a mapping with time_zone_meridian, "
                              f"gradient and so on; got {section!r}")
            return None
        before = len(self.problems)
        self.known_keys(f"{key}.", section, (
            "time_zone_meridian", "gradient", "variable_light_transmittance",
            "constants", "start", "output"))
        soil, vegetation = data.get("soil"), values["vegetation"]
        for name, there in (
                ("soil", soil), ("soil.depth", soil.get("depth") if
                                 isinstance(soil, dict) else True),
                ("vegetation", data.get("vegetation")),
                ("forcing", data.get("forcing"))):
            if there is None:
                self.problem(key, "the input files of DHSVM need the section "
                                  f"{name}")
        meridian = self.meridian(section, f"{key}.time_zone_meridian")
        if period:
            self.dhsvm_steps(period, None if meridian is None else
                             period.start.astimezone(timezone(
                                 timedelta(hours=meridian / 15))), said=True)
        if self._get(section, f"{key}.gradient") is not None:
            self.choice(section, f"{key}.gradient", tuple(GRADIENTS))
        made = dict(
            meridian=meridian, gradient=section.get("gradient"),
            variable_light=self.flag(
                section, f"{key}.variable_light_transmittance"),
            constants=self.constants(section, f"{key}.constants",
                                     vegetation),
            start=self.given_states(section, f"{key}.start", STAMP,
                                    "10.01.2015.00.00.00"),
            **self.dhsvm_output(section, f"{key}.output", values))
        return None if len(self.problems) > before else DhsvmOptions(**made)

    def dhsvm_steps(self, period, start, said=False):
        """DHSVM stops unless a day is a whole number of steps and one of
        them starts at midnight on its clock (Calendar.c:403-414 at e6f333d).
        ``start`` is the start of the period on that clock, or None. Without
        a meridian the clock that period.start is written in stands for it.
        """
        day, step = timedelta(days=1), period.timestep
        if day % step:
            self.problem("period.timestep_minutes",
                         "DHSVM needs a step that divides 24 hours")
            return
        if start is None:
            return
        midnight = start.replace(hour=0, minute=0, second=0, microsecond=0)
        if (start - midnight) % step:
            self.problem(
                "period.start", "DHSVM needs a start that is a whole number "
                "of steps after midnight" + (
                    f"; this is {start:%Y-%m-%d %H:%M} on its clock, "
                    f"{clock_name(start.utcoffset())}" if said else ""))

    def meridian(self, section, key):
        """The meridian whose standard time is on the clock of DHSVM."""
        value = self.number(section, key)
        if value is None:
            return None
        if not -180 <= value <= 180:
            self.problem(key, f"must be from -180 to 180, got {value:g}")
            return None
        # clocks differ from UTC by quarters of an hour
        if value % 3.75:
            self.problem(key, "must be the meridian of the standard time of "
                         "the clock on which DHSVM shall run, 15 degrees for "
                         "each hour ahead of UTC, such as -75 for Eastern "
                         "Standard Time; it is not the longitude of the "
                         f"basin. Got {value:g}")
            return None
        return value

    def flag(self, section, key):
        """A key that must be there and true or false."""
        value = self._get(section, key)
        if value is not None and not isinstance(value, bool):
            self.problem(key, f"must be true or false, got {value!r}")
        return value

    def constants(self, section, key, vegetation):
        """The constants of DHSVM, or None. ``vegetation`` is the checked
        section, or None."""
        given = self._get(section, key)
        if given is None:
            return None
        if not isinstance(given, dict):
            self.problem(key, f"must be a mapping, got {given!r}")
            return None
        before = len(self.problems)
        self.known_keys(f"{key}.", given, tuple(CONSTANTS))
        made = {}
        for name, item in CONSTANTS.items():
            made[name] = self.number(given, f"{key}.{name}")
            problem = made[name] is not None and item.problem(made[name])
            if problem:
                self.problem(f"{key}.{name}", problem)
        if len(self.problems) == before:
            found = constant_problems(made)
            # which classes of a land cover map there are is not known yet;
            # the writer looks at those of the case
            if vegetation is not None and vegetation.map != "nlcd":
                found += canopy_problems(vegetation.classes, made)
            for name, text in found:
                self.problem(f"{key}.{name}", text)
        return made

    def given_states(self, section, key, pattern, example):
        """The state files to start from; None for a cold start, or if they
        are not usable. The date in their names follows ``pattern``."""
        given = self._get(section, key)
        if given is None or given == "cold":
            return None
        if not isinstance(given, dict):
            self.problem(key, "must be cold, or the state files of an "
                         f"earlier run as {{folder: ..., stamp: {example}}}; "
                         f"got {given!r}")
            return None
        self.known_keys(f"{key}.", given, ("folder", "stamp"))
        folder, stamp = self.path(given, f"{key}.folder"), given.get("stamp")
        if stamp is not None and not (isinstance(stamp, str)
                                      and pattern.fullmatch(stamp)):
            self.problem(f"{key}.stamp", "must be the date in the names of "
                         f"the state files, such as {example}; got "
                         f"{stamp!r}")
        return GivenStates(folder, stamp)

    def output(self, section, key, more=()):
        """What a model shall write: the section ``output``, and of it what
        every model has. ``more`` are its other keys."""
        given = section.get("output")
        if given is None:       # optional, also with every line commented
            return {}, {}
        if not isinstance(given, dict):
            self.problem(key, f"must be a mapping, got {given!r}")
            return {}, {}
        self.known_keys(f"{key}.", given, ("streamflow", "state_at_end",
                                           *more))
        return given, dict(
            streamflow=self.choice(given, f"{key}.streamflow",
                                   ("outlets", "all")),
            state_at_end=self.flag({"state_at_end": True, **given},
                                   f"{key}.state_at_end"))

    def dhsvm_output(self, section, key, values):
        """What DHSVM shall write, as values of DhsvmOptions."""
        given, made = self.output(section, key, ("pixels", "maps"))
        return dict(made, pixels=self.pixels(given, f"{key}.pixels"),
                    maps=self.maps(given, f"{key}.maps", values))

    def ef5(self, data, values):
        """The settings of EF5; None if there are none or they are not
        usable. ``values`` are the checked sections, None where one is not
        usable."""
        models, key = data.get("models"), "models.ef5"
        section = models.get("ef5") if isinstance(models, dict) else None
        if section is None:
            return None
        if not isinstance(section, dict):
            self.problem(key, "must be a mapping with snow, parameters and "
                              f"start; got {section!r}")
            return None
        before = len(self.problems)
        self.known_keys(f"{key}.", section, (
            "snow", "temperature_lapse_rate", "parameters",
            "overland_manning_n", "start", "output"))
        if self._get(section, f"{key}.snow") is not None:
            self.choice(section, f"{key}.snow", SNOW)
        parameters = self.ef5_parameters(
            section, f"{key}.parameters",
            warm=isinstance(section.get("start"), dict))
        made = dict(
            snow=section.get("snow"), parameters=parameters,
            lapse_rate=self.ef5_lapse_rate(
                section, f"{key}.temperature_lapse_rate"),
            roughness=self.overland_roughness(
                section, f"{key}.overland_manning_n",
                parameters.get("alpha0", DERIVED) == DERIVED),
            start=self.given_states(section, f"{key}.start",
                                    ef5_states.STAMP, "20151001_0000"),
            **self.output(section, f"{key}.output")[1])
        self.ef5_needs(data, values, key, made)
        return None if len(self.problems) > before else Ef5Options(**made)

    def ef5_lapse_rate(self, section, key):
        """How the temperature changes with the height, or None."""
        name = key.rpartition(".")[2]
        if section.get("snow") == NO_SNOW and name in section:
            self.problem(key, "is not used: EF5 takes a temperature for its "
                              "snow alone, and snow is none")
        if section.get("snow") != SNOW17:
            return None
        value = self.number(section, key)
        # the limits are those of DHSVM's constant with this name
        problem = value is not None and CONSTANTS[name].problem(value)
        if problem:
            self.problem(key, problem)
        return value

    def ef5_parameters(self, section, key, warm):
        """The parameters of EF5, as Ef5Options has them. A run that starts
        from given states (``warm``) has the water in the soil from there."""
        given = self._get(section, key)
        if given is None:
            return {}
        if not isinstance(given, dict):
            self.problem(key, f"must be a mapping, got {given!r}")
            return {}
        used = parameters_of(section.get("snow") == SNOW17)
        self.known_keys(f"{key}.", given, tuple(PARAMETERS))
        for name in given if section.get("snow") == NO_SNOW else ():
            if name in PARAMETERS and name not in used:
                self.problem(f"{key}.{name}", "is not used: it is one of "
                             "Snow-17, and snow is none")
        made = {}
        for name, item in used.items():
            if name == "iwu" and warm:
                if name in given:
                    self.problem(f"{key}.{name}", "is not used: the water in "
                                 "the soil is that of the given state")
                continue
            made[name] = self.ef5_parameter(given, f"{key}.{name}", item)
        for pair in PAIRS:
            one, other = (made[name] for name in pair)
            if None not in (one, other) \
                    and (one == DERIVED) != (other == DERIVED):
                self.problem(key, f"{' and '.join(pair)} are one equation: "
                                  "derive both of them, or give both")
        least, most = made.get("mfmin"), made.get("mfmax")
        if type(least) is type(most) is float and least > most:
            self.problem(key, f"mfmin, {least:g}, is above mfmax, {most:g}. "
                              "They are the melt factors of December 21, the "
                              "least of the year, and of June 21, the "
                              "greatest")
        return made

    def ef5_parameter(self, section, key, item):
        """A number, DERIVED or a Raster."""
        value = self._get(section, key)
        if value == DERIVED:
            if not item.derivable:
                self.problem(key, "cannot be derived from the case; give a "
                                  f"number, {item.span()}")
            return DERIVED
        if isinstance(value, dict) and item.raster:
            self.known_keys(f"{key}.", value, ("path", "factor", *_SOURCE))
            return Raster(self.path(value, f"{key}.path"),
                          1.0 if "factor" not in value else
                          self.positive(value, f"{key}.factor"),
                          self.source(value, key))
        if value is None:
            return None
        if type(value) not in (int, float) or not math.isfinite(value):
            self.problem(key, "must be a number"
                         + ", {path: ...} for a raster" * item.raster
                         + f", or {DERIVED}" * item.derivable
                         + f"; got {value!r}")
            return None
        problem = item.problem(value)
        if problem:
            self.problem(key, problem)
        return float(value)

    def overland_roughness(self, section, key, used):
        """Manning's n of the ground: a number, or {vegetation class:
        number}; None where alpha0 is not derived with it."""
        name = key.rpartition(".")[2]
        if not used:
            if name in section:
                self.problem(key, "is not used: alpha0 is not derived")
            return None
        value = self._get(section, key)
        if value is None:
            return None
        if isinstance(value, dict):
            if not value:
                self.problem(key, "must be a number, or one for each "
                                  "vegetation class; got none")
            given = {(of_class, f"{key}.{of_class}"): value
                     for of_class in value}
        else:
            given = {(None, key): section}
        made = {of_class: self.positive(where, place)
                for (of_class, place), where in given.items()}
        for (of_class, place) in given:
            if made[of_class] and made[of_class] > ROUGHEST:
                self.problem(place, f"must be at most {ROUGHEST:g}, a "
                             "Manning's n in s m-1/3; got "
                             f"{made[of_class]:g}")
        return made if isinstance(value, dict) else made[None]

    def ef5_needs(self, data, values, key, made):
        """Report the sections that these settings need and that are not
        there."""
        soil = data.get("soil")
        derived = [name for name, value in made["parameters"].items()
                   if value == DERIVED]
        of_soil = [name for name in ("wm", "b", "fc", "under", "leaki")
                   if name in derived]
        if data.get("forcing") is None:
            self.problem(key, "the input files of EF5 need the section "
                              "forcing")
        if soil is None and of_soil:
            self.problem(key, f"{', '.join(of_soil)} cannot be derived "
                              "without the section soil")
        elif isinstance(soil, dict) and soil.get("depth") is None \
                and "under" in derived:
            self.problem(key, "under and leaki cannot be derived without the "
                              "section soil.depth")
        if isinstance(made["roughness"], dict) \
                and data.get("vegetation") is None:
            self.problem(f"{key}.overland_manning_n", "has a number for each "
                         "vegetation class, and there is no section "
                         "vegetation")
        forcing = values["forcing"]
        if forcing is not None and forcing.wind_height is None:
            self.problem(key, "the evapotranspiration for EF5 needs the wind "
                              "at 2 m, so forcing.wind_height_m has to say "
                              "how high above ground it was measured")

    def report(self, data):
        """What the report gets besides the case."""
        if data.get("report") is None:
            return ReportOptions()
        section = self.section(data, "report", (
            "preparation", "wader", "expected_findings", "leave_out_days",
            "flows"))
        days = section.get("leave_out_days", LEAVE_OUT)
        if type(days) is not int or not 0 <= days <= 366:
            self.problem("report.leave_out_days", "must be a whole number of "
                         f"days, from 0 to 366; got {days!r}")
        return ReportOptions(
            wader=None if section.get("wader") is None
            else self.path(section, "report.wader"),
            expected=self.expected(section, "report.expected_findings"),
            leave_out=days, flows=self.flows(section, "report.flows"),
            preparation=None if section.get("preparation") is None
            else self._text(section, "report.preparation"))

    def expected(self, section, key):
        """The findings of wader that are known, each with its reason."""
        made = []
        for number, item in enumerate(self.items(
                section, key, "{rule: DHSVM-NET-014, warnings: 8, says: "
                "it ends in 8 places, reason: flats of the DEM}"), start=1):
            place = f"{key}.{number}"
            self.known_keys(f"{place}.", item, ("rule", "errors", "warnings",
                                                "says", "reason"))
            rule = self._text(item, f"{place}.rule")
            if rule and not _RULE.fullmatch(rule):
                self.problem(f"{place}.rule", "must be a rule of wader, such "
                             f"as DHSVM-NET-014; got {rule!r}")
            elif rule in [known.rule for known in made]:
                self.problem(key, f"{rule} is there twice")
            counts = [self.count(item, f"{place}.{kind}")
                      for kind in ("errors", "warnings")]
            if counts == [0, 0]:
                self.problem(place, "expects neither errors nor warnings")
            made.append(Expected(rule, *counts, *(
                self._text(item, f"{place}.{part}")
                for part in ("reason", "says"))))
        return tuple(made)

    def flows(self, section, key):
        """The flows that are set beside that of the case."""
        made = []
        for number, item in enumerate(self.items(
                section, key, "{name: gauge, kind: gauge, form: table, ...}"),
                start=1):
            name = self._text(item, f"{key}.{number}.name")
            if name and name in [flow.name for flow in made]:
                self.problem(key, f"{name!r} is there twice")
                continue
            if name and name.upper() in ("DHSVM", "EF5"):
                self.problem(f"{key}.{number}.name", f"{name} stands for the "
                             "model of the case in the report; give the "
                             "other flow a name of its own, such as DHSVM of "
                             "2024")
            place = f"{key}.{number}"
            self.known_keys(f"{place}.", item, (
                "name", "kind", "form", "path", "utc_offset_hours", "stamp",
                "points", *_SOURCE))
            for what, known in (("kind", FLOW_KINDS), ("form", FLOW_FORMS)):
                if self._get(item, f"{place}.{what}") is not None:
                    self.choice(item, f"{place}.{what}", known)
            form, stamp = item.get("form"), item.get("stamp")
            if form == "dhsvm" and stamp not in (None, STAMPS[0]):
                self.problem(f"{place}.stamp", "DHSVM names a step by its "
                             "start")
            elif form == "table" and self._get(
                    item, f"{place}.stamp") is not None:
                self.choice(item, f"{place}.stamp", STAMPS)
            made.append(OtherFlow(
                name, item.get("kind"), form,
                self.path(item, f"{place}.path"),
                self.offset(item, f"{place}.utc_offset_hours"),
                self.points(item, f"{place}.points"), stamp or STAMPS[0],
                self.source(item, place)))
        return tuple(made)

    def points(self, section, key):
        """Where a flow is compared."""
        made = []
        for number, item in enumerate(self.items(
                section, key, "{reach: outlet, column: outlet_1}"), start=1):
            place = f"{key}.{number}"
            self.known_keys(f"{place}.", item, (
                "reach", "column", "drainage_area_km2", "limit_pct"))
            reach = self._get(item, f"{place}.reach")
            if reach != "outlet" and type(reach) is not int:
                if reach is not None:
                    self.problem(f"{place}.reach", "must be outlet or the "
                                 f"number of a reach; got {reach!r}")
                continue
            reach = None if reach == "outlet" else reach
            if reach in [point.reach for point in made]:
                self.problem(key, f"{reach or 'outlet'} is there twice")
            made.append(Point(reach, self._text(item, f"{place}.column"), *(
                None if item.get(name) is None
                else self.positive(item, f"{place}.{name}")
                for name in ("drainage_area_km2", "limit_pct"))))
        if not section.get("points"):
            self.problem(key, "names no place, such as {reach: outlet, "
                         "column: outlet_1}")
        return tuple(made)

    def items(self, section, key, example):
        """A list of mappings; () when the key is absent or not usable."""
        given = section.get(key.rpartition(".")[2])
        if given is None:
            return ()
        if not isinstance(given, list) or not all(
                isinstance(item, dict) for item in given):
            self.problem(key, f"must be a list, such as [{example}]; got "
                              f"{given!r}")
            return ()
        return given

    def pixels(self, section, key):
        """The places for which DHSVM writes every step."""
        made = []
        for number, item in enumerate(self.items(
                section, key, "{name: ridge, x: 266633, y: 3896366}"),
                start=1):
            name = self.name(item, f"{key}.{number}.name")
            if name and name in [pixel.name for pixel in made]:
                self.problem(key, f"{name!r} is there twice")
                continue
            place = f"{key}.{name or number}"
            self.known_keys(f"{place}.", item, ("name", "x", "y"))
            made.append(Pixel(name, *(self.number(item, f"{place}.{axis}")
                                      for axis in "xy")))
        return tuple(made)

    def maps(self, section, key, values):
        """The maps that DHSVM shall write."""
        made = []
        for number, item in enumerate(self.items(
                section, key, "{variable: Snow.Swq, times: [2016-04-01]}"),
                start=1):
            place = f"{key}.{number}"
            self.known_keys(f"{place}.", item, ("variable", "layer", "times"))
            name = self._get(item, f"{place}.variable")
            if name is None:
                continue
            if not isinstance(name, str) or name not in MAP_VARIABLES:
                self.problem(f"{place}.variable", "must be one of "
                             + ", ".join(MAP_VARIABLES) + f"; got {name!r}")
                continue
            layer = self.layer(item, f"{place}.layer", name, values)
            if (name, layer) in [(m.variable, m.layer) for m in made]:
                # DHSVM would write both to one file
                self.problem(key, name + (f" layer {layer}" if layer else "")
                             + " is there twice; give all its times at once")
                continue
            made.append(MapOutput(name, layer, self.map_times(
                item, f"{place}.times", values["period"])))
        return tuple(made)

    def layer(self, section, key, name, values):
        """The layer of the map variable ``name``, or None."""
        variable, layer = MAP_VARIABLES[name], section.get("layer")
        if not variable.layers:
            if layer is not None:
                self.problem(key, f"{name} has no layers")
            return None
        soil, vegetation = values["soil"], values["vegetation"]
        if self._get(section, key) is None or None in (soil, vegetation):
            return layer
        count = layer_count(variable, vegetation.classes, len(soil.layers))
        if type(layer) is not int or not 1 <= layer <= count:
            self.problem(key, f"must be from 1 to {count}, got {layer!r}: "
                              f"the number of the {variable.layers}")
        return layer

    def map_times(self, section, key, period):
        """The times of the maps of a variable, in UTC, in their order."""
        given = self._get(section, key)
        if given is None:
            return ()
        if not isinstance(given, list) or not given:
            self.problem(key, "must be a list of times such as "
                              f"2016-04-01T00:00, got {given!r}")
            return ()
        times = [self.time({"times": item}, key) for item in given]
        times = sorted({item.astimezone(timezone.utc) for item in times
                        if item is not None})
        for item in times if period else ():
            if not period.start < item <= period.end \
                    or (item - period.start) % period.timestep:
                self.problem(key, f"{item:%Y-%m-%d %H:%M} UTC is not the end "
                             "of a step of the period. A map holds the "
                             "values at the end of a step")
        return tuple(times)


class _Absent(dict):
    """An unusable section, already reported: its keys are not reported."""
