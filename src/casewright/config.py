"""Read and check the YAML configuration of a case.

The file is checked as a whole: every problem is collected and reported with
the key it belongs to, so one run is enough to fix a file. Unknown keys are
errors, because a misspelt key would otherwise leave a default in force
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

from casewright.basin import (MAX_OUTLET_DISTANCE, MIN_OVERLAP,
                              OTHER_OUTLETS_LIMIT)
from casewright.channels import CUT_FRACTION, REGIONS, HydraulicGeometry
from casewright.dhsvm.directions import MAX_STRANDED_SHARE
from casewright.grid import (check_discretization, check_routing_resolution,
                             crs_problem)
from casewright.routing import ENGINES
from casewright.soil import build_classes
from casewright.soil_depth import CUT_DEPTHS, Formula, formula_from, too_deep
from casewright.standard_case import (FORCING_FORMS, FORCING_VALUES, GROUND,
                                      INTERPOLATIONS, MAX_SOIL_DEPTH,
                                      SOIL_DEPTH_MAPS)
from casewright.units import known_unit, unit_problem
from casewright.vegetation import build_classes as build_vegetation_classes
from casewright.vegetation import burn_classes_from, burned_name_problems

SCHEMA_VERSION = 1
MODELS = ("dhsvm", "ef5")
PLANNED_MODELS = ("wflow_sbm",)
SOIL_MAPS = ("uniform", "file")
PLANNED_SOIL_MAPS = ("solus100",)
VEGETATION_MAPS = ("uniform", "file")
PLANNED_VEGETATION_MAPS = ("nlcd",)
PLANNED_FORCING_FORMS = ("aorc",)
STAMPS = ("start", "end")

_SOURCE = ("source", "version", "licence")
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")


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
    described: tuple = ("", "", "")     # its title, version and licence
    missing_in_basin: str = "stop"      # or "nearest"


@dataclass(frozen=True)
class SoilOptions:
    """Where the soil class of a cell comes from, and the classes; see
    soil.py."""

    map: str                    # "uniform" or "file"
    layers: tuple               # thickness in m, from the surface down
    classes: tuple              # standard_case.SoilClass; class 1 first
    path: Path | None = None    # for "file": the raster of class numbers,
    described: tuple = ("", "", "")     # its title, version and licence,
    numbers: dict | None = None         # {its number: number of the class}
    missing_in_basin: str = "stop"      # or "nearest"
    depth: SoilDepthOptions | None = None   # None: the case gets no depth


@dataclass(frozen=True)
class BurnOptions:
    """Burn severity to lay over the vegetation classes; see
    vegetation.py."""

    path: Path                  # the raster of a burn severity index,
    described: tuple            # its title, version and licence
    classes: tuple              # vegetation.BurnClass; least severe first


@dataclass(frozen=True)
class VegetationOptions:
    """Where the vegetation class of a cell comes from, and the classes; see
    vegetation.py."""

    map: str                    # "uniform" or "file"
    date: str                   # the day from which the map holds
    classes: tuple              # standard_case.VegetationClass; class 1 first
    path: Path | None = None    # for "file": the raster of class numbers,
    described: tuple = ("", "", "")     # its title, version and licence,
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
    described: tuple = ("", "", "")     # title, version and licence


@dataclass(frozen=True)
class ForcingOptions:
    """Where the forcing comes from, and how its files are read; see
    forcing.py."""

    form: str                   # one of FORCING_FORMS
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
    described: tuple = ("", "", "")     # its title, version and licence,
    crs: CRS | None = None      # None: the file names it,
    variables: dict | None = None   # {name: (name in the file, unit or None
    #                                 for the one in the file)}
    missing_in_basin: str = "stop"  # or "nearest"


@dataclass(frozen=True)
class Config:
    """A checked configuration. Paths are absolute."""

    name: str
    output_dir: Path
    basin_polygon: Path
    basin_source: tuple         # title, version, licence; "" if not given
    crs: CRS
    resolution: float
    dem_path: Path
    dem_source: tuple
    routing: Routing
    channels: Channels
    period: Period
    models: tuple
    soil: SoilOptions | None = None     # None: the case gets no soil
    vegetation: VegetationOptions | None = None     # None: no vegetation
    forcing: ForcingOptions | None = None       # None: no forcing


def template_text():
    """Return the commented example configuration."""
    return (resources.files("casewright") / "template.yaml").read_text(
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
                                "models"))
    case = check.section(data, "case", ("name", "output_dir"))
    basin = check.section(data, "basin", ("polygon", "huc", *_SOURCE))
    grid = check.section(data, "grid", ("crs", "resolution", "discretization",
                                        "routing_resolution"))
    dem = check.section(data, "dem", ("path", *_SOURCE))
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
        basin_polygon=check.path(basin, "basin.polygon"),
        basin_source=check.source(basin, "basin"),
        crs=check.crs(grid, "grid.crs"),
        resolution=check.positive(grid, "grid.resolution"),
        dem_path=check.path(dem, "dem.path"),
        dem_source=check.source(dem, "dem"),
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
    values["forcing"] = check.forcing(data)
    soil = data.get("soil")
    if not isinstance(soil, dict) or soil.get("depth") is None:
        for key in ("cut_depth", "cut_depth_fraction"):
            if key in channels:     # it would be read by nothing
                check.problem(f"channels.{key}", "needs soil.depth: a cut "
                              "depth is a part of the soil depth of its cell")
    if values["period"] and "dhsvm" in (values["models"] or ()):
        check.dhsvm_steps(values["period"])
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
        output = values["output_dir"]
        if output and output.exists() and not output.is_dir():
            self.problem("case.output_dir", f"is a file: {output}")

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
        if kind in PLANNED_SOIL_MAPS:
            self.problem("soil.map", f"{kind} is planned but not supported "
                                     "yet")
        elif kind is not None and kind not in SOIL_MAPS:
            self.problem("soil.map", "must be one of " + ", ".join(SOIL_MAPS)
                         + f", got {kind!r}")
        # keys of the other kind would be read by nothing
        other = {"uniform": ("path", *_SOURCE, "numbers", "missing_in_basin"),
                 "file": ("class",)}.get(kind, ())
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
                           classes=classes, **options)

    def class_map(self, section, name, kind, options, example):
        """The classes that a class map of ``kind`` in the section ``name``
        asks for, as {class: the key that asked for it}. For a raster, its
        path and what its numbers mean go into ``options``."""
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
        return names

    def vegetation(self, data, period):
        """The vegetation section; None if there is none or it is not
        usable. ``period`` is the checked period, or None."""
        if data.get("vegetation") is None:      # optional, as soil is
            return None
        section = self.section(data, "vegetation", (
            "map", "date", "class", "path", *_SOURCE, "numbers",
            "missing_in_basin", "every_class", "classes", "burn"))
        if isinstance(section, _Absent):
            return None
        before = len(self.problems)
        if data.get("soil") is None:
            self.problem("vegetation", "needs the section soil: the roots "
                         "of a class are given for each layer of "
                         "soil.layers_m")
        kind = self._get(section, "vegetation.map")
        if kind in PLANNED_VEGETATION_MAPS:
            self.problem("vegetation.map", f"{kind} is planned but not "
                                           "supported yet")
        elif kind is not None and kind not in VEGETATION_MAPS:
            self.problem("vegetation.map", "must be one of "
                         + ", ".join(VEGETATION_MAPS) + f", got {kind!r}")
        # keys of the other kind would be read by nothing
        other = {"uniform": ("path", *_SOURCE, "numbers", "missing_in_basin"),
                 "file": ("class",)}.get(kind, ())
        for key in other:
            if key in section:
                self.problem(f"vegetation.{key}",
                             f"is not used with map: {kind}")
        day = section.get("date")
        if day is None:     # the map holds from the start of the period
            day = period and f"{period.start:%Y-%m-%d}"
        else:
            day = self.day(day, "vegetation.date")
        options = dict(map=kind, date=day)
        names = self.class_map(section, "vegetation", kind, options,
                               "{41: forest, 71: grass}")
        layers = self.soil_layers
        options["burn"] = self.burn(section, layers, names)
        if layers is None or not names:
            return None
        classes, found = build_vegetation_classes(
            names, len(layers), section.get("every_class"),
            section.get("classes"))
        for key, text in found:
            self.problem(key, text)
        if len(self.problems) > before or day is None:
            return None
        return VegetationOptions(classes=classes, **options)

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

    def forcing(self, data):
        """The forcing section; None if there is none or it is not
        usable."""
        if data.get("forcing") is None:         # optional, as soil is
            return None
        stations, grid = FORCING_FORMS
        keys = {stations: ("stations", "columns", "header_lines"),
                grid: ("path", "crs", "variables", "elevation",
                       "missing_in_basin")}
        section = self.section(data, "forcing", (
            "form", "utc_offset_hours", "stamp", *keys[stations],
            *keys[grid], *_SOURCE, "fill_gaps_up_to", "interpolation",
            "on_clock_problem", "wind_height_m"))
        if isinstance(section, _Absent):
            return None
        before = len(self.problems)
        form = self._get(section, "forcing.form")
        if form in PLANNED_FORCING_FORMS:
            self.problem("forcing.form", f"{form} is planned but not "
                                         "supported yet")
        elif form is not None and form not in FORCING_FORMS:
            self.problem("forcing.form", "must be one of "
                         + ", ".join(FORCING_FORMS) + f", got {form!r}")
        for other, names in keys.items():
            if form in FORCING_FORMS and form != other:
                for key in names:       # nothing would read them
                    if key in section:
                        self.problem(f"forcing.{key}",
                                     f"is not used with form: {form}")
        # the two have no default: the time stamps do not say them
        hours = self._get(section, "forcing.utc_offset_hours")
        if hours is not None and not (
                type(hours) in (int, float) and -12 <= hours <= 14
                and (hours * 60) % 1 == 0):
            self.problem("forcing.utc_offset_hours", "must be the hours that "
                         "the clock of the time stamps is ahead of UTC, from "
                         "-12 to 14, such as -5 for Eastern Standard Time; "
                         f"got {hours!r}")
            hours = None
        if self._get(section, "forcing.stamp") is not None:
            self.choice(section, "forcing.stamp", STAMPS)
        described = self.source(section, "forcing")
        options = dict(
            form=form, stamp=section.get("stamp"),
            utc_offset=None if hours is None else timedelta(hours=hours),
            interpolation=self.choice(
                {"interpolation": "inverse_distance" if form == stations
                 else "nearest", **section}, "forcing.interpolation",
                INTERPOLATIONS),
            longest_gap=self.count(section, "forcing.fill_gaps_up_to"),
            on_clock_problem=self.choice(
                section, "forcing.on_clock_problem", ("stop", "report")),
            wind_height=None if section.get("wind_height_m") is None
            else self.positive(section, "forcing.wind_height_m"))
        if form == stations:
            options.update(
                stations=self.stations(section, described),
                columns=self.columns(section),
                header_lines=self.count(section, "forcing.header_lines"))
        elif form == grid:
            options.update(
                path=self.path(section, "forcing.path"), described=described,
                crs=self.any_crs(section, "forcing.crs"),
                variables=self.grid_variables(section),
                missing_in_basin=self.choice(
                    section, "forcing.missing_in_basin",
                    ("stop", "nearest")))
        if len(self.problems) > before:
            return None
        return ForcingOptions(**options)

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
        """Title, version and licence of an input; "" where not given."""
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

    def dhsvm_steps(self, period):
        """DHSVM stops unless a day is a whole number of steps and one of
        them starts at midnight (Calendar.c:403-414 at e6f333d). Midnight is
        taken on the clock that period.start is written in."""
        day, step = timedelta(days=1), period.timestep
        if day % step:
            self.problem("period.timestep_minutes",
                         "DHSVM needs a step that divides 24 hours")
            return
        start = self.start_as_written
        midnight = start.replace(hour=0, minute=0, second=0, microsecond=0)
        if (start - midnight) % step:
            self.problem("period.start", "DHSVM needs a start that is a "
                                         "whole number of steps after "
                                         "midnight")

    def models(self, data):
        value = data.get("models")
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


class _Absent(dict):
    """An unusable section, already reported: its keys are not reported."""
