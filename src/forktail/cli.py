"""The ``forktail`` command.

Exit status: 0 on success, 1 when the configuration or a file is not usable,
2 when the command line itself is wrong (argparse).
"""

import argparse
import sys
from contextlib import ExitStack
from datetime import timedelta
from pathlib import Path

from pyogrio.errors import DataSourceError
from rasterio.errors import RasterioIOError

from forktail import __version__, prism
from forktail.basin import BasinError, OutletError
from forktail.checksums import lines_of
from forktail.config import ConfigError, load_config, template_text
from forktail.dhsvm import DhsvmFileError
from forktail.dhsvm.directions import (StrandedWaterError,
                                       check_stranded_water)
from forktail.dhsvm.forcing import MAX_STATIONS
from forktail.dhsvm.input_set import write_input_set
from forktail.downloads import DownloadError
from forktail.ef5 import input_set as ef5
from forktail.ef5.check import LOG
from forktail.ef5.settings import DERIVED
from forktail.ef5.terrain import EF5Error
from forktail.evapotranspiration import add_evapotranspiration
from forktail.forcing import (FETCHED, ForcingError, add_forcing,
                              clock_name)
from forktail.network import NetworkError
from forktail.report.runs import ResultError
from forktail.report.whole import REPORT, write_report
from forktail.routing import RoutingError
from forktail.soil import SoilError, add_soil
from forktail.soil_depth import add_cut_depths, add_soil_depth
from forktail.standard_case import (CASE, READ, SAID, SUMS, CaseError,
                                    new_file, new_folder, write_case)
from forktail.terrain import InputError, elevations, terrain_case
from forktail.vegetation import VegetationError, add_vegetation

# For each model, what writes its input into a folder of its name, and how
# to start it there.
WRITERS = {
    "dhsvm": (write_input_set, "start DHSVM in that folder: DHSVM INPUT"),
    "ef5": (ef5.write_input_set,
            f"start EF5 in that folder: ef5 {ef5.CONTROL} > {LOG}")}


def main(argv=None):
    args = _parser().parse_args(argv)
    return args.run(args)


def _parser():
    parser = argparse.ArgumentParser(
        prog="forktail",
        description="Prepare input cases for distributed hydrological models "
                    "from one configuration file.")
    parser.add_argument("--version", action="version",
                        version=f"forktail {__version__}")
    commands = parser.add_subparsers(title="commands", metavar="<command>",
                                     required=True)

    init = commands.add_parser(
        "init", help="write a commented example configuration")
    init.add_argument("path", nargs="?", type=Path,
                      default=Path("forktail.yaml"),
                      help="file to write (default: %(default)s)")
    init.set_defaults(run=_init)

    validate = commands.add_parser(
        "validate", help="check a configuration and the files it names")
    validate.add_argument("config", type=Path, help="configuration file")
    validate.set_defaults(run=_validate)

    build = commands.add_parser(
        "build", help="build the standard case and the input of the models",
        description="Route the DEM, derive the basin and its channel "
                    "network, give every cell its soil class, its soil "
                    "depth and its vegetation class and every channel cell "
                    "its cut depth, read the forcing of the period, and "
                    "write them as a standard case to the folder "
                    "standard_case in case.output_dir. With settings under "
                    "models.dhsvm also write the folder dhsvm beside it, "
                    "which holds the input file of DHSVM and every file "
                    "that it names; start DHSVM there. A case for DHSVM is "
                    "not written where DHSVM's own flow directions, which "
                    "it takes from the DEM, lead to no channel from more of "
                    "the basin than routing.max_stranded_share allows. "
                    "With settings under models.ef5 also write the folder "
                    "ef5, which holds the control file of EF5 and every "
                    "file that it names. What is downloaded is kept in "
                    "case.cache_dir, and a later build reads it there. What "
                    f"the build says is kept in {SAID} beside these folders, "
                    f"the configuration that it read in {READ}, and the "
                    f"checksums of the input of the models in {SUMS}.")
    build.add_argument("config", type=Path, help="configuration file")
    build.set_defaults(run=_build)

    report = commands.add_parser(
        "report", help="write a report on a case that was built",
        description="Look at the case that build made from this "
                    "configuration, at what the models left in their "
                    "folders, and at the files that the section report "
                    f"names, and write {REPORT} beside the standard case: "
                    "one page for any browser, which says what the case is, "
                    "what is in order, what is not, and what nobody has "
                    "looked at. An older report is replaced. The exit status "
                    "says whether the report was written, not what it says.")
    report.add_argument("config", type=Path, help="configuration file")
    report.set_defaults(run=_report)
    return parser


def _init(args):
    try:
        with open(args.path, "x", encoding="utf-8") as f:  # never overwrite
            f.write(template_text())
    except OSError as exc:
        print(f"forktail: cannot write {args.path}: {exc.strerror}",
              file=sys.stderr)
        return 1
    print(f"wrote {args.path}")
    return 0


def _build(args):
    said = []

    def say(*lines):
        """Print lines while the work goes on, and keep them."""
        said.extend(lines)
        for line in lines:
            print(line, flush=True)
    try:
        config = load_config(args.config, check_files=True)
        read = args.config.read_bytes()
        folder = config.output_dir / CASE
        settings = {name: getattr(config, name) for name in WRITERS
                    if getattr(config, name) is not None}
        for made in (folder, *(config.output_dir / name
                               for name in (*settings, SAID, READ, SUMS))):
            if made.exists():           # before the work, not after it
                raise CaseError(f"{made} exists; it is never overwritten")
        case, _ = terrain_case(config, say=say)
        notes = check_stranded_water(
            case, config.routing.max_stranded_share) \
            if "dhsvm" in config.models else []
        if config.soil is not None:
            notes += add_soil(case, config.soil, config.cache_dir)
            if config.soil.depth is not None:
                notes += add_soil_depth(case, config.soil.depth)
                notes += add_cut_depths(case, config.channels)
        if config.vegetation is not None:
            notes += add_vegetation(case, config.vegetation, config.period,
                                    config.cache_dir)
        if config.forcing is not None:
            notes += add_forcing(
                case, config.forcing, config.period,
                MAX_STATIONS if "dhsvm" in config.models else None,
                elevations(config).path, config.cache_dir, say)
            if config.ef5 is not None:
                notes += add_evapotranspiration(case)
        say(*notes)                     # a long series takes a while
        with ExitStack() as drafts:     # all of it, or none
            kept = {name: drafts.enter_context(
                new_file(config.output_dir / name)) for name in (
                    SAID, READ, *([SUMS] if settings else []))}
            sums = []
            for name, options in settings.items():
                draft = drafts.enter_context(
                    new_folder(config.output_dir / name))
                say(*WRITERS[name][0](case, options, config.period, draft))
                sums += lines_of(draft, name)
            last = _written(config, folder, settings)
            kept[SAID].write_text("\n".join([*said, *last]) + "\n",
                                  encoding="utf-8")
            kept[READ].write_bytes(read)
            if sums:
                kept[SUMS].write_text("\n".join(sums) + "\n",
                                      encoding="utf-8")
            write_case(case, folder)
    except (ConfigError, CaseError, InputError, RoutingError, BasinError,
            NetworkError, OutletError, DownloadError, SoilError,
            StrandedWaterError, VegetationError, ForcingError,
            DhsvmFileError, EF5Error, RasterioIOError,
            DataSourceError) as exc:
        print(f"forktail: {exc}", file=sys.stderr)
        return 1
    print("\n".join(last))
    return 0


def _report(args):
    try:
        lines = write_report(args.config)
    except (ConfigError, CaseError, ResultError, EF5Error, OSError) as exc:
        print(f"forktail: {exc}", file=sys.stderr)
        return 1
    print("\n".join(lines))
    return 0


def _written(config, folder, settings):
    """What a build says at its end."""
    lines = [f"wrote {folder}"]
    for name in config.models:
        lines += [f"wrote {config.output_dir / name}", WRITERS[name][1]] \
            if name in settings else [
                f"{name}: models.{name} has no settings, so its input files "
                "are not written"]
    return lines


def _validate(args):
    try:
        config = load_config(args.config, check_files=True)
    except ConfigError as exc:
        print(exc, file=sys.stderr)
        return 1
    period, soil, vegetation = config.period, config.soil, config.vegetation
    depth = plants = weather = "none"
    models = "".join(f"  {name:<11}{_settings_of(config, name)}\n"
                     for name in config.models)
    dem = config.dem_path or "3dep, " + (
        f"as of {config.dem_as_of}, " if config.dem_as_of else ""
        ) + f"kept in {config.cache_dir}"
    if config.forcing is not None:
        weather = config.forcing.form + ", " + (
            f"kept in {config.cache_dir}" if config.forcing.form in FETCHED
            else str(config.forcing.path) if config.forcing.path
            else ", ".join(s.name for s in config.forcing.stations))
        if config.forcing.monthly_precipitation != prism.AS_IS:
            weather += (f"; the precipitation is brought to the months of "
                        f"{prism.TITLE}, kept in {config.cache_dir}")
    if vegetation is not None:
        plants = f"{vegetation.map}, " + (
            f"the land cover of {vegetation.year}, kept in "
            f"{config.cache_dir}" if vegetation.map == "nlcd"
            else ", ".join(c.name for c in vegetation.classes)
            + f"; the map of {vegetation.date}")
        if vegetation.burn is not None:
            plants += "; burn classes " + ", ".join(
                f"{item.name} from {item.lowest:g}"
                for item in vegetation.burn.classes)
    if soil is None:
        described = "none"
    else:
        described = (f"{soil.map}, " + (
            f"kept in {config.cache_dir}" if soil.map == "solus100"
            else ", ".join(c.name for c in soil.classes))
                     + "; layers " + ", ".join(f"{v:g}" for v in soil.layers)
                     + " m")
        if soil.depth is not None:
            depth = soil.depth.map + ", " + {
                "formula": lambda d: (f"{d.formula.least:g} to "
                                      f"{d.formula.greatest:g} m"),
                "file": lambda d: str(d.path),
                "uniform": lambda d: f"{d.depth:g} m"}[soil.depth.map](
                    soil.depth)
    print(f"{args.config}: ok\n"
          f"  case       {config.name}\n"
          f"  models     {', '.join(config.models)}\n{models}"
          f"  basin      {config.basin_polygon}\n"
          f"  dem        {dem}\n"
          f"  grid       {config.crs.to_string()}, "
          f"cell size {config.resolution:g} m\n"
          f"  soil       {described}\n"
          f"  soil depth {depth}\n"
          f"  vegetation {plants}\n"
          f"  forcing    {weather}\n"
          f"  period     {period.start:%Y-%m-%d %H:%M} to "
          f"{period.end:%Y-%m-%d %H:%M} UTC, {period.steps} steps\n"
          f"  output     {config.output_dir}")
    return 0


def _settings_of(config, name):
    """What the settings of a model are, in a few words."""
    options = getattr(config, name)
    if options is None:
        return "no settings: no input files are written"
    start = "cold start" if options.start is None else \
        f"start from the states in {options.start.folder}"
    if name == "dhsvm":
        clock = clock_name(timedelta(hours=options.meridian / 15))
        return f"{start}; clock {clock}"
    derived = [key for key, value in options.parameters.items()
               if value == DERIVED]
    snow = "Snow-17" if options.has_snow else "no snow"
    return f"{start}, {snow}; derived: {', '.join(derived) or 'nothing'}"
