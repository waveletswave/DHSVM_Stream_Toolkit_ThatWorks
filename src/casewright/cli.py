"""The ``casewright`` command.

Exit status: 0 on success, 1 when the configuration or a file is not usable,
2 when the command line itself is wrong (argparse).
"""

import argparse
import sys
from datetime import timedelta
from pathlib import Path

from pyogrio.errors import DataSourceError
from rasterio.errors import RasterioIOError

from casewright import __version__
from casewright.basin import BasinError, OutletError
from casewright.config import ConfigError, load_config, template_text
from casewright.dhsvm import DhsvmFileError
from casewright.dhsvm.directions import (StrandedWaterError,
                                         check_stranded_water)
from casewright.dhsvm.forcing import MAX_STATIONS
from casewright.dhsvm.input_set import write_input_set
from casewright.downloads import DownloadError
from casewright.forcing import (AORC, ForcingError, add_forcing,
                                clock_name)
from casewright.network import NetworkError
from casewright.routing import RoutingError
from casewright.soil import SoilError, add_soil
from casewright.soil_depth import add_cut_depths, add_soil_depth
from casewright.standard_case import CaseError, new_folder, write_case
from casewright.terrain import InputError, terrain_case
from casewright.vegetation import VegetationError, add_vegetation


def main(argv=None):
    args = _parser().parse_args(argv)
    return args.run(args)


def _parser():
    parser = argparse.ArgumentParser(
        prog="casewright",
        description="Prepare input cases for distributed hydrological models "
                    "from one configuration file.")
    parser.add_argument("--version", action="version",
                        version=f"casewright {__version__}")
    commands = parser.add_subparsers(title="commands", metavar="<command>",
                                     required=True)

    init = commands.add_parser(
        "init", help="write a commented example configuration")
    init.add_argument("path", nargs="?", type=Path,
                      default=Path("casewright.yaml"),
                      help="file to write (default: %(default)s)")
    init.set_defaults(run=_init)

    validate = commands.add_parser(
        "validate", help="check a configuration and the files it names")
    validate.add_argument("config", type=Path, help="configuration file")
    validate.set_defaults(run=_validate)

    build = commands.add_parser(
        "build", help="build the standard case and the input of DHSVM",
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
                    "Input for EF5 is not made yet. What is downloaded is "
                    "kept in case.cache_dir, and a later build reads it "
                    "there.")
    build.add_argument("config", type=Path, help="configuration file")
    build.set_defaults(run=_build)
    return parser


def _init(args):
    try:
        with open(args.path, "x", encoding="utf-8") as f:  # never overwrite
            f.write(template_text())
    except OSError as exc:
        print(f"casewright: cannot write {args.path}: {exc.strerror}",
              file=sys.stderr)
        return 1
    print(f"wrote {args.path}")
    return 0


def _build(args):
    try:
        config = load_config(args.config, check_files=True)
        folder = config.output_dir / "standard_case"
        model = config.output_dir / "dhsvm"
        for made in (folder, model) if config.dhsvm else (folder,):
            if made.exists():           # before the work, not after it
                raise CaseError(f"{made} exists; it is never overwritten")
        case, notes = terrain_case(config)
        if "dhsvm" in config.models:
            notes += check_stranded_water(case,
                                          config.routing.max_stranded_share)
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
                config.dem_path, config.cache_dir, _say)
        print("\n".join(notes), flush=True)     # a long series takes a while
        if config.dhsvm is None:
            write_case(case, folder)
        else:                           # both, or none of them
            with new_folder(model) as draft:
                print("\n".join(write_input_set(
                    case, config.dhsvm, config.period, draft)), flush=True)
                write_case(case, folder)
    except (ConfigError, CaseError, InputError, RoutingError, BasinError,
            NetworkError, OutletError, DownloadError, SoilError,
            StrandedWaterError, VegetationError, ForcingError,
            DhsvmFileError, RasterioIOError, DataSourceError) as exc:
        print(f"casewright: {exc}", file=sys.stderr)
        return 1
    print(f"wrote {folder}")
    if config.dhsvm is not None:
        print(f"wrote {model}\nstart DHSVM in that folder: DHSVM INPUT")
    elif "dhsvm" in config.models:
        print("dhsvm: models.dhsvm has no settings, so its input files are "
              "not written")
    return 0


def _say(line):
    """Print what a download is doing, while it does it."""
    print(line, flush=True)


def _validate(args):
    try:
        config = load_config(args.config, check_files=True)
    except ConfigError as exc:
        print(exc, file=sys.stderr)
        return 1
    period, soil, vegetation = config.period, config.soil, config.vegetation
    depth = plants = weather = "none"
    dhsvm = ""
    if config.dhsvm is not None:
        start = config.dhsvm.start
        clock = clock_name(timedelta(hours=config.dhsvm.meridian / 15))
        dhsvm = ("  dhsvm      " + (
            "cold start" if start is None else
            f"start from the states in {start.folder}")
            + f"; clock {clock}\n")
    elif "dhsvm" in config.models:
        dhsvm = "  dhsvm      no settings: no input files are written\n"
    if config.forcing is not None:
        weather = config.forcing.form + ", " + (
            f"kept in {config.cache_dir}" if config.forcing.form == AORC
            else str(config.forcing.path) if config.forcing.path
            else ", ".join(s.name for s in config.forcing.stations))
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
          f"  models     {', '.join(config.models)}\n{dhsvm}"
          f"  basin      {config.basin_polygon}\n"
          f"  dem        {config.dem_path}\n"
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
