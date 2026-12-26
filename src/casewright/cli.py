"""The ``casewright`` command.

Exit status: 0 on success, 1 when the configuration or a file is not usable,
2 when the command line itself is wrong (argparse).
"""

import argparse
import sys
from pathlib import Path

from casewright import __version__
from casewright.config import ConfigError, load_config, template_text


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


def _validate(args):
    try:
        config = load_config(args.config)
        missing = config.missing_inputs()
        if missing:
            raise ConfigError(args.config, missing)
    except ConfigError as exc:
        print(exc, file=sys.stderr)
        return 1
    period = config.period
    print(f"{args.config}: ok\n"
          f"  case       {config.name}\n"
          f"  models     {', '.join(config.models)}\n"
          f"  basin      {config.basin_polygon}\n"
          f"  dem        {config.dem_path}\n"
          f"  grid       {config.crs.to_string()}, "
          f"cell size {config.resolution:g} m\n"
          f"  period     {period.start:%Y-%m-%d %H:%M} to "
          f"{period.end:%Y-%m-%d %H:%M} UTC, {period.steps} steps\n"
          f"  output     {config.output_dir}")
    return 0
