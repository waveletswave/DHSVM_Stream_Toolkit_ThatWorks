"""The parts of the report on where the case comes from: its data, its
parameters, how to make it again, and what it does not show."""

import os
import re
import shlex
from pathlib import Path, PurePath
from textwrap import dedent

import numpy as np
import rasterio
import yaml

from forktail import ADDRESS, commit, dhsvm, ef5
from forktail.dhsvm.input_set import OUTPUT, at_the_example
from forktail.dhsvm.settings import (CHIWAWA, CHIWAWA_FIXED, CONSTANTS,
                                     DHSVMS_OWN)
from forktail.ef5.check import LOG
from forktail.ef5.input_set import CONTROL, DISCHARGE, STATES
from forktail.report.look import (MEASURED, MODELS, leaves,
                                  without_report)
from forktail.report.outcome import ANSWER, ASK, start_of
from forktail.report.page import (BREAK, GONE, NOTHING, count, items, join,
                                  para, plain, table, tag)
from forktail.report.runs import (BALANCE, STREAMFLOW, ResultError,
                                  number_of)
from forktail.report.wader import ADDRESS as WADER
from forktail.report.wader import KNOWN_AT, RULES
from forktail.standard_case import (CANOPY_LAYERS, MANIFEST, READ, SAID,
                                    SOIL_VALUES, SUMS, checksum,
                                    layer_values)
from forktail.terrain import NEWEST
from forktail.vegetation import CONFIGURATION

NOT_STATED = "not stated"
SAME = "as the one above"       # of two data sets with the same words
FORMERLY = "casewright"         # the name of Forktail until January 1, 2027
NOTE = "note: "                 # begins a warning of the build
FAR = 2                         # folders from a state up to its case
LEFT = {                        # of a model, where in a case its run leaves it
    "dhsvm": ("dhsvm", OUTPUT), "ef5": ("ef5", STATES)}
BEFORE = "before_"              # the configuration of the run before
CAME = '"$OLDPWD"'              # to a shell the folder that it comes from
FILES = "path", "polygon"       # keys of a configuration that name a file
MANY = 4                        # names in a sentence
RESULTS = {                     # of a model, what parts 6 and 7 are made of
    "dhsvm": (f"{OUTPUT}/{STREAMFLOW}", f"{OUTPUT}/{BALANCE}"),
    "ef5": (DISCHARGE,)}
# Options of DHSVM that the user sets, and the key of each.
CHOSEN = {"Gradient": "models.dhsvm.gradient",
          "Interpolation": "forcing.interpolation",
          "Variable Light Transmittance":
              "models.dhsvm.variable_light_transmittance"}
PARAMETER_SETS = ("CrestParamSet", "KWParamSet", "Snow17ParamSet")
IN_CHANNELS = ("ALPHA",)        # EF5 reads it nowhere else
SEALED = "Impervious Fraction"  # DHSVM's, with the number of a class
MEANS = {SEALED: "the part of a cell that is sealed, for each vegetation "
         "class"}
GEOMETRY = "channels.hydraulic_geometry"
WIDTHS = {0: 27, 1: 19, 2: 10}  # of the tables of the classes, %
WORDS = {"lai": "leaf area index",
         "rpc": "light at which the stomata are half open"}


# -------------------------------- sources ------------------------------
def sources(found):
    """The data that went into the case."""
    rows, open_, before = [], [], None
    for name, item in found.manifest["sources"].items():
        if not any(item[part] for part in ("version", "sha256", "url")):
            # the configuration itself, which part 10 has
            rows.append([name, found.clean(item["title"]), NOTHING, NOTHING])
            continue
        if item["licence"] in ("", NOT_STATED):
            open_.append(name)
        title = found.clean(item["title"])
        rows.append([
            name, join(SAME if title == before else title,
                       *_address(item["url"]), *_fetched(item), by=BREAK),
            found.clean(item["version"]) or NOTHING,
            found.clean(item["licence"]) or NOT_STATED])
        before = title
    yield table(
        "data", ["Data", "What it is", "Version", "Terms"], rows,
        "Every data set that the case is made of. The checksum, SHA-256, is "
        "that of the file as the build read it, or of the numbers that were "
        "fetched. A file that somebody converted before has another one than "
        "its original.", wide=True, once=(2, 3))
    if open_:
        yield para(
            tag("strong", "Terms that nobody stated: "),
            f"{_shortened(open_)}. The configuration names no licence for "
            "them, so this report cannot say whether they may be used "
            "elsewhere or passed on. Whoever gave the file knows.")
    flows = found.config.report.flows
    if flows:
        yield table(
            "flows", ["Flow", "What it is", "Version", "Terms"],
            [_flow(found, flow) for flow in flows],
            "The flows that part 7 sets beside those of the case. The "
            "checksum is that of the file as this report read it.",
            wide=True, once=(2, 3))


def _flow(found, flow):
    title, version, licence = map(found.clean, flow.described)
    return [found.clean(flow.name), join(
        title or NOT_STATED, tag("code", checksum(flow.path), class_="sum")
        if flow.path.is_file() else "the file is not there", by=BREAK),
        version or NOTHING, licence or NOT_STATED]


def _address(url):
    """An address as a link; as text if it is no web page."""
    if not url:
        return []
    return [tag("a", url, href=url) if re.match(r"https?://", url) else url]


def _fetched(item):
    """The day of the download and the checksum."""
    said = []
    if item["retrieved"]:
        said.append(f"Fetched on {item['retrieved']}" + (
            f", from {count(len(item['files']), 'file')} of the server; "
            f"{MANIFEST} has the checksum of each." if item["files"]
            else "."))
    if item["sha256"]:
        said.append(tag("code", item["sha256"], class_="sum"))
    return said


def _shortened(names, most=4):
    """Some names, and how many more there are."""
    if len(names) <= most + 1:
        return ", ".join(names)
    return ", ".join(names[:most]) + f" and {len(names) - most} more"


# ------------------------------- parameters ----------------------------
def parameters(found):
    """The numbers that the models run with."""
    yield para(
        "A number here is one of three things. The user, who wrote the "
        "configuration, gave it. Or it is a default of Forktail, taken "
        "from a table or from another example, and calibrated for no basin. "
        "Or it was derived from the maps by a rule. Forktail calibrates "
        "nothing: it chose none of these numbers by the flow that it gives. "
        "Whether one of the user's was calibrated, and for which basin, only "
        "the user knows.")
    yield from _settings(found)
    if found.case.soil:
        yield from _soils(found)
    if found.case.vegetation:
        yield from _plants(found)
    if found.entries:
        yield from _constants(found)
        yield from _options(found)
    if (found.folder / "ef5" / CONTROL).is_file():
        yield from _ef5(found)


def _settings(found):
    given = _keys(found.read or "")
    rows = []
    for name, item in found.manifest["parameters"].items():
        reason = item["reason"]
        if reason == CONFIGURATION:
            reason = "the user" if name in given or not found.read \
                else "a default of Forktail"
        rows.append([name, _curves(item["value"]) if name == GEOMETRY else
                     said(item["value"]), _unit(item["units"]), reason])
    yield tag("h3", "How the basin and its channels were made")
    yield table("settings", ["Key of the configuration", "Value", "Unit",
                             "From"], rows, once=(3,))


def _curves(value):
    """The two curves of the hydraulic geometry as formulas."""
    region = value.get("region")
    curves = "; ".join(
        f"{what} = {plain(value[key][0])} A^{plain(value[key][1])}"
        for what, key in (("width", "width"), ("bank height", "depth")))
    return f"{said(region)}: {curves}" if region else curves


def _keys(text):
    """Every key of a configuration, as a.b.c."""
    found = set()

    def walk(data, prefix):
        for key, value in data.items():
            found.add(prefix + str(key))
            if isinstance(value, dict):
                walk(value, f"{prefix}{key}.")
    walk(yaml.safe_load(text) or {}, "")
    return found


def _soils(found):
    case = found.case
    inside = case.fields["basin_mask"].values == 1
    there = np.unique(case.fields["soil_class"].values[inside])
    yield tag("h3", "Soil classes")
    yield para("Where a number is given for each layer, they go from the "
               "surface down.")
    for i, item in enumerate(case.soil.classes, start=1):
        yield table(
            f"soil_{i}", [item.name, "Value", "Unit", "From"],
            [[name.replace("_", " "), said(item.values[name]),
              _unit(SOIL_VALUES[name][0]), found.clean(item.sources[name])]
             for name in SOIL_VALUES if name in item.values],
            None if i in there else f"{item.name} is not in the basin, and "
            "the models get it all the same.", (1,), once=(3,), widths=WIDTHS)


def _plants(found):
    case = found.case
    yield tag("h3", "Vegetation classes")
    yield para("Where there are twelve numbers, they are those of January to "
               "December. Shares of roots go from the upper layer of the "
               "soil down.")
    for i, item in enumerate(case.vegetation.classes, start=1):
        rows = []
        for layer in CANOPY_LAYERS:
            if layer not in item.canopy:
                continue
            rows.append(layer[0].upper() + layer[1:])
            for name, (unit, *_) in layer_values(layer).items():
                rows.append([
                    WORDS.get(name) or name.replace("_", " "),
                    said(item.values[layer][name]), _unit(unit),
                    found.clean(item.sources[layer][name])])
        if rows:
            yield table(f"vegetation_{i}", [item.name, "Value", "Unit",
                                            "From"], rows, None, (1,),
                        once=(3,), widths=WIDTHS)
        else:
            yield para(f"{item.name} has no canopy and so no numbers.")


def _constants(found):
    # [OPTIONS] has two of these names as well
    own = [item for item in found.entries if item.section == "CONSTANTS"]
    values = {name: number_of(own, item.key)
              for name, item in CONSTANTS.items()}
    same, as_dhsvm = (sum(theirs.get(name) == value for name, value
                          in values.items()) for theirs in (
                              CHIWAWA, DHSVMS_OWN))
    others = len(values) - same - as_dhsvm
    remarks = {item.key: item.remark for item in own} | MEANS
    yield tag("h3", "The constants of DHSVM")
    yield para(
        f"DHSVM takes these {len(values)} numbers for the whole basin. The "
        "user gave all of them (models.dhsvm.constants), and nothing here "
        "says that they were calibrated for it. " + (
            f"{same} of them are the same as in PNNL's example of the "
            "Chiwawa, a river in the Cascades of Washington. " + (
                "This basin lies on the map of that example, so they do not "
                "come from another basin." if at_the_example(found.case) else
                "This basin lies elsewhere, so they come from another basin, "
                "and somebody has to choose them for this one.") if same else
            "None is the one of PNNL's Chiwawa example.") + (
                "" if not as_dhsvm else f" {as_dhsvm} "
                + ("is not in that example, and has the value"
                   if as_dhsvm == 1 else
                   "are not in that example, and have the values")
                + " that DHSVM takes by itself there.") + (
                "" if not others else f" {others} " + (
                    "has another value than there." if others == 1 else
                    "have other values than there.")))

    def beside(theirs, value):
        return tag("strong", "the same") if value == theirs else plain(theirs)
    head = ["Constant", "Value", "Unit and meaning", "PNNL's Chiwawa example"]
    yield table(
        "constants", head,
        [[item.key, plain(values[name]), remarks.get(item.key, ""),
          beside(CHIWAWA[name], values[name]) if name in CHIWAWA else
          f"none; there DHSVM takes {plain(DHSVMS_OWN[name])} by itself"]
         for name, item in CONSTANTS.items()], None, (1,))
    yield para("Forktail writes these by itself, the same in every case:")
    fixed = {key: [entry for entry in found.entries if key == (
        entry.key.rstrip(" 0123456789") if key == SEALED else entry.key)]
        for key in CHIWAWA_FIXED}
    yield table(
        "fixed", head,
        [[key, " ".join(dict.fromkeys(plain(float(entry.value))
                                      for entry in entries)),
          remarks.get(key, ""), join(*dict.fromkeys(
              beside(CHIWAWA_FIXED[key], float(entry.value))
              for entry in entries), by=" ")]
         for key, entries in fixed.items() if entries], None, (1,))


def _options(found):
    given = _keys(found.read or "")

    def origin(key):
        if key not in CHOSEN:
            return "set by Forktail"
        return ("the user" if CHOSEN[key] in given else
                "a default of Forktail") + f", {CHOSEN[key]}"
    yield tag("h3", "The options of DHSVM")
    yield table(
        "options", ["Option", "Value", "What it does", "From"],
        [[item.key, item.value, item.remark, origin(item.key)]
         for item in found.entries if item.section == "OPTIONS"], once=(3,))


def _ef5(found):
    folder, case = found.folder / "ef5", found.case
    inside = case.fields["basin_mask"].values == 1
    cells = case.network.channel_cells
    channels = np.zeros_like(inside)
    channels[cells.row, cells.col] = True
    yield tag("h3", "The parameters of EF5")
    yield para(
        "EF5 multiplies a number for the whole basin with a grid, if there "
        "is one. The table has the product: one number, or the smallest, "
        "the middle and the largest of the basin, and for "
        f"{' and '.join(IN_CHANNELS)} of its channel cells.")
    rows = []
    for kind, key, value, remark, grid, how in ef5_parameters(folder
                                                              / CONTROL):
        try:
            values = np.array([float(value)])
        except ValueError:
            raise ResultError(f"{CONTROL}: {key} is no number: {value}"
                              ) from None
        if grid:
            with rasterio.open(folder / grid) as src:
                values = values * src.read(1).astype("float64")[
                    channels if key in IN_CHANNELS else inside]
        meaning, _, origin = remark.partition("; ")
        source = how.partition("; ")[2] or how or origin
        rows.append([key, _three(values), meaning, "the user"
                     if source == CONFIGURATION else found.clean(source)])
    yield table("ef5", ["Parameter", "Value", "Unit and meaning", "From"],
                rows, None, (1,))


def ef5_parameters(path):
    """The parameters in a control file of EF5 as (set, name, number, what
    is said of it, grid or None, what is said of the grid)."""
    found, kind = {}, None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        text, _, remark = (part.strip() for part in line.partition("#"))
        if text.startswith("["):
            kind = text[1:].split()[0].rstrip("]")
        elif kind in PARAMETER_SETS and "=" in text:
            key, _, value = text.partition("=")
            if key == "GAUGE":
                continue
            name = key.removesuffix("_GRID")
            entry = found.setdefault((kind, name), {})
            entry["grid" if key != name else "number"] = (value, remark)
    return [(kind, name, *item.get("number", ("1", "")),
             *item.get("grid", (None, "")))
            for (kind, name), item in found.items()]


def _three(values):
    """One number, two with the cells of each, or the smallest, the middle
    and the largest."""
    each, cells = np.unique(values, return_counts=True)
    if len(each) == 1:
        return f"{each[0]:.4g}"
    if len(each) == 2:
        return ", ".join(f"{value:.4g} in {count(int(n), 'cell')}"
                         for value, n in zip(each, cells))
    return " / ".join(f"{v:.4g}" for v in (
        each[0], np.median(values), each[-1]))


# ------------------------------ once again -----------------------------
def again(found):
    """How to make the case again: what has to be there, the runs that come
    first, the commands, what has to come out, and the configuration."""
    config, manifest = Path(found.path).name, found.manifest
    yield tag("h3", "What has to be there first")
    yield from _there_first(found)
    yield table(
        "software", ["Program", "Version"],
        [*_made_with(found), *manifest["other_software"].items(),
         *_programs(found)],
        "What the case was made with, on "
        f"{manifest['created'][:16].replace('T', ' ')} UTC, and the programs "
        "for its input. Each of these repositories says in its README how "
        "the program is installed. The commands below call it by its name, so "
        "it has to be on the PATH." + (
            " DHSVM writes its version into none of its files, so this "
            "report cannot say which one ran." if "dhsvm" in found.runs
            else ""))
    before = list(_before(found))
    for run in before:
        yield tag("h3", "First the run that leaves the state")
        yield from run
    yield tag("h3", "Then this case" if before else "The commands")
    said = leaves(_shown(found))
    folder = found.clean(PurePath(str(said["case.output_dir"])))
    commands = _commands(_name_then(found), config, folder, found.runs,
                         *_answer(found, folder, said.get("report.wader")))
    yield para("The commands, in the folder of ", tag("code", config), " and "
               "in this order", *(
                   [". Take a folder of your own in the place of ",
                    tag("code", GONE.rstrip("/")), ", here and in the "
                    "configuration"] if GONE in commands else []), ":")
    yield commands
    yield tag("h3", "What has to come out")
    yield from _comes_out(found, folder, before)
    yield tag("h3", "The configuration")
    yield from _configuration(found)


def _there_first(found):
    """The files that the configuration names, how these were made, and where
    they have to lie for the commands. The second can be a script that makes
    all of the case, and who has that needs no more."""
    config, how = Path(found.path).name, found.config.report.preparation
    names = [] if found.read is None else [*named(_shown(found))]
    these, were = ("this file", "it was") if len(names) == 1 else (
        "all of these files", "they were")
    yield para(
        "Which files the build read this report cannot say: the configuration "
        "was not kept." if found.read is None else
        "The configuration at the end of this part names "
        f"{count(len(names), 'file')}, which this report does not have.",
        f" How {were} made", (
            ", in the words of the user (report.preparation):" if how else
            " the configuration does not say (report.preparation)."))
    if how:
        yield tag("blockquote", *_blocks(found.clean(how)))
    if found.read is None:
        return
    places = {_place(name) for name in names}
    cache = leaves(_shown(found)).get("case.cache_dir")
    yield para(
        "For the commands below, save that configuration as ",
        tag("code", config), f", with {these} ", *(
            ["in the folder ", _code(found, *places), " beside it"]
            if len(places) == 1 and None not in places
            and not places & {str(PurePath(name)) for name in names}
            else ["where it says"]), ". Part 8 says where the data and the "
        "flows come from, and has the checksum of each. A build writes into "
        "no folder that is there already, so move an output folder from "
        "before away first.", *(
            [" What it downloads it keeps in ",
             tag("code", found.clean(cache)), " (case.cache_dir), and any "
             "other folder does as well."]
            if cache else []), *_newest(found))


def _newest(found):
    """How to get the elevation map of 3DEP again, if the configuration does
    not name its day."""
    chosen = found.manifest["parameters"].get("dem.as_of")
    if chosen is None or chosen["value"] != NEWEST:
        return []
    *_, day = found.manifest["sources"]["dem"]["version"].split()
    return [" The elevation map was the newest when it was fetched. With ",
            tag("code", f"as_of: {day}"), " under ", tag("code", "dem"),
            " a build takes the same one again, also when there is a newer "
            "one."]


def named(data):
    """The files that a configuration names, as it names them."""
    if isinstance(data, dict):
        yield from (value for key, value in data.items() if key in FILES
                    and isinstance(value, str))
        data = data.values()
    if not isinstance(data, str) and hasattr(data, "__iter__"):
        for item in data:
            yield from named(item)


def _place(name):
    """What lies beside a configuration and is or has the file of this
    ``name``; None for a file that lies elsewhere."""
    path = PurePath(name)
    return None if name.startswith("~") or path.is_absolute() \
        or ".." in path.parts else path.parts[0]


def _code(found, place):
    """The name of a folder or a file beside the configuration, without that
    of a user, which only a path shows."""
    return tag("code", found.clean(f"{place}/").rstrip("/"))


def _blocks(text):
    """A text of the user as HTML. An empty line ends a paragraph, and lines
    that all begin with a space are there to be copied."""
    for block in re.split(r"\n\s*\n", text.strip("\n")):
        lines = block.splitlines()
        yield tag("pre", dedent(block)) \
            if all(line[:1].isspace() for line in lines) \
            else para(" ".join(line.strip() for line in lines))


def _commands(program, config, folder, models, answer=None, new=None,
              name=None):
    """What makes the case in the ``folder``, from that of its configuration,
    with the package under the name that its ``program`` had. One that gets a
    report has a file for the ``answer`` of wader, which can need a ``new``
    folder, and one whose folder has another ``name`` now gets that at the
    end."""
    steps = [f"{program} build {_typed(config)}"]
    if "dhsvm" in models:
        steps += [*([f"mkdir -p {_typed(new)}"] if new else []),
                  f"cd {_typed(f'{folder}/dhsvm')}",
                  *([ASK.format(_typed(answer))] if answer else []),
                  "DHSVM INPUT", "cd -"]
    if "ef5" in models:
        steps += [f"cd {_typed(f'{folder}/ef5')}", f"ef5 {CONTROL} > {LOG}",
                  "cd -"]
    if name:
        # "mv -T" would refuse a folder that is there; a Mac's mv has no -T
        steps.append(f"mv {_typed(folder)} {_typed(name)}")
    if answer:
        steps.append(f"{program} report {_typed(config)}")
    return tag("pre", "\n".join(steps))


def _typed(name):
    """A name as a shell takes it for one. A ~ in quotes is a letter to it,
    and what stands for the folders that are left out is no name. One that
    begins with - would be an option."""
    name = str(name)
    first, slash, rest = name.partition("/")
    if first not in ("~", GONE.rstrip("/"), CAME):
        return shlex.quote(f"./{name}" if name.startswith("-") else name)
    return first + slash + (rest and shlex.quote(rest))


def _comes_out(found, folder, before):
    """By which files somebody can tell that the case is the same."""
    if found.built is None:
        yield para(f"This report cannot say it: {SUMS} is missing. The build "
                   "keeps the checksums of the input there." if found.runs
                   else "The build keeps the checksums of the input of a "
                   "model, and this case has no such input.")
        return
    files = sum(item.files for item in found.built.values())
    names, without = [SUMS], []
    for key, run in found.runs.items():
        if run.finished and not run.newer and not run.wrong \
                and key in found.built and found.built[key].same:
            names += [f"{key}/{name}" for name in RESULTS[key]]
        else:
            without.append(run.model)
    fetched = any(item["retrieved"]
                  for item in found.manifest["sources"].values())
    yield para(
        "Made with the same programs, each of these files comes out as it "
        "was, byte for byte, and the report says the same but for the times "
        f"of the build{', of the downloads' if fetched else ''} and of the "
        "runs. The first file is the list of the checksums of all "
        f"{count(files, 'file')} that the models read"
        f"{', the states at the start among them' if before else ''}."
        + (f" The other{'s are' if names[2:] else ' is'} the output that "
           "parts 6 and 7 are about." if names[1:] else "") + (
            f" The output of {' and '.join(without)} is not in the table: "
            "part 6 does not show that it is that of a whole run with this "
            "input." if without else ""))
    yield table("results", ["File", "SHA-256"], [
        [f"{folder}/{name}", tag("span", checksum(found.folder / name),
                                 class_="sum")] for name in names])
    yield para(
        "Another version of a program can make another map, and another "
        "compiler or another processor can round in another way. Where a "
        "checksum is another one, compare the balance in part 6 and the flow "
        "in part 7 with those of the new report. They say how far the two "
        "cases are apart.")


def _shown(found):
    """What the configuration of the build says, with the section `report` of
    now. If it was not kept, that of now stands for it."""
    section = (yaml.safe_load(found.now) or {}).get("report")
    return without_report(found.read or found.now) | (
        {"report": section} if section else {})


def _configuration(found):
    """That of the build, with the section `report` of now, as one file."""
    if found.read is None:
        yield para("The one that the build read was not kept.")
        return
    if found.changed:
        yield para(tag("strong", "The configuration was changed since: "),
                   ", ".join(found.changed) + ". The case is that of the one "
                   "below.")
    shown = _shown(found)
    yield para(
        tag("code", Path(found.path).name), " as the build read it, without "
        "its comments, and without the folders of absolute paths." + (
            " The last section, report, is as it is now: no build reads it."
            if "report" in shown else ""))
    yield tag("pre", written(shown, found.clean), class_="two")


def _name_then(found):
    """What the package and its command were called when it built the case."""
    return FORMERLY if FORMERLY in found.manifest["software"] else "forktail"


def _short(name):
    """A commit, or the tag of one as it is."""
    return name if name.startswith("v") else name[:7]


def _made_with(found):
    """The package with the commit of its code, and what it needs. Code from
    before the rename knows its repository by the address of that time alone,
    and GitHub sends that one on."""
    programs, own = found.manifest["software"], _name_then(found)
    known = programs.get(f"{own}_commit")
    address = commit.FORMERLY if own == FORMERLY else ADDRESS
    for name, version in programs.items():
        called = f"{name}, as Forktail was called then" \
            if name == FORMERLY else name
        if name == own and known:
            code = _short(known["id"]) + (" and changes that are in no commit"
                                          if known["changed"] else "")
            # the manifest of an older case does not say whether it is public
            yield called, f"{address} at {code}, {version}" \
                if known.get("public", True) else (
                    f"commit {code}, {version}. It is not known to be in "
                    f"{address}: it can be one of a fork, or somebody's own")
        elif name == own:
            yield called, (f"{address}, {version}. {MANIFEST} does not name "
                           "the commit")
        elif name != f"{own}_commit":
            yield name, version


def _programs(found):
    """Those that the input is for, and the one that looked at it."""
    if "dhsvm" in found.runs:
        yield "DHSVM, the one that the input is written for", dhsvm.MADE_FOR
    if "ef5" in found.runs:
        yield "EF5, the one that the input is written for", ef5.MADE_FOR
        if found.runs["ef5"].version:
            yield ("EF5, the one that ran, by its log",
                   found.runs["ef5"].version)
    if found.answer:
        same = {rule.id for rule in found.answer.rules} == {*RULES}
        yield ("wader, whose answer is in part 5",
               f"{WADER}, {found.clean(found.answer.version)}. The answer "
               "does not name the commit; its rules have "
               f"{'the numbers of' if same else 'other numbers than'} the "
               f"{len(RULES)} at commit {KNOWN_AT}")


def _before(found):
    """The runs that left the states from which the models start: for each
    what somebody has to know who wants to make it."""
    named, cases = leaves(without_report(found.read or found.now)), {}
    for key in found.runs:
        options = getattr(found.config, key)
        if options is None or options.start is None:
            continue
        folder = options.start.folder
        places = (folder, *folder.parents)[:FAR + 1]
        up = next((n for n, place in enumerate(places)
                   if (place / READ).is_file()), None)
        cases.setdefault(places[up or 0], []).append((key, up, named.get(
            f"models.{key}.start.folder", folder.name)))
    for case, states in cases.items():
        yield _run_before(found, case, states)


def _run_before(found, case, states):
    """One of them. ``states`` are (model, how many folders its state lies
    below the ``case``, the name that the configuration gives to its
    folder)."""
    one, up = len(states) == 1, states[0][1]
    config = Path(found.path).name
    yield para(
        " and ".join(found.runs[key].model for key, *_ in states),
        " starts from the state" if one else " start from the states",
        " that another run left at its end, in ",
        join(*(tag("code", found.clean(folder)) for *_, folder in states),
             by=" and "), ". That run comes first.", (
            " How it was made this report cannot say: no configuration was "
            "found there." if up is None else ""))
    if up is None or found.read is None:
        return
    told = without_report((case / READ).read_text(encoding="utf-8"))
    then, now = leaves(told), leaves(without_report(found.read))
    others = [f"{key}: {said(value)}" for key, value in then.items()
              if now.get(key, leaves) != value] + [
        f"no {key}" for key in _without(then, now)]
    folder = str(then.get("case.output_dir"))
    home, name = _put(found, states, folder) or (None, None)
    folder = found.clean(PurePath(folder))
    first, this = tag("code", BEFORE + config), tag("code", config)
    yield para(
        "Its configuration, called ", first, " here, is the one at the end of "
        "this part", *([
            f" with {'this change' if len(others) == 1 else 'these changes'}"
            ": ", join(*(tag("code", found.clean(text)) for text in others),
                       by="; ")] if others else []), ".", *(
            join(" ", _codes(keys), " is one line there" if len(keys) == 1
                 else " are one line each there", ", in the place of ",
                 _codes(lines), ", which ", this, " has below "
                 f"{'it' if len(keys) == 1 else 'them'}.")
            for lines, keys in _in_one_line(then, now).items()))
    yield para("Save ", first, *(
        [" beside ", this, "."] if home == "." else [
            *([" in a folder of its own"] if home is None else
              [" in ", tag("code", home)]),
            *([", seen from the folder of ", this]
              if home and not _is_whole(home) else []),
            ". It looks for its files from there",
            _there_too(found, named(told)), "."]))
    yield from _still_before(found, first, [
        str(value) for key, value in then.items()
        if re.fullmatch(r"models\.\w+\.start\.folder", key)])
    if home is None:
        yield para(
            f"The commands leave the {'state' if one else 'states'} in ",
            _codes("/".join((folder, *LEFT[key])) for key, *_ in states),
            ", seen from that folder. ", this,
            f" looks for {'it' if one else 'them'} in ",
            _codes(found.clean(place) for *_, place in states), ", so write ",
            "the place where it is" if one else "the places where they are",
            " now into ", this, ", as ",
            _codes(f"models.{key}.start.folder" for key, *_ in states), ".")
    if name:
        yield para(
            "If there is a folder ", tag("code", name), " already, from an "
            "earlier time, move it away as well: mv would put the new output "
            "into it, and ", this, " would start from the old "
            f"{'state' if one else 'states'}.")
    yield para(
        "The commands, in the folder of ", first, " and in this order", *(
            [". The last one gives the output the name under which ", this,
             " looks for it"] if name else []), ":")
    yield _commands(_name_then(found), BEFORE + config, folder,
                    [key for key, *_ in states], name=name)


def _still_before(found, config, folders):
    """That the run of this ``config`` starts from the states in some
    ``folders`` in its turn."""
    if folders:
        one = len(folders) == 1
        yield para(
            "That run starts from ", "a state too, the one in " if one else
            "states too, those in ", _codes(map(found.clean, folders)), *(
                [", seen from the folder of ", config]
                if not any(map(_is_whole, folders)) else []),
            ". This page does not tell how to make "
            f"{'that one' if one else 'these'}.")


def _is_whole(name):
    """Whether a name says where a folder is without a configuration, or did
    before the page left out what is above it."""
    return PurePath(name).is_absolute() or name.startswith(("~", GONE))


def _codes(names):
    """Some keys in a sentence."""
    return join(*(tag("code", name) for name in names), by=" and ")


def _in_one_line(then, now):
    """The keys that have a value of their own in ``then`` and lines below
    them in ``now``, by these lines."""
    found = {}
    for key in then:
        lines = tuple(dict.fromkeys(
            name[len(key) + 1:].partition(".")[0] for name in now
            if name.startswith(f"{key}.")))
        if lines:
            found.setdefault(lines, []).append(key)
    return found


def _there_too(found, names):
    """What has to lie beside a configuration of another folder as well. A
    name with .. leads to another place from there."""
    places = list(dict.fromkeys(_place(name) or str(PurePath(name))
                                for name in names if not _is_whole(name)))
    if not places:
        return ""
    one, more = len(places) == 1, len(places) - MANY
    return join(
        ", so ", join(*(_code(found, place) for place in places[:MANY]),
                      by=", "), f" and {more} more" if more > 0 else "",
        f" {'has' if one else 'have'} to be there too, as "
        f"{'a copy or a link' if one else 'copies or links'}", *(
            [f", {'its' if one else 'each'} name counted from that folder"]
            if any(".." in PurePath(place).parts for place in places)
            else []))


def _put(found, states, folder):
    """Where the configuration of a run that writes into ``folder`` has to
    lie, so that this case finds the ``states`` in its output: its folder, as
    this configuration would name it, and the name that the output needs
    then, None for its own. Nothing where the names do not say it, and where
    the page does not have them as they are."""
    own, places = PurePath(folder).parts, set()
    for key, up, name in states:
        parts = PurePath(name).parts
        places.add(parts[:-FAR] if up == FAR and parts[-FAR:] == LEFT[key]
                   else ())
    place, *others = places
    if others or not place or not own or any(
            found.clean(name) != name
            for name in (folder, *(name for *_, name in states))):
        return None
    if place[-len(own):] == own:
        return PurePath(*place[:-len(own)]).as_posix(), None
    if ".." in own or place[-1] in ("..", "~", own[0]):
        return None
    # the folders above the output stay if the new name has them too
    above = own[:-1]
    kept = len(place) - 1 - len(above)
    if place[kept:-1] != above:
        kept, above = len(place) - 1, ()
    return (PurePath(*place[:kept]).as_posix(),
            PurePath(*above, place[-1]).as_posix())


def _without(then, now):
    """The keys of ``now`` that ``then`` lacks, both as look.leaves() gives
    them; a section that it lacks as a whole is named once."""
    there = {key[:end] for key in then for end in (
        *(dot.start() for dot in re.finditer(r"\.", key)), None)}
    gone = {}
    for key in now:
        parts = key.split(".")
        names = [".".join(parts[:n + 1]) for n in range(len(parts))]
        if not any(name in then for name in names):
            gone |= dict.fromkeys([name for name in names
                                   if name not in there][:1])
    return list(gone)


class _Dumper(yaml.SafeDumper):
    """Writes a list of numbers or names into one line, and a text of several
    lines as they are."""


_Dumper.add_representer(list, lambda dumper, items: dumper.represent_sequence(
    "tag:yaml.org,2002:seq", items, flow_style=not any(
        isinstance(item, dict) for item in items)))
_Dumper.add_representer(str, lambda dumper, text: dumper.represent_scalar(
    "tag:yaml.org,2002:str", text, style="|" if "\n" in text else None))


def written(data, clean):
    """What a configuration says as a file of it, without the comments. Every
    text is made ``clean`` before, as a whole."""
    def walk(value):
        if isinstance(value, dict):
            return {walk(key): walk(item) for key, item in value.items()}
        if isinstance(value, list):
            return [walk(item) for item in value]
        return clean(value) if isinstance(value, str) else value
    return yaml.dump(walk(data), Dumper=_Dumper, default_flow_style=False,
                     sort_keys=False, allow_unicode=True,
                     width=float("inf")).rstrip()


def _answer(found, folder, name):
    """The file for wader's answer, from the folder of DHSVM's input in the
    output ``folder``, and the folder that has to be made for it before, None
    if there is one. The configuration calls the file ``name``. The page has
    both names without the folders of a disk and the name of a user, and who
    follows it has a configuration with these."""
    if name is None:
        return ANSWER, None
    name = PurePath(found.clean(PurePath(name)))
    beside, asked = name.parent, PurePath(folder, "dhsvm")
    new = None if (
        set(beside.parts) <= {".."}         # with none it is that folder
        or beside in (PurePath("~"), asked, *asked.parents)
        or beside.is_absolute() or beside.parts[0] == GONE.rstrip("/")
        ) else beside
    if _is_whole(str(name)):
        return name, new
    if _is_whole(folder) or ".." in asked.parts:
        return f"{CAME}/{name}", new
    same = len(os.path.commonprefix([name.parts, asked.parts]))
    return PurePath(*[".."] * len(asked.parts[same:]), *name.parts[same:]), new


# ------------------------------- the limits ----------------------------
def limits(found):
    """What one may not conclude from the case."""
    config, made = found.config, []
    gauges = [item for item in found.flows
              if item.kind == MEASURED and item.places]
    if not gauges:
        made.append("Whether the flow is right. It was compared with no "
                    "measured flow.")
    made.append(
        "What the models would say with parameters that were calibrated for "
        "this basin. The defaults and the derived numbers of part 9 were "
        "calibrated for none, and whether those of the user were, this "
        "report does not know.")
    made.append(
        "Whether the maps and the weather are right. The report says where "
        "they come from. Forktail does not compare the soil, the "
        "vegetation, the channels or their depth with the ground.")
    made.append(
        "Whether the input is free of mistakes. The checks of the first page "
        "look for those that are known. A check that is passed says nothing "
        "about the others.")
    for run in found.runs.values():
        state = start_of(found, run)
        if state is None:
            made.append(
                f"The first months of {run.model}. It starts cold, and the "
                "flow shows that until the soil has filled.")
        elif state != run.begin:
            made.append(
                f"What the real time before the start did to the flow of "
                f"{run.model}. It starts from the state of "
                f"{state:%Y-%m-%d}, the end of another run, and not from "
                f"that of {run.begin:%Y-%m-%d}.")
    said_ = {item.key: item.value for item in found.entries}
    if said_.get("Shading") == "FALSE":
        made.append(
            "What terrain shading does (slope, aspect and shadows). DHSVM "
            "runs without it here, so every cell gets the sunlight of flat, "
            "open ground. On the Chiwawa, a steep basin of 446 km2, to leave "
            "it out changed the flow of a year by at most 1.4% with the "
            "default values, in the mean of 6 or 22 years, and took 4 to 7% "
            "off the flow of May. A small basin can face one way as a whole: "
            "Camp Branch, 3.4 km2 that face southeast, had 2% more flow in a "
            "year without it, and with the light turned as if it faced north "
            "3 to 5% less.")
    if "ef5" in found.runs and config.ef5.snow == "none":
        made.append("What snow does to the flow of EF5. It runs without a "
                    "snow model here and takes all precipitation for rain.")
    if len(found.runs) > 1:
        made.append(
            f"Which of the models is right. {' and '.join(MODELS.values())} "
            "get the same basin and the same weather and make other things "
            "of them.")
    if any(run.written for run in found.runs.values()):
        made.append(
            "Whether a model read the files that are there now. None of them "
            "writes what it read. A file that was another one while the "
            "model ran and was put back later, with its own time, looks "
            "untouched here.")
    made.append("What another year would show, or a change of the land within "
                "the time: the vegetation stays the same in the whole run.")
    yield para("From this case alone one cannot say:")
    yield items(made)
    yield tag("h3", "What the build warned of")
    notes = warnings(found)
    if notes:
        yield items(found.clean(note[0].upper() + note[1:])
                    for note in notes)
    elif found.said is None:
        yield para(f"That was not kept, {SAID} is missing.")
    else:
        yield para("Nothing.")


def warnings(found):
    """What the build warned of, in its words."""
    return [line.removeprefix(NOTE) for line in found.said or []
            if line.startswith(NOTE)]


# --------------------------------- words -------------------------------
def said(value):
    """A value of the configuration or of a class in words."""
    if isinstance(value, dict):
        return "; ".join(f"{key.replace('_', ' ')} {said(item)}"
                         for key, item in value.items())
    if isinstance(value, (list, tuple)):
        texts = [plain(item) for item in value]
        return f"{texts[0]} in each" if len(set(texts)) == 1 < len(texts) \
            else " ".join(texts)
    return plain(value)


def _unit(unit):
    """A unit, which does not break after the sign of its exponent."""
    return "" if unit == "1" else tag("span", unit, class_="fix") \
        if len(unit) < 16 else unit
