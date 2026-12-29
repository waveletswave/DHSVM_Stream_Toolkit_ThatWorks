"""The parts of the report on where the case comes from: its data, its
parameters, how to make it again, and what it does not show."""

import os
import re
from pathlib import Path

import numpy as np
import rasterio
import yaml
from rasterio.crs import CRS

from casewright import ADDRESS, dhsvm, ef5
from casewright.dhsvm.settings import (CHIWAWA, CHIWAWA_FIXED, CHIWAWA_MAP,
                                       CONSTANTS, DHSVMS_OWN)
from casewright.ef5.check import LOG
from casewright.ef5.input_set import CONTROL
from casewright.report.land import middle
from casewright.report.look import (MEASURED, MODELS, leaves,
                                    without_report)
from casewright.report.outcome import ANSWER, ASK, start_of
from casewright.report.page import (BREAK, GONE, NOTHING, count, items, join,
                                    para, plain, table, tag)
from casewright.report.runs import ResultError, number_of
from casewright.report.wader import ADDRESS as WADER
from casewright.standard_case import (CANOPY_LAYERS, MANIFEST, READ, SAID,
                                      SOIL_VALUES, checksum, layer_values)
from casewright.vegetation import CONFIGURATION

NOT_STATED = "not stated"
SAME = "as the one above"       # of two data sets with the same words
NOTE = "note: "                 # begins a warning of the build
FAR = 2                         # folders from a state up to its case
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
        "configuration, gave it. Or it is a default of casewright, taken "
        "from a table or from another example, and calibrated for no basin. "
        "Or it was derived from the maps by a rule. casewright calibrates "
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
                else "a default of casewright"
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
    same = [name for name, value in values.items()
            if CHIWAWA.get(name) == value]
    remarks = {item.key: item.remark for item in own} | MEANS
    yield tag("h3", "The constants of DHSVM")
    yield para(
        f"DHSVM takes these {len(values)} numbers for the whole basin. The "
        "user gave all of them (models.dhsvm.constants), and nothing here "
        "says that they were calibrated for it. " + (
            f"{len(same)} of them are the same as in PNNL's example of the "
            "Chiwawa, a river in the Cascades of Washington. " + (
                "This basin lies on the map of that example, so they do not "
                "come from another basin." if _at_the_example(found.case) else
                "This basin lies elsewhere, so they come from another basin, "
                "and somebody has to choose them for this one.") if same else
            "None is the one of PNNL's Chiwawa example."))

    def beside(theirs, value):
        return tag("strong", "the same") if value == theirs else plain(theirs)
    head = ["Constant", "Value", "Unit and meaning", "PNNL's Chiwawa example"]
    yield table(
        "constants", head,
        [[item.key, plain(values[name]), remarks.get(item.key, ""),
          beside(CHIWAWA[name], values[name]) if name in CHIWAWA else
          f"none; there DHSVM takes {plain(DHSVMS_OWN[name])} by itself"]
         for name, item in CONSTANTS.items()], None, (1,))
    yield para("casewright writes these by itself, the same in every case:")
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


def _at_the_example(case):
    """Whether the middle of the basin lies on the map of PNNL's example."""
    code, (west, south, east, north) = CHIWAWA_MAP
    x, y = middle(case, CRS.from_epsg(code))
    return west <= x <= east and south <= y <= north


def _options(found):
    given = _keys(found.read or "")

    def origin(key):
        if key not in CHOSEN:
            return "set by casewright"
        return ("the user" if CHOSEN[key] in given else
                "a default of casewright") + f", {CHOSEN[key]}"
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
    """How to make the case again."""
    config = Path(found.path).name
    manifest = found.manifest
    yield table(
        "software", ["Program", "Version"],
        [*manifest["software"].items(), *manifest["other_software"].items(),
         *_programs(found)],
        "What the case was made with, on "
        f"{manifest['created'][:16].replace('T', ' ')} UTC, and the programs "
        f"for its input. casewright is at {ADDRESS}." + (
            " DHSVM writes its version into none of its files, so this "
            "report cannot say which one ran." if "dhsvm" in found.runs
            else ""))
    steps = [f"casewright build {config}"]
    base, folder = (path.resolve() for path in (found.path.parent,
                                                found.folder))
    where = folder.relative_to(base) if folder.is_relative_to(base) \
        else Path(GONE, folder.name)
    if "dhsvm" in found.runs:
        steps += [f"cd {where}/dhsvm", ASK.format(_answer(found)),
                  "DHSVM INPUT", "cd -"]
    if "ef5" in found.runs:
        steps += [f"cd {where}/ef5", f"ef5 {CONTROL} > {LOG}", "cd -"]
    steps.append(f"casewright report {config}")
    yield para("The commands, in this order. A build writes into no folder "
               "that is there already, so remove it or name another.")
    yield tag("pre", "\n".join(steps))
    yield from _states(found)
    if found.read is None:
        yield para("The configuration that the build read was not kept.")
        return
    if found.changed:
        yield para(tag("strong", "The configuration was changed since: "),
                   ", ".join(found.changed) + ". The case is that of the one "
                   "below.")
    yield para(
        "The configuration that the build read, without its comments, and "
        "without the folders of absolute paths. The files that it names are "
        "not in this report. Part 8 says where the data and the flows come "
        "from, and has the checksum of each.")
    yield tag("pre", written(without_report(found.read), found.clean),
              class_="two")
    yield para("Its section report, as it is now:")
    yield tag("pre", written(
        {"report": (yaml.safe_load(found.now) or {}).get("report") or {}},
        found.clean))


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
        yield ("wader, whose answer is in part 5",
               f"{WADER}, {found.answer.version}")


def _states(found):
    """The runs that left the states from which the models start. Their
    folder has the name that the configuration gives it."""
    named = leaves(without_report(found.read or found.now))
    for key, run in found.runs.items():
        options = getattr(found.config, key)
        if options is None or options.start is None:
            continue
        folder = options.start.folder
        yield para(
            f"{run.model} starts from the state that another run left at its "
            "end, in ", tag("code", found.clean(named.get(
                f"models.{key}.start.folder", folder.name))),
            ". That run comes first.", " " + _earlier(found, folder)
            if found.read is not None else "")


def _earlier(found, folder):
    """How the configuration of an earlier run is another one than this. It
    is there where that run is one of a case that was built."""
    for place in (folder, *folder.parents)[:FAR + 1]:
        if (place / READ).is_file():
            then, now = (leaves(without_report(text)) for text in (
                (place / READ).read_text(encoding="utf-8"), found.read))
            said_ = [f"{key}: {said(value)}" for key, value in then.items()
                     if now.get(key, leaves) != value] + [
                f"no {name}" for name in _without(then, now)]
            return ("Its configuration is the one below" + (
                f" with {'; '.join(map(found.clean, said_))}" if said_
                else "") + ".")
    return ("How it was made this report cannot say: no configuration was "
            "found there.")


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
    """Writes a list of numbers or names into one line."""


_Dumper.add_representer(list, lambda dumper, items: dumper.represent_sequence(
    "tag:yaml.org,2002:seq", items, flow_style=not any(
        isinstance(item, dict) for item in items)))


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


def _answer(found):
    """The file for wader's answer, from the folder of DHSVM's input."""
    path = found.config.report.wader
    return ANSWER if path is None else found.clean(
        os.path.relpath(path.resolve(), (found.folder / "dhsvm").resolve()))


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
        "they come from. casewright does not compare the soil, the "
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
            "What the shadow of the mountains does. DHSVM runs without it "
            "here. In PNNL's Chiwawa example a run without it had 7% more "
            "flow in a year than one with it, when both began with PNNL's "
            "first state, and 4% more when each began with the state at its "
            "own end.")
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
