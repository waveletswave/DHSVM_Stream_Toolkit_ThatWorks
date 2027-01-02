"""The parts of the report on what the case is made of: the basin and its
outlet, the channels, soil, vegetation and weather."""

from datetime import timedelta

import numpy as np
import pandas as pd

from forktail import prism
from forktail.channels import REGIONS
from forktail.ef5.forcing import on_the_basin
from forktail.forcing import CLOCK_LIMIT, clock_name
from forktail.nldas2 import GROUND
from forktail.report import figures, heads
from forktail.report.checks import CLOCK, FLATS, STRANDED, reason
from forktail.report.look import at_the_edge, leaves, without_report
from forktail.report.page import (SQUARE, count, items, number, para, plain,
                                  share, signed, table, tag)
from forktail.report.runs import classes_of, number_of
from forktail.standard_case import FORCING_VALUES
from forktail.vegetation import CONFIGURATION

KM2 = 1e6
LISTED = 12                     # places of stranded water in the table
MAPS = 12                       # classes with a map of their own
NAMED = 3                       # sources of a class, where part 9 has them all


# -------------------------------- the basin ----------------------------
def basin(found):
    """The basin and its outlet."""
    case, grid = found.case, found.case.grid
    inside = case.fields["basin_mask"].values == 1
    height = case.fields["elevation"].values[inside]
    outlets = case.network.outlets.sort_values("drainage_area",
                                               ascending=False)
    rows = []
    for row in outlets.itertuples():
        x, y = grid.centers(row.row, row.col)
        rows.append([row.reach_id, row.row, row.col, number(x, 1),
                     number(y, 1), number(row.elevation, 2),
                     number(row.drainage_area / KM2, 3)])
    yield figures.figure(
        figures.terrain_map(case, _places(case)),
        "The land with the sun in the north-west, darker inside the basin. "
        "A channel is wider where more land drains through it." + (
            " The yellow marks are the places of the weather that lie on "
            "this map." if case.forcing else ""))
    outline, outlet = (found.manifest["checks"].get(f"basin.{name}")
                       for name in ("outline", "outlets"))
    dem = _title(found, case.fields["elevation"].sources)
    said = [f"The basin has {count(int(inside.sum()), 'cell')} of "
            f"{number(grid.dx, 1)} m, {number(_area(case), 3)} {SQUARE}, "
            f"between {number(height.min())} and {number(height.max())} m "
            f"above sea level. The elevation comes from {dem}. Part 8 has its "
            "version, its terms and its checksum. The basin is every cell "
            "from which water runs to the outlet by the flow directions of "
            "the case."]
    below = outlets.elevation.iloc[0] - height
    below = below[below >= 0.005]       # what the page shows as 0.01 m
    if below.size and outlet and not outlet["found"][
            "above_the_lowest_place"]:
        said.append(
            f"{count(below.size, 'cell')} of the basin "
            f"{'lies' if below.size == 1 else 'lie'} lower than the outlet, "
            f"by up to {number(below.max(), 2)} m. They are in hollows of "
            "the elevation map, which the build fills for the flow "
            "directions and for the height of the outlet on the first page.")
    if outline:
        got = outline["found"]
        said.append(
            f"The polygon that the user gave has "
            f"{number(got['polygon_area'] / KM2, 3)} {SQUARE} in cells of "
            "the grid: a cell counts if its middle lies in the polygon. "
            f"{100 * got['overlap']:.2f}% of the land that lies in one of "
            "the two lies in both.")
        if got["touches_the_edge_of_the_dem"]:
            where = at_the_edge(case)
            said.append("The basin touches the edge of the elevation map"
                        + (f" with {where}" if where else "") + ". There its "
                        "border is that edge and not a divide, so a part of "
                        "the basin may be missing. How much that is, the map "
                        "cannot tell.")
    yield para(" ".join(said))
    yield table(
        "outlets", ["Reach", "Row", "Column", "x, m", "y, m",
                    "Elevation, m", f"Drains, {SQUARE}"], rows,
        f"{'The outlet' if len(rows) == 1 else 'The outlets'}. Rows and "
        "columns count from 0 in the north-west; x and y are the middle of "
        f"the cell in {_crs(grid.crs)}.", range(1, 7))
    if len(rows) == 1:
        yield para("There is no other place where water leaves the basin.")
    yield from _stranded(found)


def _stranded(found):
    """Water that stays on the ground in DHSVM."""
    item = found.manifest["checks"].get(STRANDED)
    if item is None:
        return
    said, most = item["found"], found.config.routing.max_stranded_share
    yield tag("h3", "Water that reaches no channel")
    way = ("DHSVM does not read the flow directions by which the basin was "
           "found. It finds the way of the water on the ground for itself, "
           "from one cell to the lowest one beside it, so the water of a "
           "cell of the basin can miss the channels. ")
    if not said["stranded_cells"]:
        yield para(way + "From every cell of this basin that way leads to a "
                   "channel.")
        return
    yield para(
        way + f"From {said['stranded_cells']:,} of "
        f"{said['basin_cells']:,} cells, {100 * said['stranded_share']:.2f}% "
        "of the basin, it leads to no channel but round in a flat or a pit "
        "of the elevation map. That water stays there for the whole run, "
        "without a message of DHSVM. It counts as stored, and the flow lacks "
        "it.")
    yield para(
        f"The configuration allows it for {100 * most:g}% of the basin "
        f"(routing.max_stranded_share). {_reason(found, FLATS)}")
    places = sorted(said["places"], key=lambda place: (
        -place["cells"], place["x"], place["y"]))
    yield table(
        "stranded", ["x, m", "y, m", "Cells whose water ends here",
                     "of them in the loop"],
        [[number(p["x"], 1), number(p["y"], 1), number(p["cells"]),
          number(p["cells_in_the_loop"])] for p in places[:LISTED]],
        "Where the water stays" + (
            f", the {LISTED} largest of {len(places)} places"
            if len(places) > LISTED else ""), range(4))


# ------------------------------ the channels ---------------------------
def network(found):
    """The channels."""
    case, config = found.case, found.config
    reaches, cells = case.network.reaches, case.network.channel_cells
    area = reaches.drainage_area / KM2
    # the area of the build: the configuration can be a newer one
    yield para(
        f"A channel begins where {plain(found.drops.own.area / KM2)} "
        f"{SQUARE} drain through a cell (routing.channel_area_m2). That "
        f"gives {count(len(reaches), 'reach', 'reaches')} in "
        f"{count(len(cells), 'cell')}, "
        f"{number(reaches.length.sum() / 1000, 1)} km in all. How they were "
        f"found: {case.network.method}.")
    depth = "cut_depth" in cells
    rows = []
    for low, high in _decades(area):
        here = reaches[(area >= low) & (area < high)]
        own = cells[cells.reach_id.isin(here.reach_id)]
        rows.append([
            f"{low:,g} to {high:,g}", len(here),
            number(here.length.sum() / 1000, 1), _span(here.slope, 4),
            _span(here.width, 1), _span(here.bank_height, 2),
            *([_span(own.cut_depth, 2)] if depth else [])])
    yield table(
        "reaches", [f"Drains, {SQUARE}", "Reaches", "Length, km",
                    "Slope, m/m", "Width, m", "Bank height, m",
                    *(["Cut depth, m"] if depth else [])], rows,
        "The reaches by the land that drains through their lower end: the "
        "smallest, the middle and the largest value of each class.",
        range(1, 7), wide=True)
    options = config.channels
    geometry = options.geometry
    yield para(
        f"Width = {plain(geometry.width[0])} A^{plain(geometry.width[1])} m "
        f"and bank height = {plain(geometry.depth[0])} "
        f"A^{plain(geometry.depth[1])} m, with A the land that drains "
        f"through the reach in {SQUARE}. "
        + _region(options.region, area))
    flat = int((reaches.slope <= options.min_slope).sum())
    said = [f"Manning's n is {plain(options.manning_n)} in every reach "
            "(channels.manning_n), one number for all and not a measured "
            "one."]
    if flat:
        said.append(f"{count(flat, 'reach', 'reaches')} do not descend on "
                    "the elevation map and got the smallest slope that is "
                    f"allowed, {plain(options.min_slope)}.")
    yield para(" ".join(said))
    yield from _classes_of(found)
    if depth:
        yield para(_cut(options, cells))
    yield from heads.part(found)


def _classes_of(found):
    """How the reaches are another thing in the files of DHSVM."""
    classes = classes_of(found.folder / "dhsvm", found.entries)
    if classes is None:
        return
    # by reach, of those that both have
    reaches = found.case.network.reaches.set_index("reach_id")
    bank = (classes.bank_height - reaches.bank_height).abs().max()
    width = 100 * (classes.width / reaches.width - 1)
    different = classes["class"].nunique()
    yield para(
        "DHSVM reads the reaches in "
        f"{count(different, 'class', 'classes')}"
        ". The bank height of a class is at most "
        f"{number(100 * bank, 1)} cm from that of its reaches. Its width is "
        "the mean of theirs, "
        f"{signed(width.min(), 1)} to {signed(width.max(), 1)}% from that of "
        "one of them, and DHSVM does not use it: it has the width of a "
        "channel from another file, in which each cell has its own.")


def _region(region, area):
    """Where the two curves come from, and whether they hold here."""
    if region not in REGIONS:
        return "The user gave these numbers (channels.hydraulic_geometry)."
    low, high = REGIONS[region].areas
    away = [f"{number_}{of}, {100 * number_ / len(area):.0f}%, drain {how}"
            for number_, how, of in _beyond(area, low, high)]
    return (
        "These are the curves of Bieger and others (2015) for the region "
        f"{region.replace('_', ' ')}, drawn through streams that were "
        "measured there and that drain "
        f"{plain(low)} to {number(high)} {SQUARE}" + (
            f". {_and(away)}; their size goes beyond the data." if away else
            ", as all of the reaches here do."))


def _beyond(area, low, high):
    """How many reaches drain less than ``low``, and how many more than
    ``high``: (number, less or more, of how many)."""
    of = f" of the {count(len(area), 'reach', 'reaches')} here"
    for there, how in (area < low, "less"), (area > high, "more"):
        if there.any():
            yield int(there.sum()), how, of
            of = ""


def _cut(options, cells):
    """Where the depth of the cut comes from."""
    least, most = cells.cut_depth.min(), cells.cut_depth.max()
    text = ("The cut depth is how far a channel is cut into the soil of its "
            "cell. In DHSVM the soil gives its water to the channel through "
            "that face. The bank height is another number: from it, the slope "
            "and Manning's n DHSVM calculates how fast the water runs in the "
            f"channel. The cut depth is {number(least, 2)} to "
            f"{number(most, 2)} m here: ")
    if options.cut_depth == "soil_depth":
        return (text + f"{plain(options.cut_fraction)} of the depth of the "
                "soil in the cell (channels.cut_depth_fraction). That is a "
                "rule of Forktail and no measured depth. A deeper cut "
                "makes the flow of DHSVM more even, higher in dry weather "
                "and lower in storms.")
    return text + "the bank height of the reach (channels.cut_depth)."


# ---------------------- soil, vegetation and weather -------------------
def ground(found):
    """Soil, vegetation and weather."""
    for title, name, make in (("Soil", "soil", _soil),
                              ("Vegetation", "vegetation", _vegetation),
                              ("Weather", "forcing", _weather)):
        yield tag("h3", title)
        if getattr(found.case, name) is None:
            yield para("The case has none: its configuration has no section "
                       f"{name}.")
        else:
            yield from make(found)


def _classes(case, field, classes, name, *more):
    """The shares of classes as a table, and maps of them if there are
    several. ``more`` are (heading, what it is for a class)."""
    inside = case.fields["basin_mask"].values == 1
    cells = np.bincount(case.fields[field].values[inside],
                        minlength=len(classes) + 1)[1:]
    order = [i for i in np.argsort(-cells, kind="stable") if cells[i]]
    if len(order) > 1:
        kept = (f" The {MAPS} largest are drawn." if len(order) > MAPS
                else "")
        yield figures.figure(
            figures.class_maps(case, field, [c.name for c in classes], MAPS),
            "Each class in blue, the rest of the basin in gray." + kept)
    yield table(
        name, ["Class", "Cells", "Share of the basin, %",
               *(heading for heading, _ in more)],
        [[classes[i].name, number(cells[i]),
          share(cells[i] / cells.sum()),
          *(of(classes[i]) for _, of in more)] for i in order], None, (1, 2))


def _soil(found):
    case, options = found.case, found.config.soil
    inside = case.fields["basin_mask"].values == 1
    title = _title(found, case.fields["soil_class"].sources)
    if options and options.map == "uniform":
        yield para("The user gave one class for the whole basin.")
    elif case.soil.texture:
        yield para(
            f"The classes are those of the soil texture triangle of the "
            f"USDA, from sand, silt and clay of {title}, each a mean over "
            f"the upper {plain(sum(case.soil.layers))} m of the soil.")
    else:
        yield para(f"The classes come from {title}.")
    if case.soil.filled[1]:
        yield para(f"{count(case.soil.filled[1], 'cell')} of the basin had "
                   "no class there and took that of the nearest cell.")
    yield from _classes(
        case, "soil_class", case.soil.classes, "soil_classes",
        ("Where its numbers come from",
         lambda item: found.clean(_origin(item))))
    layers = ", ".join(plain(v) for v in case.soil.layers)
    yield para(f"Below the surface come {len(case.soil.layers)} layers of "
               f"{layers} m, and then soil without roots down to the depth "
               "of the soil. Part 9 has the numbers of each class.")
    if case.soil.depth is None:
        yield para("The case has no soil depth.")
        return
    values = case.fields["soil_depth"].values[inside]
    if np.ptp(values) > 0:
        yield figures.figure(
            figures.depth_map(case, "soil_depth", "m"),
            f"The depth of the soil: {number(values.min(), 2)} to "
            f"{number(values.max(), 2)} m, the middle value "
            f"{number(np.median(values), 2)} m.")
    yield para(_depth(found, values))


def _depth(found, values):
    depth = found.case.soil.depth
    if depth.map == "uniform":
        return (f"The depth of the soil is {plain(float(values[0]))} m in "
                "every cell, as the user gave it (soil.depth).")
    if depth.map == "file":
        text = ("The depth of the soil comes from "
                f"{_title(found, found.case.fields['soil_depth'].sources)}.")
        if depth.filled[1]:
            text += (f" {count(depth.filled[1], 'cell')} of the basin had "
                     "no depth there and took that of the nearest cell.")
        return text
    settings = depth.settings
    return (
        "Nobody measured the depth of the soil. It comes from a formula of "
        "PNNL for DHSVM, which makes it deeper where the land is flat, low "
        "and gathers water, between the two ends that the user gave, "
        f"{plain(settings['least_m'])} and {plain(settings['greatest_m'])} "
        "m (soil.depth).")


def _vegetation(found):
    case, options = found.case, found.config.vegetation
    title = _title(found, case.fields["vegetation_class"].sources)
    one, day = options and options.map == "uniform", case.vegetation.date
    given = {"vegetation.date", "vegetation.year"} & leaves(
        without_report(found.read or found.now)).keys()
    yield para(
        ("The user gave one class for the whole basin." if one else
         f"The classes come from {title}.") + (
            f" {'It stands' if one else 'The map holds'} for {day}." if given
            else " For which year it holds nobody said. In the place of a "
            f"date the case has the first day of the period, {day}, and that "
            "says nothing of its age.")
        + " The vegetation stays the same in the whole run.")
    if case.vegetation.filled[1]:
        yield para(f"{count(case.vegetation.filled[1], 'cell')} of the basin "
                   "had no class there and took that of the nearest cell.")
    yield from _classes(
        case, "vegetation_class", case.vegetation.classes,
        "vegetation_classes",
        ("What grows there", _stand),
        ("Where its numbers come from",
         lambda item: found.clean(_origin(item))))
    if case.vegetation.burn:
        yield from _burn(case)


def _burn(case):
    """What a map of burn severity did to the classes."""
    burn = case.vegetation.burn
    missing = burn.basin["cells_without_burn_severity"]
    yield para(
        "A map of burn severity was laid on the classes: a cell has the mean "
        "of that map over the cell, "
        f"{plain(burn.basin['burn_severity']['least'])} to "
        f"{plain(burn.basin['burn_severity']['greatest'])} here. A class "
        "that burned is a class of its own, with the severity in its name."
        + (f" {count(missing, 'cell')} of the basin had no severity and "
           "count as not burned." if missing else ""))
    yield table(
        "burn", ["Burn class", "Severity from", "Takes away", "Sets"],
        [[item["name"], plain(item["from"]),
          " and ".join(item["without"]) or "nothing",
          "; ".join(f"{layer}: {_said(values)}" for layer, values
                    in item["values"].items()) or "nothing"]
         for item in burn.settings["classes"]], None, (1,))


def _said(value):
    """A setting in words."""
    if isinstance(value, dict):
        return ", ".join(f"{key.replace('_', ' ')} {_said(item)}"
                         for key, item in value.items())
    if isinstance(value, (list, tuple)):
        return " ".join(_said(item) for item in value)
    return plain(value)


def _stand(item):
    """What a class of the vegetation is, whatever its name says."""
    said = []
    for layer in item.canopy:
        values = item.values[layer]
        said.append(f"{layer} of {plain(values['height'])} m" + (
            f" over {100 * values['cover']:g}% of a cell"
            if "cover" in values else ""))
    return ", ".join(said) or "bare ground"


def _origin(item):
    """Where the numbers of a class come from, in short."""
    texts = []
    for value in item.sources.values():
        texts += value.values() if isinstance(value, dict) else [value]
    own = [text for text in texts if "not calibrated" not in text]
    if not own:
        return "defaults of Forktail, not calibrated"
    named = [text.removesuffix(f": {CONFIGURATION}")    # of a burn class
             for text in dict.fromkeys(own) if text != CONFIGURATION]
    every = len(own) == len(texts)
    said = f"the user {'took' if named else 'gave'} " + (
        "them" if every else "the others") + (
        "" if not named else f" from {'; '.join(named)}"
        if len(named) <= NAMED else f" from {len(named)} sources: part 9")
    return said if every else (
        f"{len(texts) - len(own)} of {len(texts)} are defaults of Forktail, "
        f"not calibrated; {said}")


# -------------------------------- weather ------------------------------
def _weather(found):
    case, clock = found.case, found.clock
    forcing = case.forcing
    points = forcing.points(case.grid.crs)
    titles = dict.fromkeys(found.manifest["sources"][name]["title"]
                           for name in forcing.sources
                           if not name.startswith(f"{prism.NAME}_"))
    grid = forcing.form != "stations"
    where = (f"{count(len(points.names), 'cell')} of the grid of "
             f"{_and([found.clean(v) for v in titles if v != GROUND])}"
             if grid else f"{count(len(points.names), 'place')}, "
             + ("a file for each" if len(points.names) > 1 else "in one "
                "file"))
    how = ("the nearest of them" if forcing.interpolation == "nearest" else
           "all of them, each with the inverse square of its distance as "
           "its weight")
    stamp, offset = (forcing.settings.get(key) for key in (
        "stamp", "utc_offset_hours"))
    read = "" if stamp is None or offset is None else (
        f" Its times were read as the {stamp} of an interval on a clock of "
        f"{clock_name(timedelta(hours=offset))}.")
    yield para(
        f"The weather comes from {where}, with a record for every "
        f"{_hours(forcing.step)}." + (
            "" if grid else " Whether a station stood there, as DHSVM calls "
            "each of them, or the numbers are those of a grid, the files do "
            "not say. Part 8 has what the configuration says of their "
            "source.") + f"{read} A cell of the basin takes {how}." + (
            " DHSVM then changes the temperature and the precipitation with "
            "the elevation of the cell, by the two lapse rates of part 9."
            if "dhsvm" in found.runs else "") + _wind(found))
    rain = forcing.values["precipitation"].astype("float64")
    heat = forcing.values["air_temperature"].astype("float64")
    pick = (lambda v: v[:, forcing.needed]) if grid else (lambda v: v)
    yield table(
        "weather", ["Place", "x, m", "y, m", "Elevation, m",
                    "Precipitation, mm", "Mean temperature, \N{DEGREE SIGN}C"],
        [[name, number(x, 1), number(y, 1), number(z, 1), number(p, 1),
          number(t, 2)] for name, x, y, z, p, t in zip(
            points.names, points.x, points.y, points.elevation,
            pick(rain).sum(axis=0), pick(heat).mean(axis=0))],
        "The places of the weather, over the whole time.", range(1, 6),
        wide=True)
    months = by_month(case, clock)
    first = [pd.Timestamp(month) for month in months.index]
    if len(first) > 1:
        yield figures.figure(
            figures.columns(first, months.precipitation, "mm",
                            figures.WEATHER, "Precipitation of each month"),
            "Precipitation of each month, the mean of the basin.")
        yield figures.figure(
            figures.columns(first, months.air_temperature,
                            "\N{DEGREE SIGN}C", figures.WEATHER,
                            "Mean temperature of each month"),
            "Mean temperature of each month, the mean of the basin.")
    others = [name for name in ("reference_evapotranspiration",)
              if name in months]
    yield table(
        "months", ["Month", "Precipitation, mm",
                   "Mean temperature, \N{DEGREE SIGN}C",
                   *["Reference evapotranspiration, mm" for _ in others]],
        [*([f"{first_:%Y-%m}", number(row.precipitation, 1),
            number(row.air_temperature, 1),
            *(number(row[name], 1) for name in others)]
           for first_, (_, row) in zip(first, months.iterrows())),
         ["All", number(months.precipitation.sum(), 1),
          number(np.average(months.air_temperature, weights=months.steps),
                 1), *(number(months[name].sum(), 1) for name in others)]],
        "The mean over the cells of the basin, before a model changes it "
        "with the elevation. Months are those of a clock of "
        f"{clock_name(clock)}.", range(1, 5))
    yield from _by_prism(forcing.record.get("monthly_precipitation"))
    span = forcing.record.get("over_the_period") or {}
    yield table(
        "means", ["Mean over the whole time", "Lowest place",
                  "Highest place", "Unit"],
        [[name.replace("_", " "), number(low, 2), number(high, 2),
          tag("span", FORCING_VALUES[name].units, class_="fix")]
         for name, (low, high) in span.items() if name != "precipitation"],
        None, (1, 2))
    yield from _record(found)


def _by_prism(record):
    """What the precipitation was before it was brought to PRISM."""
    if record is None:
        return
    name, months = prism.TITLE, record["months"]
    yield para(
        f"The precipitation is brought to the monthly sums of {name} "
        "(forcing.monthly_precipitation): in every cell of the grid all "
        "hours of a month are multiplied by one factor. So the amount of a "
        f"month is that of {name}, and the hours in which it falls are those "
        "of the source of the weather. This report cannot say which of the "
        "two amounts is closer to the truth; rain gauges or a measured flow "
        "may. It is no calibration of a model.")
    rows = [[month, *(number(item[key], 1) for key in (
        "source_mm", "prism_mm", "case_mm")), *(
            number(v, 2) for v in item["times"] or ()), *(
                [] if item["times"] else ["", ""])]
            for month, item in months.items()]
    yield table(
        "prism", ["Month", "Source, mm", f"{name}, mm", "This case, mm",
                  "Smallest factor", "Largest factor"],
        rows + [["All", *(number(sum(item[key] for item in months.values()),
                                 1) for key in ("source_mm", "prism_mm",
                                                "case_mm")), "", ""]],
        f"Months as {name} counts them: each ends at 12 UTC on its own last "
        "day, where the next one begins. They are whole here, also where the "
        "period has only a part of one. Sums are the mean of the basin, and "
        "the factors are those of its cells. This case stays below "
        f"{name} where a cell has no rain in a month, or so little that it "
        f"would take a factor above {prism.MOST}.", range(1, 6))


def _wind(found):
    """At which height DHSVM takes the wind to be, and where it was
    measured."""
    if not found.entries:
        return ""
    height = number_of(found.entries, "Reference Height")
    measured = found.case.forcing.settings.get("wind_height_m")
    return (
        f" It takes the wind for that {plain(height)} m above the ground, "
        "its Reference Height. " + (
            "At which height the wind was measured nobody said "
            "(forcing.wind_height_m)." if measured is None else
            "That is where it was measured (forcing.wind_height_m)."
            if measured == height else
            f"It was measured {plain(measured)} m above the ground "
            "(forcing.wind_height_m), and nothing converts it."))


def by_month(case, clock):
    """The weather of every month on a ``clock``, as the mean of the basin:
    sums of what falls and evaporates, means of the temperature, and how many
    steps there are."""
    forcing = case.forcing
    times = pd.date_range(forcing.start.replace(tzinfo=None) + clock,
                          periods=len(forcing.values["precipitation"]),
                          freq=forcing.step)
    month = (times.year - times.year[0]) * 12 + times.month
    numbers, where = np.unique(month, return_inverse=True)
    counts = np.bincount(where)
    made = {}
    for name in ("precipitation", "air_temperature",
                 "reference_evapotranspiration"):
        if name not in forcing.values:
            continue
        values = forcing.values[name].astype("float64")
        sums = np.zeros((len(numbers), *values.shape[1:]))
        np.add.at(sums, where, values)
        mean = on_the_basin(case, sums).mean(axis=1)
        made[name] = mean / counts if name == "air_temperature" else mean
    index = [times[where == i][0].strftime("%Y-%m-01")
             for i in range(len(numbers))]
    return pd.DataFrame({**made, "steps": counts}, index)


def _record(found):
    """What was done to the weather and what is odd about it."""
    record = found.case.forcing.record
    said = ["Filled in between two good records, because it was missing: "
            + _counts(record["filled"]) + "." if record.get("filled")
            else "No record was missing, and none was filled in."]
    if record.get("set_to_the_limit"):
        said.append("Just outside of what there can be, and set to the limit "
                    "of it: " + _counts(record["set_to_the_limit"]) + ".")
    shares = [part for part in record.get("above_the_sky", {}).values()
              if part is not None]
    said.append(_sky(max(shares)) if shares else
                "It has no sunlight, so the sun cannot show whether the "
                "clock is right.")
    if shares and max(shares) > CLOCK_LIMIT:
        said[-1] += (" The configuration lets the build go on with it "
                     "(forcing.on_clock_problem). " + _reason(found, CLOCK))
    for name, places in (record.get("unlikely") or {}).items():
        said.append(f"The mean of the {name.replace('_', ' ')} is unlikely "
                    f"at {count(len(places), 'place')}: {', '.join(places)}.")
    yield items(said)


def _reason(found, rule):
    """Why the configuration accepts what this rule of wader looks at."""
    why = reason(found, rule)
    if why:
        return f"The reason that it gives: {why}."
    return ("It gives no reason (report.expected_findings, for the rule "
            f"{rule} of wader).")


def _sky(share_):
    """What the sunlight says of the clock. ``share_`` is the part of its
    records that no sun can give, at the worst place."""
    above = "more than reaches the top of the atmosphere at that time"
    if share_ > CLOCK_LIMIT:
        return ("The sunlight does not fit the sun: at the worst place "
                f"{100 * share_:.2f}% of the records with sunlight are "
                f"{above}, and {100 * CLOCK_LIMIT:g}% are allowed. A clock "
                "that is wrong by hours looks like that, and so does light "
                "that was spread over the wrong hours of the day. Part 11 "
                "says what another clock would change, by the build.")
    return "The sunlight fits the sun: " + (
        f"at most {100 * share_:.2f}% of the records with sunlight at a place "
        f"are {above}." if share_ else f"none of its records is {above}.")


def _counts(places):
    """Counts of each place, {place: {variable: count}}, in words."""
    sums = {}
    for found in places.values():
        for name, number_ in found.items():
            sums[name] = sums.get(name, 0) + number_
    return _and([f"{count(number_, 'record')} of the "
                 f"{name.replace('_', ' ')}"
                 for name, number_ in sums.items()]) \
        + f", at {count(len(places), 'place')}"


# --------------------------------- words -------------------------------
def _places(case):
    if case.forcing is None:
        return []
    points = case.forcing.points(case.grid.crs)
    return list(zip(points.names, points.x, points.y))


def _area(case):
    mask = case.fields["basin_mask"].values == 1
    return mask.sum() * case.grid.dx * case.grid.dy / KM2


def _crs(crs):
    code = crs.to_epsg()
    return f"EPSG:{code}" if code else "the coordinate system of the case"


def _decades(area):
    """Classes of the drainage area from one power of ten to the next."""
    low, high = (int(np.floor(np.log10(v))) for v in (area.min(),
                                                      area.max()))
    edges = [10.0 ** n for n in range(low, high + 2)]
    return [(a, b) for a, b in zip(edges, edges[1:])
            if ((area >= a) & (area < b)).any()]


def _span(values, decimals):
    """The smallest, the middle and the largest of some values."""
    if values.max() == values.min():
        return number(values.max(), decimals)
    return " / ".join(number(v, decimals) for v in (
        values.min(), values.median(), values.max()))


def _title(found, names):
    """The titles of some sources."""
    known = found.manifest["sources"]
    return _and([found.clean(known[name]["title"]) for name in names])


def _and(texts):
    return texts[0] if len(texts) == 1 else \
        ", ".join(texts[:-1]) + " and " + texts[-1]


def _hours(step):
    hours = step / timedelta(hours=1)
    return "hour" if hours == 1 else f"{plain(hours)} hours" if hours > 1 \
        else f"{step // timedelta(minutes=1)} minutes"
