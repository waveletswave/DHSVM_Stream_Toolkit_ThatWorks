"""Draw the hourly precipitation that a case can have, for the Chiwawa River
basin: AORC and NLDAS-2, as they are and by the months of PRISM.

    python scripts/figures/precipitation.py [--to docs/figures] [--pdf]

Every number comes from the tables in docs/audit/prism_2027_01_01/, which
scripts/acceptance/t30_prism.py writes. It is shown 900 pixels wide and saved
with twice as many, or with --pdf as a page whose words and lines are sharp at
any size. Needs matplotlib: pip install -e ".[analysis]".
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sheet import AXIS, GRID, HIGH, INK, POINT, SMALL, SOFT, WATER, Sheet

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "docs" / "audit" / "prism_2027_01_01"
# the left edges of the two columns of frames, their width, and the space that
# a frame leaves on both sides of what is in it
WIDTH, LEFT, RIGHT, WIDE, EDGE = 900, 8, 454, 438, 10
# By its name in the tables: name, color, marker and the size of it in points.
# By the months of PRISM the marks are open, and those of AORC so much wider
SOURCES = {"aorc": ("AORC", WATER, "o", 5.6),
           "nldas2": ("NLDAS-2", "#cb7c2d", "s", 4.9)}
WIDER = {"aorc": 3.6, "nldas2": 0}
PRISM = "PRISM", INK, "D", 4.8
BESIDE = 42                 # pixels that the numbers beside a chart take
DAYS = 3                    # of the storm that are drawn, from STORM on
STORM = np.datetime64("2021-11-12T08")      # midnight, Pacific Standard Time


def line(ax, x, y, look, **more):
    _, color, marker, size = look
    ax.plot(x, y, color=color, marker=marker, ms=size, mec="w", mew=0.5,
            lw=1.5, clip_on=False, **more)


def rings(ax, x, y, name):
    """The marks of a source by the months of PRISM. They are open, so that
    both can be seen where they coincide."""
    _, color, marker, size = SOURCES[name]
    ax.plot(x, y, color=color, marker=marker, ms=size + WIDER[name], mfc="w",
            mec=color, mew=1.2, lw=0, clip_on=False, zorder=5 - WIDER[name])


def key(sheet, y):
    """What the marks are, in one line."""
    x = LEFT + 4
    for look in (*SOURCES.values(), PRISM):
        ax = sheet.axes(x, y - 12, 34, 14)
        ax.axis("off")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        line(ax, [0, 0.5, 1], [0.5] * 3, look, markevery=[1])
        x += 40 + sheet.text(x + 40, y, look[0]) + 22
    for name in SOURCES:
        ax = sheet.axes(x, y - 14, 18, 18)
        ax.axis("off")
        rings(ax, [0], [0], name)
        x += 22 + sheet.text(x + 22, y, f"{SOURCES[name][0]} scaled to PRISM"
                             ) + 22


def totals(sheet, x, y, high, table, top, step, ticks):
    """A chart of sums: both sources, PRISM, and both by PRISM on its line."""
    ax = sheet.chart(x + EDGE + BESIDE, y, WIDE - 2 * EDGE - BESIDE - 6, high)
    at = np.arange(len(table))
    for name, look in SOURCES.items():
        line(ax, at, table[name], look, zorder=3)
    ax.plot(at, table["prism"], color=INK, lw=1.8, zorder=2.5, clip_on=False)
    for name in SOURCES:
        rings(ax, at, table[f"{name}_by_prism"], name)
    ax.set_xlim(-0.4, len(table) - 0.6)
    ax.set_ylim(0, top)
    ax.set_yticks(np.arange(0, top + 1, step), [
        f"{v:,}" for v in np.arange(0, top + 1, step)])
    ax.set_xticks(*ticks)


def storm(sheet, x, y, high, hours, name, times, last):
    """The hours of a storm, as they are and by PRISM."""
    title, color, *_ = SOURCES[name]
    at = ((hours.end - STORM) / np.timedelta64(1, "h")).to_numpy() / 24
    ax = sheet.chart(x + EDGE + BESIDE, y, WIDE - 2 * EDGE - BESIDE - 6, high)
    edges = np.r_[at[0] - 1 / 24, at]
    ax.stairs(hours[name], edges, fill=True, color=color, alpha=0.38, lw=0)
    ax.stairs(hours[f"{name}_by_prism"], edges, color=color, lw=1.3,
              baseline=None, clip_on=False)
    ax.set_xlim(0, DAYS)
    ax.set_ylim(0, 9)
    ax.set_yticks([0, 3, 6, 9])
    if max(hours[name].max(), hours[f"{name}_by_prism"].max()) > 9:
        raise SystemExit(f"{title} leaves its chart")
    first = pd.Timestamp(STORM).day
    ax.set_xticks(range(DAYS + 1), [first + day for day in range(DAYS + 1)]
                  if last else [])
    ax.text(0.02, 0.97, f"{title}, basin-mean factor {times:.2f}", color=INK,
            va="top", transform=ax.transAxes, fontsize=SMALL * POINT)


def gauges(sheet, x, y, high, table):
    """The sums at each gauge over those of the gauge."""
    names = 126
    ax = sheet.chart(x + EDGE + names, y, WIDE - 2 * EDGE - names - 10, high)
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color=GRID, lw=0.8)
    places = list(dict.fromkeys(table.place))
    for row, place in enumerate(places):
        part = table[table.place == place]
        total = part[["gauge", "aorc", "nldas2", "prism"]].sum()
        ax.axhline(row, color=AXIS, lw=0.6, zorder=1)
        for name, look in {**SOURCES, "prism": PRISM}.items():
            ax.plot(total[name] / total.gauge, row, marker=look[2],
                    color=look[1], ms=look[3] * 1.5, mec="w", mew=0.6,
                    zorder=4)
        at = y + high * (row + 0.5) / len(places)
        sheet.text(x + EDGE, at - 2, place, SMALL)
        sheet.text(x + EDGE, at + 14,
                   f"{12 * total.gauge / len(part):,.0f} mm/year", SMALL, SOFT)
    ax.axvline(1, color=INK, lw=1.1, zorder=2)
    ax.set_ylim(len(places) - 0.5, -0.5)
    ax.set_yticks([])
    ax.set_xlim(0.65, 1.15)
    ax.set_xticks(np.arange(0.7, 1.11, 0.1))
    return x + EDGE + names + (WIDE - 2 * EDGE - names - 10) / 2


def precipitation():
    sums = pd.read_csv(TABLES / "basin_months.csv")
    sums = sums[sums.basin == "chiwawa"].drop(columns="basin")
    around = pd.read_csv(TABLES / "around.csv")
    around = around[around.basin == "chiwawa"]
    hours = pd.read_csv(TABLES / "storm.csv", parse_dates=["end"])
    hours = hours[(hours.end > STORM) & (
        hours.end <= STORM + np.timedelta64(DAYS, "D"))]
    year, month = (sums.month.str[part].astype(int) for part in (
        slice(4), slice(5, 7)))
    years = sums.drop(columns="month").groupby(year).sum()
    means = sums.drop(columns="month").groupby(month).mean()
    this = sums.set_index("month").loc[str(STORM)[:7]]

    sheet = Sheet(WIDTH, 788)
    sheet.title(f"Precipitation in the Chiwawa River basin, {years.index[0]}"
                f"\N{EN DASH}{years.index[-1]}")
    key(sheet, 74)
    top, high = 92, 186                     # of the frames, of the charts
    chart = top + HIGH + 18
    tall = chart + high + 32 - top
    sheet.frame(LEFT, top, WIDE, tall, "a", "Annual precipitation (mm)")
    totals(sheet, LEFT, chart, high, years, 2000, 500,
           (np.arange(0, len(years), 2), years.index[::2]))
    sheet.frame(RIGHT, top, WIDE, tall, "b", "Mean monthly precipitation (mm)")
    totals(sheet, RIGHT, chart, high, means, 300, 100,
           (range(12), list("JFMAMJJASOND")))

    top += tall + 8
    chart, high = top + HIGH + 18, 196
    below = chart + high + 42               # what an axis is, and then a note
    tall = below + 56 - top
    sheet.frame(LEFT, top, WIDE, tall, "c",
                "Hourly precipitation in one storm (mm/h)")
    for name in SOURCES:
        last = name == list(SOURCES)[-1]
        storm(sheet, LEFT, chart + (high / 2 + 7) * last, high / 2 - 7, hours,
              name, this.prism / this[name], last)
    sheet.text(LEFT + EDGE + BESIDE + (WIDE - 2 * EDGE - BESIDE - 6) / 2,
               below, "Day of November 2021 (UTC\N{MINUS SIGN}8)", SMALL,
               ha="center")
    sheet.text(LEFT + EDGE, below + 26, "\n".join((
        "Filled: original; line: scaled. November totals (mm):",
        f"AORC {this.aorc:.0f}, NLDAS-2 {this.nldas2:.0f}, PRISM "
        f"{this.prism:.0f}")), color=SOFT, wide=WIDE - 2 * EDGE)
    sheet.frame(RIGHT, top, WIDE, tall, "d", "Ratio to rain gauges")
    middle = gauges(sheet, RIGHT, chart, high, around)
    sheet.text(middle, below, "Grid-cell precipitation / gauge precipitation",
               SMALL, ha="center")
    sheet.text(RIGHT + EDGE, below + 26, "\n".join((
        "Trinity is in the basin, the others are within 7 km of it.",
        "PRISM uses all four: no independent test of PRISM")), color=SOFT,
        wide=WIDE - 2 * EDGE)
    sheet.text(LEFT + 4, top + tall + 26, "\n".join((
        "(a)\N{EN DASH}(c) Basin means (447 km²). AORC v1.1 (NOAA), about "
        "800 m; NLDAS-2 (NASA), about 12 km; PRISM",
        "(Oregon State University), about 800 m, monthly. Scaled: each hourly "
        "value is multiplied by the ratio of the",
        "PRISM monthly total to the source monthly total in its grid cell")),
        color=SOFT, wide=WIDTH - 2 * LEFT - 8)
    return sheet


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("--to", type=Path, default=ROOT / "docs" / "figures")
    parser.add_argument("--pdf", action="store_true")
    options = parser.parse_args()
    options.to.mkdir(parents=True, exist_ok=True)
    path = options.to / f"precipitation.{'pdf' if options.pdf else 'png'}"
    precipitation().save(path)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
