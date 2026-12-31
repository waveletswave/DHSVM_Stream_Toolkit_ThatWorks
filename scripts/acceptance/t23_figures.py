"""The figures of T23, from the files of the days and of PRISM.

    python scripts/acceptance/t23_figures.py FOLDER

FOLDER has the days, the tables of t23_gauge.py and those of t23_prism.py. It
gets

    daily_flow.png         the flow of every day of A and D beside the gauge,
                           with the precipitation above it, and the summed
                           difference of A, C and D
    daily_flow_c.png       the same for C alone, on the same axes
    flow_shares.png        the days sorted by their flow, and the mean flow of
                           each month with its difference from the gauge
    precipitation_map.png  the mean precipitation of PRISM, its oldest and its
                           newest, and of AORC, and how much AORC has of the
                           newest

Every number in them is one of these tables. Needs matplotlib, which the
package itself does not.
"""

import sys
from pathlib import Path
from statistics import NormalDist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.patheffects import withStroke  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from t23_gauge import (ALL, MONTHS, Days, parts_of,  # noqa: E402
                       percent, period)

INK, SOFT, GRID, RAIN = "#1F2328", "#6B6B6B", "#E8E8EA", "#8FB3DC"
DASH = (0, (3.2, 1.2))
# run: words in the key, colour, colour of its numbers, width, dash, marker
LINES = {
    "A": ("A: AORC, defaults", "#5B3FC8", "#5B3FC8", 1.3, "-", "o"),
    "C": ("C: PNNL's weather, defaults", "#E5533D", "#C43D28", 0.9, "-",
          "s"),
    "D": ("D: PNNL's weather and values", "#2FA084", "#1F7A64", 1.1, DASH,
          "^")}
DAILY = "A", "D"                        # at most three lines with the gauge
WEATHER = {"A": "AORC", "C": "PNNL's weather"}
STRIPS = (1992, 1998), (1999, 2005), (2006, 2013)
YEARS_WIDE = 8
DAY = pd.Timedelta(days=1)
# SNOTEL: latitude and longitude, and where its name begins or ends, points
STATIONS = {"Trinity": (48.07471, -120.84989, "left", (5, 0)),
            "Lyman Lake": (48.19798, -120.91678, "left", (5, 0)),
            "Pope Ridge": (47.9909, -120.56622, "right", (8, 9))}
WET = LinearSegmentedColormap.from_list("wet", [
    "#F3F6FB", RAIN, "#3F6FA8", "#142B4D"])
LESS = LinearSegmentedColormap.from_list("less", [
    "#6B3A06", "#C98A3C", "#F5F5F5", "#6FA3CF", "#1D4E86"])


def style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Inter", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "axes.titlelocation": "left", "legend.fontsize": 8,
        "legend.frameon": False, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 3,
        "ytick.major.size": 3, "axes.spines.top": False,
        "axes.spines.right": False, "savefig.dpi": 250,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.03})


def signed(text):
    return text.replace("-", "\N{MINUS SIGN}")


def key(fig, x, *rows, marker=False):
    """What is what, above the panels, in rows at the heights that are given:
    each a height and its entries, which are runs, "Gauge", or a sign with
    its words."""
    for y, *entries in rows:
        signs = []
        for entry in entries:
            if entry == "Gauge":
                entry = Line2D([], [], color=INK, lw=1.4), entry
            elif isinstance(entry, str):
                words, colour, _, width, dash, sign = LINES[entry[0]]
                entry = Line2D([], [], color=colour, lw=width + 0.4, ls=dash,
                               marker=sign if marker else "",
                               ms=3.5), words + entry[1:]
            signs.append(entry)
        fig.legend(*zip(*signs), loc="upper left", bbox_to_anchor=(x, y),
                   ncols=len(signs), handlelength=2.2, columnspacing=1.5,
                   handletextpad=0.6, borderpad=0)


def log_flow(ax, low, high):
    ticks = [t for t in (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50)
             if low <= t <= high]
    ax.set_yscale("log")
    ax.set_ylim(low, high)
    ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_ylabel("Flow (mm/day)")


def grid(ax):
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def water_years(ax, first, last, every=1):
    """A tick at each October 1, and the water year between two of them."""
    starts = pd.date_range(f"{first - 1}-10-01", periods=last - first + 2,
                           freq=pd.DateOffset(years=1))
    ax.set_xticks(starts, [""] * len(starts))
    for year in range(first, last + 1, every):
        ax.annotate(str(year), (pd.Timestamp(year, 4, 1), 0),
                    xycoords=("data", "axes fraction"), xytext=(0, -4),
                    textcoords="offset points", ha="center", va="top",
                    fontsize=7)


def daily_flow(data, runs=DAILY, below=tuple(LINES)):
    """Every day of the 22 years in three strips, with the precipitation of
    the first of the ``runs``, and under them how much water each run of
    ``below`` has more or less than the gauge up to a day. The axes are the
    same for any choice of runs."""
    gauge = data.gauge
    flows = {run: data.flows[run] for run in LINES}
    rains = {run: data.runs[run]["precipitation_mm"] for run in WEATHER}
    rain = rains[runs[0]]
    shown = pd.concat([gauge, *flows.values()])
    low, high = 0.8 * shown.min(), 1.25 * shown.max()
    fig = plt.figure(figsize=(7.2, 8.7))
    rows = fig.add_gridspec(
        11, 1, height_ratios=[0.42, 1.5, 0.26] * 3 + [0.12, 1.25],
        left=0.085, right=0.985, top=0.94, bottom=0.04, hspace=0.06)
    for i, (first, last) in enumerate(STRIPS):
        days = period(first, last)
        above, flow = (fig.add_subplot(rows[3 * i + j]) for j in (0, 1))
        above.bar(days + DAY / 2, rain[days], width=1.0, color=RAIN, lw=0)
        above.set_ylim(1.05 * pd.concat(rains).max(), 0)
        above.set_yticks([0, 100])
        above.set_ylabel("Precip.\n(mm/day)")
        for side in ("top", "bottom"):
            above.spines[side].set_visible(False)
        for run in runs:
            _, colour, _, width, dash, _ = LINES[run]
            flow.plot(days + DAY / 2, flows[run][days], color=colour,
                      lw=width, ls=dash, zorder=3)
        flow.plot(days + DAY / 2, gauge[days], color=INK, lw=0.9, zorder=4)
        log_flow(flow, low, high)
        begin = days[0]
        for ax in (above, flow):
            ax.set_xlim(begin, begin + pd.DateOffset(years=YEARS_WIDE))
            grid(ax)
        water_years(flow, first, last)
        above.set_xticks(flow.get_xticks(), [""] * len(flow.get_xticks()))
        above.tick_params(axis="x", length=0)
    ax = fig.add_subplot(rows[10])
    ax.plot(gauge.index[[0, -1]], [0, 0], color=INK, lw=0.9)
    ends = {}
    for run, (_, colour, dark, width, dash, _) in LINES.items():
        summed = (flows[run] - gauge).cumsum() / 1000
        ax.plot(summed.index + DAY, summed, color=colour, lw=width, ls=dash,
                visible=run in below)
        ends[run] = summed.iloc[-1], dark, percent(flows[run].sum(),
                                                   gauge.sum())
    span = np.subtract(*ax.get_ylim()[::-1])
    at = None
    for run, (end, dark, share) in sorted(ends.items(),
                                          key=lambda item: -item[1][0]):
        at = end if at is None else min(end, at - 0.1 * span)
        ax.text(summed.index[-1] + 60 * DAY, at, signed(
            f"{run}  {end:+.1f} m, {share:+.0f}%"), color=dark, va="center",
            fontsize=8, bbox={"fc": "white", "ec": "none", "pad": 0.8},
            visible=run in below)
    low, high = ax.get_ylim()
    ax.set_ylim(min(low, at - 0.08 * span), high)
    ax.set_xlim(gauge.index[0], gauge.index[-1] + pd.DateOffset(months=34))
    water_years(ax, *ALL, every=2)
    ax.set_ylabel("Run less gauge,\nsummed (m)")
    ax.set_xlabel("Water year, October to September", labelpad=10)
    grid(ax)
    key(fig, 0.076, (0.986, "Gauge", *runs), (
        0.967, *(f"{run} (bottom panel only)" for run in below
                 if run not in runs),
        (Patch(color=RAIN), f"Precipitation of {WEATHER[runs[0]]}")))
    return fig


def flow_shares(data):
    """The days sorted by their flow, and the months."""
    gauge = data.gauge
    fig = plt.figure(figsize=(7.2, 3.9))
    halves = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], left=0.07,
                              right=0.985, top=0.86, bottom=0.115,
                              wspace=0.24)
    curve = fig.add_subplot(halves[0])
    share = np.arange(1, len(gauge) + 1) / (len(gauge) + 1)
    place = np.array([NormalDist().inv_cdf(p) for p in share])
    series = {"gauge": (gauge, INK, 1.2, "-"), **{
        run: (data.flows[run], line[1], line[3], line[4])
        for run, line in LINES.items()}}
    for name, (flow, colour, width, dash) in series.items():
        curve.plot(place, np.sort(flow)[::-1], color=colour, lw=width,
                   ls=dash, zorder=4 if name == "gauge" else 3)
    every = pd.concat([flow for flow, *_ in series.values()])
    log_flow(curve, 0.8 * every.min(), 1.25 * every.max())
    ticks = (0.1, 1, 5, 20, 50, 80, 95, 99, 99.9)
    curve.set_xticks([NormalDist().inv_cdf(t / 100) for t in ticks],
                     [f"{t:g}" for t in ticks])
    curve.set_xlabel("Days with at least this much flow (%)")
    curve.set_title("a   All days of the 22 years, sorted")
    parts = halves[1].subgridspec(2, 1, hspace=0.28)
    mean, less = (fig.add_subplot(cell) for cell in parts)
    months = np.arange(12)
    old = np.array([parts_of(gauge, ALL)[name] for name in MONTHS])
    mean.plot(months, old, color=INK, lw=1.2, zorder=4)
    less.axhline(0, color=INK, lw=1.2, zorder=2)
    for run, (_, colour, _, width, dash, marker) in LINES.items():
        new = np.array([parts_of(data.flows[run], ALL)[name]
                        for name in MONTHS])
        look = dict(color=colour, lw=width, ls=dash, marker=marker, ms=3.5,
                    zorder=3)
        mean.plot(months, new, **look)
        less.plot(months, new - old, **look)
    mean.set_title("b   Mean flow of each month")
    less.set_title("c   Run less gauge")
    for ax in (mean, less):
        ax.set_xlim(-0.4, 11.4)
        ax.set_xticks(months, [name[0] for name in MONTHS])
        ax.set_ylabel("mm a month")
    mean.set_ylim(bottom=0)
    for ax in (curve, mean, less):
        grid(ax)
    key(fig, 0.062, (0.985, "Gauge", *LINES), marker=True)
    return fig


def precipitation_map(folder):
    """Two means of PRISM and AORC in the cells of AORC, and how much AORC
    has of the newer one."""
    cells = pd.read_csv(folder / "prism.csv")
    mean = pd.read_csv(folder / "prism_places.csv", index_col="place").loc[
        "basin"]
    # AORC has 120 cells to a degree
    row, col = (np.rint(cells[name] * 120).astype(int)
                for name in ("latitude", "longitude"))
    edges = [np.arange(v.min(), v.max() + 2) / 120 - 1 / 240
             for v in (col, row)]
    amounts = ["prism_1971_2000_mm", "prism_1991_2020_mm", "aorc_mm"]
    limits = (250 * np.floor(cells[amounts].min(axis=None) / 250),
              250 * np.ceil(cells[amounts].max(axis=None) / 250))
    of_newest = 100 * cells["aorc_mm"] / cells["prism_1991_2020_mm"]
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.6), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, wspace=0.02)
    for ax, values, (low, high), colours, title in zip(
            axes, [*(cells[name] for name in amounts), of_newest],
            [limits] * 3 + [(40, 160)], [WET] * 3 + [LESS],
            (f"a   PRISM, 1971 to 2000\n     {mean[amounts[0]]:,.0f} mm",
             f"b   PRISM, 1991 to 2020\n     {mean[amounts[1]]:,.0f} mm",
             f"c   AORC, 1992 to 2013\n     {mean[amounts[2]]:,.0f} mm",
             "d   AORC, % of map b\n"
             f"     {mean['aorc_of_1991_2020_pct']:.0f}% in the mean")):
        table = np.full((len(edges[1]) - 1, len(edges[0]) - 1), np.nan)
        table[row - row.min(), col - col.min()] = values
        drawn = ax.pcolormesh(*edges, table, cmap=colours, vmin=low,
                              vmax=high)
        for name, (lat, lon, side, away) in STATIONS.items():
            ax.plot(lon, lat, "^", ms=4.5, mfc="white", mec=INK, mew=0.9)
            if ax is axes[0]:
                ax.annotate(name, (lon, lat), xytext=away, ha=side,
                            va="center", textcoords="offset points",
                            fontsize=7, color=INK, path_effects=[
                                withStroke(linewidth=2, foreground="white")])
        ax.set_title(title)
        ax.set_aspect(1 / np.cos(np.radians(48)))
        ax.set_xlim(edges[0][0] - 0.01, STATIONS["Pope Ridge"][1] + 0.015)
        ax.set_ylim(edges[1][0] - 0.02, STATIONS["Lyman Lake"][0] + 0.015)
        ax.set_axis_off()
        if ax in axes[2:]:
            wide = ax is axes[2]
            fig.colorbar(
                drawn, ax=axes[:3] if wide else ax, orientation="horizontal",
                pad=0.02, shrink=0.55 if wide else 0.9,
                aspect=30 if wide else 16, format="{x:,.0f}",
                label="mm a year" if wide else "AORC, % of PRISM",
                extend="max" if values.max() > high else "neither")
    wide = 10 / (111.32 * np.cos(np.radians(48)))
    left, low = axes[0].get_xlim()[0] + 0.01, axes[0].get_ylim()[0] + 0.02
    axes[0].plot([left, left + wide], [low, low], color=INK, lw=1.2)
    axes[0].text(left + wide / 2, low + 0.006, "10 km", ha="center",
                 va="bottom", fontsize=7)
    return fig


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    folder = Path(sys.argv[1])
    style()
    data = Days(folder)
    for name, draw, *given in (
            ("daily_flow", daily_flow, data),
            ("daily_flow_c", daily_flow, data, ("C",), ("C",)),
            ("flow_shares", flow_shares, data),
            ("precipitation_map", precipitation_map, folder)):
        fig = draw(*given)
        fig.savefig(folder / f"{name}.png")
        plt.close(fig)
        print(folder / f"{name}.png")


if __name__ == "__main__":
    main()
