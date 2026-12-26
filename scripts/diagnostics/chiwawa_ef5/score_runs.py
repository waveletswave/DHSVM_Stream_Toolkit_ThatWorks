# =====================================================================
# score_runs.py  -  streamflow of the networks against PNNL's network
#
# Compares Streamflow.Only of every variant with the ref run at the basin
# outlet, cell (418, 262), and at the three interior points: difference
# in flow volume for the year, for November to March, and for each month,
# and the NSE of the 3-hourly flow of the year. For a network with more
# than one outlet the sum of its outlets is scored too, because the sum
# hides a misplaced outlet.
#
# The first five days are left out: the variants start with another water
# volume in the channels (Channel.State) than the reference.
#
# Output: $CHI_WORK/results/{flow_bias,flow_bias_monthly}.csv
#
# Run:  python score_runs.py [--check]
#       --check compares the result with docs/audit/chiwawa_ef5_2026_12_25/
# =====================================================================
import argparse
import csv

import numpy as np

from common import INPUTS, RECORD, RESULTS, WORK, map_cells, records, streamflow

VARIANTS = {"asis": "asis", "outlet": "outlet", "cut": "outlet", "pyflwdir": "pyflwdir"}
POINTS = ("p250", "p110", "p30")
OUTLET_CELL = (418, 262)        # last cell of PNNL's outlet reach (494)
REF_OUTLET = "Chiwawa"          # its SAVE name in PNNL's stream.network.dat
SKIP = 40                       # five days of 3-hour steps
WINTER = ("11", "12", "01", "02", "03")
TOLERANCE = 0.15                # percentage points, for --check


def outlets(tag, folder):
    """SAVE names of the outlets, and the one at PNNL's outlet cell."""
    cells = map_cells(WORK / folder / "DHSVM_input_streams" / "stream.map.dat")
    names, here = [], None
    for line, f in records(INPUTS / f"{tag}.network.dat"):
        if f[5] == "0" and "SAVE" in line:
            name = line.split('"')[1]
            names.append(name)
            if OUTLET_CELL in cells[int(f[0])]:
                here = name
    if here is None:
        raise SystemExit(f"{tag}: no outlet segment holds cell {OUTLET_CELL}")
    return names, here


def bias(ref, own, select):
    """Difference in flow volume over the selected steps, in percent."""
    return 100 * float(own[select].sum() / ref[select].sum() - 1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    stamps, ref = streamflow("ref")
    used = np.arange(len(stamps)) >= SKIP
    winter = used & np.array([s[:2] in WINTER for s in stamps])
    month = np.array([f"{s[6:10]}-{s[:2]}" for s in stamps])
    months = [m for m in sorted(set(month[used])) if (used & (month == m)).sum() > 50]

    lines, monthly = [], []
    for tag, folder in VARIANTS.items():
        own_stamps, own = streamflow(tag)
        if own_stamps != stamps:
            raise SystemExit(f"{tag} and ref have different time steps")
        names, here = outlets(tag, folder)
        series = {"outlet": (ref[REF_OUTLET], own[here])}
        if len(names) > 1:
            series["all outlets"] = (ref[REF_OUTLET], sum(own[n] for n in names))
        series.update({p: (ref[p], own[p]) for p in POINTS})
        for point, (a, b) in series.items():
            nse = 1 - ((b - a)[used] ** 2).sum() / ((a[used] - a[used].mean()) ** 2).sum()
            each = {m: bias(a, b, used & (month == m)) for m in months}
            low, high = min(each, key=each.get), max(each, key=each.get)
            lines.append(dict(
                variant=tag, point=point, nse=f"{nse:.3f}", year_pct=f"{bias(a, b, used):.2f}",
                nov_mar_pct=f"{bias(a, b, winter):.2f}", lowest_month=low,
                lowest_month_pct=f"{each[low]:.1f}", highest_month=high,
                highest_month_pct=f"{each[high]:.1f}"))
            monthly.append(dict(variant=tag, point=point,
                                **{m: f"{v:.1f}" for m, v in each.items()}))
    for name, table in (("flow_bias", lines), ("flow_bias_monthly", monthly)):
        with open(RESULTS / f"{name}.csv", "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)

    whole, cold = ref[REF_OUTLET][used], ref[REF_OUTLET][winter]
    print(f"reference mean flow at the outlet {whole.mean() / 10800:.2f} m3/s; November to March "
          f"carries {100 * cold.sum() / whole.sum():.1f}% of the year's volume")
    form = "{:<9}{:<13}{:>7}{:>9}{:>11}   {}"
    print(form.format("variant", "point", "NSE", "year %", "Nov-Mar %", "lowest and highest month"))
    for r in lines:
        span = (f"{r['lowest_month_pct']} ({r['lowest_month']}), "
                f"{r['highest_month_pct']} ({r['highest_month']})")
        print(form.format(r["variant"], r["point"], r["nse"], r["year_pct"], r["nov_mar_pct"],
                          span))
    if args.check:
        check(lines)


def check(lines):
    """Stop if a yearly or winter difference is not the recorded one."""
    with open(RECORD / "flow_bias.csv") as f:
        record = {(r["variant"], r["point"]): r for r in csv.DictReader(f)}
    if set(record) != {(r["variant"], r["point"]) for r in lines}:
        raise SystemExit("the table and the record have different rows")
    off = 0
    for r in lines:
        for column in ("year_pct", "nov_mar_pct"):
            was = record[r["variant"], r["point"]][column]
            if abs(float(was) - float(r[column])) > TOLERANCE:
                off += 1
                print(f"{r['variant']} {r['point']} {column}: record {was}, now {r[column]}")
    if off:
        raise SystemExit(f"{off} values differ from the record")
    print(f"all {len(lines)} rows match the record within {TOLERANCE} percentage points")


if __name__ == "__main__":
    main()
