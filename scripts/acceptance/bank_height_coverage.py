"""How many reaches wader's DHSVM-NET-010 judges for a small bank height.

    export CHI_WORK=~/chiwawa_ef5 CB_WORK=~/camp_branch
    python scripts/acceptance/t11_chiwawa_flows.py      # the Chiwawa networks
    python scripts/acceptance/t09_camp_branch_flows.py  # the Camp Branch ones
    python scripts/acceptance/bank_height_coverage.py [--write FILE]

wader `ecd5ca3` warns when the bank height of a reach is below
0.15 m x (km / 100)^(1/3), where km is the channel length that drains through
the reach, the reach itself included. A reach with less than 10 km is not
judged (`src/wader/models/dhsvm/rules/net.py`, `DHSVM-NET-010`). "No warning"
therefore says nothing about a network that is smaller than that.

This script reads the stream files only and needs neither wader nor DHSVM.
For every network it prints the reaches, the channel length, the reaches the
rule judges, how far the judged ones are above the limit, and what the same
limit would give if it were applied to every reach.
"""

import argparse
import csv
import os
import sys
from pathlib import Path

LOWEST_AT_100_KM = 0.15     # m, wader's `min_bank_height_100km_m`
NOT_JUDGED_BELOW = 10.0     # km, wader's `small_stream_km`

CHI = Path(os.environ.get("CHI_WORK", "~/chiwawa_ef5")).expanduser()
CB = Path(os.environ.get("CB_WORK", "~/camp_branch")).expanduser()
NETWORKS = (
    ("Chiwawa", "pyflwdir", CHI / "casewright" / "pyflwdir_soil"),
    ("Chiwawa", "GRASS", CHI / "casewright" / "grass_soil"),
    ("Camp Branch", "pyflwdir", CB / "runs" / "new_soil"),
    ("Camp Branch", "GRASS", CB / "runs" / "grass_soil"),
)


def data_lines(path):
    return [line.split() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def upstream_km(reaches):
    """Channel length through each reach, its own included, in km.

    reaches: id -> (length in m, id of the reach downstream, 0 at an outlet).
    """
    total = {reach: length for reach, (length, _) in reaches.items()}
    waiting = {reach: 0 for reach in reaches}
    for _, down in reaches.values():
        if down:
            waiting[down] += 1
    ready = [reach for reach, count in waiting.items() if count == 0]
    done = 0
    while ready:
        reach = ready.pop()
        done += 1
        down = reaches[reach][1]
        if down:
            total[down] += total[reach]
            waiting[down] -= 1
            if waiting[down] == 0:
                ready.append(down)
    if done != len(reaches):
        raise SystemExit("the network has a cycle")
    return {reach: metres / 1000 for reach, metres in total.items()}


def coverage(folder):
    banks = {int(line[0]): float(line[2])
             for line in data_lines(folder / "stream.class.dat")}
    reaches, bank = {}, {}
    for line in data_lines(folder / "stream.network.dat"):
        reaches[int(line[0])] = (float(line[3]), int(line[5]))
        bank[int(line[0])] = banks[int(line[4])]
    km = upstream_km(reaches)
    margin = {reach: bank[reach]
              - LOWEST_AT_100_KM * (km[reach] / 100) ** (1 / 3)
              for reach in reaches}
    judged = [reach for reach in reaches if km[reach] >= NOT_JUDGED_BELOW]
    return {
        "reaches": len(reaches),
        "channel_km": f"{max(km.values()):.2f}",
        "judged": len(judged),
        "least_margin_judged_m": (f"{min(margin[r] for r in judged):.2f}"
                                  if judged else ""),
        "below_if_all_were_judged": sum(m < 0 for m in margin.values()),
        "least_margin_all_m": f"{min(margin.values()):.2f}",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", type=Path, help="CSV file for the table")
    args = parser.parse_args()
    rows = []
    for basin, engine, folder in NETWORKS:
        if not (folder / "stream.network.dat").is_file():
            sys.exit(f"{folder} has no stream files: run the two scripts "
                     "named at the top of this file first")
        rows.append({"basin": basin, "engine": engine, **coverage(folder)})
    for row in rows:
        print("  ".join(f"{key}={value}" for key, value in row.items()))
    if args.write:
        with open(args.write, "w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]),
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
