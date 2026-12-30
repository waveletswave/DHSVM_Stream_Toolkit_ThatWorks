"""Print the runoff of every month in mm, from runs of DHSVM.

    python monthly_runoff.py 3.389 output second

The first number is what drains through the outlet, in km2; the build says
it. The others are folders that `casewright build` wrote.
"""

import sys

import pandas as pd


def monthly(area, folder):
    """The runoff of each month in mm, on the clock of DHSVM."""
    flow = pd.read_csv(f"{folder}/dhsvm/output/Streamflow.Only", sep=r"\s+",
                       index_col="DATE")["outlet_1"]
    flow.index = pd.to_datetime(flow.index, format="%m.%d.%Y-%H:%M:%S")
    return flow.resample("MS").sum() / area / 1000      # m3 on km2 to mm


def main(area, *folders):
    table = pd.DataFrame({folder: monthly(float(area), folder)
                          for folder in folders})
    table.index = table.index.strftime("%Y-%m").rename(None)
    table.loc["sum"] = table.sum()
    print(table.round(1).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
