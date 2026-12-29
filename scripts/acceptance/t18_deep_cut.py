"""What PNNL's cut depth does to the flow of each reach of Chiwawa (T18).

    python scripts/acceptance/t18_deep_cut.py [--write FOLDER]

with the variables that t18_end_to_end.py needs. That script has to have run
for Chiwawa in the same CHI_WORK: its runs are read here and not made again.

Against PNNL's case without shadows and without the old snow (`no_old_snow`)
some reaches with the same area still have another flow from November to
March. PNNL's network is cut 0.95 x the soil depth deep in most rows of its
map, like every cell in this package, and less deep in the others. So that
case runs once more with 0.95 in every row, and nothing else is changed:
`deep_cut`. It runs twice, the second time from the state at its own end, and
the second pass is compared with `values`, as in t18_end_to_end.py.

The tables:

- `deep_cut_map.csv`: the cut depth in the rows of PNNL's map, as a share of
  the soil depth of the cell.
- `deep_cut_runs.csv`: whether the two runs ended well.
- `deep_cut_reaches.csv`: every reach that has a new one, and the flow of
  that against `no_old_snow` and against `deep_cut`, %.
- `deep_cut.csv`: of the reaches with the same area, how many have a flow that
  differs from that of `no_old_snow` by over 5%, how many of these are within
  5% of `deep_cut`, and how many of the others are not.

Two runs of DHSVM, one after the other, in about seven minutes. No other script
may use CHI_WORK meanwhile. They have to end as well as the other runs without
a limit in t18_end_to_end.py, with a mass error of at most 1 mm, or the exit
status is 1. The comparison has no limit.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import t18_end_to_end as t18  # noqa: E402

CUT = 0.95                  # of the soil depth, the default of this package
FIRST, SECOND = t18.PASSES[:2]


class Chiwawa(t18.Chiwawa):
    at_every_reach = "no_old_snow", "deep_cut"

    def folders(self):
        """The runs of t18_end_to_end.py that are read here."""
        found = {("no_old_snow", SECOND): self.folder_of(
            f"no_old_snow_{SECOND}"), **{
                (f"{engine}_values", number): self.folder
                / f"{engine}_values_{number}" / "out" / "dhsvm"
                for engine in t18.ENGINES for number in (FIRST, SECOND)}}
        for folder in found.values():
            if not (folder / "output" / "Streamflow.Only").exists():
                raise SystemExit(f"{folder} has no run: t18_end_to_end.py "
                                 "chiwawa comes first")
        return found

    def deep_cut(self):
        """`no_old_snow` with the same share of the soil depth in every row of
        the map, and a row that says what the shares were."""
        text, *others = self.present_cases()["no_old_snow"]
        rows = t18.cb.data_lines(self.streams / "stream.map.dat")
        soil = np.array([self.depth[int(row[1]), int(row[0])]
                         for row in rows])
        share = np.array([float(row[4]) for row in rows]) / soil
        like = np.abs(share - CUT) < 0.005
        for row, depth in zip(rows, soil):
            row[4] = f"{CUT * depth:.4f}"
        text = t18.t12.set_entry(text, "ROUTING", "Stream Map File",
                                 t18.written(self.folder / "deep_cut.map.dat",
                                             rows))
        return (text, *others), {
            "rows": len(rows), f"with_{CUT}": int(like.sum()),
            f"with_{CUT}_pct": round(100 * like.mean(), 1),
            "others_least": round(share[~like].min(), 2),
            "others_most": round(share[~like].max(), 2)}


def compared(rows):
    """The table in short, for each engine. A flow is off if it is so in the
    whole period or from November to March."""
    found = []
    for engine, own in pd.DataFrame(rows).groupby("engine", sort=False):
        same = own[own.area_pct.abs() <= t18.AREA]
        now, deep = ((same[[f"{case}_{key}_pct" for key in (
            "all", "nov_mar")]].abs() > t18.FLOW).any(axis=1)
            for case in Chiwawa.at_every_reach)
        found.append({
            "engine": engine, f"area_within_{t18.AREA}_pct": len(same),
            f"flow_over_{t18.FLOW}_pct": int(now.sum()),
            "of_these_within_it_with_the_deep_cut": int((now & ~deep).sum()),
            "others_over_it_with_the_deep_cut": int((deep & ~now).sum())})
    return found


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    basin = Chiwawa()
    folders = basin.folders()
    case, share = basin.deep_cut()
    runs = t18.present_runs(basin, "deep_cut", *case)
    folders["deep_cut", SECOND] = runs[SECOND]
    reaches = pd.DataFrame(t18.reach_rows(basin, folders))
    reaches = reaches[reaches.new_reach != ""].rename(columns={
        f"{key}_pct": f"no_old_snow_{key}_pct" for key in ("all", "nov_mar")})
    tables = {
        "deep_cut_map": [share],
        "deep_cut_runs": [t18.run_row(basin, "deep_cut", number, folder)
                          for number, folder in runs.items()],
        "deep_cut_reaches": reaches[[
            "engine", "reach", "km2", "new_reach", "area_pct", *(
                f"{case}_{key}_pct" for case in basin.at_every_reach
                for key in ("all", "nov_mar"))]],
        "deep_cut": compared(reaches)}

    for name, rows in tables.items():
        table = pd.DataFrame(rows)
        if name == "deep_cut_reaches":  # of eight hundred, those that are off
            off = table[(table.filter(regex="_(all|nov_mar)_pct").abs()
                         > t18.FLOW).any(axis=1)
                        & (table.area_pct.abs() <= t18.AREA)]
            print(f"\n{name}, with the same area and another flow\n"
                  + off.to_string(index=False))
        else:
            print(f"\n{name}\n" + table.to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            table.to_csv(args.write / f"{name}.csv", index=False,
                         lineterminator="\n")
    failed = t18.failures({"second_build": [], "flow_change": [],
                           "runs": tables["deep_cut_runs"]}, [], ())
    print("\n" + ("\n".join(failed) or "both runs ended well"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
