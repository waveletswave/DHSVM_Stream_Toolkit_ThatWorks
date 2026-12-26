# The networks of M1 checked again with wader's new rules, 2026-12-26

wader `ecd5ca3` (14 rules), DHSVM-PNNL `e6f333d`, pyflwdir 0.6.0, GRASS 8.3.2.

Two points of M1 waited for wader. T08 was accepted with this package's own
outlet check, to be checked again when wader had the outlet rule of T05. And
`DHSVM-NET-010` warned on small headwater reaches of three of the four
networks of T09. wader's main now holds `DHSVM-MAP-002` (T04: a class of the
table in every cell), the outlet rule in `DHSVM-NET-006` (T05),
`DHSVM-NET-012` (the channel is smaller than its cell) and a `DHSVM-NET-010`
that judges a bank height by the size of the stream.

## Commands

```bash
export CHI_WORK=~/chiwawa_ef5
bash scripts/diagnostics/chiwawa_ef5/setup.sh --official
bash scripts/diagnostics/chiwawa_ef5/run_all.sh        # networks of the earlier pipeline
python scripts/acceptance/t11_chiwawa_flows.py         # this package's networks, Chiwawa
python scripts/acceptance/t09_camp_branch_flows.py     # Camp Branch; needs the forcing file
wader check dhsvm INPUT --workdir .                    # in every run folder
```

The run folders are `$CHI_WORK/cache/cases/chiwawa-e6f333d/run/<name>/` and
`$CB_WORK/runs/<name>/`. The Python environment of the two acceptance scripts
has this package and wader `ecd5ca3`.

## This package's networks

| basin | engine | cut depth | reaches | errors | warnings | `DHSVM-NET-006` | bank height, m |
|---|---|---|---|---|---|---|---|
| Chiwawa | pyflwdir | 0.95 x soil depth | 506 | 0 | 0 | 1 outlet, 0.0 cells from the lowest place of the basin's edge | 0.18-1.38 |
| Chiwawa | pyflwdir | bank height | 506 | 0 | 0 | the same | 0.18-1.38 |
| Chiwawa | GRASS | 0.95 x soil depth | 353 | 0 | 0 | 1 outlet, 0.0 cells | 0.08-1.38 |
| Chiwawa | GRASS | bank height | 353 | 0 | 0 | the same | 0.08-1.38 |
| Camp Branch | pyflwdir | 0.95 x soil depth | 39 | 0 | 0 | 1 outlet, 0.0 cells | 0.11-0.37 |
| Camp Branch | pyflwdir | bank height | 39 | 0 | 0 | the same | 0.11-0.37 |
| Camp Branch | GRASS | 0.95 x soil depth | 25 | 0 | 0 | 1 outlet, 0.0 cells | 0.12-0.37 |

All 14 rules pass in every line.

- **T08, checked again.** `DHSVM-NET-006` finds one outlet at the lowest place
  of the basin's edge, with both engines, on both basins.
- **T09, "`DHSVM-NET-010` gives no warning".** Met by all four networks now.
  With wader `8f14c04` it was met by Chiwawa with pyflwdir only: 4 reaches of
  the GRASS network there, and 17 and 7 reaches on Camp Branch, had a bank
  height below 0.15 m (`channels_2026_12_26.md`). No channel was changed. The
  rule changed: the smallest bank height that passes is now
  0.15 m x (km / 100)^(1/3), with km the channel length that drains through
  the reach, and a reach that drains less than 10 km of channel is not
  judged. The bounds are wader's own, not limits of DHSVM.
- `DHSVM-NET-012`: the channel covers at most 49.5% of its cell on Chiwawa,
  and 26.0% (pyflwdir) or 24.2% (GRASS) on Camp Branch.
- `DHSVM-MAP-002`: every cell of both grids has class 1 of both tables. The
  Camp Branch script sets class 1 outside the basin, where `bins.py` of the
  earlier pipeline writes 0.

## Networks and maps with known faults

| input | what wader `ecd5ca3` reports |
|---|---|
| earlier pipeline on Chiwawa, as it is (`asis`) | `DHSVM-NET-006`, error: 3 outlets; the one that drains 94.7% of the channel length lies 21.6 cells (1.95 km) from the lowest place of the basin's edge, and the other two drain 5.3%. `DHSVM-NET-010`, warning: the bank heights are the placeholders of PNNL's class template |
| the same, routed before clipping (`outlet`, `cut`, `pyflwdir`) | `DHSVM-NET-006` passes. The warning of `DHSVM-NET-010` stays |
| earlier pipeline on Camp Branch (fixture `CA_28m`, runs `old`, `old_soil`, `old_bank`) | `DHSVM-NET-006`, warning: 2 outlets, the second drains 14.3% of the channel length. `DHSVM-NET-010`, warning: placeholders |
| PNNL's own Chiwawa network | `DHSVM-NET-013`, warning: the outlet is written as -1 |
| Chiwawa with vegetation class 0 outside the basin (`pnnl_veg0`, `toolkit`) | `DHSVM-MAP-002`, error: 72,454 cells |
| Chiwawa with soil class 0 outside the basin (`pnnl_soil0`, `toolkit`) | `DHSVM-MAP-002`, warning: 72,454 cells |

So the rule of T05 finds the early exit of the earlier pipeline on Chiwawa and
passes the repaired networks, and the rule of T04 finds class 0 outside the
basin.

## Tables that did not change

Made again with wader at `ecd5ca3`, these files are byte-identical to the
records: the nine of `chiwawa_ef5_2026_12_25/`, the two of
`chiwawa_flows_2026_12_26/`, and the three of `channels_2026_12_26/` that the
Camp Branch script writes (`flow_bias.csv`, `flow_bias_reaches.csv`,
`networks.csv`).

These are also the two reruns that AGENTS.md asks for at the end of a
milestone: the Camp Branch regression is part of `python -m pytest` (231
passed at `678c0e3`, with GRASS), and the one-year Chiwawa benchmark is the
script of T11.

## What this does not show

wader has no rule yet for the values in the soil and vegetation tables, for
the forcing or for the configuration (T17). The cases here take those from
PNNL and from the earlier pipeline.
