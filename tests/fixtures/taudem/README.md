# A table of TauDEM's DropAnalysis

`camp_branch.txt`: what `dropanalysis` of TauDEM 5.3.8 wrote for Camp Branch,
as it came out. It had the flow directions and the filled elevation of the
standard case that casewright makes of `../camp_branch`, with cells of
28.158 m and pyflwdir, and tried 60 areas from 5 to 300 cells. The columns: the
area in cells, the drainage density in 1/m, the streams of order 1 and of
higher orders, the mean drop of both and its standard deviation in m, and t.

`tests/test_constant_drop.py` holds the numbers of the package against it.
`scripts/acceptance/t27_constant_drop.py` makes it again, and compares many
more cases (`docs/audit/constant_drop_2026_12_31.md`).

TauDEM is Copyright David Tarboton and others, GPL-3. It was run here as a
program. None of its code is in this repository.
