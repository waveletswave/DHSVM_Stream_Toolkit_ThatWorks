# Check reports of three cases

What `casewright report` writes, for someone who has not seen how the case was
made. Each report is one file with its maps and charts inside. GitHub shows
the source of such a file and not the page: open the file there, take
"Download raw file", and open the copy in a browser. It needs no network, and
it prints on A4 and Letter.

| file | case |
|---|---|
| `camp_branch_aorc.html` | Camp Branch in North Carolina, 3.4 km2, from October 2016 to September 2017, for DHSVM and EF5. The weather is AORC's. Neither flow is compared with another run or a gauge |
| `chiwawa.html` | The Chiwawa in Washington, 446 km2, from October 1970 to September 1971, for DHSVM, with the weather, the soil depth and the numbers of PNNL's example. Its flow stands beside that of PNNL's own input, without the old snow of its first state and with it |
| `chiwawa_gauge.html` | The Chiwawa from October 2012 to September 2013, for DHSVM, as the example of `casewright init` makes it: the weather of AORC and the default values of soil and vegetation. The basin and its elevation are those of PNNL's example. Its flow stands beside a measured one, that of the gauge USGS 12456500 |

All three show the second run of the case, which starts from the states at the
end of the first, with the network of pyflwdir. casewright calibrated nothing
for them. A small difference in `chiwawa.html` says that two runs of DHSVM
agree, and not that one of them is right.

In `chiwawa_gauge.html` nothing on the first page is out of order, and yet its
flow is 47% below the measured one. A report checks how a case was made, and a
gauge has no limit there unless the user gives one. In the mean of 22 years the
flow of such a case is a third too low: the weather has too little precipitation
in this basin, and the default trees use much water
(`docs/audit/chiwawa_gauge_2026_12_30.md`). This report was made and checked by
a script of its own, the other two by the one that is named below:

    python scripts/acceptance/t23_report.py --browser CHROMIUM \
        --reports docs/reports

The first page of `chiwawa.html` has a check that is not passed. PNNL's example
gets its weather three hours late, and this case does the same on purpose, so
that the flows of the two can be compared. Two are not done. The basin touches
the edge of PNNL's elevation map with 22 of its cells, and nobody knows from
that map what lies beyond. And 0.405 km2, the area of PNNL's example at which
channels begin, just fails the constant drop test; the report suggests 0.5 km2.
The USGS has mapped more streams in this basin than even 0.405 km2 gives, so
the area stays as it is (`docs/audit/constant_drop_2026_12_31.md`). Both stand
on the first page of `chiwawa_gauge.html` too.

The reports were made by

    python scripts/acceptance/t19_report.py EF5 WORK --browser CHROMIUM \
        --reports docs/reports

and the same script checks them: `docs/audit/check_report_2026_12_29.md`. Part
10 of each report has the lines that make that case alone, from a clone of this
repository on. They need no file that is not public. Whoever renews the reports
has to push the commit first: a page says of one that git did not get from here
that it is not known to be here.

**Data.** The maps and tables of `chiwawa.html` are made from PNNL's Chiwawa
example, `TestCase/Chiwawa` of DHSVM-PNNL at `e6f333d`, Copyright Battelle
Memorial Institute 2020, BSD 2-clause (`LICENSES/DHSVM-PNNL.txt`), and so are
the basin and the elevation of `chiwawa_gauge.html`. PNNL added that licence to
its repository on 2026-12-19, at `d9a7d10`, so `e6f333d` itself has no file with
it. The rest of `chiwawa_gauge.html` comes from SOLUS100, Annual NLCD, AORC and
the USGS, and `camp_branch_aorc.html` from the elevation of USGS 3DEP,
SOLUS100, Annual NLCD and AORC. Part 8 of each report has the version, the
address, the terms and the checksum of each data set.
