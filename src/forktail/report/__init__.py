"""The report of a case: one page on what a case holds and whether it is in
order, for somebody who has not seen how it was made.

It reads what the models read and what they wrote, not what the build meant to
write. It adds no check of its own to a finished input: it repeats those of
the build and of wader, and looks at whether the runs are whole.

look.py         everything that the report looks at, gathered
runs.py         what the models left in their folders
wader.py        what wader said of the input of DHSVM
flow.py         how one flow differs from another
checks.py       what of it is in order: passed, not passed or not done
whole.py        the page: its first part, and the others in their order
land.py         parts 2 to 4: the basin, the channels, soil, vegetation and
                weather
outcome.py      parts 5 to 7: wader, the runs and the flow
origin.py       parts 8 to 11: sources, parameters, how to make it again, and
                what it does not show
figures.py      its maps, as PNG, and its charts, as SVG
page.py         HTML: tables, numbers and texts, without paths of a computer
"""
