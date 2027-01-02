# The check report (T19), 2026-12-29

DHSVM-PNNL `e6f333d`, EF5 `chrimerss/EF5@ac5b513`, wader `ca3fdf2` with 40
rules for DHSVM, pyflwdir 0.6.0, GRASS 8.3.2, Chromium 159. Scripts in
`scripts/acceptance/`: `t19_report.py`, and `report_again.py`, the second
program. Tables in `check_report_2026_12_29/`. Issue #76; the design is in
PLAN.md 2.12.

`casewright` is the name that Forktail had until January 1, 2027.

`casewright report` writes one page for a case: what it is, what of it is in
order, what is not, and what nobody has looked at, and then ten parts with its
maps, flows, sources and parameters. It was tried on four cases, each with both
routing engines, and each in its second run, from the states at the end of the
first:

| | case | models | its flow stands beside |
|---|---|---|---|
| A | Camp Branch, 3.4 km2, the water year 2017 with the weather of AORC | DHSVM, EF5 | nothing |
| B | Chiwawa, 446 km2, October 1970 to September 1971 with PNNL's weather and values | DHSVM | PNNL's case without the snow of its first state, and that with it |
| C | Camp Branch with the file of a station, as in T18 | DHSVM | the present case |
| D | Arrowwood, likewise | DHSVM | the present case |

The report is as it is after five reviews and three tests with readers who had
seen nothing of the work. What these found stands where it belongs.

The reports of A and B are in `docs/reports/`. The files of C and D are not
public. Their reports went to the owner of the files, and so did what their
first pages say. The tables here have no rain and no flow of them, only by how
many percent the flow differs, as in T18.

## The criteria: all nine are met

(`reports.csv`; pyflwdir / GRASS)

| | limit | A | B | C | D |
|---|---|---|---|---|---|
| 1. size of the file, kB | 2,000 | 145 / 137 | 336 / 313 | 152 / 145 | 144 / 140 |
| 1. scripts, and files that it loads | 0 | 0 | 0 | 0 | 0 |
| 1. bytes that differ in a second call | 0 | 0 | 0 | 0 | 0 |
| 3. cells of the tables that were made again; numbers in them | all | 1,420 / 1,363; 1,412 / 1,341 | 1,445 / 1,376; 1,895 / 1,837 | 1,336 / 1,279; 1,250 / 1,192 | 1,329 / 1,279; 1,235 / 1,194 |
| 3. of these another one | 0 | 0 | 0 | 0 | 0 |
| 4. rows of flow, and numbers in each, as in T18 | all | none | 16 of 16; 5 of 5 | 8 of 8; 8 of 8 | 8 of 8; 8 of 8 |
| 6. constants of DHSVM that the build says are PNNL's, and that are | the same | 13, the same | 14, the same | 12, the same | 12, the same |
| 7. lines that the build printed, and that `build.txt` has | the same | 53, the same | 39 / 42, the same | 29, the same | 29, the same |
| 9. sheets of A4, of Letter | | 24 / 23; 25 | 26; 27 / 26 | 21 / 20; 22 | 21 / 20; 22 |
| 9. what is wider or higher than a page, or cut | none | none | none | none | none |

2\. Each of the eight has the eleven parts. What is not there is named. For A
that is a flow to compare with, not done; for the others it is EF5, which does
not apply, because these cases are not made for it.

4\. All 32 rows of flow are those of T18's record, `flow_change.csv`, number by
number as printed there, 208 in all (`flows.csv`).

5\. Thirty-five mistakes were made on purpose, the ten kinds of the issue among
them. The first page tells 34 of them by the word of a check. One check stays
passed, and the number beside it tells the mistake (below).

8\. A reader who had seen neither the work nor the answers could answer 14 of
the 18 questions in full, and 4 in part. What those lacked was put into the
report, and another such reader was asked the four. All four answers are right,
and by the third review that is enough. For the last one, how to make the case
again, they looked for some things that were not there. These were put in, and
a third such reader was asked that one alone. They found the answer, both ways
and in the right order. So for each of the 18 questions there is a reader who
answered it from nothing but the report. This last one named five details that
they could not find. They are in the report now. By the letter of issue #76 the
question would be asked again for these. Instead of that, the lines that the
page gives were typed as they stand (next section).

## The readers

The questions were set in issue #76, before the report was written. The first
reader was the reviewer of the pull request. They found all 18 answers, but had
read them in this record before, so that was no test. The second had seen
neither the work nor the answers: a new conversation with Claude that got the
file `chiwawa.html`, as it was at `9248150`, and the questions, and nothing
else. It answered 14 questions in full and wrote down 25 places that are hard
to understand, easy to misread, or do not agree.

| what could be answered in part | what was missing | what the page said then |
|---|---|---|
| 5. Which DEM is it, and may it be used and passed on? | which elevation product it is; what the name of the license allows | part 8: PNNL does not say which product. The license lets the file be used and passed on, also changed, as long as its notice goes with it |
| 7. For which year does the vegetation hold? | the year; "it stands for 1970-10-01" sounded like one | part 4: nobody said for which year the class holds, so the case takes it for that of 1970-10-01, where the period starts |
| 16. Which constants of DHSVM are taken from another basin? | where the two come from that PNNL's example does not have | part 9: the basin lies on the map of that example, so none is from another basin. For those two DHSVM has a number of its own, and the table shows it |
| 18. How would you make it again? | the files, the way they were converted, the version of DHSVM | part 8 names the files with their place in PNNL's example, the scripts that converted them, and the checksums, those of the flows to compare with too. Part 10 has the programs with their addresses and versions |

Three places on the first page gave a wrong idea:

- *The largest difference is 0.25%.* That is between two runs of DHSVM with
  nearly the same input, and says nothing about the river. The page said that
  no flow was measured, but not that the other flow is DHSVM's too. Above the
  checks a table now has each comparison: beside what, whether that was
  measured, and the largest difference of a volume and of a month.
- *The other comparison was not there.* With the snow of PNNL's first state the
  flow of August is up to 37% away, at reach 458. That comparison has no limit,
  so it has no check. It is in the same table now.
- *wader found nothing.* It has 1 error and 8 warnings, all of them known, and
  the three rows of it were passed. They count the known ones now and name
  their rules.

Of the other 22 places 20 are changed. Two are not. The words "not done" stand
beside a basin that touches the edge of its elevation map, though somebody has
looked. Issue #76 has these words, and they are for what somebody still has to
judge; the row says now on which sides the map ends and that somebody has to.
And part 5 has 1,156 to 2,360 mm of precipitation in a year where part 4 has
1,155.0 to 2,358.1 mm. Part 5 has wader's own words, and a year of wader's has
365.25 days.

One of the 25 was a question about the numbers. The water in the basin at the
start is 332.2 mm in part 6 and 335.7 mm as the sum of what wader says in part
5. Both are right, and the page has the reason now (below).

**The third reader**, again a new conversation with Claude, got the page as it
was at `7b7555c` and these four questions. They answered 5, 7 and 16 in full.
What they could not find for 5 and 7, the elevation product and the year of the
vegetation, nobody has stated, and they found that the page says so. For 18
they had the right order: the run that starts cold, and then `build`, wader,
DHSVM and `report`. They had to look for it. That first run stood behind the
commands, so whoever types what the page says would have had no state to begin
with. And they did not find how the files in `given/` were made, the commits
of casewright and wader, and how the programs are installed. They also wrote
down eight places that are hard to understand. All of it is changed:

| what the third reader found | what the page says since |
|---|---|
| the run that comes first stands behind the commands | it stands before them. It has commands of its own, and its configuration is told as the changes to the one that is printed |
| it is in `../first`, and nobody says from where | seen from the folder of `case.yaml` |
| no commit of casewright and of wader | the manifest of a case keeps the commit of the code that made it, and part 10 names it. wader's answer does not have wader's; the page says at which commit its 40 rules have these numbers |
| nothing on how the files were made that the configuration names | only the user knows. The configuration has a key for it now, `report.preparation`, and part 10 prints it, or says that it is not there |
| nothing on how the programs are installed, and which DHSVM ran | each of the repositories says the first in its README, and part 10 says so. The second it cannot say, for DHSVM writes its version into none of its files |
| the configuration is printed in two pieces, and the second is easy to miss | in one |
| the case takes the vegetation "for that of 1970-10-01", which reads like its year | the case has the first day of the period in the place of a date, and that says nothing of its age |
| `Dry1`, and "the user's, from PNNL's" | "overstory of 2.5 m over 15% of a cell, understory of 0.5 m"; "the user took them from" and the source |
| the build warns that 14 constants are those of PNNL's example, as if that were another basin | the build says whether the basin lies on the map of that example |
| part 2 does not say where the terms of the elevation map are, and part 4 not that part 8 knows more of the weather | both name part 8 |

**The fourth reader**, once more a new conversation with Claude, got the page
as it was at `d20b187` and question 18 alone. They read the page and ran
nothing. They found both ways to make the case again: with one script, or by
hand, first the run that starts cold in `../first`, and then `build`, wader,
DHSVM and `report`. They named five things that they could not find and eight
places that are hard to understand. Each was looked up in the page and in the
code, and all of them are right:

| what the fourth reader found | what the page says now |
|---|---|
| one script makes all of it, but that stands behind all commands, and how to start it stands only in its own first lines | part 10 begins with it, and the lines to type are there: the clone and its commit, `setup.sh`, the installation of casewright and wader, and the script |
| do its 10 minutes have the downloads and the building of DHSVM in them? | 3 minutes for these, and about 10 minutes for the script |
| the commands begin before anybody says that the files in `given/` have to be there | that stands before them |
| does `../first` need `given/` too? | yes, as a copy or a link |
| `models.dhsvm.start: cold`: do the two lines below `start` stay? | it is one line there, in the place of `folder` and `stamp` |
| the page says that a new build can have another name for its folder, but the commands and the configuration have the old one | it does not say so any more: the old folder has to be moved away |
| when is a case that was made again the same one? | when the checksums in part 10 are the same, those of all input and of the output of the models. Where another version of a program makes another map, the numbers of parts 6 and 7 say how far the two are apart |
| parts 2, 4 and 8 name `t18_end_to_end.py`, and part 10 `t19_report.py`: which one has to be started? | the second. It calls the first |
| part 5 has `./dhsvm/output`, part 10 `out/dhsvm` | a path is told as it is seen from the folder of the configuration, `./out/dhsvm/output` |
| how are the programs installed? | the lines at the start of part 10 do it for this case. What holds for every case is in the README of each repository, and the page says so |
| which DHSVM ran, and which commit of wader was asked? | neither leaves that in a file, so the report cannot find it out. For this case the user says it: `e6f333d` and `ca3fdf2` |

The words on how a case is made are the user's own, `report.preparation`. They
can have several paragraphs now, and lines to be copied. The page of A had one
more trap, which none of the readers saw, for they had that of B: its
configuration keeps the downloads four folders above its own. The page says
now where they go, and that any other folder does as well.

What a reader is told to type was typed too. The acceptance does it for A
(`by_its_report.csv`). It has the page and what the configuration on it names,
the files in `given/` and the downloads in the cache, and nothing else. It
writes the two configurations into empty folders and does what part 10 says,
for DHSVM, EF5 and wader. All 35,114 files that the models read in the two runs
come out as they were, byte for byte. So do the 38 that they wrote, but for the
seconds that EF5 took, and all 325 lines of the report, but for the times of
the build and of the output. The lines that start the script were typed for
both cases, each in an empty home folder (see the last run).

## A run before that was moved since

All of that was one way to lay out a case: the run before in `../first`, and
its output with the name that its configuration has. The fourth review tried
others. A build writes into no folder that is there, so whoever runs a case
twice in one folder has to give the first output another name. Part 10 did not
speak of it. Its commands left the old name, and the second build ended with
`no such folder`. In a chain of three runs the page of the last one told the
second, and did not say that this one begins with a state too.

The page says both now. It has the names in both configurations, and from these
it follows in which folder the run before has to be made and which name its
output needs at the end. Where they do not say it, somebody has to write the
place of the state into the configuration, and the page says so. The acceptance
makes a day of Chiwawa in seven such ways, types what each page says in empty
folders, and compares every file and every line (`by_its_report.csv`):

| the run before | what the page says of it |
|---|---|
| its output got another name | its commands end with `mv out warm` |
| its output got another name, in another folder | the same with `mv out spinup`, and that its configuration belongs into `../first` |
| its output went to another folder | the same with `mv out warm`, and that its configuration belongs into `..` |
| its folder has a name with a space | the same with `mv 'my runs/first' 'my runs/warm'`; the names in the other commands have quotes too |
| both outputs go to `../runs`, beside the folder of the configuration | the commands with `../runs/first` and `../runs/second`. From there the file for wader's answer lies in the folder of the configuration, whose name the page leaves out, so the command says `"$OLDPWD"/wader.json` |
| the configuration has the whole path of the state | no such path is printed. The commands leave the state in `out/dhsvm/output`, and its place has to be written into the configuration, as `models.dhsvm.start.folder` |
| it begins with a state too | that this state was in `../zero/out/dhsvm/output`, and that the page does not tell how to make it. It was given here |

In each of the seven the 52 files that DHSVM read, the 20 that it wrote and the
395 to 397 lines of the report came out as they were.

The seventh came with the fifth review. That one put together eight names of
the output with twenty places of the state, and did each time what the page
says. In 100 of these 160 ways the page gives the place, and all are right. In
the other 60 it says that the place has to be written into the configuration.
The review had three suggestions, and the page has them now:

- Whoever makes the case a second time in the same place has a folder `warm`
  there from the first time. `mv out warm` puts the new output into it without
  a word, and the case starts from the old state. The page says to move that
  folder away as well.
- The commands and the table of the checksums had the name that the output has
  now. If somebody changed it after the run, they did not fit the configuration
  below them, which is what the build follows. Now they follow it too. A shell
  typed them for 80 ways to name the output and the file for wader's answer, in
  a folder with another name and with stand-ins for the programs. Each file
  came to where the configuration says (by hand).
- What has to lie in the folder of the run before was told without the files
  whose names begin with `../`. They are on that list now, and the page says
  that these names count from there.

The second look at #86 made sixteen such ways with DHSVM itself, and three of
them stopped. There the file for wader's answer has a folder of its own, as
`asked/it.json`, and nobody made that folder. The commands do it now, with a
line `mkdir -p asked` behind the build.

Another name of that file went wrong too. The page has `~` in the place of a
user's name. For a user `anna` the file `anna/it.json` is `~/it.json` in the
configuration that the page prints, and the commands wrote to
`'../../~/it.json'`, where nobody looks for it. They follow the printed name
now. In the tests a shell types the commands for 22 ways to name the output and
that file, with stand-ins for the programs. Five ways were typed with the
programs themselves, for ten days of Camp Branch with both models, each in a
new folder. The input and what the models wrote came out as they were, and so
did the report but for its times (by hand).

**Which code made a case.** The third reader had asked for the commit. The
fourth review installed the package in seven ways and found two in which the
answer was not right. A file that somebody changed after `pip install` was not
told, and is now, for pip keeps a checksum of each file. And a commit of
somebody's own or of a fork stood behind the address of this repository, where
nobody can find it. So `manifest.json` now has `casewright_commit.public`: a
branch or a version that git fetched from this repository has the commit, or
pip took it from here. Of any other commit the page says that it is not known
to be in this repository. The page also said that the 40 rules in wader's
answer "are those" of `ca3fdf2`. The report compares their numbers and nothing
else, and says so now.

## What the page has of a path

Of a path from the root of a disk the page has the last part, `…/dem.tif`. Of
an output that does not lie in the folder of the configuration it has what is
below it as well, `…/out/dhsvm/INPUT`, because that says which file it is. The
change after the fourth reader's test (`31748e5`) did this by leaving all that
stands behind an ellipsis as it was. The fifth review found that the page then
had the names of folders and of users:

| the configuration names | a text says | the page had | and has now |
|---|---|---|---|
| `/data/dem.tif` | `/data/clients/acme/dem.tif` | `…/clients/acme/dem.tif` | `…/dem.tif` |
| `/home/readme.txt` | `/home/bob/x/y.tif` | `…/bob/x/y.tif` | `…/y.tif` |
| | `数据来自…/home/alice/secret/dem_raw.tif` | the same | `数据来自……/dem_raw.tif` |

None of the reports of the four cases has an ellipsis, so none had such a name.
What the page itself cuts has two letters of its own now while a text is
cleaned, one for the folders above the output and one for a folder that is
known. Only behind the first of them the path stays. An ellipsis in a text is a
letter like any other.

Chinese showed another gap, which was there before too. A sentence has no space
before a path, as in `数据来自/home/alice/secret/dem_raw.tif`, and to Python a
Chinese letter is one of a word. So this was no path, and the page had all of
it. It is one now where it names a person or a machine: `/home`, `/Users`,
`/media`, `C:\`, `\\server`, `~anna`, `sftp://`. Any other path right behind
such a letter stays as it is, for in `数据/x/dem.tif` nothing tells whether it
begins with the `/` or with the folder `数据` (PLAN.md, section 7).

To see whether the page now has anything that it left out before that change,
60,000 texts were put together at random, each with the name of a folder that
nobody should see, and around it known folders, ellipses, addresses, English
and Chinese words. The code before the change (`2e37702`) and this one cleaned
them, and then 60,000 others. No text has the name now that did not have it
before, and 473 and 472 have lost it (by hand).

The second look at #86 still found texts of which the page had more folders
than before that pull request, or less than a reader needs. They are the first
three rows here. The other five came up while these were mended, and are older
than #86:

| the configuration names | a text says | the page had | and has now |
|---|---|---|---|
| `/lab/O'Brien/home/dem.tif` | the same | `…/O'Brien/home/dem.tif` | `…/dem.tif` |
| `/data/home/dem.tif` | the same | `~` | `…/dem.tif` |
| | `数据放在/home/alice，已裁剪` | `数据放在~` | `数据放在~，已裁剪` |
| | `/mnt/disk/home/alice` | `…/alice` | `~` |
| | `D:\Backup\Users\alice` | `…/alice` | `~` |
| | `-I/home/alice/x/include` | the same as in the text | `-I…/include` |
| | `copied /srv/raw/dem to /home/alice/dem` | `copied …/dem` | `copied …/dem to …/dem` |
| `/data/soil.tif` | `https://www.mrlc.gov/data/x` | `https://www.mrlc.gov…/x` | the same as in the text |

What lies in a folder `home` has the name of a person, so #86 took nothing
there for known. But a file of the configuration can lie there too, as on the
disk of a NAS that is called `home`. The page now asks the disk whether it is a
file. What is none, or is not there any more, stays `~`. A mark such as `，`
ends the name of a person now if no more of the path comes behind it, and that
of a known folder in any case. A person whose own name has such a mark pays for
it: at the end of a path `/home/甲，乙` is `~，乙` now, and was `~`. A known folder
is not taken any more for a part of another name or of an address, a path can
begin right behind an option, and no name of a folder goes on over the
beginning of another path.

Again texts were put together at random. In 812,860 of them each folder and
each person had a name of its own, and many names were like those above. In
122,225 the page had such a name with the code of #86 that it does not have
now. In 717 it is the other way round, because these were cut by chance before:
387 times the path stands right behind a Chinese letter, 322 times it has a
name that no rule knows, such as `O'Brien`, and eight times a part of it looks
like a known folder. All three are in section 7 of PLAN.md. In another 214,420
texts each word around the paths had a name of its own. In 21,689 of these a
word is there now that was lost with the code of #86. In 3,721 one is lost:
right behind the folder of a person, where nothing tells its name from the next
word, or between two paths of a Chinese sentence (by hand).

The review of #89 found that the last row of this table went too far. A known
folder was not taken out any more behind a letter, a digit or one of `_~.-`,
because it can be a part of another name there. But a list begins with `-` or
`1.`, and where somebody had left out the space behind it, the page had the
whole path with the name of the person. #86 did not have it. The last two rows
here are about two paths in one Chinese sentence, and are older than #86:

| the configuration names | a text says | the page had | and has now |
|---|---|---|---|
| `/home/alice/gis/soil.tif` | `-/home/alice/gis/soil.tif` | the same as in the text | `-…/soil.tif` |
| | `1./home/alice/gis/soil.tif` | the same as in the text | `1.…/soil.tif` |
| `/data/clients/acme/dem.tif` | `DEM-/data/clients/acme/dem.tif` | the same as in the text | `DEM-…/dem.tif` |
| `/home/alice/gis/soil.tif` | `from/home/alice/gis/soil.tif` | the same as in the text | `from…/soil.tif` |
| | `-/home/bob/x/y.tif` | the same as in the text | `-…/y.tif` |
| | `高程：/srv/x/dem.tif；土壤：/lab/y/soil.tif` | `高程：…/soil.tif` | `高程：…/dem.tif；土壤：…/soil.tif` |
| `/data/x/dem.tif` | `降水来自/data/x/p.nc，单位 m/s` | `降水来自…/s` | `降水来自…/p.nc，单位 m/s` |

A path can begin behind the mark of a list, behind an underscore and behind
three dots now, as it can behind an option. A known folder is taken out behind
any hyphen, and that of a person out of any name in front of it, but for an
address of the web. `given/data/dem.tif`, `../data/dem.tif` and
`https://www.mrlc.gov/data/x` stay as they are. The name of a folder can have a
mark such as `；` in it, but it ends there if another path comes behind it.

266,950 sentences were put together at random, each path right behind one of 24
marks or words, with a space or without. In 33,578 of them one path stands
behind a hyphen, a number with a dot or an ellipsis. In 14,899 of these the
page had a name before this change that it did not have with the code of #86,
and now in none. A path behind a word without a space, as in `from/data/x/a.tif`
or `图1/data/x/a.tif`, still has all its folders there if none is that of a
person, for it looks like one that begins with the folder `from` (by hand).

The page has two things more since then. A name that begins with `-` gets `./`
in the commands, because `mkdir -p -asked` is an error in a shell. And where a
command has an ellipsis, for the output or the file of wader's answer lies
elsewhere, the sentence before it says to take a folder of one's own there.

## What was changed in the specification

**The mass error.** Issue #76 allows DHSVM's mass error 0.1% of the
precipitation. The code allows 0.1% **or 0.5 mm, whichever is more**. The first
case of ten days that was made for the mistakes showed why: the error is
DHSVM's rounding (`end_to_end_2026_12_28.md`), it is there without rain too,
and then a share says nothing. So eight short runs were made on each of two
basins, over the days with the least and with the most precipitation
(`short_runs.csv`):

| | days | start | precipitation, mm | error, mm | share, % | without the rounding, mm |
|---|---|---|---|---|---|---|
| Camp Branch, the least | 1 | cold | 0.000 | -0.029 |  | 0.000 |
| Camp Branch, the least | 10 | cold | 0.000 | -0.025 |  | 0.000 |
| Camp Branch, the least | 10 | a state | 0.000 | +0.001 |  | 0.001 |
| Camp Branch, the least | 30 | cold | 0.167 | -0.026 | 15.569 | 0.001 |
| Camp Branch, the least | 30 | a state | 0.167 | +0.003 | 1.796 | 0.000 |
| Camp Branch, the most | 1 | cold | 3.705 | -0.019 | 0.513 | 0.000 |
| Camp Branch, the most | 10 | cold | 117.585 | -0.029 | 0.025 | 0.000 |
| Camp Branch, the most | 10 | a state | 117.585 | -0.001 | 0.001 | 0.000 |
| Chiwawa, the least | 1 | cold | 0.000 | +0.009 |  | 0.000 |
| Chiwawa, the least | 10 | cold | 0.000 | +0.257 |  | 0.000 |
| Chiwawa, the least | 10 | a state | 0.000 | +0.124 |  | 0.000 |
| Chiwawa, the least | 30 | cold | 1.486 | +0.185 | 12.450 | 0.000 |
| Chiwawa, the least | 30 | a state | 1.486 | +0.096 | 6.460 | 0.000 |
| Chiwawa, the most | 1 | cold | 10.497 | +0.023 | 0.219 | 0.001 |
| Chiwawa, the most | 10 | cold | 156.235 | +0.107 | 0.068 | 0.000 |
| Chiwawa, the most | 10 | a state | 156.235 | +0.017 | 0.011 | 0.000 |

The largest error is 0.26 mm. With the share alone, 12 of the 16 would be
called not passed, and nothing is wrong with them. They pass only because of
the 0.5 mm, and their pages say so. A run in which water is lost by a mistake
is far beyond both: a tenth of the rain of ten wet days is 4.7 mm. The 43 runs
of T18 have at most 0.44 mm in one to three years, so none of the runs on
record is above 0.5 mm. At first the code allowed 1 mm. The review found that
too much for a short run, and it was.

Later a month on 21,675 cells had 0.985 mm, and was not passed. That is
rounding too, and it grows with the number of cells. Since 2026-12-31 the
report takes the rounding of DHSVM's two sums of the water in the basin and of
its sum of the precipitation out before it judges. The limit is the same. The
last column of the table has what is left then, 0.001 mm at most. Two of the
sixteen runs still need the 0.5 mm, because next to nothing falls in them
(`mass_error_2026_12_31.md`).

**A fourth word.** Criterion 2 calls what cannot be there, such as EF5 in B,
not done. The page says now that it *does not apply*. "Not done" stays for what
somebody could still do.

**The input beside the build.** The issue wants no check of its own for the
finished input, and none judges a number of it. But the review changed the
input of DHSVM by hand after the build, and the first page stayed in order
while the parameters that it printed were not those of the run. So the build
writes the checksum of every file that it gives to a model into `build.sha256`,
and the report compares them. It also compares the time of the run with that of
the configuration, and what DHSVM got as precipitation with what the case has,
spread over the cells as DHSVM does it: a station lies on the middle of its
cell, and its weight has one byte. In a year or more the two differ by 0.0012%
at most, and in 1 to 30 days by less than 0.001 mm, for DHSVM adds up in
numbers of 4 bytes. 0.1% or 0.05 mm are allowed, whichever is more. An even
storm over 781,043 cells is further off for that rounding, by 1.1%, and there
the balance of DHSVM decides (`mass_error_2026_12_31.md`). The sum of the
months in part 4 is another one, by 0.16 mm in the report of A and 0.29 mm in
that of B: there the stations lie where they are, and nothing changes with the
elevation. Part 6 says so.

**What the parts are of.** Issue #76 says that the report reads the files that
the models read. It does so for the constants, the options and the times.
Soil, vegetation, weather and channels are those of the standard case, from
which the build wrote the files, and the checksums say whether these are still
the same. Where DHSVM's own file has another number, part 3 says so. DHSVM has
the reaches in classes, with pyflwdir the 506 of Chiwawa in 85 and the 39 of
Camp Branch in 19. The bank height of a class is within 0.5 cm of that of its
reaches. Its width is the mean of theirs, which is up to 3.6 and 6.5% away from
that of one of them. DHSVM does not use it (`channel.c:304-319`): it has the
width of a channel in `stream.map.dat`, for each cell and as it is in the case.

**With what EF5 begins.** EF5 goes on without a grid of its first state that is
not there, and says so in its log alone. The second review ran it in another
folder, forgot the states, and put its output back, and the first page was in
order. Made again here, for the case of A: with its four grids the year has
653.4 mm of flow and October to December 66.8 mm, without them 595.1 and
20.6 mm. EF5 comes to its end with status 0, and its log has `not found!` four
times. So the report reads in the log which grids EF5 found and compares that
with the start in the configuration. A cold start that finds a state is told as
well.

**Of how much time a comparison is.** The review left 364 days out of a year,
and the page called the volume of the one day that was left passed. It says now
of how many days a comparison is, and one of less than half of the run is not
done.

**What wader is known to find** is listed with wader's own words (`says`). The
number of the rule and how many places it finds do not tell one mistake from
another.

## Thirty-five mistakes

Twenty-nine are made in copies of the same case: Camp Branch, ten wet days from
2017-04-01 05:00 UTC on, for DHSVM and EF5, in which everything is in order
before. One is made on ten wet days of Chiwawa, where wader has findings that
are known, two on the year of Chiwawa, and three on that of Camp Branch. The
page then says (`mistakes.csv`, which has the other checks too that change with
a mistake):

| mistake | what the first page says |
|---|---|
| The files that DHSVM reads get twice the precipitation, before wader is asked and DHSVM runs. | DHSVM got the precipitation of the case: **not passed**, 93.46 mm, and the case has 46.73 mm |
| The soils get ten times the lateral conductivity in the input file of DHSVM, before wader is asked and DHSVM runs. | The input of DHSVM is the one that the build wrote: **not passed**, 1 of its 23 files is changed: INPUT |
| The control file of EF5 gets twice the evapotranspiration, before EF5 runs. | The input of EF5 is the one that the build wrote: **not passed**, 1 of its 492 files is changed: control.txt |
| A constant is changed by hand after the run, and the file keeps its time, as it does with cp -p. | The input of DHSVM is the one that the build wrote: **not passed**, 1 of its 23 files is changed: INPUT |
| A file of the weather of DHSVM is removed after the run. | The input of DHSVM is the one that the build wrote: **not passed**, none of its 23 files is changed; 1 is missing: forcing/cell_0_1.txt |
| A constant is changed by hand after the run. | No input of DHSVM is newer than its output: **not passed**, 1 file newer, such as INPUT |
| EF5 was not started. | EF5 came to its end: **not done**, EF5 has not run |
| DHSVM is killed on its way. | DHSVM came to its end: **not passed**, 15 of 240 steps |
| The input file of DHSVM asks for three days less, before wader is asked and DHSVM runs. | DHSVM came to its end: **not passed**, 168 of 240 steps, for its input asks for 168 |
| A tenth of the precipitation is missing. DHSVM made no such error here; the number is changed in its file. | The mass error of DHSVM, without the rounding of its sums: **not passed**, 10.0623%, 4.702 mm of 47 mm; with the rounding 4.673 mm; its lines do not add up: Mass Error (mm) is 4.673 mm, and its parts come to -0.029 mm |
| 999 mm flow into the channels by the balance of DHSVM, more than leaves by it. The number is changed in its file. | The mass error of DHSVM, without the rounding of its sums: **not passed**, 0.0000%, 0.000 mm of 47 mm; with the rounding 0.029 mm; its lines do not add up: Total Outflow is 16.821 mm, and its parts come to 1,015.572 mm |
| 5 mm less evaporate than DHSVM took out of the basin. The numbers are changed in its file, and the lines still add up. | The mass error of DHSVM, without the rounding of its sums: **not passed**, 10.7000%, 5.000 mm of 47 mm; with the rounding 5.029 mm |
| The soil of DHSVM at the end of the run is removed. | The mass error of DHSVM, without the rounding of its sums: **not done**, 0.0621%, 0.029 mm of 47 mm. It has the rounding in it, up to 1.22 mm, and nobody can say how much that is: Soil.State of the end is not there |
| The soil of DHSVM at the end of the run is that of its start. | The mass error of DHSVM, without the rounding of its sums: **not done**, 0.0621%, 0.029 mm of 47 mm. It has the rounding in it, up to 1.22 mm, and nobody can say how much that is: by the states of the end the basin holds 523.008 mm, and by the balance 552.737 mm |
| Less than no water leaves DHSVM in its last step. The number is changed in its file. | The flow of DHSVM: **not passed**, below 0 in 1 step |
| The flow of EF5 is 0 in every step. The numbers are changed in its file. | The flow of EF5: **not done**, 0 at the outlet in every step. That can be right in dry weather after a cold start; else water is lost |
| Nobody asked wader. | Errors in the input of DHSVM that nobody expected: **not done**, there is no file wader.json |
| wader was asked about the same input in another folder. | Errors in the input of DHSVM that nobody expected: **not done**, wader was asked about another folder |
| wader was asked for one of its rules alone. | Errors in the input of DHSVM that nobody expected: **not done**, none in 1 rule, and the answer lacks 39 of the 40 that this report knows, such as DHSVM-CFG-001 |
| The answer of wader has no rule. | Errors in the input of DHSVM that nobody expected: **not done**, none in 0 rules, and the answer lacks 40 of the 40 that this report knows, such as DHSVM-CFG-001 |
| The meridian of DHSVM's clock is that of Greenwich, and wader is asked about it before the run. | Errors in the input of DHSVM that nobody expected: **not passed**, 1 error of DHSVM-CFG-001 |
| The configuration lists what wader does not find here. | The known findings of wader are unchanged: **not passed**, not as listed: DHSVM-NET-014 |
| A file of the folder precip is gone, and EF5 runs. | EF5 found the precipitation of every step: **not passed**, it took 1 step for dry |
| A file of the folder pet is gone, and EF5 runs. | The log of EF5: **not passed**, 1 step without a PET file, read as zeros |
| Somebody puts the state of another time into the folder states of a case that begins cold, and EF5 runs. | EF5 began as the configuration says: **not passed**, it read 4 grids of a state, such as states/crest_SM_20170401_0500.tif |
| Nobody kept the log of EF5. | The log of EF5: **not done**, nobody kept it as ef5.log. Files other than those of the precipitation that EF5 did not find are named there alone |
| The flow to compare with ends on the eighth day. | The volume of the flow of DHSVM beside the run before, the outlet (3.39 km²): **not done**, largest difference 0.00% (all), in 2 of 10 days, less than half of the run, for the rest is not in both flows; daily NSE 1.0000 |
| There is no flow to compare with. | The flow beside another run or a gauge: **not done**, the configuration names none to compare with, report.flows |
| The configuration was changed after the build. | The configuration is the one of the build: **not passed**, 1 key changed: channels.manning_n |
| The files of the first state are elsewhere while EF5 runs, and are put back with their own time. (Camp Branch, the year) | EF5 began as the configuration says: **not passed**, it did not find 4 of the 4 grids of the state, such as states/crest_SM_20161001_0500.tif, and began without them |
| Half of the water leaves DHSVM in each step. The numbers are changed in its file. (Camp Branch, the year) | What runs into the channels of DHSVM leaves them at the outlet: **not passed**, 281.204 mm leave them, and by the balance it is 562.406 mm |
| A hundred times the water leaves DHSVM in each step. The numbers are changed in its file. (Camp Branch, the year) | What runs into the channels of DHSVM leaves them at the outlet: **not passed**, 56,240.778 mm leave them, and by the balance it is 562.406 mm |
| The meridian of DHSVM's clock is that of Greenwich, and wader is asked about it before the run. (Chiwawa, ten days) | The known findings of wader are unchanged: **not passed**, not as listed: DHSVM-CFG-001 |
| The flow to compare with is moved by 30 days from April to September, and as much water runs off as before. (Chiwawa, the year) | The volume of the flow of DHSVM beside PNNL's case without the snow of its first state, the outlet (445.95 km²): **passed**, largest difference +0.05% (all), in 360 of 365 days; daily NSE -0.3022 |
| The configuration leaves 364 of the 365 days of the run out of the comparison. (Chiwawa, the year) | The volume of the flow of DHSVM beside PNNL's case without the snow of its first state, the outlet (445.95 km²): **not done**, largest difference -0.52% (all), in 1 of 365 days, less than half of the run |

The flow that is moved by 30 days is passed, because the limit holds for
volumes, and the volume is right. The efficiency of the daily flow beside it is
what tells it: it was 0.9998 before.

Fourteen of them were there from the start. Twelve are mistakes that the first
review made and that the first page did not tell then: the precipitation, the
conductivity, the constant with the old time of its file, the file of the
weather, the three days less, the three numbers that cannot be, the two answers
of wader that lack rules, the clock of Chiwawa and the flow that is moved. One
was added beside them, the control file of EF5. Three came with the second
review: EF5 without its first state, EF5 with one that nobody asked for, and
the comparison of one day. Two came with the third: half of DHSVM's flow, and a
hundred times as much. Three came on 2026-12-31, when the report began to take
the rounding out of the mass error: 5 mm that are lost while all lines add up,
and a last state that is not there or is another one.

## The second program

`report_again.py` reads the page as a browser would and the files of the models
with readers of its own. It imports nothing of the package. It computes each
number of each table again and compares what is printed: the areas and the
reaches, the classes, the months of the weather, the sunlight, the water
balance, the flows, the constants, the parameters and the options. A cell of
text, such as a source or a unit, has to be the same too. So it makes the
checks of the first page again as well, with their words: the checksums of the
input, what DHSVM got as precipitation, the lines of its balance, the rules of
wader, the state that EF5 found. Of the running text it makes the sentences
with a result again, 33 to 36 on a page, such as those on the depths of the
channels, on the rounding of DHSVM's sums or on the days on which two flows lie
on each other. Not made again are numbers in the text that only the build has,
such as how many reaches do not descend. It makes the commands, the
configuration and the checksums of part 10 as well, compares the words of the
user there with those in the configuration, and sees whether the changes that
the page names turn that configuration into the one of the run before. It does
the same for the reports of the seven cases whose run before was moved, and for
those of the sixteen short runs, which lack much of what a year has, such as a
winter or any precipitation. The short runs have 1,119 to 1,563 numbers in
each, and none is another (`short_runs.csv`).

It found two faults of the report, which are mended: names of sources were cut
short, and places with equally many cells came in an order that was not fixed.
Five times the fault was in the program itself: where a source of a station
stands, that order, the name of a place where there is only one, a flow to
compare with, which it counted twice among the files that somebody needs if the
build had seen its name too, and the sun. For the last it follows the sun in
steps of a minute, and the package integrates over the interval. A record that
lies very near to the limit can then fall on one side here and on the other
there. So the program takes a share of the records for the same if it is right
for a sun that is 0.1% weaker or stronger. Both programs are by the same hand;
what they share is the reading of the models' files.

Until 2027-01-01 it stopped at a case with the channel sizes that
`forktail init` writes, `conterminous_us`: it had the curves of the two regions
of the four cases alone (review of #103). It has all seven now, taken from the
tables of the paper and not from the package, and it reads curves of the user.
Tried on the first case of the quick start, with each of the seven, with curves
of the user and without the key: the page has 1,160 to 1,178 numbers, and none
is another (by hand).

## On another basin

On 2026-12-31 both programs were run on a basin that none of the four cases
has, the Cane Creek of the quick start, with cells of 30 m. The work on the DEM
download (T26) had found the first of these there and the second on Camp
Branch. The second program found the third:

- **A flow of next to nothing stopped the report.** In the first days after a
  cold start the channels of Cane Creek lose the water that they begin with,
  and no other follows: the highest daily flow is 9e-22 m3/s. The report
  rounded every number beside the axis of its chart to 0 and ended with an
  error of Python. An axis is 0.0002 m3/s long now or more. After runs of 3,
  24, 25, 48, 72 and 120 hours with both models the report is written (by
  hand).
- **The area of the polygon.** The page gives the area of the cells whose
  middle lies in the polygon, and called it the area of the polygon. In the
  four cases the two are the same, because their polygons follow the cells. On
  cells of 30 m that of Camp Branch has 3.444 km2 and not 3.436. The page now
  says what it counts.
- **The lowest place of the basin.** The first page says that the outlet is
  0.00 m above it. That is so once the hollows of the elevation map are filled,
  and the rule on the outlet is about that map (`PLAN.md`, section 2). In the
  map itself 4 cells of Cane Creek lie lower than the outlet, by up to 0.18 m.
  Part 2 names such cells now where there are any.

On the pages of the four cases one sentence is another since then, that on the
polygon (by hand).

## Three numbers of the page that needed a reason

**The water in the basin at the start.** DHSVM prints it as `Initial Storage`.
wader adds up what stands in the files of the first state: the water in the
soil over its whole depth, on the ground, in the snow and in the canopy. The
two differ, and neither is wrong. A channel takes a part of the soil of its
cell away, and DHSVM leaves the water of that part out (`Aggregate.c:148-153`,
`CutBankGeometry.c:93-122` at `e6f333d`). What is left is rounding: DHSVM adds
up the cells one after the other in a number of 4 bytes. `report_again.py` does
the same from the maps, the root depths and `stream.map.dat`, mm over the
basin:

| case | begins | wader's sum | in the soil of the channels | rounding of the sum | so DHSVM has to have | `Initial Storage` |
|---|---|---|---|---|---|---|
| Chiwawa, pyflwdir | from a state | 335.763 | -3.542 | -0.073 | 332.149 | 332.152 |
| Chiwawa, GRASS | from a state | 349.781 | -3.481 | -0.071 | 346.228 | 346.232 |
| Camp Branch, AORC, pyflwdir | from a state | 601.238 | -4.769 | -0.002 | 596.467 | 596.467 |
| Camp Branch, AORC, GRASS | from a state | 602.085 | -4.784 | -0.001 | 597.300 | 597.300 |
| Chiwawa, pyflwdir | cold | 220.716 | -1.408 | -0.192 | 219.116 | 219.116 |
| Camp Branch, AORC, pyflwdir | cold | 526.256 | -3.273 | +0.025 | 523.008 | 523.008 |

In the eight cases and the sixteen short runs what it gets is within 0.004 mm
of what DHSVM printed. It had only the channels at first, and allowed 0.1 mm.
The short runs of Chiwawa that begin cold had 0.19 mm left then, and the
acceptance did not pass before that had its reason.

**What runs into the channels, and what leaves the basin.** `ChannelInt` of
DHSVM's balance is the first, the outlet in `Streamflow.Only` the second.
Between the two lie the flow of the first step, which DHSVM writes only as a
sum of all outlets (the first line of `Stream.Flow`), and the change of the
water in the channels (`Channel.State` at the start and at the end), mm over
the basin:

| case | `ChannelInt` | the outlet | first step | change of the water in the channels | left |
|---|---|---|---|---|---|
| Chiwawa, pyflwdir | 1357.905 | 1357.789 | +0.1132 | +0.0012 | +0.0016 |
| Chiwawa, GRASS | 1341.121 | 1341.007 | +0.1138 | +0.0011 | -0.0005 |
| Camp Branch, AORC, pyflwdir | 562.449 | 562.408 | +0.0425 | +0.0000 | -0.0013 |
| Camp Branch, AORC, GRASS | 562.095 | 562.052 | +0.0416 | +0.0000 | +0.0012 |

In 35 runs of 1 day to 3 years, which these scripts and those of T18 leave,
0.0117 mm are left at most. That is in three years, and 0.0004% of what ran
into the channels; in the runs of 1 to 30 days it is 0.0005 mm at most (by
hand).

After the second review the page gave the first step and the change as the
reason for the difference, however large it was. The third review halved every
number of the flow of A in DHSVM's file, and then took a hundred times as much.
Both times the first page stayed in order, and that reason stood in part 6. The
page now has the two numbers as well. Only where nothing is left does it call
them the reason; else it says that the two do not go together. The first page
has a check of it, within 0.01% or 0.005 mm, whichever is more, and both
mistakes are among those above. Where one of the files is not there nobody can
say it, and that is not done.

At first 0.05 mm were allowed. The fourth review found that too much for a cold
start of a few days, whose whole flow can be less. It put other numbers into
the flow of 17 runs of 1 to 30 days. With 0.05 mm the check passed a flow of 0
in 4 of them, and one that is 10% off in 10. With 0.005 mm it passes the first
in none and the second in 4. Made again here, that is so, and the right flow
passes in all 33 runs that were looked at (by hand). The review also ran DHSVM
with two outlets, which no case here has. The first line of `Stream.Flow` is
the sum of both, and in a day the 1.146 mm that leave are those that the
balance asks for. The fifth review found a run that this limit cannot judge, a
cold start of one day: but for the first step 0.004 mm leave the basin in it,
and 0 would pass.

**What the shadows of the mountains are worth.** The page, the README and the
plan said that a year on Chiwawa has 7% more flow without them. The second
review found that this is so in the first year from PNNL's state alone. The
runs were made again here: PNNL's case, with nothing changed but `Shading`, for
the year twice, without the first five days, at the outlet:

| both runs begin with | year | November to March | highest 1% of the steps | daily NSE |
|---|---|---|---|---|
| PNNL's first state | +6.94% | -5.35% | +26.26% | 0.813 |
| the state at the end of their own first year | +3.78% | -12.86% | +28.66% | 0.784 |

The cases of this package begin with a state at their own end. So the page
gave both numbers then. Most of either comes from faults of PNNL's case
(`terrain_shading_2026_12_30.md`), so the page now gives those of this
package's own values (`chiwawa_gauge_2026_12_30.md`).

## The tests

3,084 tests pass with Python 3.12 and with 3.11, and none is skipped. 1,120 of
them came with this task, 44 of these after the test with the third reader, 46
after the third review, 18 after the test with the fourth reader, 46 after the
fourth review, 54 after the fifth, 122 after the second look at #86, 92 after
the review of #89, 73 with the rounding of DHSVM's sums, 20 after the runs on
another basin, 29 after the review of #100 and 2 after that of #102; 98 are
those of the second part of T20.

To see whether the tests would notice a fault, 385 small changes were made in
the new code, one at a time: a limit moved, a sign turned, a line left out, a
word swapped. The first tests did not notice 87 of them. One of these makes no
difference to the command, two were in lines that are gone, and each of the
others has a test now. Another 200 were made in what changed after the first
review. The tests did not notice 19 of these at first. Two were in lines that
are gone, one showed a fault of the command, and all others have a test now.
Another 200 were made in what changed after the second review. The tests did
not notice 24 of these at first. Five were in code that made no difference and
is gone, one makes no difference and stays, and the other 18 have a test now.
Another 141 were made in what changed after the third reader's test. The tests
did not notice 24 of these at first. Five were in a first form of `commit.py`,
which is written in a simpler way now, and the other 19 have a test. Another 72
were made in what changed after the third review. The tests did not notice 8 of
these at first. One was in code that made no difference and is gone, and the
other 7 have a test now. Another 105 were made in what changed after the fourth
reader's test. The tests did not notice 12 of these at first. One makes no
difference with any file that a build writes, and the other 11 have a test now.
Another 110 were made in what changed after the fourth review. The tests did
not notice 6 of these at first. One was in code that made no difference and is
gone, one makes no difference with a list that pip writes, and the other 4 have
a test now. Another 76 were made in what changed after the fifth review. The
tests did not notice 13 of these at first. One makes no difference, and the
other 12 have a test now. More than 110 were made in what changed after the
second look at #86. The tests did not notice 27 of these at first. Nine were in
code that is gone, and the other 18 have a test now. The review of #89 made 91
of its own there, and three of them were not noticed. They have a test now.
About 100 were made in what changed after that review. The tests did not notice
16 of these at first. Five were in code that is gone, two make a long text slow
and nothing else, and the other nine have a test now. About 100 were made in
what takes the rounding out of the mass error. The tests did not notice 7 of
these at first. One makes no difference, and the other six have a test now. Of
32 in what the other basin led to, four were not noticed at first and are now.
The review of #100 made 146 of its own in both and found seven places without a
test. Each has one now. Of 71 in what changed after it, five were not noticed
at first. One makes no difference, one was in a line that is gone, and the
other three have a test now. The review of #102 made 82 more. Four were not
noticed: one has a test now, one makes no difference, and two change a number
by 0.0014 mm at most.

Three cases were found in which the command stopped with an error of Python and
wrote no page. A model that has just begun has files that are there and still
empty, because both models write in blocks; the page now says "0 of 8,760
steps". A line of `INPUT` or `control.txt` that somebody changed into what is
no number or no time is now named. The third is the one of the small changes:
DHSVM left a flow, but not that of the outlet, and EF5 stood beside it. All
three have tests, and so has a fourth that came later ("On another basin").

wader was asked with two versions about all eight inputs, `38c2e60` with 37
rules and `94c5b3c` with 40. The three new rules find nothing in them, and
nothing else is different. A third one, `ca3fdf2`, has the same 40 rules for
DHSVM, and the answers of the last two about 19 inputs of DHSVM are the same,
byte for byte (by hand). It has three rules for EF5 too. The seven inputs of
EF5 that belong to these cases pass them (by hand). The report does not take
that answer yet (PLAN.md, section 7).

The pages were read on the screen and on paper, A4 and Letter.

## The last run

The tables here, the mistakes, the short runs and the pages of A and B in
`docs/reports/` come from one run of `t19_report.py` at `71c3154`, on
2027-01-01 from 05:41 to 06:10 UTC, and the pages name that commit. It is the
first one with the name Forktail. The run made every build again and every run
of both models, those of PNNL's case and of the present cases too. All criteria
are met.

The eight pages are those of the run before but for names, the commit, times,
one sentence and one checksum. Every other word is the same, and so is every
map and every chart of the two in `docs/reports/` (by hand). The sentence says
that the precipitation "is added up cell by cell too", which the review of #102
asked for. The checksum is that of the list of all input. The first line of
`INPUT` and of `control.txt` names the package, so these two are other files
now, and with the old name in that line the list has its old checksum.

No number of a model is another one. The models read 105,558 files in the 18
folders with the runs of the four cases, and all but `INPUT` and `control.txt`
are those of the run before, byte for byte. Of the 198 files that they wrote
there only EF5's `results.json` is another one, for it has the seconds that EF5
took (by hand). `flows.csv`, `mistakes.csv` and `by_its_report.csv` are the
same files too, and every mass error in `short_runs.csv` is the same. The
second program counts up to eight numbers more on a page, or four fewer,
because it takes each group of digits in a commit or in a checksum for a
number.

The run before was made at `ff832bd`, on 2026-12-31 from 22:01 to 22:27 UTC. It
had all that had changed on the page since `77b2c0a`, with which the pages
before those were made: what a page keeps of a path; what it says of a DEM that
the package fetched; the constant drop test; the mass error without the
rounding of DHSVM's sums; three things that another basin showed; what terrain
shading is worth with this package's own values; and what the review of #100
found. All criteria were met.

No model saw any of that. `flows.csv` and `mistakes.csv` were the files of the
run before it, byte for byte, and every mass error in `short_runs.csv` was the
same. The pages of A and B had one check more than those before, that of the
drop test. A passes it. The area of B just fails it, and the word for that is
not done, because the test alone does not prove an area wrong
(`constant_drop_2026_12_31.md`). A page with that part takes one or two sheets
more.

One more run had the code that takes the rounding out of the mass error
(#100), on 2026-12-31 from 09:45 to 10:20 UTC. It met all criteria too.

Before that the tables came from a run at `a18fc2e`, on 2026-12-30 from 08:38 to
09:01 UTC. It has the second part of T20 and what was changed after the third
reader's test (`a7047e7`), after the third review (`d20b187`), after the fourth
reader's test (`31748e5`) and after the fourth review. The run made every build
again and every run of both models, those of PNNL's case and of the present
cases too. All criteria are met.

What was changed after the fifth review (`77b2c0a`) is only how the page is
written. So the script ran again for A and B alone, on 2026-12-31 from 01:37 to
01:56 UTC. All criteria are met. The two pages that were in `docs/reports/`
until the run at `ff832bd` came from this one, and named that commit. But for
that and for the times they were those of `a18fc2e`. The reports of C and D,
written again by the new code, were the same byte for byte. The tables of this
run were those of the first but for one thing: the second program counted one
number more on each page, because `77b2c0a` has digits in three places and
`a18fc2e` in two. Each commit was on GitHub before its run began, `ff832bd` and
`71c3154` too, for of any other one the pages would say that it is not known
there.

What was changed after the second look at #86 is only how the page is written
too, and none of the four reports has one of the texts above. The new code
wrote all four again, the same byte for byte, so the two in `docs/reports/`
stayed as they were (by hand). The script ran once more with this code for A and
B, on 2026-12-31 from 06:00 to 06:19 UTC, and all criteria are met (by hand).
After the review of #89 nine pages were written with the code before it and
with the new one: those of the four cases, of two short runs and of three runs
that were moved. They are the same byte for byte (by hand).

No model sees these changes. The script keeps 33 folders that a build wrote.
The 71,351 files in them that a model reads have the checksums that they had
before `a7047e7`, and so every number of `flows.csv` is the same, every mass
error, and the word of every check that was there before.

With the second part of T20 the build says one thing more for A, that EF5's
store of the interflow has no upper limit, so the page has 53 lines of the
build and not 52. With the network of GRASS EF5's flow is 651.3 mm in the year
and not 653.2, because 49 cells of the hillsides have another slope now
(`ef5_input_set_2026_12_28.md`). No other flow, no check, no mistake and no
short run became another one by it.

One run was not in order, that of 2026-12-29 from 22:15 to 22:36 UTC. In the
five short runs of Chiwawa that begin cold, 0.19 mm of `Initial Storage` had no
reason. They have one now (above). The page says it, and the second program
calculates it. The flows, the mass errors and the checks were the same.

The flows of Chiwawa, and those of Camp Branch and Arrowwood with the files of
their stations, are those of `9248150`, the state after the first review, in
every number of `flows.csv`. Camp Branch with AORC has another flow of DHSVM,
562 mm at the outlet and 593 mm before, because `main` has the leaf areas of
three forests measured now (`leaf_area_2026_12_29.md`). EF5 reads no leaf area,
and its 653 mm are the same.

The outline of the basin is a GeoPackage, which keeps the time at which it was
written. The script gives it a fixed one. So all twelve that it writes for
Chiwawa in one run are the same file, and somebody else can make the checksum
in the report of B again.

What the two pages say was done as well (by hand), with those of `a18fc2e`, of
`ff832bd` and of `71c3154`. The lines at the start of part 10 were typed as
they stand there, for A and for B: each in an empty home folder, from a new
clone, with the packages that pip finds today and with nothing but public
files. Only what `setup.sh` fetches and builds was there already, because that
computer has no access to the other repositories. The last time the repository
still had its old name, so a line in the settings of git led from the new
address to the old one. All criteria were met. The checksums that part 10 has
under "What has to come out" were the same, and each page was the one of the
acceptance but for its times, and that of A for the days on which its data were
fetched. Both ran at the same time. Alone on four cores A takes 11 minutes, its
downloads among them, and B 9, without EF5.

The fifth review typed the lines of B on another computer, with all that
`setup.sh` fetches and builds. That and the clone took 2 minutes and a half,
and the script 11 minutes beside other tests. The three checksums were those of
the page, and the new page was another one in two times alone.

The other way was done for B (by hand): the files in `given/`, the two
configurations as the page has them, and its commands one after the other. The
page was the one after the fourth reader's test. Its commands are the same
since then, and so are its configurations but for the words on two sources. The
three checksums were the same again, and so was the page but for its times.
wader ends with status 1 there, because it finds the error that is known, so
the commands are none for a script that stops at the first one.

## The end of M3

AGENTS.md asks for two reruns at the end of a milestone. The Camp Branch
regression is part of `python -m pytest` (2,104 tests pass, with GRASS). The
one-year benchmark of Chiwawa is the script of T11: its ten runs were made from
the start with the code of this pull request, and its nine tables came out as
they are in `chiwawa_flows_2026_12_26/`. The five tables of T09, for Camp
Branch and for the short reaches, are those of `channels_2026_12_26/`. All 14
are byte for byte the same. So nothing in M3 has changed a network, a cut depth
or a flow of M1.

## The questions for the reader

Of B, `docs/reports/chiwawa.html`. The answers are those that the file gives;
whoever wants to be the reader should go to the file first.

<details>
<summary>The eighteen questions and where the answers stand</summary>

| | question | answer | part |
|---|---|---|---|
| 1 | Where is the basin, how large is it, and how large is a cell? | 47.999° N, 120.789° W; 445.95 km2; 90 m | 1 |
| 2 | Where does the water leave it, and is there another outlet? | At reach 506, row 418, column 262, 643.28 m. There is no other | 2 |
| 3 | Does all of the basin drain to a channel? If not, how much does not, and why was that accepted? | No: 234 of 55,056 cells, 0.43%, in 8 places. They are flats in PNNL's DEM, which is not changed; 2% is allowed, because it is 1.81% with the network of GRASS | 2 |
| 4 | How many reaches are there, and how deep are the channels cut? Where does that depth come from? | 506; 0.92 to 1.44 m; 0.95 of the depth of the soil, a rule and no measurement | 3 |
| 5 | Which DEM is it, and may it be used and passed on? | `dem.bin` of PNNL's Chiwawa example at `e6f333d`, written as a GeoTIFF; PNNL does not say which elevation product it is from. Yes, both: BSD 2-clause, with its notice. The file with these terms is in PNNL's repository since `d9a7d10`, 2026-12-19 | 8 |
| 6 | Where do the soil classes and their numbers come from? | One class for the whole basin, given by the user, with the numbers of PNNL's INPUT file | 4, 9 |
| 7 | Where does the vegetation come from, and for which year does it hold? | One class, likewise: trees of 2.5 m over 15% of a cell, and plants of 0.5 m below. For which year it holds nobody said, and it stays the same in the whole run | 4, 9 |
| 8 | Where does the weather come from, and how much precipitation falls in the time? | 13 places of `LivnehForcing` in PNNL's example, by its name the data of Livneh and others; 1,576 mm | 1, 4, 8 |
| 9 | Which clock do the times have? | UTC-8, and a step has the time at which it begins | 1 |
| 10 | Which period was run, with which step, and from which state? | 1970-10-01 to 1971-10-01, 3 h, from the state at the end of another run, of 1971-10-01 | 1, 6 |
| 11 | Did the model come to its end? How large is its mass error, and is that much? | Yes, 2,920 of 2,920 steps; 0.001 mm without the rounding of DHSVM's own sums, 0.0001% of the precipitation, where 0.1% or 0.5 mm is allowed, whichever is more; 0.004 mm with it | 1, 6 |
| 12 | What did wader find? Which of it was expected, and why? | The clock, 1 error, because PNNL's case gets its weather three hours late and the comparison keeps that; 8 warnings for the 8 places of question 3. Both are listed in the configuration, so all of it was expected | 1, 5 |
| 13 | With what is the flow compared? Was that measured? | With DHSVM's flow from PNNL's own input, without the snow of its first state and with it; no | 1, 7 |
| 14 | How large is the difference over the year and from November to March, at the outlet and where it is largest? | At the outlet +0.05 and -0.04%. The largest are +0.15% at 113 km2 and -0.25% at 30 km2; with the snow of the first state -3.78 and -4.45% at 113 km2 | 7 |
| 15 | Which numbers are calibrated for this basin, and which are not? | Forktail calibrated none; of those that the user gave only the user knows | 9, 11 |
| 16 | Which constants of DHSVM are taken from another basin? | None. 14 of the 16 are those of PNNL's Chiwawa example, which is this basin. The other two are not in the example, and the page has the number that DHSVM takes for them by itself | 9 |
| 17 | What may one not conclude from this case? | Whether the flow is right, for it was compared with no measured flow; and seven more | 11 |
| 18 | How would you make it again? | With one script of Forktail, by the lines at the start of part 10: it makes all of it from PNNL's example, the files in `given/` too. Or by hand, with these files: first the run that starts cold, in `../first` seen from the folder of `case.yaml`: `build`, DHSVM. Then this case from the state at its end: `build`, wader, DHSVM, `report`. The page has the commands, both configurations, the programs with their addresses and versions, and the checksums that tell whether it is the same | 8, 10 |

</details>

## What this does not show

- That a person understands the page. All readers were conversations with
  Claude, and no reader has seen what part 10 says since the fourth one. Its
  lines were typed as they stand there (above).
- How to make more than two runs in a row. The page tells the one before the
  case, and names the state that this one began with (PLAN.md, section 7).
- Which files a model read. None of the two writes that. An input that was
  another one while the model ran, and was put back with its old time, looks
  untouched, and part 11 says so.
- That a case is right. The page repeats the checks of the build and of wader,
  and a mistake that none of them knows is not on it.
- A year with snow in EF5: none of the four cases has it. Ten days of Chiwawa
  with EF5's Snow-17 and DHSVM were made by hand when this came together with
  the second pull request of #74. The second program computes every number of
  that report again. With one of the four grids of the snow's first state away
  while EF5 runs, the first page says that EF5 did not find 1 of the 8 grids of
  its state.
- A comparison with a gauge. The report takes one, and tests have one. The
  first real one came with T23: `docs/reports/chiwawa_gauge.html`, described in
  `chiwawa_gauge_2026_12_30.md`.
- Other browsers than Chromium, and paper that was in a printer.
