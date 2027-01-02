# Working rules

For everyone who changes this repository, person or coding agent. Read this
file, then the task in [docs/plan/TASKS.md](docs/plan/TASKS.md). The scope,
the design and the measurements behind it are in
[docs/plan/PLAN.md](docs/plan/PLAN.md).

## The two parts of the repository

- `src/forktail/` and `tests/`: Forktail, the new preprocessor. New work goes
  here. `scripts/acceptance/` holds checks that need data or programs that are
  not in the repository, and `scripts/figures/` draws the figures of the
  pages for users. Until January 1, 2027 the package was called
  `casewright`, and the records in `docs/audit/` from before keep that name.
- `standalone_CA/`, `qgis_CA/`, `scripts/`: the earlier pipeline. It stays in
  place until the release and is not edited, except to fix a record. The tag
  `toolkit-2026.9.0` marks it as it was before the new work.

## How a task runs

1. Take one task from TASKS.md. One task, one branch, one pull request. From
   T06 on, open an issue first with inputs, outputs, evidence and acceptance
   numbers, and wait for the maintainer to confirm it.
2. Write the tests first: one case that must pass and one that must fail. A
   test for a known defect must fail on the old code.
3. Implement from model documentation, model source code, papers and data
   descriptions, within the limits under "Sources" below.
4. Check: the unit tests; [wader](https://github.com/waveletswave/wader) on
   any finished DHSVM case; a one-month DHSVM run when written files change.
5. In the pull request give the task number, the acceptance numbers, and the
   command that produces each of them. If a written file changes, show the
   numbers before and after and record them under `docs/audit/`.
6. CI passes, someone who did not write the change reviews it, and the
   maintainer merges. The reviewer works from the task, the code and the
   check results, and looks for a case that breaks the change.
7. Record a change that affects results in
   `standalone_CA/docs/validation_log.md`. At the end of each milestone rerun
   the Camp Branch regression and the one-year Chiwawa benchmark.

Pushing a tag and publishing a release need the maintainer's explicit yes.

## A release

What a user notices gets a line in the first section of `CHANGELOG.md`, in the
pull request that brings it. The version ends in `.dev0` between releases.
Before the first release the maintainer turns this repository on at zenodo.org,
under GitHub: Zenodo takes the releases that come after that. What PyPI and
GitHub need once is at the head of `.github/workflows/publish.yml`.

1. One pull request sets the version in `pyproject.toml`, `CITATION.cff` and
   the quick start, and the day in `CITATION.cff` and `CHANGELOG.md`.
   `tests/test_release.py` names what is missing, also every place marked
   `TO FILL IN`.
2. The maintainer merges it and publishes the release on GitHub, with `v` and
   the version as the tag, such as `v0.1.0`. Zenodo makes its copy from that,
   with what `CITATION.cff` says, and `.github/workflows/publish.yml` builds
   the files for PyPI and waits.
3. The maintainer looks at both, writes the DOI into the text of the release
   and approves the upload to PyPI.
4. The next pull request sets the next version, with `.dev0`, in the same
   three files and opens its section in `CHANGELOG.md`.

## Commands

```bash
python -m pip install -e ".[dev]"
python -m pytest                      # all tests; the GRASS ones skip without GRASS
python -m pycodestyle src tests       # style of the new package
```

Python 3.11 is the lowest supported version.

An environment from before January 1, 2027 has the package under its earlier
name, and `git pull` leaves a part of that in the clone. These lines set both
right:

```bash
python -m pip uninstall -y casewright
rm -r src/casewright*
python -m pip install -e ".[dev]"
```

What `t11_chiwawa_flows.py` and `t15_aorc.py` have left in the folder
`casewright` of `~/chiwawa_ef5` they look for in its folder `forktail` now.

## Rules for code

- **Statements about a model carry their evidence**: file and line, and one of
  four states: *source* (read in the code), *run* (seen by running the model),
  *reported* (someone else's result), *open*. DHSVM lines refer to
  [`pnnl/DHSVM-PNNL`](https://github.com/pnnl/DHSVM-PNNL) `e6f333d`,
  `DHSVM/sourcecode/`; EF5 lines to
  [`chrimerss/EF5`](https://github.com/chrimerss/EF5) `ac5b513`, `src/`.
- **No silent fallback.** A request the code cannot serve stops with a message
  that names it. The models themselves often run on wrong input without a
  word; this tool must not.
- **Units, coordinate system and source** travel with every variable. Times
  are UTC, and the start and end of each interval are explicit.
- Rasters are read and written with rasterio, not `osgeo`.
- One flow-direction encoding inside (ESRI); adapters convert.
- The DEM that is written to a model is the original one. Filling and burning
  serve the flow directions only and are stored separately.
- A model adapter never changes terrain, soil or forcing code.
- Forktail does not import wader, and wader does not depend on Forktail:
  the checker has to stay independent of what it checks.
- Documents, comments and names in this repository are in English, in American
  spelling: neighbor, center, meter, license, vapor, gray. The words of others
  stay as they are, such as a title, or what wader prints.
- A folder of your own, on your computer or on a cluster, is `/path/to/...` in
  a file of this repository. `tests/test_spelling.py` looks for such folders
  and for British words.

## Rules for tests

- Tests do not use the network; fixtures are small and fixed.
- A test that needs GRASS, DHSVM or EF5 may skip where the program is missing,
  and says why. In CI it must run: a skipped test there hides the problem.
- Never weaken, skip or delete a test to get a pass.

## Comparing flows

An outlet hydrograph that fits does not show that the network is right. On
Chiwawa, a reversed network kept an outlet NSE of 0.98 while interior reaches
lost 85 to 99.7% of their water. So:

- drop the first five days, where the initial channel storage dominates;
- compare the year and November to March;
- compare interior points as well as the outlet;
- run both routing engines, pyflwdir and GRASS;
- start runs that differ in soil or vegetation values each from its own
  state, written by a run with those values. A state made for one soil is
  another state for another soil (`InitModelState.c:318-337`). On Chiwawa two
  soils differed by 46% from November to March when both started from the
  state file of the case, and by 26% when each started from its own state a
  year later (`docs/audit/soil_2026_12_27.md`).

## Sources

| source | license | what is allowed |
|---|---|---|
| WW-DHSVM | MIT, parts BSD | Nothing is taken from it: do not clone or open it for work on this package, and do not use its code, parameter tables, land-cover tables, tests or comments. This is an independent implementation. |
| DHSVM-PNNL | BSD 2-clause | Read, cite, adapt. Adapted code keeps the notice in `LICENSES/DHSVM-PNNL.txt` and a line in PROVENANCE.md |
| EF5 (both repositories) | public domain | Read, cite, adapt |
| WRF | public domain | Read, cite, take values from its tables. The notice in `LICENSES/WRF.txt` stays with them, and PROVENANCE.md names what was taken |
| HydroMT-wflow, SYMFLUENCE | GPL-3 | Run for comparison. Do not copy code |
| EF5-builder-toolkit | none stated | Run for comparison. Do not copy code |
| EF5 parameter data sets | none stated | Find the terms before bundling or using them in an example |

`scripts/diagnostics/cross_engine/compare_engines.py` runs WW-DHSVM. It is a
record of a past comparison and does not move into the package.

Any file that is adapted from elsewhere gets a line in
[PROVENANCE.md](PROVENANCE.md) in the same pull request.
