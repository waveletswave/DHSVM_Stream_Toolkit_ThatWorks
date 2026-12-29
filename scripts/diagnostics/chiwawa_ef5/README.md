# Chiwawa and EF5 experiments

The scripts behind `docs/audit/chiwawa_ef5_2026_12_25.md`: the standalone
pipeline on PNNL's Chiwawa case, checked with one-year DHSVM runs, and EF5
on the UTM grids that DHSVM uses. They start from an empty work folder,
write nothing into the repository and edit no pipeline file.

## Run

```bash
export CHI_WORK=~/chiwawa_ef5       # keep it short: DHSVM limits path lengths
bash setup.sh --official            # about 3 minutes
bash run_all.sh                     # about 15 minutes on two cores
```

`setup.sh` lists the Ubuntu 24.04 packages it needs. DHSVM, the Chiwawa case
and the DHSVM runs come from [wader](https://github.com/waveletswave/wader),
pinned at `94c5b3c`; EF5 is `chrimerss/EF5` at `ac5b513`. To use an existing
wader checkout, case cache or EF5 build, set `WADER_DIR`, `WADER_CACHE` or
`EF5_BIN`. Leave out `--official` to skip the comparison with
`HyDROSLab/EF5`. A `wader/` folder that is already in `$CHI_WORK` is used as
it is: delete it before `setup.sh` runs again when the pin has moved.
`setup.sh` prints a warning when that folder is not at the pinned commit.

`run_all.sh` ends the scoring with `score_runs.py --check`, which fails if a
yearly or winter difference is more than 0.15 percentage points from the
recorded table.

## Scripts

| script | writes (in `$CHI_WORK/results/`) | shows |
|---|---|---|
| `build_networks.py` | `networks.csv`, `terrain.csv` | outlets, segments, cut depths, slopes and drainage areas of four networks; soil depth against PNNL's; the cut depth that 0.95 x soil depth means on Camp Branch |
| `run_dhsvm.py` | runs in the case cache | one simulated year for PNNL's network and the four variants |
| `score_runs.py` | `flow_bias.csv`, `flow_bias_monthly.csv` | flow at the outlet and three interior points against PNNL's network |
| `basin_edge.py` | `edge_margin.csv`, `edge_shift.csv` | how wide the DEM margin must be, and what a basin boundary that does not fit the DEM does |
| `check_class_codes.py` | `class_codes.csv` | what DHSVM does with soil and vegetation class 0 outside the basin |
| `ef5_uniform_rain.py` | `ef5_uniform_rain.csv` | EF5 routing on the Chiwawa and Camp Branch grids, and two wrong inputs it accepts |
| `setup.sh` | `ef5_mass_balance.txt` | EF5's own mass balance test on both versions |

`common.py` holds the paths, the grid, the D8 code tables and the file
readers.

## What differs from the code in the repository

| where | change |
|---|---|
| `asis` | None to the code. `slope.py` stops without a QGIS slope to compare with, so after that first failed run a copy of the pipeline's own `slope_filled.tif` is put in its place and the pipeline is run again. |
| `outlet` | `run_hydrology_grass.sh` gets the whole DEM instead of the clipped one. Its `flow_acc`, `flow_dir`, `stream_raster` and `stream_dir` are clipped to the basin and replace the originals; `segments_from_raster.py`, `channelclass_standalone.py`, `network_files.py` and `states.py` then run unchanged. |
| `cut` | The network of `outlet`; column 5 of `stream.map.dat` is 0.95 x the cell's soil depth in PNNL's `soild.bin`. |
| `pyflwdir` | As `cut`, but the four rasters come from `pyflwdir.from_dem` on the whole DEM, with the directions written as GRASS codes and every cell with 50 or more cells upstream as a stream cell. |
| all variants | Interior points get a `SAVE` field in `stream.network.dat`. The INPUT file takes the three stream files and `Channel.State` from the variant and everything else from PNNL. |
| `toolkit_class1` | `soil.bin` and `veg.bin` hold class 1 outside the basin instead of 0. |
| official EF5 | `-Werror` is taken out of `configure.ac` and `Makefile.am`, or GCC 13 does not build it. |
