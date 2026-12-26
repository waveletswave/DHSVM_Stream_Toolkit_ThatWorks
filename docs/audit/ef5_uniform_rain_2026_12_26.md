# EF5 on the package's terrain files (T10), 2026-12-26

`chrimerss/EF5@ac5b513`, pyflwdir 0.6.0, GRASS 8.3.2. Script:
`scripts/acceptance/t10_ef5_uniform_rain.py`; tables in
`ef5_uniform_rain_2026_12_26/`.

10 mm of rain in the first of 240 hours on an impervious basin, CREST with
kinematic wave routing, steps of 15 minutes. The DEM, direction and
accumulation grids come from the standard case; the basin is the one derived
from the outlet (T08).

| basin | engine | cells | reach the outlet | outlet volume / rain |
|---|---|---|---|---|
| Chiwawa | pyflwdir | 55,056 | all | 0.9996 |
| Chiwawa | GRASS | 55,033 | all | 0.9996 |
| Camp Branch | pyflwdir | 4,276 | all | 0.9976 |
| Camp Branch | GRASS | 4,297 | all | 0.9964 |

Accepted: every cell reaches the outlet and every volume is within 1%.

## Three mistakes made on purpose

| mistake | EF5's exit status | check before the run | check of the log |
|---|---|---|---|
| GRASS's direction codes under `ESRIDDM=false` | 0 | 1 of 4,276 cells leads to the gauge | the same |
| the file with the rain is missing | 0 | names the file | 1 step read as zeros |
| one PET file is missing | 0 | names the file | 1 step read as zeros |

`run_ef5` does both checks and stops.

## Notes for later tasks

- A forcing file carries the end of its interval. With monthly PET a run that
  starts on 1 June reads July's file (`Simulator.cpp:117-119, 840-853`; read
  in the source, not run). T20 has to write PET with that in mind.
- EF5 starts a thread per core. Four runs at once on four cores did not end
  in two and a half minutes; with `OMP_NUM_THREADS=1` each takes seconds.

This says that the terrain files are right. It says nothing about EF5's
parameters or about real rain.
