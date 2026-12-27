# Twelve rows of WRF's soil table

`SOILPARM_STAS_1_12.TBL`: lines 2 to 15 of `run/SOILPARM.TBL` of
[wrf-model/WRF](https://github.com/wrf-model/WRF) at `e209f84` (v4.8.1): the
head of the section `STAS` and its rows 1 to 12, the twelve USDA texture
classes, unchanged. The whole file has the sha256
`1e2275a32d8cd3b48ca693d22c0816df0013f83b6594ac632716361db337d58f`. Fetched
on 2026-12-26 from
`https://raw.githubusercontent.com/wrf-model/WRF/e209f84/run/SOILPARM.TBL`.

WRF is in the public domain. UCAR asks that its notice stays with full or
partial copies: [LICENSES/WRF.txt](../../../LICENSES/WRF.txt).

`tests/test_soil.py` compares the columns BB, MAXSMC, SATPSI and SATDK with
the table in `src/casewright/soil.py`.
