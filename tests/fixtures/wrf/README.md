# Rows of WRF's soil and vegetation tables

Lines of three tables of [wrf-model/WRF](https://github.com/wrf-model/WRF),
unchanged. Fetched on 2026-12-26 from
`https://raw.githubusercontent.com/wrf-model/WRF/`.

| file here | upstream | lines | sha256 of the whole file |
|---|---|---|---|
| `SOILPARM_STAS_1_12.TBL` | `e209f84/run/SOILPARM.TBL` (v4.8.1) | 2 to 15: the head of the section `STAS` and its rows 1 to 12, the twelve USDA texture classes | `1e2275a32d8cd3b48ca693d22c0816df0013f83b6594ac632716361db337d58f` |
| `VEGPARM_NLCD40.TBL` | `e209f84/run/VEGPARM.TBL` (v4.8.1) | 126 to 168: the head of the section `NLCD40` and its rows; 21 to 40 are the land cover classes of NLCD | `ed5478afbe49af51492256c1eb6cf88b3948590308525b32df1ddec28687b40e` |
| `MPTABLE_MODIS_LAI.TBL` | `v4.3/run/MPTABLE.TBL` | 169 to 190 and 282 to 307: the names of the classes of `noahmp_modis_parameters`, and their stem area index and leaf area index from January to December | `edd418363e1548ab379000eecd20858e6e4c386cb1ea766e6caa0d57112e62e2` |

`MPTABLE.TBL` is not in WRF's own repository from v4.4 on.

WRF is in the public domain. UCAR asks that its notice stays with full or
partial copies: [LICENSES/WRF.txt](../../../LICENSES/WRF.txt).

`tests/test_soil.py` compares the columns BB, MAXSMC, SATPSI and SATDK with
the table in `src/casewright/soil.py`, and `tests/test_nlcd.py` the others
with the two in `src/casewright/nlcd.py`.
