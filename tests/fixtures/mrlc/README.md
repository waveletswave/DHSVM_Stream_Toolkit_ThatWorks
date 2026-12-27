# Two answers of the MRLC map server

What `https://www.mrlc.gov/geoserver/mrlc_Land-Cover-Native_conus_year_data/wcs`,
the Web Coverage Service with the land cover of Annual NLCD, sent on
2026-12-27, unchanged:

- `DescribeCoverage.xml`: how the map is laid out, and the 41 years that the
  server has, 1985 to 2025.
- `no_data.xml`: for the map of 2030. The same comes for 1984 and for a place
  beside the map, each time with the status 200.

`tests/test_nlcd.py` lets a server on the same computer give these answers.
