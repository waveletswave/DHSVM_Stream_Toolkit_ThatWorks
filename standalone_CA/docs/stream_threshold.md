# Stream Initiation Threshold

How the stream network threshold is set in the standalone pipeline, the methods
considered, and the reasoning. Recorded so the choice is not lost and can be
revisited.

## What the threshold controls

The pipeline extracts the stream network with r.stream.extract, which marks a
cell as channel once its upslope contributing area exceeds a threshold. This
threshold is the critical support area at the channel head: how much drainage
area must accumulate before a hillslope becomes a channel. It is a geomorphic
quantity, not a numerical knob. It sets drainage density, and therefore how many
channel segments DHSVM routes.

Only one threshold is involved. In this pipeline r.watershed runs without a
threshold; it produces only flow accumulation and drainage direction.
r.stream.extract holds the single threshold that defines the network.

## Current value and its problems

The threshold is 60 cells, selected by visual inspection in QGIS. Two problems.

First, a cell count is not a physical quantity. At 30 m, 60 cells is about
0.054 km square. At 10 m the same 60 cells is about 0.006 km square, nine times
smaller, so the identical setting produces a far denser network on a finer DEM.
The threshold has to be expressed as area, not cells, for the network to mean
the same thing across resolutions.

Second, visual selection is not objective or reproducible. Geomorphology has
established methods to set this threshold on a principled basis.

## Methods considered

Constant support area (O'Callaghan and Mark, 1984). All channel heads begin at
one contributing area A_c; the cell threshold is A_c divided by cell area. This
is what r.stream.extract implements. Simple and native to GRASS, but a single
A_c cannot capture the way drainage density varies across a basin.

Slope-area threshold (Montgomery and Dietrich, 1988, 1989, 1992). Channel
initiation depends on both contributing area and local slope, A times S to a
power above a constant, because steeper slopes channelize at smaller areas. This
inverse area-slope relationship holds in humid terrain, which describes the
Southern Appalachian study area. More physical, but r.stream.extract is
constant-area; a slope-area rule has to be built by hand in raster algebra.
Likely more than DHSVM needs here.

Constant drop analysis (Broscoe, 1959; Tarboton, Bras, and Rodriguez-Iturbe,
1991). An objective statistical method. The constant stream drop law holds that
the mean elevation drop along streams of each Strahler order is statistically
the same. The method sweeps a range of thresholds and tests whether the mean
drop of first-order streams differs from the higher orders by a t-test. The
smallest threshold for which the difference is not significant (absolute t below
2) gives the finest network consistent with the geomorphic law, and is taken as
the objective threshold. TauDEM implements this, and it is available in the QGIS
TauDEM tools. It uses only the DEM, depends on no regional data, and replaces
visual selection with a reproducible criterion.

Drainage density calibration. Adjust the threshold so the extracted network
matches an observed one, such as the USGS NHD high-resolution flowlines. Most
accurate against the real network, but limited to areas where such data exist.

## Decision

Two layers, kept separate.

Mechanism. The threshold is expressed as a physical support area A_c. The cell
count is computed from A_c and the DEM cell size at run time, so it scales with
resolution. A 30 m to 10 m change rescales the cell count automatically and the
network keeps the same physical drainage density. A_c is also a parameter that
transfers across watersheds, which suits a pipeline meant to run on any basin
from its boundary.

Value. A_c is a choice, and the pipeline consumes the area it is given. The plan
was to set it by constant drop analysis, with diagnostics/drop_analysis.py. That
script is wrong (see the next section) and must not be used for it. The check
report of casewright has the constant drop test as the papers define it. It says
whether the area of a case passes and from which area on the test finds nothing
against it, and leaves the choice to the user. On a basin of a few square
kilometres it can say little, because there are few streams. NHD serves as a
sanity check where available, confirming the extracted channel heads sit near
the observed ones.

## Result for the CA case

Wrong, found on 2026-12-31 (docs/audit/constant_drop_2026_12_31.md). The script
takes each link between two confluences for a stream. The method compares whole
Strahler streams, and with these the default of 60 cells, 0.0476 km square,
passes: absolute t is 1.4, from 20 streams of first order and 8 of higher ones
on the terrain that casewright draws for the same basin. The objective of 120
cells, 0.0951 km square, and the sentence that the default does not satisfy the
law are no results of the method. The text below is kept as the record of what
was done.

Drop analysis was run on the CA 28.16 m DEM with diagnostics/drop_analysis.py,
which builds D8 flow routing with pyflwdir, sweeps support-area thresholds,
assigns Strahler order, and tests first-order against higher-order stream drops
by a Welch t-test. TauDEM was not available on the cluster; the pyflwdir
implementation applies the same constant-drop criterion. The D8 routing here is
independent of the pipeline's MFD routing by design, because the analysis yields
a physical support area, and the area is the algorithm-independent quantity the
pipeline consumes.

Corrected on 2026-09-23 (docs/audit/drop_analysis_strahler_cache_2026_09_23.md):
the sweep had reused the Strahler orders of its first threshold for every
later one, through a cache in pyflwdir's stream_order, and the objective it
reported (50 cells, band 50 to 100) was an artefact. With the order recomputed
per threshold, the objective threshold, the start of the first band of three
consecutive thresholds with absolute t below 2, is 120 cells, 0.0951 km
square, and every threshold from 120 to 600 cells passes. Absolute t falls
steadily from 8 at 10 cells to 2.8 at 60 cells and 1.9 at 120 cells. At 120
cells the network has 17 streams, 9 of first order against 8 higher, so the
test has little power there: on a basin of 4334 cells the criterion says where
the law is violated (below about 100 cells) more firmly than where it holds.

The default of 60 cells, 0.0476 km square, is therefore a visual choice, at
half the corrected objective, and does not satisfy the constant-drop law on CA
at 28 m. It is kept as the default because it is the value the manuscript runs
and the Tier E audit used; moving A_c changes the channel cell set and belongs
with the manuscript's input-set decision. The sweep is saved to drop_sweep.csv
and plotted in drop_sweep.png by diagnostics/plot_drop.py.

## Resolution dependence

Rescaling A_c to a cell count assumes the channel-head support area does not
change with resolution, which is the constant-area assumption. A finer DEM
resolves smaller valleys and finer convergence, so the objective threshold need
not equal the rescaled coarse one. The rigorous check is to re-run drop analysis
on the finer DEM and compare its A_c to the rescaled value. Agreement means A_c
is stable across the scale and rescaling is sound. Disagreement means the finer
DEM reveals network structure the coarse one could not, which is itself a
finding. The quick-look figure shows the difference between the two networks
directly.

The 10 m results once recorded here and in the validation log were computed
with the cached orders described above and are withdrawn; the check was not
repeated (2026-09-23).

## References

Broscoe, A. J. (1959). Quantitative analysis of longitudinal stream profiles of
small watersheds. Office of Naval Research Project NR 389-042, Technical Report
18, Department of Geology, Columbia University.

Montgomery, D. R., and Dietrich, W. E. (1988). Where do channels begin? Nature,
336, 232-234.

Montgomery, D. R., and Dietrich, W. E. (1989). Source areas, drainage density,
and channel initiation. Water Resources Research, 25(8), 1907-1918.

Montgomery, D. R., and Dietrich, W. E. (1992). Channel initiation and the
problem of landscape scale. Science, 255, 826-830.

O'Callaghan, J. F., and Mark, D. M. (1984). The extraction of drainage networks
from digital elevation data. Computer Vision, Graphics, and Image Processing,
28, 323-344.

Tarboton, D. G., Bras, R. L., and Rodriguez-Iturbe, I. (1991). On the extraction
of channel networks from digital elevation data. Hydrological Processes, 5(1),
81-100.
