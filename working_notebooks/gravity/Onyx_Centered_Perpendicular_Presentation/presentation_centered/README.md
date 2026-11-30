# Onyx presentation supplement — centered perpendicular tunnel test

This is a forward-model sensitivity and survey detectability test, **not inversion**. The original Onyx_Analysis folder and correction products are unchanged. All observed gravity values are from the earlier provisional DEM-corrected station CSV files. No new correction, station substitution or deletion has been applied.

## Main-slide figures (PNG and vector PDF)
1. **01_survey_geometry** — intended crossing geometry, inferred nominal axes, real station positions and QC flags. The tunnel is not surveyed by this analysis.
2. **06_weighted_gravity_primary** — preferred primary result, with a common numerical color scale but separate base-relative zero for each grid. Flags remain visible.
3. **02_gravity_methods** — all-point IDW, uncertainty-weighted IDW, high-uncertainty exclusion sensitivity. No interpolated estimate replaces a measurement. Unsupported regions are blank. Place this after the main weighted map or in backup.
4. **03_uncertainty** — local weight proxy and largest absolute individual correction scenario, not independent confidence intervals. Show how location and uncertainty affect interpretation.
5. **04_cross_tunnel_profiles** — station observations and physical predictions after identical local-weighted planar background removal. Error bars are projected local uncertainty proxies (not total uncertainty or confidence intervals). All lines are projected to signed distance in the nominal crossing direction. The illustrated central 30 m tunnel has 1.524 m square cross section, 2 m clay layer, lower-host density 2670 kg/m³, air-filled void. These are assumed, not measured.
6. **05_detectability** — model sampled contrast and conditional synthetic recovery with planar background. Shading spans minimum to maximum modeled contrast. Dotted line on the right is the 5% null false-positive target, not a detection-probability benchmark.

## Geometry and tests
Grid 1 line axis 179.28°, inferred tunnel azimuth 89.28° clockwise from north; Grid 2 line axis 19.44°, inferred tunnel azimuth 109.44°. Angles are axial (180° ambiguity). Use the station centroid as nominal intersection, allow ±15° orientation and independent ±1 m east/north offset. Gray band illustrates the maximum radial offset of about 1.4 m, not a geologically mapped confidence corridor. Actual tunnel alignment or center may differ. The same 10/30 m length, 2/6 m clay thickness, 2200/2670 kg/m³ lower-host and 1900 kg/m³ clay assumptions are retained. Depth means center depth; roof is 0.762 m shallower. Each grid has 648 allowed models. Broad comparison uses 864 templates with the original four azimuths and ±3 m E/N center offsets; both searches use 1200 trials per depth/noise/background combination and 5% search-wide empirical false-positive threshold.

| Center depth | Grid 1 median modeled range (µGal) | Grid 2 median modeled range (µGal) | Grid 1 correlated-stress plane recovery | Grid 2 correlated-stress plane recovery |
|---:|---:|---:|---:|---:|
| 5 m | 9.27 | 9.51 | 61.2% | 70.3% |
| 7.5 m | 5.13 | 5.23 | 33.7% | 38.9% |
| 10 m | 2.88 | 2.89 | 17.8% | 20.7% |

These rates are conditional on the modeled tunnel dimensions, correction scenarios, assumed noise covariance and uniform sampling of enumerated alternatives. They are not estimates of the probability a tunnel exists or of field-survey success. Greater recovery is partly due to reduced search penalty and partly due to better sampled geometry. Under correlated-stress + plane, both grids fail the centered/perpendicular detection test: best improvements in chi-square −4.97 (threshold 4.01), −6.51 (threshold 4.33). Every constrained template scores worse than background-only for this criterion. This is not proof of absence: especially at 7.5–10 m, recovery is poor. Grid 1's broad-search score clears its conditional threshold but does not support the intended geometry and should not be presented as a confirmed detection. No inversion is justified or performed.

## Reuse
Extract the supplement. Copy centered_presentation.py into the root of the earlier Onyx_Analysis package (alongside config.json, onyx_forward.py, onyx_uncertainty.py, baseline/, data/ and outputs/). Run the earlier analysis first if map-estimate CSVs do not yet exist. Then run:

    python centered_presentation.py

The script writes only to presentation_centered/. It uses existing modules, baseline CSVs and map CSVs. Edit the script's geometry range and trial count if independently mapped tunnel information becomes available. geometry_configs.json records actual settings. constrained_recovery.csv and broad_recovery.csv preserve trial statistics. cross_tunnel_profiles.csv contains the plotted station data. Selected candidate tables and model summaries permit checking the scenario comparison.

## What to add with field information
A measured tunnel cross-section or photographic/geological evidence (roof depth, width, height, clay thickness, host density), and a survey plan with surveyed tunnel trace if available. Then repeat the same forward model with those ranges; avoid tuning geometry to anomalous stations. If none are available, use an explicitly schematic conceptual cross-section and present this work as a test of survey sensitivity rather than a mapped void.
