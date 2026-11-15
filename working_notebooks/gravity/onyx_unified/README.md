# Onyx unified microgravity project — provisional workflow

Copy the uploaded TXT, GPS CSV, and DEM TIFF files into the **parent** directory of this folder (or adjust `DATA` in notebooks). Run `pip install -r requirements.txt`, then notebooks 01, 02, 03 in order. The notebooks and module use the uploaded filenames with `(1)` suffixes; rename constants in `onyx_processing.py` if your repository names differ.

## Current data audit
- `Onyx_Merged_025m_UTM13N.tif`: **0/112 GPS locations have valid raster elevations**. Do not use this DEM for terrain correction as provided. Pixel size is 0.25 m, not demonstrated native accuracy.
- `Onyx_Profile_Merged_DEM_UTM13N(1).tif`: 112/112 valid; ~0.9143 m pixels; GPS ellipsoidal minus DEM median = -13.24085 m; median-centered RMSE ~0.08291 m. This does NOT prove a vertical datum conversion or absolute accuracy.
- Original 3 m EPSG:6430 tiles provided individually do not cover sampled GPS points; check for missing source tile(s) and mosaic provenance.
- Grid 1: 194 CG-5 readings, 55 non-base unique station IDs; apparent base median change ~-0.0005 mGal.
- Grid 2: 181 CG-5 readings, 55 non-base unique station IDs; apparent base median change ~+0.1400 mGal. This may include tides, instrument drift, and/or a change in physical base location; do not label it pure instrument drift.
- Each grid has 56 GPS names. GPS mapping is sequential **assumption**, not verified against field log. Grid 2 line 4 station 0 is intentionally left unmatched; do not treat as a base reading.

## Before defensible complete Bouguer/terrain anomaly maps
1. Verify both physical base occupations, instrument internal drift settings and CG-5 calibration, whether gravity values have already been corrected, and whether the exported tide column is applied. Grid 1 explicitly says Tide Correction: NO.
2. Resolve grid 2 base apparent change and confirm whether the initial and final base occupations share identical gravimeter height.
3. Obtain field station↔GPS lookup (especially grid 2 line 4) and sensor-height-to-GPS-marker offsets. RTK ellipsoidal heights are not automatically instrument heights.
4. Determine DEM vertical datum/geoid, LiDAR source/native resolution, classification and bare-earth quality, and whether 0.914 m DEM was resampled from 3 m source.
5. Compute station-centered terrain corrections using validated DEM geometry and density, consistent gravity sign conventions, near-field treatment, integration radius and sensitivity to DEM height, horizontal registration, density, and extent. No such corrections are claimed here.
6. Estimate error budget (station repeatability, drift/tides, vertical/horizontal registration, terrain/density), then detrend and interpret residuals separately for the two grids.

**Why no 3D continuous anomaly surface?** The provided station-to-GPS association is provisional. The notebooks generate colored 3D station scatter plots, not unsupported interpolated geology. Relative slab-corrected points are illustrative only.
