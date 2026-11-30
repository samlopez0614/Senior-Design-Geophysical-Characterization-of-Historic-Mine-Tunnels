# Onyx microgravity reduction and audit

**Start with `Onyx_Gravity_Corrections.ipynb`.** This is a replacement workflow for both October 17 grids. It does not alter the supplied files or a GitHub repository. The example results are provisional relative gravity, not final anomalies or a tunnel interpretation.

## Run it

Extract the ZIP. Put both CG-5 exports, the RTK CSV, and the profile DEM in a `data/` folder beside the notebook, or change `DATA_DIR`. The 0.25 m raster is optional and is audited only. If you have both the original and numbered copy of an input, keep one or pass explicit paths to `run`. Use the same Python environment for package installation and Jupyter. Python 3.12 was used for validation.

```bash
python -m pip install -r requirements.txt
python -m jupyterlab Onyx_Gravity_Corrections.ipynb
```

Or run the CLI directly. For a repo with both the survey and profile data below `Data/`, pass its path to `--data-dir`.

```bash
python onyx_reduce.py --data-dir data --output results
python -m unittest -v
```

`example_results/` contains a run on the supplied files, including reading- and station-level CSVs, candidate mapping CSVs, QA JSON, and PNG figures. Intermediate readings retain the raw line and station labels, timestamp and source row. The station tables expose every term in the reduction and keep the gravity columns in mGal. The 3D z-axis is gravity, not terrain height or tunnel depth.

## What was inconsistent

| Uploaded file | Finding and change |
| --- | --- |
| `1_Corrections_DEM_Alignment(2).ipynb` | The setup uses undefined `GPS_FILE`, `DEM_`, and `PROJECT_DIR` before assignment. Stored outputs show a NameError and later a missing results CSV. The code also requests a reading-level gravity column from the station table. Inputs and outputs now have one shared contract. |
| `Grid2_Corrections_DEM_Alignment_Refined(3).ipynb` | The notebook runs processing before path validation, then runs it a second time. Hard-coded repo layout differs from other files. The notebook's residual-column detection selected the unshifted GPS-minus-DEM column in one cell, while a later cell correctly used the aligned residual. The replacement uses distinct, explicit fields. |
| `no_corrections(1).ipynb` | The final Grid 2 readings are already line 0, station 1 in the supplied dump, so do not relabel them. This notebook shifts all line-4 station IDs by one in place, unlike the first-pass script, which leaves them unmatched. Preserve raw IDs and record a separate, reviewable join. Subtracting a first-station reading for a comparison plot is not drift correction. |
| `Untitled(1).ipynb` | It successfully wrote a file, but did not validate valid-data overlap at survey points before or after reprojection. The supplied 0.25 m file has 0/112 valid interpolated survey/base elevations. Stations are inside the bounding rectangle but in a NoData area. Its output pixel size is not proof of source resolution. Rebuild only after locating source LiDAR tiles that actually cover the GPS locations and checking masks before and after warping. The raw source tiles and acquisition metadata are not included, so the reason the mosaic is missing data at the site is unverified. |
| `gravity_processing(4).py` | Intended as input audit only, but its default 0.25 m DEM does not cover the stations with valid elevations. Masked-array stacking and NoData handling in a sampling loop are fragile. The new code explicitly reads raster masks, checks units/CRS, uses pixel-center bilinear interpolation, and rejects an invalid working DEM rather than aligning its sentinel values. |
| `grid2_first_pass(3).py` | Its standalone entry point passes two arguments to a four-argument function. The code models apparent base drift and free-air only, and its straight sequential station join may reverse even lines. The replacement has one engine for both grids and tests the join alternative separately. |

## Station and base assignments

- Grid 1 is `T095927` (S/N 40353), with 194 CG-5 readings including 11 base readings. Grid 2 is `T095903` (S/N 41422), with 181 readings including 9 base readings. Both have 55 unique survey labels, all mapped provisionally.
- GPS station coordinates alternate acquisition direction between odd and even lines. The CG-5 readings generally trend toward lower gravity as station number increases on both grids. Together these support a candidate in which the CG-5 numbered stations in one spatial direction, so GPS indices on lines 2 and 4 are reversed. The straight sequential comparison changes simple Bouguer at fixed GPS sites by up to **0.367 mGal on Grid 1** and **0.574 mGal on Grid 2**. This is a diagnostic, not independent proof of the map. Confirm direction and labels from field notes.
- Grid 2 line 4 has raw labels 1–10, then a late occupation logged as 0, with median 3929.554 mGal. The candidate treats 0 as the missing downhill end (ordinal 1, GPS `grid2_44`) and 10 as the uphill end (ordinal 11, GPS `grid2_34`). The late timestamp does not prove where it was measured. Do not automatically infer 0 is GPS 34 or interpret a low from this line without verification. Edit a copy of `example_results/grid2_station_map.csv` and pass `--grid2-map path/to/map.csv` or change the notebook inputs. Same option for Grid 1.
- The model assumes line 0/station 0 and line 0/station 1 are repeated occupations of each grid's own physical base. It interpolates the medians over time and subtracts the modeled base at each observation before taking survey station medians. This estimates the **residual linear base change in the recorded values**, not the intrinsic meter drift. There is no mid-survey tie to test nonlinearity. It keeps all repeats unless you explicitly select the flags for exclusion. Grid 1 opening readings include a 0.030 mGal range. Using only the three later opening readings instead changes the estimated base difference by 0.001 mGal. On the recorded GRAV values, the base difference is −0.0005 mGal for Grid 1 and +0.140 mGal for Grid 2.
- Grid 1's header says tide correction was OFF and includes an onboard drift parameter of −0.531. Grid 2's supplied header omits both settings. Do not reapply internal drift or assume the exported TIDE values are already reflected in GRAV on both meters. The meter header reports GMT diff 5 and a different nominal location from the GPS. The RTK log shows UTC−06:00. Confirm meter clock settings and independently validate the tide model/sign. A hypothetical addition of TIDE would change base differences to −0.0725 and +0.069 mGal and change individual simple Bouguer values by up to 0.016 and 0.014 mGal. This is a sensitivity check, not the default correction.
- The base coordinates and zeros are separate. Do not merge the grids on a single gravity scale without a verified tie. The listed GNSS antenna height is not the CG-5 sensor height. Use RTK point heights as ground only once you confirm that the Reach export had already reduced for the antenna offset.

## Equations and sign convention

Every delta below is survey station minus its grid base. Height is positive upward and gravity is positive downward. Ground height comes from RTK. Sensor height equals ground height plus the CG-5 sensing element's elevation above the ground, not the tripod or GNSS antenna height. The illustrative 0.30 m setup height is not measured. Equal sensor heights cancel from differential free-air but still enter DEM geometry. A 0.10 m error in the difference between survey and base sensor heights means 0.03086 mGal of free-air error before terrain.

1. **Drift**. Subtract the linearly interpolated base value, conditional on tide handling.
2. **Free-air**. Add `0.3086 × Δh_sensor` mGal. Also subtract the difference in WGS84 normal gravity at the station and base latitudes (Somigliana formula). This is a local reduction, not absolute gravity or an ellipsoidal gravity disturbance.
3. **Simple Bouguer**. Subtract `2πGρ × Δh_ground × 10^5` mGal. Use ground height for rock thickness, not sensor height. At 2670 kg/m³ the coefficient is about 0.112 mGal/m. The density is a starting assumption, not measured rock density. Try a second density with `--density`; both slab and terrain scale with density.
4. **Terrain**. At each observation location, build signed prisms from its horizontal plane at RTK ground height to the aligned DEM, with density +ρ for surplus rock, −ρ for a deficit. Evaluate at RTK ground plus sensor height. Harmonica expects `(west, east, south, north, bottom, top)` with ascending vertical bounds, metres, and kg/m³. `g_z` returns **downward acceleration in mGal** even though its z coordinates point upward. Subtract Δ of the modeled relief-only field from simple Bouguer. Do not subtract a second full DEM-to-datum mass model after applying the slab. Positive-density relief can pull up or down depending on its position relative to the sensor, so do not force all relative terrain add-ons positive.
5. **Interpret after QC**. No upward continuation or regional detrending is applied. Upward continuation would attenuate short wavelengths and does not replace these acquisition-height or topography corrections.

See [Fatiando discussion #104](https://github.com/orgs/fatiando/discussions/104), [Harmonica topographic correction guide](https://www.fatiando.org/harmonica/latest/user_guide/topographic_correction.html), [prism API](https://www.fatiando.org/harmonica/latest/api/generated/harmonica.prism_gravity.html), [v0.7.0 source](https://github.com/fatiando/harmonica/blob/v0.7.0/harmonica/_forward/prism_gravity.py), and the [Scintrex CG‑5 manual](https://scintrexltd.com/wp-content/uploads/2017/02/CG-5-Manual-Ver_8.pdf). Fatiando discusses complete topographic mass removal relative to a theoretical Earth. This implementation adapts its prism and density-contrast concepts to a **local, differential** slab-plus-relief reduction. It is not a complete regional topographic correction.

## Is the DEM good enough?

The profile raster is EPSG:26913, with 0.914 m cell spacing and valid samples at all 112 GPS points. After removing a per-grid median GPS-minus-DEM offset of −13.230 m and −13.259 m, the residual RMSE is 0.068 m on each grid; max absolute residuals are 0.154 and 0.176 m. The shift is an empirical registration, not a vertical datum transformation. The GeoTIFF does not specify a vertical CRS or band units. This run assumes metre elevations, and the comparison supports that scale, but native resolution, elevation type, and source epoch still need metadata.

| Terrain diagnostic | Grid 1 (mGal) | Grid 2 (mGal) |
| --- | ---: | ---: |
| Base-relative terrain add-on range | −0.0201 to +0.0572 | −0.0167 to +0.0286 |
| Maximum change from averaging near DEM to ~1.83 m | 0.0069 | 0.0129 |
| Maximum change from averaging near DEM to ~3.66 m | 0.0219 | 0.0284 |
| Maximum change from ±0.10 m DEM shift | 0.0048 | 0.0042 |
| Largest change from adding the last valid shell | 0.0051 | 0.0071 |

The near zone uses native cells. Outer rectangular shells use disjoint block-average prisms, reaching about 380 m half-width around each grid center with full valid coverage within that footprint. The outermost shell measures sensitivity to **added coverage inside the raster**, not the total unmodeled far-field. Small changes on 2× coarsening support using the profile DEM for preliminary work. Larger changes on 4× coarsening show that near-zone resolution matters at a 0.020 mGal target. Neither result proves subpixel accuracy, complete terrain removal, or tunnel detectability. The alignment RMSE alone corresponds to about 0.013 mGal on the simple Bouguer elevation slope **if** DEM heights were substituted for GPS, which this code does not do. Do not treat that number as the terrain model uncertainty.

Before interpreting the smallest features, verify the field map and bases, verify tides and sensor heights, retrieve the original ground-classified LiDAR and metadata, check horizontal registration with independent control, and extend the far-field model with overlapping terrain to see if the remaining differential signal is stable.
