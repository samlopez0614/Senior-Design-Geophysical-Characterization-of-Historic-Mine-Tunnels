# Initial results using supplied corrected CSVs

These values depend on config.json assumptions; they are not a calibrated accuracy estimate or geological interpretation.

| Metric | Grid 1 | Grid 2 |
|---|---:|---:|
| Observed stations | 55.00 | 55.00 |
| QC flags | 17.00 | 10.00 |
| Excluded from C only | 10.00 | 2.00 |
| Median repeat SD (µGal) | 3.60 | 2.79 |
| Median local weight proxy (µGal) | 8.83 | 7.26 |

## GRID1

Common held-out line targets (only supported locations):
- A | All stations, unweighted: 35.61 µGal RMSE on 29 common held-out stations.
- B | Uncertainty-weighted: 34.28 µGal RMSE on 29 common held-out stations.
- C | Exclusion sensitivity: 34.69 µGal RMSE on 29 common held-out stations.

Median sampled tunnel peak-to-peak contrast and conditional detection under correlated stress + planar background:
- 5 m center depth: 9.25 µGal; 29.8% detected, 29.8% detected and correct depth bin.
- 7.5 m center depth: 5.03 µGal; 14.2% detected, 0.0% detected and correct depth bin.
- 10 m center depth: 2.79 µGal; 10.2% detected, 0.0% detected and correct depth bin.
- Observed best score exceeds the conditional null threshold: True.

## GRID2

Common held-out line targets (only supported locations):
- A | All stations, unweighted: 17.38 µGal RMSE on 31 common held-out stations.
- B | Uncertainty-weighted: 17.89 µGal RMSE on 31 common held-out stations.
- C | Exclusion sensitivity: 17.33 µGal RMSE on 31 common held-out stations.

Median sampled tunnel peak-to-peak contrast and conditional detection under correlated stress + planar background:
- 5 m center depth: 9.87 µGal; 42.0% detected, 42.0% detected and correct depth bin.
- 7.5 m center depth: 5.20 µGal; 18.2% detected, 0.0% detected and correct depth bin.
- 10 m center depth: 2.86 µGal; 10.2% detected, 0.0% detected and correct depth bin.
- Observed best score exceeds the conditional null threshold: False.

Grid 1 exceeds the conditional null threshold, but poor held-out prediction, unresolved systematic effects, and an uncalibrated covariance prevent a definitive detection. Grid 2 does not exceed it. At 7.5–10 m, low recovery means nondetection cannot rule out a tunnel. No inversion recommended yet.

Four unit tests passed and the complete CSV-based analysis ran on both grids. Optional fresh raw reduction not executed in this environment; it uses the unchanged supplied engine.
