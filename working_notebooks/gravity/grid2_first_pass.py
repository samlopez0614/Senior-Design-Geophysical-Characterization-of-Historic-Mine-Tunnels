"""Onyx Grid 2: first-pass, *provisional* relative microgravity analysis.

This script intentionally does not apply Bouguer/terrain/tide corrections.
It checks the survey, estimates linear base drift, and plots preliminary
relative gravity and a GPS/DEM alignment audit.

Run:
    python grid2_first_pass.py --data-dir /path/to/data --output-dir results/grid2

Dependencies: numpy, pandas, matplotlib, rasterio, pyproj.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from gravity_processing import read_cg5, read_gps, sample_dem, align_dem_to_gps


def linear_base_drift(obs):
    """Estimate additive linear instrumental drift from line-0 base readings.

    Assumes all line-0 observations are the SAME physical base and that the
    recorded GRAV field has not already had equivalent base drift removed.
    Tide remains unresolved: this is apparent base change, not proven drift.
    """
    base = obs.loc[obs.is_base].copy().sort_values('timestamp')
    if base.empty or base.station.nunique() < 2:
        raise ValueError('Need initial and final base observations')
    initial = base.loc[base.station == 0]
    final = base.loc[base.station == 1]
    if initial.empty or final.empty:
        raise ValueError('Expected initial base line=0 station=0, final base line=0 station=1')
    t0 = initial.timestamp.mean()
    t1 = final.timestamp.mean()
    g0 = initial.gravity_mgal.median()
    g1 = final.gravity_mgal.median()
    elapsed_h = (t1 - t0).total_seconds() / 3600
    if elapsed_h <= 0:
        raise ValueError('Invalid base observation times')
    rate = (g1 - g0) / elapsed_h
    result = obs.copy()
    result['hours_since_initial_base'] = (result.timestamp - t0).dt.total_seconds() / 3600
    result['estimated_base_change_mgal'] = rate * result.hours_since_initial_base
    result['gravity_drift_corrected_mgal'] = result.gravity_mgal - result.estimated_base_change_mgal
    result['gravity_relative_to_initial_base_mgal'] = result.gravity_drift_corrected_mgal - g0
    return result, dict(g_initial=float(g0), g_final=float(g1),
                        base_change_mgal=float(g1-g0), rate_mgal_per_hour=float(rate),
                        initial_base_time=str(t0), final_base_time=str(t1))


def provisional_station_number(line, station):
    """Provisional GPS mapping for lines 1,2,3,5 ONLY.

    Assumes GPS names grid2_1..55 are ordered by line then by station 1..11.
    Grid 2 line 4 contains a station 0 and only stations 0..10, so it is
    deliberately left unmatched pending the field-book check.
    """
    if line not in (1, 2, 3, 5) or not 1 <= station <= 11:
        return np.nan
    return (line - 1) * 11 + station

def run(
    data_dir: Path,
    gps_file: Path,
    dem_file: Path,
    output_dir: Path):
    output_dir.mkdir(parents=True, exist_ok=True)
    obs, metadata = read_cg5(data_dir / 'T095903.TXT')
    corrected, drift = linear_base_drift(obs)
    corrected.to_csv(output_dir / 'grid2_all_readings_drift_qc.csv', index=False)
    print('Grid 2 CG-5 metadata:', metadata)
    print('Apparent linear base drift:', drift)
    print('NOTE: confirm tide correction and internal CG-5 drift settings before final reduction.')

    # Aggregate corrected repeats by station; do not discard QC flags silently.
    survey = corrected.loc[~corrected.is_base].copy()
    stations = survey.groupby(['line', 'station'], as_index=False).agg(
        gravity_relative_mgal=('gravity_relative_to_initial_base_mgal', 'median'),
        gravity_uncorrected_mgal=('gravity_mgal', 'median'),
        n_readings=('gravity_mgal', 'size'),
        mean_sd_mgal=('sd_mgal', 'mean'),
        any_high_sd=('qc_high_sd', 'any'),
        any_large_tilt=('qc_large_tilt', 'any'),
        first_timestamp=('timestamp', 'min'),
    )
    stations['gps_station_number_provisional'] = [
        provisional_station_number(int(l), int(s))
        for l, s in zip(stations.line, stations.station)
    ]

    gps = read_gps(gps_file)
    gps2 = gps.loc[(gps.grid == 'grid2') & gps.sequential_station.notna()].copy()
    gps2['gps_station_number_provisional'] = gps2.sequential_station
    gps2 = gps2[['gps_station_number_provisional','Name','Longitude','Latitude','Ellipsoidal height']]
    stations = stations.merge(gps2, on='gps_station_number_provisional', how='left', validate='many_to_one')

    # DEM registration using all valid grid-2 GPS stations, not just mapped gravity readings.
    gps_dem, dem_info = sample_dem(
    gps.loc[gps.grid == 'grid2'].copy(),
    dem_file)
    shift, residual = align_dem_to_gps(gps_dem.dem_z, gps_dem['Ellipsoidal height'])
    gps_dem['dem_shift_m'] = shift
    gps_dem['dem_aligned_z_m'] = gps_dem.dem_z + shift
    gps_dem['gps_minus_aligned_dem_m'] = residual
    gps_dem.to_csv(output_dir / 'grid2_gps_dem_alignment.csv', index=False)
    print(f'Grid 2 GPS/DEM median shift = {shift:.5f} m; residual std = {np.nanstd(residual):.5f} m')
    print('DEM:', dem_info)

    # First-pass *free-air-only* correction using height DIFFERENCES. The constant
    # ellipsoidal/orthometric offset cancels when subtracting a reference height.
    # A sensor height correction may still be needed.
    ref = float(gps2['Ellipsoidal height'].median())
    stations['height_relative_to_reference_m'] = stations['Ellipsoidal height'] - ref
    stations['fac_relative_mgal'] = 0.3086 * stations.height_relative_to_reference_m
    stations['gravity_free_air_only_mgal'] = stations.gravity_relative_mgal + stations.fac_relative_mgal
    stations['gps_match_status'] = np.where(stations.Name.notna(), 'PROVISIONAL', 'UNMATCHED')
    stations.to_csv(output_dir / 'grid2_station_first_pass.csv', index=False)
    print('GPS mapping: PROVISIONAL for lines 1,2,3,5; line 4 intentionally UNMATCHED.')

    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    b = corrected.loc[corrected.is_base]
    axes[0,0].scatter(b.timestamp, b.gravity_mgal, c='black', s=30)
    axes[0,0].plot(b.timestamp, b.estimated_base_change_mgal + drift['g_initial'], color='tab:orange')
    axes[0,0].set(title='Base observations and linear apparent drift', ylabel='CG-5 gravity (mGal)')
    for line, sub in stations.groupby('line'):
        sub = sub.sort_values('station')
        axes[0,1].plot(sub.station, sub.gravity_relative_mgal, 'o-', label=f'Line {line}')
    axes[0,1].set(title='Drift-corrected relative gravity (no terrain correction)', xlabel='CG-5 station', ylabel='Relative gravity (mGal)')
    axes[0,1].legend(fontsize=8)
    axes[1,0].scatter(gps_dem.dem_x, gps_dem.dem_y, c=gps_dem['Ellipsoidal height'], s=35)
    axes[1,0].set(title='Grid 2 GPS survey geometry', xlabel='UTM easting (m)', ylabel='UTM northing (m)')
    axes[1,0].set_aspect('equal', adjustable='datalim')
    axes[1,1].scatter(gps_dem.sequential_station, gps_dem.gps_minus_aligned_dem_m, s=20)
    axes[1,1].axhline(0, color='black', lw=1)
    axes[1,1].set(title='GPS minus vertically aligned DEM', xlabel='GPS sequential station', ylabel='Elevation residual (m)')
    for ax in axes.flat:
        ax.grid(alpha=0.25)
    fig.savefig(output_dir / 'grid2_first_pass_qc.png', dpi=180)
    plt.close(fig)
    print('Saved results in:', output_dir.resolve())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-dir', type=Path, default=Path(__file__).parent)
    p.add_argument('--output-dir', type=Path, default=Path('results/grid2'))
    a = p.parse_args()
    run(a.data_dir, a.output_dir)
