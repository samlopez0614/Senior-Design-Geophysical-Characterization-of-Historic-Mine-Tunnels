"""Onyx microgravity: reproducible input audit and GPS/DEM registration.

This is stage 1, not a complete gravity reduction. It deliberately does NOT
apply drift, free-air, Bouguer, or terrain corrections until datums and
instrument processing are validated.

Usage:
  python gravity_processing.py --data-dir /path/to/data --output-dir results
Dependencies: numpy, pandas, rasterio, pyproj, matplotlib
"""
from __future__ import annotations
import argparse
from pathlib import Path
import re
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
import matplotlib.pyplot as plt

GRID_FILES = {"grid1": "../../Data/Gravity data/cg5_1/T095927.TXT", "grid2": "../../Data/Gravity data/cg5_2/T095903.TXT"}
GPS_FILE = "../../Data/DGPS data/onyx_101726.csv"
DEM_FILE = "../../Data/DEM data/Onyx_Merged_025m_UTM13N.tif"
COLUMNS = ["line", "station", "cg5_alt", "gravity_mgal", "sd_mgal", "tilt_x", "tilt_y", "temp", "tide", "duration_s", "rejected", "time", "excel_datetime", "terrain", "date"]

def read_cg5(path: Path) -> tuple[pd.DataFrame, dict]:
    """Preserve every CG-5 observation and metadata; no averaging or filtering."""
    records, metadata = [], {}
    for line_number, raw in enumerate(path.read_text(errors="replace").splitlines(), 1):
        stripped = raw.strip()
        if stripped.startswith("/"):
            m = re.match(r"/\s*([^:]+):\s*(.*)", stripped)
            if m:
                metadata[m.group(1).strip()] = m.group(2).strip()
            continue
        fields = stripped.split()
        if len(fields) != 15:
            continue
        try:
            values = [float(v) for v in fields[:11]]
            records.append(dict(zip(COLUMNS, values + fields[11:])))
            records[-1]["source_line"] = line_number
        except ValueError:
            continue
    if not records:
        raise ValueError(f"No CG-5 records parsed from {path}")
    df = pd.DataFrame(records)
    df[["line", "station", "duration_s", "rejected"]] = df[["line", "station", "duration_s", "rejected"]].astype(int)
    df["timestamp"] = pd.to_datetime(df["date"] + " " + df["time"], errors="coerce")
    df["is_base"] = df["line"] == 0
    df["qc_high_sd"] = df["sd_mgal"] > 0.05  # exploratory flag, not a hard rejection
    df["qc_large_tilt"] = (df[["tilt_x", "tilt_y"]].abs() > 100).any(axis=1)
    return df, metadata

def read_gps(path: Path) -> pd.DataFrame:
    gps = pd.read_csv(path)
    required = ["Name", "Longitude", "Latitude", "Ellipsoidal height"]
    if gps[required].isna().any().any():
        raise ValueError("Missing required GPS names, coordinates, or ellipsoidal heights")
    gps["grid"] = gps["Name"].str.extract(r"^(grid[12])_")
    gps["sequential_station"] = pd.to_numeric(gps["Name"].str.extract(r"^grid[12]_(\d+)$")[0], errors="coerce")
    return gps

def sample_dem(gps: pd.DataFrame, dem_path: Path) -> tuple[pd.DataFrame, dict]:
    result = gps.copy()
    with rasterio.open(dem_path) as dem:
        transformer = Transformer.from_crs("EPSG:4326", dem.crs, always_xy=True)
        x, y = transformer.transform(result["Longitude"].to_numpy(), result["Latitude"].to_numpy())
        result["dem_x"] = x
        result["dem_y"] = y
        samples = np.ma.asarray(list(dem.sample(zip(x, y), masked=True)))[:, 0]
        result["dem_z"] = samples.filled(np.nan) if np.ma.isMaskedArray(samples) else samples
        result["gps_minus_dem_m"] = result["Ellipsoidal height"] - result["dem_z"]
        metadata = {"crs": str(dem.crs), "resolution": dem.res, "bounds": tuple(dem.bounds), "nodata": dem.nodata}
    return result, metadata

def align_dem_to_gps(dem_heights, gps_heights):
    """
    Calculate the median vertical offset between GPS and DEM elevations.

    Both inputs must contain elevations in meters sampled at
    corresponding geographic locations.
    """

    dem = np.asarray(dem_heights, dtype=float)
    gps = np.asarray(gps_heights, dtype=float)

    valid = np.isfinite(dem) & np.isfinite(gps)

    if not np.any(valid):
        raise ValueError("No valid GPS and DEM elevation pairs.")

    # Median vertical difference between GPS and DEM
    vertical_shift = np.median(gps[valid] - dem[valid])

    # Residual difference after alignment
    residuals = gps - (dem + vertical_shift)

    return vertical_shift, residuals
    
def make_alignment_figure(gps: pd.DataFrame, path: Path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for grid, group in gps.groupby("grid"):
        if grid not in GRID_FILES:
            continue
        axes[0].scatter(group["dem_x"], group["dem_y"], s=13, label=grid)
        axes[1].scatter(group["dem_z"], group["Ellipsoidal height"], s=13, label=grid)
    axes[0].set(xlabel="DEM easting (m)", ylabel="DEM northing (m)", title="GPS station locations")
    axes[0].set_aspect("equal", adjustable="datalim")
    axes[1].set(xlabel="DEM elevation (m)", ylabel="GPS ellipsoidal height (m)", title="Vertical-reference comparison")
    for ax in axes:
        ax.legend()
        ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).parent)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    gps, dem_meta = sample_dem(read_gps(args.data_dir / GPS_FILE), args.data_dir / DEM_FILE)
    gps.to_csv(args.output_dir / "gps_dem_alignment.csv", index=False)
    make_alignment_figure(gps, args.output_dir / "gps_dem_alignment.png")
    print("DEM:", dem_meta)
    print("GPS/DEM differences by grid (m):")
    print(gps.groupby("grid")["gps_minus_dem_m"].agg(["count", "median", "std", "min", "max"]).to_string())
    for grid, filename in GRID_FILES.items():
        obs, meta = read_cg5(args.data_dir / filename)
        obs.to_csv(args.output_dir / f"{grid}_cg5_readings_qc.csv", index=False)
        print(f"\n{grid}: {len(obs)} readings, {obs.is_base.sum()} base readings; "
              f"high-SD={obs.qc_high_sd.sum()}, large-tilt={obs.qc_large_tilt.sum()}")
        print("Instrument S/N:", meta.get("Instrument S/N", "unknown"))
        station_counts = obs.loc[~obs.is_base].groupby("line")["station"].nunique()
        print("Unique stations by line:", station_counts.to_dict())
    print("\nStage 1 complete. No gravity corrections applied.")

if __name__ == "__main__":
    main()
