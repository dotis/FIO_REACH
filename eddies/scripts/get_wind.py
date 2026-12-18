"""Download Copernicus Marine L4 hourly wind (0.125 deg) for the box and make daily means.

Usage:
    python scripts/get_wind.py [--start YYYY-MM-DD] [--end YYYY-MM-DD]

Defaults: config period, NRT dataset (starts 2024-06-13). Writes

    data/raw/wind/wind_nrt_<start>_<end>.nc   hourly, as downloaded
    data/raw/wind/wind_daily.nc               daily means of all variables, plus speed

Credentials: `copernicusmarine login` once (stored in ~/.copernicusmarine/, never in the repo).
"""
import argparse

import copernicusmarine as cm
import numpy as np
import pandas as pd
import xarray as xr

from common import RAW, load_cfg
from get_altimetry import time_range

OUT = RAW / "wind"


def main():
    cfg = load_cfg()
    w = cfg["wind"]
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default=cfg["period"]["start"])
    ap.add_argument("--end", default=cfg["period"]["end"])
    a = ap.parse_args()
    first, last = time_range(w["datasets"]["nrt"])
    t0, t1 = max(pd.Timestamp(a.start), first), min(pd.Timestamp(a.end), last)
    OUT.mkdir(parents=True, exist_ok=True)
    fname = f"wind_nrt_{t0:%Y%m%d}_{t1:%Y%m%d}.nc"
    d = w["download_domain"]
    print(f"NRT wind {t0:%Y-%m-%d} to {t1:%Y-%m-%d} -> {fname}")
    if not (OUT / fname).exists():
        cm.subset(dataset_id=w["datasets"]["nrt"], variables=w["variables"],
                  minimum_longitude=d["lon_min"], maximum_longitude=d["lon_max"],
                  minimum_latitude=d["lat_min"], maximum_latitude=d["lat_max"],
                  start_datetime=f"{t0:%Y-%m-%d}T00:00:00", end_datetime=f"{t1:%Y-%m-%d}T23:59:59",
                  output_directory=OUT, output_filename=fname, disable_progress_bar=True)
    ds = xr.open_dataset(OUT / fname)
    ds["speed"] = np.hypot(ds.eastward_wind, ds.northward_wind)
    day = ds.resample(time="1D").mean()
    day["n_hours"] = ds.eastward_wind.notnull().resample(time="1D").sum().astype("int16")
    day.attrs["history_eddies"] = f"daily means of {w['datasets']['nrt']} by scripts/get_wind.py"
    day.to_netcdf(OUT / "wind_daily.nc")
    print("wrote", OUT / "wind_daily.nc", dict(day.sizes))


if __name__ == "__main__":
    main()
