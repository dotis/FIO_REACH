"""Download daily DUACS L4 altimetry (Copernicus Marine) for the eddy work.

Usage:
    python scripts/get_altimetry.py [--start YYYY-MM-DD] [--end YYYY-MM-DD] [--dry-run]

Defaults come from config.yaml (period, altimetry.*). The script uses the
reprocessed "MY" dataset for the part of the period it covers, and the
near-real-time "NRT" dataset for the rest. Both are 0.125 deg daily grids with
the same variables. It writes:

    data/raw/altimetry/duacs_<source>_<start>_<end>.nc   (one file per source)
    data/raw/altimetry/duacs_daily_merged.nc              (MY + NRT, with 'source' per day)

Credentials: run `copernicusmarine login` once. This stores them in
~/.copernicusmarine/. Never put credentials in this repo.
"""
import argparse
import pathlib

import copernicusmarine as cm
import numpy as np
import pandas as pd
import xarray as xr
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "altimetry"


def time_range(dataset_id):
    """Return (first, last) available day of a Copernicus Marine dataset."""
    cat = cm.describe(dataset_id=dataset_id, disable_progress_bar=True)
    for prod in cat.products:
        for ds in prod.datasets:
            if ds.dataset_id != dataset_id:
                continue
            for svc in ds.versions[-1].parts[0].services:
                for var in svc.variables:
                    for co in var.coordinates:
                        if co.coordinate_id == "time":
                            to_day = lambda ms: pd.Timestamp(ms, unit="ms").normalize()
                            return to_day(co.minimum_value), to_day(co.maximum_value)
    raise RuntimeError(f"no time axis found for {dataset_id}")


def main():
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    alt = cfg["altimetry"]
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default=cfg["period"]["start"])
    ap.add_argument("--end", default=cfg["period"]["end"])
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    start, end = pd.Timestamp(a.start), pd.Timestamp(a.end)
    OUT.mkdir(parents=True, exist_ok=True)

    # Split the period: MY up to its last day, NRT after it.
    my_first, my_last = time_range(alt["datasets"]["my"])
    nrt_first, nrt_last = time_range(alt["datasets"]["nrt"])
    print(f"MY  available {my_first:%Y-%m-%d} to {my_last:%Y-%m-%d}")
    print(f"NRT available {nrt_first:%Y-%m-%d} to {nrt_last:%Y-%m-%d}")
    pieces = []
    if start <= my_last:
        pieces.append(("my", max(start, my_first), min(end, my_last)))
    nrt_start = max(start, my_last + pd.Timedelta(days=1), nrt_first)
    if nrt_start <= min(end, nrt_last):
        pieces.append(("nrt", nrt_start, min(end, nrt_last)))

    d = alt["download_domain"]
    files = []
    for src, t0, t1 in pieces:
        fname = f"duacs_{src}_{t0:%Y%m%d}_{t1:%Y%m%d}.nc"
        print(f"{src}: {t0:%Y-%m-%d} to {t1:%Y-%m-%d} -> {fname}")
        cm.subset(
            dataset_id=alt["datasets"][src],
            variables=alt["variables"],
            minimum_longitude=d["lon_min"], maximum_longitude=d["lon_max"],
            minimum_latitude=d["lat_min"], maximum_latitude=d["lat_max"],
            start_datetime=f"{t0:%Y-%m-%d}T00:00:00",
            end_datetime=f"{t1:%Y-%m-%d}T23:59:59",
            output_directory=OUT, output_filename=fname,
            overwrite=True, dry_run=a.dry_run, disable_progress_bar=True,
        )
        files.append((src, OUT / fname))

    if a.dry_run or not files:
        return

    parts = []
    for src, f in files:
        ds = xr.open_dataset(f)
        ds["source"] = ("time", np.full(ds.sizes["time"], src.upper(), dtype="<U3"))
        parts.append(ds)
    merged = xr.concat(parts, dim="time").sortby("time")
    merged["source"].attrs["long_name"] = "DUACS stream: MY (reprocessed) or NRT"
    merged.attrs["history_eddies"] = (
        "Merged by FIO_REACH/eddies/scripts/get_altimetry.py from "
        + ", ".join(alt["datasets"][s] for s, _ in files))
    out = OUT / "duacs_daily_merged.nc"
    merged.to_netcdf(out)
    print(f"wrote {out}: {dict(merged.sizes)}, "
          f"{merged.time.values[0]!s:.10} to {merged.time.values[-1]!s:.10}")


if __name__ == "__main__":
    main()
