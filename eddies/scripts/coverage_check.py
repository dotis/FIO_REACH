"""Measure cloud and mask coverage of a daily ERDDAP grid over the study box.

Usage:
    python scripts/coverage_check.py [dataset_key] [--stride N]

dataset_key is a key under erddap.datasets in config.yaml (default: chl_modis).
Downloads a spatially subsampled cube (default stride 4, about 4 km) for the
study period and prints daily, monthly and composite-window coverage.
Results are only an estimate of cloud cover: subsampling does not change the
fractions much, but rerun with --stride 1 for final numbers.
"""
import argparse
import pathlib
import urllib.request

import pandas as pd
import xarray as xr
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]


def griddap_url(cfg, key, stride):
    ds = cfg["erddap"]["datasets"][key]
    r, p = cfg["region"], cfg["period"]
    # The box edges fall exactly on cell edges of the 1/96 deg grid, and ERDDAP
    # rounds a constraint to the nearest cell centre. Nudging each bound
    # inward by EPS (much less than half a cell) makes it pick the cell inside.
    eps = 0.001
    # ERDDAP latitude axis in these datasets is descending (north to south)
    sel = (
        f"{ds['var']}"
        f"[({p['start']}T00:00:00Z):1:(last)]"
        f"[({r['lat_max'] - eps}):{stride}:({r['lat_min'] + eps})]"
        f"[({r['lon_min'] + eps}):{stride}:({r['lon_max'] - eps})]"
    )
    sel = sel.replace("[", "%5B").replace("]", "%5D")
    return f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.nc?{sel}", ds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset_key", nargs="?", default="chl_modis")
    ap.add_argument("--stride", type=int, default=4)
    a = ap.parse_args()

    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    url, ds = griddap_url(cfg, a.dataset_key, a.stride)
    out = ROOT / "data" / "raw" / f"coverage_{ds['id']}_s{a.stride}.nc"
    if not out.exists():
        print("downloading", url)
        urllib.request.urlretrieve(url, out)

    c = xr.open_dataset(out)[ds["var"]]
    c = c.sel(time=slice(cfg["period"]["start"], cfg["period"]["end"]))
    ocean = c.notnull().any("time")          # pixels valid at least once = water
    n_ocean = int(ocean.sum())
    f = ((c.notnull() & ocean).sum(("latitude", "longitude")) / n_ocean).to_series()

    span = pd.date_range(f.index.min().normalize(), f.index.max().normalize())
    print(f"dataset {ds['id']}:{ds['var']}  grid {dict(c.sizes)}  water pixels {n_ocean}")
    print(f"time steps {len(f)} of {len(span)} calendar days "
          f"({f.index.min():%Y-%m-%d} to {f.index.max():%Y-%m-%d})")
    print(f"daily valid fraction: median {f.median():.2f}, mean {f.mean():.2f}")
    thr = cfg["dineof"]["min_daily_coverage"]
    print(f"days below DINEOF threshold ({thr:.0%}): {(f < thr).sum()}")
    print("monthly mean of daily valid fraction:")
    print(f.resample("MS").mean().round(2).to_string())
    for w in (7, 8):
        any_valid = c.notnull().resample(time=f"{w}D", origin="start").max()
        fw = ((any_valid & ocean).sum(("latitude", "longitude")) / n_ocean).to_series()
        print(f"{w}-day composite valid fraction: median {fw.median():.2f}, "
              f"10th percentile {fw.quantile(0.1):.2f}")
    pv = c.notnull().mean("time").where(ocean)
    print(f"per-pixel fraction of days valid: median {float(pv.median()):.2f}")


if __name__ == "__main__":
    main()
