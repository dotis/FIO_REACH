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


def q(sel):
    return sel.replace("[", "%5B").replace("]", "%5D")


def available_times(cfg, ds):
    """Times on the server from period.start to period.end (cheap axis-only request)."""
    p = cfg["period"]
    url = (f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.csv0?"
           + q(f"time[({p['start']}T00:00:00Z):1:(last)]"))
    with urllib.request.urlopen(url, timeout=300) as r:
        t = pd.to_datetime(r.read().decode().split(), utc=True).tz_localize(None)
    return t[t <= pd.Timestamp(p["end"]) + pd.Timedelta(days=1)]


def griddap_url(cfg, ds, stride, t0, t1):
    r = cfg["region"]
    # The box edges fall exactly on cell edges of the 1/96 deg grid, and ERDDAP
    # rounds a constraint to the nearest cell centre. Nudging each bound
    # inward by EPS (much less than half a cell) makes it pick the cell inside.
    eps = 0.001
    # ERDDAP latitude axis in these datasets is descending (north to south)
    sel = (
        f"{ds['var']}"
        f"[({t0:%Y-%m-%dT%H:%M:%SZ}):1:({t1:%Y-%m-%dT%H:%M:%SZ})]"
        f"[({r['lat_max'] - eps}):{stride}:({r['lat_min'] + eps})]"
        f"[({r['lon_min'] + eps}):{stride}:({r['lon_max'] - eps})]"
    )
    return f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.nc?{q(sel)}"


def download(cfg, ds, stride, chunk_days):
    """Download the box in time chunks (large single requests time out with HTTP 504).

    Chunks are cached in data/raw/coverage_<id>_s<stride>/, so an interrupted
    run resumes where it stopped.
    """
    times = available_times(cfg, ds)
    cache = ROOT / "data" / "raw" / f"coverage_{ds['id']}_s{stride}"
    cache.mkdir(parents=True, exist_ok=True)
    chunks = pd.Series(times, index=times).groupby(
        (times - times[0]).days // chunk_days)
    files = []
    for _, tc in chunks:
        t0, t1 = tc.iloc[0], tc.iloc[-1]
        f = cache / f"{t0:%Y%m%d}_{t1:%Y%m%d}.nc"
        if not f.exists():
            print(f"downloading {ds['id']} {t0:%Y-%m-%d} to {t1:%Y-%m-%d}")
            tmp = f.with_suffix(".part")
            urllib.request.urlretrieve(griddap_url(cfg, ds, stride, t0, t1), tmp)
            tmp.rename(f)
        files.append(f)
    return xr.open_mfdataset(files, combine="by_coords").drop_duplicates("time")[ds["var"]].load()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset_key", nargs="?", default="chl_modis")
    ap.add_argument("--stride", type=int, default=4)
    ap.add_argument("--chunk-days", type=int, default=60)
    a = ap.parse_args()

    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    ds = cfg["erddap"]["datasets"][a.dataset_key]
    c = download(cfg, ds, a.stride, a.chunk_days)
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
