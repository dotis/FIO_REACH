"""MODIS-Aqua mission chlorophyll climatology for the plume analysis (one value per pixel).

    python scripts/chl_mission_clim.py            # resumable; ~1 h for the full record

The West Florida Shelf plume is seasonal, so a seasonal (e.g. 8-day-of-year) climatology
removes much of the signal we want to see. Following the PI, the reference is a single
**mission climatology** per pixel built from every daily MODIS-Aqua image (2002-07-04 to
the end of the record), and 8-day composites are compared with it (chl_plume_8day.py).

Input: IMaRS ERDDAP `moda_oc_1d_gom` (config erddap.datasets.chl_modis), chlor_a and
STRAYLIGHT_MASK, full 1/96 deg resolution over config `region`, streamed in 30-day
chunks. Pixels with STRAYLIGHT_MASK == 2 (straylight only) are excluded, as in the
pipeline's own climatology; chlor_a <= 0 is excluded.

Accumulated per calendar month (so seasonal sampling can be checked or rebalanced):
count, sum and sum of squares of log10(chl), and sum of chl. Progress is checkpointed
after every chunk in data/products/chl/mission_clim_accum.npz.
Daily chunks from 2025-01-01 on are kept in data/raw/modis_chl_daily/ for the 8-day
composites.

Output data/products/chl/modis_chl_mission_clim.nc:
  mean_log10      mean of log10(chl) over all valid days (the plume reference)
  std_log10       standard deviation of log10(chl) over all valid days
  gmean_chl       10**mean_log10 (geometric mean, mg m-3)
  mean_chl        arithmetic mean chl
  n_days          number of valid days
  mean_log10_monthbal   mean of the 12 monthly means of log10(chl) (removes the bias
                        from cloudier months being under-sampled)
  month_mean_log10, month_n   per calendar month
"""
import pathlib
import time
import urllib.request

import numpy as np
import pandas as pd
import xarray as xr

from common import EPS, ROOT, RAW, _q, load_cfg

OUT = ROOT / "data" / "products" / "chl"
ACC = OUT / "mission_clim_accum.npz"
KEEP = RAW / "modis_chl_daily"
KEEP_FROM = pd.Timestamp("2025-01-01")
CHUNK_DAYS = 30


def url(cfg, t0, t1):
    ds, r = cfg["erddap"]["datasets"]["chl_modis"], cfg["region"]
    box = (f"[({t0:%Y-%m-%d}T00:00:00Z):1:({t1:%Y-%m-%d}T23:59:59Z)]"
           f"[({r['lat_max'] - EPS}):1:({r['lat_min'] + EPS})]"
           f"[({r['lon_min'] + EPS}):1:({r['lon_max'] - EPS})]")
    q = f"{ds['var']}{box},STRAYLIGHT_MASK{box}"
    return f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.nc?{_q(q)}"


def fetch(cfg, t0, t1, dest):
    tmp = dest.with_suffix(".part")
    for attempt in range(5):
        try:
            urllib.request.urlretrieve(url(cfg, t0, t1), tmp)
            tmp.rename(dest)
            return True
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return False                 # no time steps in this window
            err = e
        except Exception as e:               # network hiccup: retry
            err = e
        time.sleep(20 * (attempt + 1))
    raise RuntimeError(f"download failed {t0:%Y-%m-%d}: {err}")


def main():
    cfg = load_cfg()
    OUT.mkdir(parents=True, exist_ok=True)
    KEEP.mkdir(parents=True, exist_ok=True)
    tl = pd.read_csv(f"{cfg['erddap']['base_url']}/griddap/{cfg['erddap']['datasets']['chl_modis']['id']}.csv0?time",
                     header=None)[0]
    first, last = pd.Timestamp(tl.iloc[0]).tz_localize(None), pd.Timestamp(tl.iloc[-1]).tz_localize(None)

    if ACC.exists():
        a = dict(np.load(ACC, allow_pickle=True))
        start = pd.Timestamp(str(a.pop("next")))
        lat, lon = a.pop("lat"), a.pop("lon")
        print(f"resuming at {start:%Y-%m-%d}")
    else:
        a, start, lat, lon = None, first, None, None

    t0 = start
    while t0 <= last:
        t1 = min(t0 + pd.Timedelta(days=CHUNK_DAYS - 1), last)
        keep = t1 >= KEEP_FROM
        f = (KEEP if keep else OUT) / f"modis_chl_{t0:%Y%m%d}_{t1:%Y%m%d}.nc"
        if f.exists() or fetch(cfg, t0, t1, f):
            with xr.open_dataset(f) as d:
                chl = d.chlor_a.values
                sl = d.STRAYLIGHT_MASK.values
                months = d.time.dt.month.values
                if a is None:
                    lat, lon = d.latitude.values, d.longitude.values
                    shp = (12,) + chl.shape[1:]
                    a = dict(n=np.zeros(shp, np.int32), s=np.zeros(shp), ss=np.zeros(shp),
                             lin=np.zeros(shp))
            ok = np.isfinite(chl) & (chl > 0) & (sl != 2)
            lg = np.where(ok, np.log10(np.where(ok, chl, 1.0)), 0.0)
            for m in np.unique(months):
                k = months == m
                a["n"][m - 1] += ok[k].sum(0)
                a["s"][m - 1] += lg[k].sum(0)
                a["ss"][m - 1] += (lg[k] ** 2).sum(0)
                a["lin"][m - 1] += np.where(ok[k], chl[k], 0.0).sum(0)
            if not keep:
                f.unlink()
        t0 = t1 + pd.Timedelta(days=1)
        np.savez(ACC, next=str(t0.date()), lat=lat, lon=lon, **a)
        print(f"{t1:%Y-%m-%d} done", flush=True)

    n = a["n"].sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = a["s"].sum(0) / n
        std = np.sqrt(np.maximum(a["ss"].sum(0) / n - mean ** 2, 0))
        mmean = a["s"] / a["n"]
        bal = np.nanmean(np.where(a["n"] >= 5, mmean, np.nan), axis=0)
        lin = a["lin"].sum(0) / n
    nan = n == 0
    dims = ("latitude", "longitude")
    ds = xr.Dataset(
        dict(mean_log10=(dims, np.where(nan, np.nan, mean).astype("f4")),
             std_log10=(dims, np.where(nan, np.nan, std).astype("f4")),
             gmean_chl=(dims, np.where(nan, np.nan, 10 ** mean).astype("f4")),
             mean_chl=(dims, np.where(nan, np.nan, lin).astype("f4")),
             n_days=(dims, n),
             mean_log10_monthbal=(dims, bal.astype("f4")),
             month_mean_log10=(("month",) + dims, mmean.astype("f4")),
             month_n=(("month",) + dims, a["n"])),
        coords=dict(latitude=lat, longitude=lon, month=np.arange(1, 13)),
        attrs=dict(title="MODIS-Aqua mission chlorophyll climatology, REACH box",
                   source=f"IMaRS ERDDAP {cfg['erddap']['datasets']['chl_modis']['id']} daily chlor_a",
                   period=f"{first:%Y-%m-%d} to {last:%Y-%m-%d}",
                   screening="STRAYLIGHT_MASK != 2, chlor_a > 0",
                   created_by="FIO_REACH/eddies/scripts/chl_mission_clim.py"))
    ds.to_netcdf(OUT / "modis_chl_mission_clim.nc")
    print(f"wrote {OUT / 'modis_chl_mission_clim.nc'}  ({first:%Y-%m-%d} to {last:%Y-%m-%d})")


if __name__ == "__main__":
    main()
