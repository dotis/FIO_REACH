"""MODIS-Aqua mission chlorophyll climatology for the plume analysis (one value per pixel).

    python scripts/chl_mission_clim.py            # resumable; ~1 h for the full record

The West Florida Shelf plume is seasonal, so a seasonal (e.g. 8-day-of-year) climatology
removes much of the signal we want to see. Following the PI, the reference is a single
**mission climatology** per pixel built from every daily MODIS-Aqua image (2002-07-04 to
the end of the record), and 8-day composites are compared with it (chl_plume_8day.py).

Input: IMaRS ERDDAP `moda_oc_1d_gom` (config erddap.datasets.chl_modis), chlor_a and
STRAYLIGHT_MASK, full 1/96 deg resolution over config `region`, streamed in 30-day
chunks; chlor_a <= 0 is excluded.

STRAYLIGHT_MASK (IMaRS): 0 clean, 1 mixed, 2 straylight only. The product leaves it to the
user whether and at what level to screen. To test this, statistics are accumulated
separately for each mask level and per calendar month: count, sum and sum of squares of
log10(chl), and sum of chl. Any screening can then be built without downloading again.
Three versions are written (suffix): _all (levels 0-2), _no2 (0-1, as the pipeline's own
8-day climatology), _clean (0 only). Progress is checkpointed every few chunks in
data/products/chl/mission_clim_accum.npz.
Daily chunks from 2025-01-01 on are kept in data/raw/modis_chl_daily/ for the 8-day
composites.

Output data/products/chl/modis_chl_mission_clim.nc:
  for each screening suffix S in (_all, _no2, _clean):
  mean_log10S     mean of log10(chl) over all valid days (the plume reference)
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
    # ERDDAP picks the NEAREST time step, so the end must be the last day itself (00:00Z):
    # T23:59:59Z would also return the next day (bug in the first run, fixed by --fix-duplicates)
    box = (f"[({t0:%Y-%m-%d}T00:00:00Z):1:({t1:%Y-%m-%d}T00:00:00Z)]"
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

    t0, nchunk = start, 0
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
                    shp = (3, 12) + chl.shape[1:]
                    a = dict(n=np.zeros(shp, np.int32), s=np.zeros(shp), ss=np.zeros(shp),
                             lin=np.zeros(shp))
            valid = np.isfinite(chl) & (chl > 0)
            lgall = np.log10(np.where(valid, chl, 1.0))
            for lev in (0, 1, 2):
                ok = valid & (sl == lev)
                lg = np.where(ok, lgall, 0.0)
                for m in np.unique(months):
                    k = months == m
                    a["n"][lev, m - 1] += ok[k].sum(0)
                    a["s"][lev, m - 1] += lg[k].sum(0)
                    a["ss"][lev, m - 1] += (lg[k] ** 2).sum(0)
                    a["lin"][lev, m - 1] += np.where(ok[k], chl[k], 0.0).sum(0)
            if not keep:
                f.unlink()
            nchunk += 1
        t0 = t1 + pd.Timedelta(days=1)
        if nchunk % 10 == 0 or t0 > last:
            np.savez(ACC, next=str(t0.date()), lat=lat, lon=lon, **a)
        print(f"{t1:%Y-%m-%d} done", flush=True)

    write(cfg, a, lat, lon, first, last)


def write(cfg, a, lat, lon, first, last):
    dims = ("latitude", "longitude")
    vars_ = {}
    for suf, levs in (("_all", [0, 1, 2]), ("_no2", [0, 1]), ("_clean", [0])):
        A = {k: a[k][levs].sum(0) for k in ("n", "s", "ss", "lin")}     # (12, lat, lon)
        n = A["n"].sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = A["s"].sum(0) / n
            std = np.sqrt(np.maximum(A["ss"].sum(0) / n - mean ** 2, 0))
            mmean = A["s"] / A["n"]
            bal = np.nanmean(np.where(A["n"] >= 5, mmean, np.nan), axis=0)
            lin = A["lin"].sum(0) / n
        nan = n == 0
        vars_.update({
            f"mean_log10{suf}": (dims, np.where(nan, np.nan, mean).astype("f4")),
            f"std_log10{suf}": (dims, np.where(nan, np.nan, std).astype("f4")),
            f"gmean_chl{suf}": (dims, np.where(nan, np.nan, 10 ** mean).astype("f4")),
            f"mean_chl{suf}": (dims, np.where(nan, np.nan, lin).astype("f4")),
            f"n_days{suf}": (dims, n),
            f"mean_log10_monthbal{suf}": (dims, bal.astype("f4")),
            f"month_mean_log10{suf}": (("month",) + dims, mmean.astype("f4")),
            f"month_n{suf}": (("month",) + dims, A["n"])})
    ds = xr.Dataset(
        vars_,
        coords=dict(latitude=lat, longitude=lon, month=np.arange(1, 13)),
        attrs=dict(title="MODIS-Aqua mission chlorophyll climatology, REACH box",
                   source=f"IMaRS ERDDAP {cfg['erddap']['datasets']['chl_modis']['id']} daily chlor_a",
                   period=f"{first:%Y-%m-%d} to {last:%Y-%m-%d}",
                   screening="chlor_a > 0; suffix _all: STRAYLIGHT_MASK 0-2, _no2: 0-1, _clean: 0",
                   created_by="FIO_REACH/eddies/scripts/chl_mission_clim.py"))
    ds.to_netcdf(OUT / "modis_chl_mission_clim.nc")
    print(f"wrote {OUT / 'modis_chl_mission_clim.nc'}  ({first:%Y-%m-%d} to {last:%Y-%m-%d})")


def fix_duplicates():
    """Remove the double-counted chunk-boundary days from the accumulators.

    The first full run requested [t0, t1 23:59:59Z]; ERDDAP snapped the end to t1 + 1 day,
    so the first day of every following chunk was counted twice. Each such day is
    downloaded alone and subtracted once. Run once; a flag in the accumulator file prevents
    a second application.
    """
    cfg = load_cfg()
    a = dict(np.load(ACC, allow_pickle=True))
    if "dupfix" in a:
        print("already fixed")
        return
    lat, lon = a.pop("lat"), a.pop("lon")
    a.pop("next")
    tl = pd.read_csv(f"{cfg['erddap']['base_url']}/griddap/{cfg['erddap']['datasets']['chl_modis']['id']}.csv0?time",
                     header=None)[0]
    days = pd.DatetimeIndex(pd.to_datetime(tl).dt.tz_localize(None))
    first, last = days[0], days[-1]
    t0, n = first + pd.Timedelta(days=CHUNK_DAYS), 0
    tmp = OUT / "_dup.nc"
    while t0 <= last:
        if t0 in days:
            assert fetch(cfg, t0, t0, tmp)
            with xr.open_dataset(tmp) as d:
                assert d.sizes["time"] == 1
                chl, sl, m = d.chlor_a.values[0], d.STRAYLIGHT_MASK.values[0], int(d.time.dt.month[0])
            tmp.unlink()
            valid = np.isfinite(chl) & (chl > 0)
            lg = np.log10(np.where(valid, chl, 1.0))
            for lev in (0, 1, 2):
                ok = valid & (sl == lev)
                a["n"][lev, m - 1] -= ok
                a["s"][lev, m - 1] -= np.where(ok, lg, 0.0)
                a["ss"][lev, m - 1] -= np.where(ok, lg ** 2, 0.0)
                a["lin"][lev, m - 1] -= np.where(ok, chl, 0.0)
            n += 1
        t0 += pd.Timedelta(days=CHUNK_DAYS)
    assert (a["n"] >= 0).all()
    np.savez(ACC, next=str((last + pd.Timedelta(days=1)).date()), lat=lat, lon=lon, dupfix=n, **a)
    print(f"subtracted {n} duplicated boundary days")
    write(cfg, a, lat, lon, first, last)


if __name__ == "__main__":
    import sys
    fix_duplicates() if "--fix-duplicates" in sys.argv else main()
