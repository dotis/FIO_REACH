"""MODIS-Aqua chl and night SST4 at every REACH site (stations and moorings), 2002-07 onward.

    python scripts/get_site_series.py            # resumable: finished SST chunks are kept

chl (no download; local products):
  8-day: the full-resolution 8-day composites (chl_8day_record.py for 2002-2024,
         chl_plume_8day.py for 2025+), median of the 3 x 3 pixels (about 3 x 3 km) at the site.
  daily 2025+: data/raw/modis_chl_daily (straylight levels in plume.straylight_keep), 3 x 3 median.
SST4 (ERDDAP): requests for single sites over years time out (504), so one box around all sites
  is requested at half resolution (1/48 deg) in 3-month chunks (about 17 s each). The daily site
  value is the median of the 3 x 3 half-resolution pixels (about 7 x 7 km) at the site.

Writes
  data/raw/sites_sst/sst_<start>.csv             daily site SST per chunk (box files are not kept)
  data/products/sites/site_chl_8day.csv         period_start, site, log10_chl
  data/products/sites/site_chl_daily.csv        date, site, log10_chl, n  (2025+)
  data/products/sites/site_sst_daily.csv        date, site, sst, n
"""
import glob
import tempfile
import time
import urllib.request

import numpy as np
import pandas as pd
import xarray as xr

from common import ROOT, RAW, _q, load_cfg

PROD = ROOT / "data" / "products"
BOX = dict(lat_max=30.3, lat_min=27.3, lon_min=-87.85, lon_max=-83.55)   # all REACH sites + margin


def site_table():
    e = pd.read_csv(PROD / "eddies" / "site_eddy_daily.csv", usecols=["site", "lon", "lat"])
    return e.drop_duplicates("site").reset_index(drop=True)


def nearest_idx(coord, vals):
    return np.abs(np.asarray(coord)[:, None] - np.asarray(vals)[None, :]).argmin(0)


def extract(arr, lat, lon, sites, h=1):
    """arr (time, lat, lon) -> (time, site) median of (2h+1)^2 pixels; and count of valid pixels."""
    ii, jj = nearest_idx(lat, sites.lat), nearest_idx(lon, sites.lon)
    med, cnt = [], []
    for i, j in zip(ii, jj):
        w = arr[:, max(i - h, 0):i + h + 1, max(j - h, 0):j + h + 1].reshape(arr.shape[0], -1)
        with np.errstate(all="ignore"):
            med.append(np.nanmedian(w, 1))
        cnt.append(np.isfinite(w).sum(1))
    return np.array(med).T, np.array(cnt).T


def long(times, med, cnt, sites, name, tcol="date"):
    df = pd.DataFrame(med, columns=sites.site).assign(**{tcol: times}).melt(id_vars=tcol, var_name="site", value_name=name)
    n = pd.DataFrame(cnt, columns=sites.site).assign(**{tcol: times}).melt(id_vars=tcol, var_name="site", value_name="n")
    df["n"] = n["n"].values
    return df


def chl_8day(sites):
    files = sorted((PROD / "chl" / "8day_record").glob("modis_chl_8day_*.nc")) + [PROD / "chl" / "modis_chl_8day_anom.nc"]
    parts = []
    for f in files:
        with xr.open_dataset(f) as ds:
            a = ds.log10_chl_8day.load()
        med, cnt = extract(a.values, a.latitude.values, a.longitude.values, sites)
        parts.append(long(pd.DatetimeIndex(a.time.values), med, cnt, sites, "log10_chl", "period_start"))
    df = pd.concat(parts).drop_duplicates(["period_start", "site"])
    return df.dropna(subset=["log10_chl"])


def chl_daily(sites, keep):
    parts = []
    for f in sorted(glob.glob(str(RAW / "modis_chl_daily" / "*.nc"))):
        with xr.open_dataset(f) as ds:
            c = ds.chlor_a.where(ds.STRAYLIGHT_MASK.isin(keep) & (ds.chlor_a > 0)).load()
        med, cnt = extract(np.log10(c.values), c.latitude.values, c.longitude.values, sites)
        parts.append(long(pd.DatetimeIndex(c.time.values).normalize(), med, cnt, sites, "log10_chl"))
    df = pd.concat(parts).drop_duplicates(["date", "site"])
    return df[df.date >= "2025-01-01"].dropna(subset=["log10_chl"])


def sst_daily(sites, cfg):
    ds = cfg["erddap"]["datasets"]["sst_modis"]
    out = RAW / "sites_sst"
    out.mkdir(parents=True, exist_ok=True)
    end = pd.Timestamp.today().normalize() - pd.Timedelta(days=2)
    starts = pd.date_range("2002-07-01", end, freq="QS-JAN")
    parts = []
    for k, t0 in enumerate(starts):
        t0 = max(t0, pd.Timestamp("2002-07-04"))
        t1 = min(starts[k + 1] - pd.Timedelta(days=1), end) if k + 1 < len(starts) else end
        f = out / f"sst_{t0:%Y%m%d}.csv"
        if not f.exists():
            sel = (f"{ds['var']}[({t0:%Y-%m-%d}T00:00:00Z):1:({t1:%Y-%m-%d}T00:00:00Z)]"
                   f"[({BOX['lat_max']}):2:({BOX['lat_min']})][({BOX['lon_min']}):2:({BOX['lon_max']})]")
            url = f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.nc?{_q(sel)}"
            for attempt in range(6):
                try:
                    with tempfile.NamedTemporaryFile(suffix=".nc") as tmp:
                        urllib.request.urlretrieve(url, tmp.name)
                        with xr.open_dataset(tmp.name) as x:
                            v = x[ds["var"]].load()
                    break
                except Exception as e:  # noqa: BLE001 - retry on network/server errors
                    print("   retry", attempt + 1, e, flush=True)
                    time.sleep(20 * (attempt + 1))
            else:
                raise RuntimeError(url)
            med, cnt = extract(v.values, v.latitude.values, v.longitude.values, sites)
            long(pd.DatetimeIndex(v.time.values).tz_localize(None).normalize() if pd.DatetimeIndex(v.time.values).tz
                 else pd.DatetimeIndex(v.time.values).normalize(), med, cnt, sites, "sst").round(3).to_csv(f, index=False)
            print(f"SST {t0:%Y-%m-%d} to {t1:%Y-%m-%d} done", flush=True)
        parts.append(pd.read_csv(f, parse_dates=["date"]))
    return pd.concat(parts).drop_duplicates(["date", "site"]).dropna(subset=["sst"])


def main():
    cfg = load_cfg()
    sites = site_table()
    (PROD / "sites").mkdir(parents=True, exist_ok=True)
    c8 = chl_8day(sites)
    c8.round(4).to_csv(PROD / "sites" / "site_chl_8day.csv", index=False)
    print("chl 8-day:", c8.shape, flush=True)
    cd = chl_daily(sites, cfg["plume"]["straylight_keep"])
    cd.round(4).to_csv(PROD / "sites" / "site_chl_daily.csv", index=False)
    print("chl daily 2025+:", cd.shape, flush=True)
    sd = sst_daily(sites, cfg)
    sd.to_csv(PROD / "sites" / "site_sst_daily.csv", index=False)
    print("SST daily:", sd.shape)


if __name__ == "__main__":
    main()
