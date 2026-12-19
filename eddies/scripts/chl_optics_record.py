"""8-day MODIS-Aqua composites of chl, nFLH and Rrs_667 for the full record at half resolution
(1/48 deg), to test whether the plume chl highs are phytoplankton.

    python scripts/chl_optics_record.py          # ~1 h; resumable by year

Why: OC3 chlor_a is a blue-green band ratio and rises in water rich in CDOM or suspended
sediment, which is common on the shallow WFS in winter. nFLH (normalised fluorescence
line height, chl fluorescence near 678 nm) responds to phytoplankton and is largely
insensitive to CDOM; Rrs_667 rises with suspended sediment (and, weakly, with chl
fluorescence). A plume of phytoplankton should raise chl AND nFLH; a resuspension event
raises chl and Rrs_667 with little nFLH change.

Input: IMaRS ERDDAP moda_oc_1d_gom, every 2nd pixel, one request per NASA 8-day period,
chlor_a, nflh, Rrs_667, STRAYLIGHT_MASK; days kept where STRAYLIGHT_MASK in
plume.straylight_keep. Composite per variable over the valid days of each variable:
chl as mean log10 (geometric mean), nflh and Rrs_667 as arithmetic means (they can be <= 0).

Writes data/products/chl/optics_record/modis_optics_8day_<year>.nc
       (log10_chl, nflh, Rrs_667, n_chl; dims time, latitude, longitude)
"""
import sys
import time
import urllib.request

import numpy as np
import pandas as pd
import xarray as xr

from common import EPS, ROOT, _q, load_cfg

OUT = ROOT / "data" / "products" / "chl" / "optics_record"
VARS = ["chlor_a", "nflh", "Rrs_667", "STRAYLIGHT_MASK"]
STRIDE = 2
FIRST_DAY = pd.Timestamp("2002-07-04")


def url(cfg, t0, t1):
    ds, r = cfg["erddap"]["datasets"]["chl_modis"], cfg["region"]
    box = (f"[({t0:%Y-%m-%d}T00:00:00Z):1:({t1:%Y-%m-%d}T00:00:00Z)]"   # ERDDAP snaps to nearest
           f"[({r['lat_max'] - EPS}):{STRIDE}:({r['lat_min'] + EPS})]"
           f"[({r['lon_min'] + EPS}):{STRIDE}:({r['lon_max'] - EPS})]")
    return f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.nc?{_q(','.join(v + box for v in VARS))}"


def fetch(cfg, t0, t1, dest):
    tmp = dest.with_suffix(".part")
    err = None
    for attempt in range(5):
        try:
            urllib.request.urlretrieve(url(cfg, t0, t1), tmp)
            tmp.rename(dest)
            return True
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return False
            err = e
        except Exception as e:  # noqa: BLE001 - network hiccup: retry
            err = e
        time.sleep(20 * (attempt + 1))
    raise RuntimeError(f"download failed {t0:%Y-%m-%d}: {err}")


def periods(year, last):
    for d in range(1, 367, 8):
        a = pd.Timestamp(year=year, month=1, day=1) + pd.Timedelta(days=d - 1)
        if a.year != year or a > last:
            break
        b = min(a + pd.Timedelta(days=7), pd.Timestamp(year=year, month=12, day=31), last)
        if b >= FIRST_DAY:
            yield max(a, FIRST_DAY), b, a


def main():
    cfg = load_cfg()
    keep = sorted(cfg["plume"]["straylight_keep"])
    tl = pd.read_csv(f"{cfg['erddap']['base_url']}/griddap/{cfg['erddap']['datasets']['chl_modis']['id']}.csv0?time",
                     header=None)[0]
    last = pd.Timestamp(tl.iloc[-1]).tz_localize(None)
    y0, y1 = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (FIRST_DAY.year, last.year)
    OUT.mkdir(parents=True, exist_ok=True)
    for year in range(y0, y1 + 1):
        dest = OUT / f"modis_optics_8day_{year}.nc"
        if dest.exists() and year < last.year:
            print(year, "exists")
            continue
        parts, grid = [], None
        for t0, t1, start in periods(year, last):
            tmp = OUT / f"_daily_{t0:%Y%m%d}.nc"
            if not fetch(cfg, t0, t1, tmp):
                continue
            with xr.open_dataset(tmp) as d:
                d = d.load()
            tmp.unlink()
            sl = d.STRAYLIGHT_MASK.isin(keep)
            chl = d.chlor_a.where(sl & (d.chlor_a > 0))
            out = xr.Dataset(dict(log10_chl=np.log10(chl).mean("time"), n_chl=chl.notnull().sum("time").astype("i1"),
                                  nflh=d.nflh.where(sl).mean("time"), Rrs_667=d.Rrs_667.where(sl).mean("time")))
            parts.append(out.expand_dims(time=[start]))
        ds = xr.concat(parts, dim="time")
        for v in ("log10_chl", "nflh", "Rrs_667"):
            ds[v] = ds[v].astype("f4")
        ds.attrs.update(source="IMaRS ERDDAP moda_oc_1d_gom, every 2nd pixel",
                        screening=f"STRAYLIGHT_MASK in {keep}; chl > 0",
                        created_by="FIO_REACH/eddies/scripts/chl_optics_record.py")
        ds.to_netcdf(dest, encoding={v: dict(zlib=True, complevel=4) for v in ds.data_vars})
        print(year, "done", ds.sizes["time"], "periods", flush=True)


if __name__ == "__main__":
    main()
