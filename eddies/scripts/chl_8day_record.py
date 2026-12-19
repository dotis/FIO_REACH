"""8-day MODIS-Aqua chl composites and plume anomalies for the full record (2002-2024), built from
the daily images on the IMaRS ERDDAP, the same way as chl_plume_8day.py does for 2025+.

    python scripts/chl_8day_record.py [first_year last_year]    # default 2002 2024; ~2.5 h

One request per NASA 8-day period (day-of-year 1, 9, 17, ...), chlor_a + STRAYLIGHT_MASK.
Composite = mean of log10 daily chl where STRAYLIGHT_MASK in plume.straylight_keep;
anomaly = composite - mission mean (same screening). One file per year, so the run is
resumable (finished years are skipped):

    data/products/chl/8day_record/modis_chl_8day_<year>.nc
        log10_chl_8day, anom_log10 (float32, compressed), n_valid_days (int8)

2025+ comes from data/products/chl/modis_chl_8day_anom.nc (chl_plume_8day.py).
Daily downloads are deleted after use.
"""
import sys

import numpy as np
import pandas as pd
import xarray as xr

from common import ROOT, load_cfg
from chl_mission_clim import fetch

PROD = ROOT / "data" / "products" / "chl"
OUT = PROD / "8day_record"
FIRST_DAY = pd.Timestamp("2002-07-04")


def periods(year):
    for d in range(1, 367, 8):
        a = pd.Timestamp(year=year, month=1, day=1) + pd.Timedelta(days=d - 1)
        if a.year != year:
            break
        b = min(a + pd.Timedelta(days=7), pd.Timestamp(year=year, month=12, day=31))
        if b >= FIRST_DAY:
            yield max(a, FIRST_DAY), b, a


def main():
    cfg = load_cfg()
    y0, y1 = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2002, 2024)
    keep = sorted(cfg["plume"]["straylight_keep"])
    suf = {(0, 1, 2): "_all", (0, 1): "_no2", (0,): "_clean"}[tuple(keep)]
    ref = xr.open_dataset(PROD / "modis_chl_mission_clim.nc")[f"mean_log10{suf}"]
    OUT.mkdir(parents=True, exist_ok=True)
    for year in range(y0, y1 + 1):
        dest = OUT / f"modis_chl_8day_{year}.nc"
        if dest.exists():
            print(year, "exists")
            continue
        comps, ns, starts = [], [], []
        for t0, t1, start in periods(year):
            tmp = OUT / f"_daily_{t0:%Y%m%d}.nc"
            if fetch(cfg, t0, t1, tmp):
                with xr.open_dataset(tmp) as d:
                    d = d.load()
                ok = (d.chlor_a > 0) & d.STRAYLIGHT_MASK.isin(keep)
                lg = np.log10(d.chlor_a.where(ok)).mean("time")
                n = ok.sum("time")
                tmp.unlink()
            else:                                    # no data at all in the period
                lg = xr.full_like(ref, np.nan)
                n = xr.zeros_like(ref, dtype="int8")
            comps.append(lg.assign_coords(latitude=ref.latitude, longitude=ref.longitude))
            ns.append(n.assign_coords(latitude=ref.latitude, longitude=ref.longitude))
            starts.append(start)
        comp = xr.concat(comps, dim=pd.Index(starts, name="time"))
        out = xr.Dataset(dict(log10_chl_8day=comp.astype("f4"), anom_log10=(comp - ref).astype("f4"),
                              n_valid_days=xr.concat(ns, dim=pd.Index(starts, name="time")).astype("i1")))
        out.attrs.update(reference=f"mission mean_log10{suf}",
                         composite=f"mean of log10 daily chl, STRAYLIGHT_MASK in {keep}",
                         created_by="FIO_REACH/eddies/scripts/chl_8day_record.py")
        enc = {v: dict(zlib=True, complevel=4) for v in out.data_vars}
        out.to_netcdf(dest, encoding=enc)
        print(year, "done", len(starts), "periods", flush=True)


if __name__ == "__main__":
    main()
