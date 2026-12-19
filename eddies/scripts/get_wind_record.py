"""Daily wind for the full MODIS record (2002+) over the plume wind boxes, from Copernicus Marine
L4 hourly wind (scatterometer-corrected ECMWF).

    python scripts/get_wind_record.py          # resumable, one year at a time

Datasets (config wind.datasets):
  my_025  0.25 deg reprocessed, 1994-06 to 2009-10   -> used before 2007-01-11
  my      0.125 deg reprocessed, from 2007-01-11       -> used until its last day
  nrt     0.125 deg near-real-time                     -> after that
Only eastward/northward wind over the union of plume.wfs_wind_box and plume.nw_wind_box is
downloaded. Hourly files are reduced to daily means and deleted.

Writes data/raw/wind/record/wind_boxes_<year>.csv (one per year; resumable) and
data/products/wind/wind_boxes_daily.csv: daily box means of eastward (u) and northward (v)
wind and of speed, for the WFS and NW boxes, with the source dataset per day.
"""
import copernicusmarine as cm
import numpy as np
import pandas as pd
import xarray as xr

from common import RAW, load_cfg
from get_altimetry import time_range

OUT = RAW / "wind" / "record"


def main():
    cfg = load_cfg()
    w, p = cfg["wind"], cfg["plume"]
    ds_id = dict(my_025=w["datasets"]["my_025"], my=w["datasets"]["my"], nrt=w["datasets"]["nrt"])
    span = {k: time_range(v) for k, v in ds_id.items()}
    b1, b2 = p["wfs_wind_box"], p["nw_wind_box"]
    box = dict(minimum_latitude=min(b1["lat_min"], b2["lat_min"]), maximum_latitude=max(b1["lat_max"], b2["lat_max"]),
               minimum_longitude=min(b1["lon_min"], b2["lon_min"]), maximum_longitude=max(b1["lon_max"], b2["lon_max"]))
    OUT.mkdir(parents=True, exist_ok=True)
    first, last = pd.Timestamp(cfg["rivers"]["start"]), span["nrt"][1]
    # which dataset for which days
    pieces = [("my_025", first, span["my"][0] - pd.Timedelta(days=1)),
              ("my", span["my"][0], span["my"][1]),
              ("nrt", span["my"][1] + pd.Timedelta(days=1), last)]
    for year in range(first.year, last.year + 1):
        dest = OUT / f"wind_boxes_{year}.csv"
        y0, y1 = max(pd.Timestamp(f"{year}-01-01"), first), min(pd.Timestamp(f"{year}-12-31"), last)
        if dest.exists() and year < last.year:
            continue
        parts = []
        for src, a, b in pieces:
            a, b = max(a, y0), min(b, y1)
            if a > b:
                continue
            tmp = OUT / f"_hourly_{src}_{year}.nc"
            cm.subset(dataset_id=ds_id[src], variables=["eastward_wind", "northward_wind"], **box,
                      start_datetime=f"{a:%Y-%m-%d}T00:00:00", end_datetime=f"{b:%Y-%m-%d}T23:59:59",
                      output_directory=OUT, output_filename=tmp.name, overwrite=True, disable_progress_bar=True)
            with xr.open_dataset(tmp) as h:
                h = h.load()
            h["speed"] = np.hypot(h.eastward_wind, h.northward_wind)
            d = h.resample(time="1D").mean()
            d["source"] = ("time", np.full(d.sizes["time"], src, dtype="<U6"))
            parts.append(d)
            tmp.unlink()
        rows = []
        for d in parts:
            out = {}
            for name, bx in (("wfs", b1), ("nw", b2)):
                sub = d.sel(latitude=slice(bx["lat_min"], bx["lat_max"]), longitude=slice(bx["lon_min"], bx["lon_max"]))
                m = sub[["eastward_wind", "northward_wind", "speed"]].mean(["latitude", "longitude"])
                out[f"{name}_u"], out[f"{name}_v"], out[f"{name}_speed"] = (m.eastward_wind.values,
                                                                          m.northward_wind.values, m.speed.values)
            rows.append(pd.DataFrame(out, index=pd.DatetimeIndex(d.time.values, name="date")).assign(source=d.source.values))
        pd.concat(rows).round(3).to_csv(dest)
        print(year, [str(d.source.values[0]) for d in parts], flush=True)
    allw = pd.concat([pd.read_csv(f, index_col=0, parse_dates=True) for f in sorted(OUT.glob("wind_boxes_*.csv"))])
    prod = RAW.parent / "products" / "wind"
    prod.mkdir(parents=True, exist_ok=True)
    allw[~allw.index.duplicated()].sort_index().to_csv(prod / "wind_boxes_daily.csv")
    print("wrote", prod / "wind_boxes_daily.csv", len(allw))

if __name__ == "__main__":
    main()
