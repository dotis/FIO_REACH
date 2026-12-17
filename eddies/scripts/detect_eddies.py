"""Daily eddy detection on DUACS ADT with py-eddy-tracker (closed SSH contours).

Run in the `pet` conda environment (see README):
    conda run -n pet python scripts/detect_eddies.py [--start YYYY-MM-DD] [--end YYYY-MM-DD]

For each day in data/raw/altimetry/duacs_daily_merged.nc:
  1. high-pass filter ADT (Bessel, config eddies.highpass_km) to remove the
     large-scale slope, as in the AVISO META3.2 atlas;
  2. detect anticyclones and cyclones as the outermost closed contours that pass
     the shape and size tests (config eddies.*), using the DUACS geostrophic
     currents (ugos, vgos) for the speed-based contour.
Writes data/products/eddies/detect/{Anticyclonic,Cyclonic}_YYYYMMDD.nc
(py-eddy-tracker observation files: centre, amplitude, radius, effective and
speed contours, ...). Days already written are skipped.
"""
import argparse
import pathlib
import warnings

import netCDF4
import pandas as pd
import yaml
from py_eddy_tracker.dataset.grid import RegularGridDataset

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "raw" / "altimetry" / "duacs_daily_merged.nc"
OUT = ROOT / "data" / "products" / "eddies" / "detect"


def main():
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    e = cfg["eddies"]
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default=None)
    ap.add_argument("--end", default=None)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    with netCDF4.Dataset(SRC) as nc:
        t = nc["time"]
        dates = pd.to_datetime(netCDF4.num2date(t[:], t.units, only_use_cftime_datetimes=False,
                                                only_use_python_datetimes=True))
    sel = [(i, d) for i, d in enumerate(dates)
           if (a.start is None or d >= pd.Timestamp(a.start))
           and (a.end is None or d <= pd.Timestamp(a.end))]
    print(f"{len(sel)} days to process")

    done = 0
    for i, d in sel:
        fa = OUT / f"Anticyclonic_{d:%Y%m%d}.nc"
        fc = OUT / f"Cyclonic_{d:%Y%m%d}.nc"
        if fa.exists() and fc.exists():
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            g = RegularGridDataset(str(SRC), "longitude", "latitude", indexs=dict(time=i))
            g.bessel_high_filter(e["variable"], e["highpass_km"])
            anti, cyc = g.eddy_identification(
                e["variable"], "ugos", "vgos", d.to_pydatetime(),
                step=e["step_m"], shape_error=e["shape_error"],
                pixel_limit=(e["pixel_min"], e["pixel_max"]))
        for obs, f in ((anti, fa), (cyc, fc)):
            with netCDF4.Dataset(f, "w") as h:
                obs.to_netcdf(h)
        done += 1
        if done % 50 == 0:
            print(f"  {d:%Y-%m-%d}: {len(anti)} anticyclones, {len(cyc)} cyclones")
    print(f"detected {done} new days in {OUT}")


if __name__ == "__main__":
    main()
