"""Export the daily py-eddy-tracker effective contours to a plain CSV, so scripts in the
main Python environment can draw eddies without py-eddy-tracker.

Run in the `pet` conda environment, after detect_eddies.py and track_eddies.py:
    conda run -n pet python scripts/export_eddy_contours.py

Only eddies whose contour reaches into the config region are kept.
Writes data/products/eddies/contours_daily.csv, one row per contour vertex:
  date, polarity, eid (eddy id within the day), track, amp_cm, radius_e_km, lon_c, lat_c,
  robust (config eddies.robust_*), lon, lat
"""
import numpy as np
import pandas as pd
import yaml

from eddy_sites import DET, OUT, ROOT, load_day, track_lookup


def main():
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    e, r = cfg["eddies"], cfg["region"]
    look = track_lookup()
    rows = []
    for f in sorted(DET.glob("*_2*.nc")):
        pol, d = f.stem.split("_")
        for k, ed in enumerate(load_day(f, pol, look)):
            c = ed["cont_e"]
            if not ((c[:, 0] > r["lon_min"]) & (c[:, 0] < r["lon_max"])
                    & (c[:, 1] > r["lat_min"]) & (c[:, 1] < r["lat_max"])).any():
                continue
            robust = ed["amp_cm"] >= 100 * e["robust_amplitude_m"] and ed["radius_e_km"] >= e["robust_radius_km"]
            rows.append(pd.DataFrame(dict(
                date=pd.Timestamp(d).date(), polarity=pol, eid=f"{pol[0]}{k}", track=ed["track"],
                amp_cm=round(ed["amp_cm"], 2), radius_e_km=round(ed["radius_e_km"], 1),
                lon_c=round(ed["lon"], 4), lat_c=round(ed["lat"], 4), robust=robust,
                lon=np.round(c[:, 0], 4), lat=np.round(c[:, 1], 4))))
    df = pd.concat(rows, ignore_index=True)
    df.to_csv(OUT / "contours_daily.csv", index=False)
    print(f"wrote {OUT / 'contours_daily.csv'}: {df.groupby(['date', 'eid']).ngroups} contours, "
          f"{df.date.nunique()} days")


if __name__ == "__main__":
    main()
