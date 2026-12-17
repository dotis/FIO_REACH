"""Link daily py-eddy-tracker detections into tracks.

Run in the `pet` conda environment, after detect_eddies.py:
    conda run -n pet python scripts/track_eddies.py

Uses py_eddy_tracker.appli.eddies.track (the code behind the EddyTracking
command). Settings are in config.yaml (eddies.track_min_days, eddies.virtual_max):
an eddy may go undetected for up to virtual_max days and still be linked, with
interpolated ("virtual") observations filling the gap.

Writes to data/products/eddies/tracks/, for each polarity:
  <Polarity>.nc                    tracks lasting at least track_min_days
  <Polarity>_track_too_short.nc    shorter tracks
  <Polarity>_untracked.nc          detections not linked to any other day
  <Polarity>_correspondances.nc    raw day-to-day associations
"""
import logging
import pathlib

import yaml
from py_eddy_tracker.appli.eddies import track

ROOT = pathlib.Path(__file__).resolve().parents[1]
DET = ROOT / "data" / "products" / "eddies" / "detect"
OUT = ROOT / "data" / "products" / "eddies" / "tracks"


def main():
    logging.basicConfig(level=logging.WARNING)
    e = yaml.safe_load((ROOT / "config.yaml").read_text())["eddies"]
    OUT.mkdir(parents=True, exist_ok=True)
    for pol in ("Anticyclonic", "Cyclonic"):
        files = sorted(str(f) for f in DET.glob(f"{pol}_*.nc"))
        print(f"{pol}: {len(files)} daily files")
        track(files, str(OUT), str(OUT / f"{pol}_correspondances.nc"),
              nb_obs_min=e["track_min_days"], virtual=e["virtual_max"])
    print("wrote", sorted(p.name for p in OUT.glob("*.nc")))


if __name__ == "__main__":
    main()
