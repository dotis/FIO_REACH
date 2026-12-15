"""Download SWOT KaRIn L2 low-rate SSH ("Basic", 2 km) passes over the study area.

Usage:
    python scripts/get_swot.py [--start YYYY-MM-DD] [--end YYYY-MM-DD] [--limit N]

Source: NASA PO.DAAC, collection set in config.yaml (swot.short_name).
Each granule is one half-orbit pass. The script downloads it to a temporary
folder, keeps only the swath lines that cross altimetry.download_domain, and
writes a small file to data/raw/swot/. The full granule is then deleted.
Passes already subset are skipped, so the script can be rerun to update.

Credentials: NASA Earthdata login in ~/.netrc (machine urs.earthdata.nasa.gov).
"""
import argparse
import pathlib
import tempfile

import earthaccess
import numpy as np
import xarray as xr
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "swot"


def subset(src, dst, dom, keep):
    # decode_times=False: some passes have all-NaN times, which xarray cannot re-encode
    ds = xr.open_dataset(src, decode_times=False)
    lon = ((ds.longitude + 180) % 360) - 180          # SWOT longitudes are 0-360
    inside = ((ds.latitude >= dom["lat_min"]) & (ds.latitude <= dom["lat_max"])
              & (lon >= dom["lon_min"]) & (lon <= dom["lon_max"]))
    lines = np.flatnonzero(inside.any("num_pixels").values)
    if lines.size == 0:
        return 0
    sub = ds[[v for v in keep if v in ds]].isel(num_lines=slice(lines[0], lines[-1] + 1))
    sub = sub.assign_coords(longitude=lon.isel(num_lines=slice(lines[0], lines[-1] + 1)))
    sub.attrs = ds.attrs
    sub.attrs["subset_eddies"] = f"lines {lines[0]}-{lines[-1]} inside {dom}"
    sub.to_netcdf(dst)
    return lines.size


def main():
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    sw, dom = cfg["swot"], cfg["altimetry"]["download_domain"]
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default=cfg["period"]["start"])
    ap.add_argument("--end", default=cfg["period"]["end"])
    ap.add_argument("--limit", type=int, default=None, help="only first N granules (testing)")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    earthaccess.login(strategy="netrc")
    granules = earthaccess.search_data(
        short_name=sw["short_name"],
        bounding_box=(dom["lon_min"], dom["lat_min"], dom["lon_max"], dom["lat_max"]),
        temporal=(a.start, a.end))
    if a.limit:
        granules = granules[: a.limit]
    print(f"{len(granules)} granules of {sw['short_name']} intersect the domain")

    done = skipped = empty = 0
    failed = []
    for g in granules:
        name = g["umm"]["GranuleUR"]
        dst = OUT / f"{name}_subset.nc"
        if dst.exists():
            skipped += 1
            continue
        try:
            with tempfile.TemporaryDirectory() as tmp:
                files = earthaccess.download([g], tmp, show_progress=False)
                n = subset(files[0], dst, dom, sw["variables"]) if files else 0
        except Exception as e:                       # log, skip, retry on next run
            dst.unlink(missing_ok=True)
            failed.append(name)
            print(f"FAILED {name}: {type(e).__name__}: {e}")
            continue
        if n:
            done += 1
        else:
            empty += 1
    print(f"subset {done}, already present {skipped}, no lines in domain {empty}, "
          f"failed {len(failed)}")
    if failed:
        (OUT / "failed_granules.txt").write_text("\n".join(failed) + "\n")
        print(f"failed granule names written to {OUT / 'failed_granules.txt'}; rerun to retry")


if __name__ == "__main__":
    main()
