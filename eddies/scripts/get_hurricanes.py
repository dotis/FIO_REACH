"""Major hurricanes (Category 3+) that crossed the study region, 2002 to now.

    python scripts/get_hurricanes.py

Sources (NOAA NHC, public):
  HURDAT2 Atlantic best track, 1851-2025  https://www.nhc.noaa.gov/data/hurdat/
  ATCF working best tracks for 2026       https://ftp.nhc.noaa.gov/atcf/btk/bal??2026.dat
    (operational, not yet reanalysed: replace with HURDAT2 when NHC posts the 2026 season)

Rule: a storm is listed when at least one 6-hourly fix with maximum sustained wind >= 96 kt
(Saffir-Simpson Category 3) lies inside the config region (26-31 N, 89-81.5 W). Also kept for
context: its peak category inside the region, the first and last day inside the region (any
intensity), and the fix nearest to the REACH stations' centroid.

Writes data/raw/hurricanes/ (downloads) and data/products/hurricanes.csv.
"""
import urllib.request

import numpy as np
import pandas as pd

from common import RAW, ROOT, load_cfg, load_sites

DIR = RAW / "hurricanes"
HURDAT = "https://www.nhc.noaa.gov/data/hurdat/hurdat2-1851-2025-092326.txt"
ATCF = "https://ftp.nhc.noaa.gov/atcf/btk/bal{:02d}2026.dat"
UA = {"User-Agent": "Mozilla/5.0"}


def get(url):
    f = DIR / url.rsplit("/", 1)[1]
    if not f.exists():
        DIR.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(url, headers=UA)
        try:
            f.write_bytes(urllib.request.urlopen(req, timeout=60).read())
        except urllib.error.HTTPError:
            return None
    return f


def cat(kt):
    return 5 if kt >= 137 else 4 if kt >= 113 else 3 if kt >= 96 else 2 if kt >= 83 else 1 if kt >= 64 else 0


def hurdat(f, y0):
    rows, sid, name = [], None, None
    for line in f.read_text().splitlines():
        p = [x.strip() for x in line.split(",")]
        if p[0].startswith("AL") and len(p) <= 4:
            sid, name = p[0], p[1].title()
            continue
        if int(sid[4:8]) < y0:
            continue
        lat = float(p[4][:-1]) * (1 if p[4][-1] == "N" else -1)
        lon = float(p[5][:-1]) * (-1 if p[5][-1] == "W" else 1)
        rows.append(dict(sid=sid, name=name, time=pd.Timestamp(f"{p[0]} {p[1][:2]}:{p[1][2:]}"),
                         lat=lat, lon=lon, kt=int(p[6])))
    return rows


def atcf(f):
    rows = []
    for line in f.read_text().splitlines():
        p = [x.strip() for x in line.split(",")]
        if len(p) < 9:
            continue
        lat = float(p[6][:-1]) / 10 * (1 if p[6][-1] == "N" else -1)
        lon = float(p[7][:-1]) / 10 * (-1 if p[7][-1] == "W" else 1)
        name = p[27].title() if len(p) > 27 and p[27] else f"AL{p[1]}"
        rows.append(dict(sid=f"AL{p[1]}2026", name=name, time=pd.Timestamp(f"{p[2][:8]} {p[2][8:]}:00"),
                         lat=lat, lon=lon, kt=int(p[8])))
    return rows


def main():
    cfg = load_cfg()
    r = cfg["region"]
    rows = hurdat(get(HURDAT), 2002)
    for k in range(1, 41):
        f = get(ATCF.format(k))
        if f is not None:
            rows += atcf(f)
    fx = pd.DataFrame(rows).drop_duplicates(["sid", "time"])
    fx["name"] = fx.groupby("sid").name.transform("last")      # ATCF names appear once named
    inside = fx[(fx.lat >= r["lat_min"]) & (fx.lat <= r["lat_max"]) & (fx.lon >= r["lon_min"]) & (fx.lon <= r["lon_max"])]
    st, _ = load_sites()
    clat, clon = st.Latitude.mean(), st.Longitude.mean()
    out = []
    for sid, g in inside.groupby("sid"):
        if g.kt.max() < 96:
            continue
        d = np.hypot((g.lat - clat) * 111.2, (g.lon - clon) * 111.2 * np.cos(np.deg2rad(clat)))
        near = g.iloc[int(np.argmin(d.values))]
        out.append(dict(sid=sid, name=g.name.iloc[0], year=g.time.dt.year.iloc[0],
                        first_in_region=g.time.min().date(), last_in_region=g.time.max().date(),
                        peak_kt_in_region=g.kt.max(), peak_cat_in_region=cat(g.kt.max()),
                        closest_km_to_stations=round(float(d.min())), closest_time=near.time,
                        source="ATCF (operational)" if sid.endswith("2026") else "HURDAT2"))
    out = pd.DataFrame(out).sort_values("first_in_region")
    (ROOT / "data" / "products").mkdir(exist_ok=True)
    out.to_csv(ROOT / "data" / "products" / "hurricanes.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
