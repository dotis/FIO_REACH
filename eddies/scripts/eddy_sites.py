"""Eddies at the REACH stations and moorings, every day.

Run in the `pet` conda environment, after detect_eddies.py and track_eddies.py:
    conda run -n pet python scripts/eddy_sites.py

For every day with detections and every site (23 stations + 4 moorings):
  - inside_e / inside_s: polarity of the eddy whose effective contour (outermost
    closed SSH contour) / speed contour (contour of maximum mean speed) contains the
    site, or "" if none. When several nest, the smallest is used.
  - for that eddy: track id, amplitude, effective radius, mean edge speed, distance
    from the site to the eddy centre, and whether it is "robust" (amplitude and
    effective radius above config eddies.robust_*).
  - nearest robust eddy of each polarity: distance from the site to its effective
    contour (negative = inside) and to its centre, and its track id.
Writes:
  data/products/eddies/site_eddy_daily.csv     one row per site per day
  data/products/eddies/cruise_site_summary.csv one row per cruise per site
  figures/eddy_sites_timeline.png              robust-eddy occupancy per site over time
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.path import Path
from py_eddy_tracker.observations.observation import EddiesObservations

ROOT = pathlib.Path(__file__).resolve().parents[1]
REPO = ROOT.parent
DET = ROOT / "data" / "products" / "eddies" / "detect"
TRK = ROOT / "data" / "products" / "eddies" / "tracks"
OUT = ROOT / "data" / "products" / "eddies"
FIG = ROOT / "figures"
EPOCH = pd.Timestamp("1950-01-01")     # py-eddy-tracker time unit: days since 1950-01-01


def wrap(lon):
    return (np.asarray(lon) + 180.0) % 360.0 - 180.0


def km(lon1, lat1, lon2, lat2):
    """Great-circle distance (km), broadcasting."""
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dl = np.deg2rad(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def track_lookup():
    """(polarity, day, lon, lat) -> track id, from the long and short track files."""
    look = {}
    for pol in ("Anticyclonic", "Cyclonic"):
        for name in (f"{pol}.nc", f"{pol}_track_too_short.nc"):
            f = TRK / name
            if not f.exists():
                continue
            o = EddiesObservations.load_file(str(f))
            if len(o) == 0:
                continue
            tag = "S" if "short" in name else "L"
            for t, x, y, tr in zip(o.time, wrap(o.lon), o.lat, o.track):
                look[(pol, int(t), round(float(x), 3), round(float(y), 3))] = f"{pol[0]}{tag}{tr}"
    return look


def load_day(f, pol, look):
    o = EddiesObservations.load_file(str(f))
    rows = []
    for k in range(len(o)):
        x, y = float(wrap(o.lon[k])), float(o.lat[k])
        rows.append(dict(
            polarity=pol, lon=x, lat=y,
            amp_cm=100 * float(o.amplitude[k]), radius_e_km=float(o.radius_e[k]) / 1e3,
            radius_s_km=float(o.radius_s[k]) / 1e3, speed_ms=float(o.speed_average[k]),
            track=look.get((pol, int(o.time[k]), round(x, 3), round(y, 3)), ""),
            path_e=Path(np.c_[wrap(o.contour_lon_e[k]), o.contour_lat_e[k]]),
            path_s=Path(np.c_[wrap(o.contour_lon_s[k]), o.contour_lat_s[k]]),
            cont_e=np.c_[wrap(o.contour_lon_e[k]), o.contour_lat_e[k]]))
    return rows


def main():
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    e = cfg["eddies"]
    st = pd.read_excel(REPO / "REACH_station_locations_vDB.xlsx").assign(kind="station")
    mo = pd.read_excel(REPO / "REACH_buoy_locations_vDB.xlsx").assign(kind="mooring")
    sites = pd.concat([st, mo], ignore_index=True)
    look = track_lookup()
    print(f"{len(look)} tracked observations indexed")

    days = sorted({f.name.split("_")[1][:8] for f in DET.glob("*_2*.nc")})
    out = []
    for d in days:
        eddies = []
        for pol in ("Anticyclonic", "Cyclonic"):
            f = DET / f"{pol}_{d}.nc"
            if f.exists():
                eddies += load_day(f, pol, look)
        for ed in eddies:
            ed["robust"] = (ed["amp_cm"] >= 100 * e["robust_amplitude_m"]
                            and ed["radius_e_km"] >= e["robust_radius_km"])
        for _, s in sites.iterrows():
            pt = (s.Longitude, s.Latitude)
            row = dict(date=pd.Timestamp(d), site=s.Name, kind=s.kind,
                       lon=s.Longitude, lat=s.Latitude, depth_m=s.Depth)
            for which in ("e", "s"):
                hits = [ed for ed in eddies if ed[f"path_{which}"].contains_point(pt)]
                h = min(hits, key=lambda z: z["radius_e_km"]) if hits else None
                row[f"inside_{which}"] = h["polarity"] if h else ""
                if which == "e":
                    for k in ("track", "amp_cm", "radius_e_km", "speed_ms", "robust"):
                        row[f"in_{k}"] = h[k] if h else (False if k == "robust" else np.nan if k != "track" else "")
                    row["in_dist_centre_km"] = km(*pt, h["lon"], h["lat"]) if h else np.nan
            for pol in ("Anticyclonic", "Cyclonic"):
                best = None
                for ed in eddies:
                    if ed["polarity"] != pol or not ed["robust"]:
                        continue
                    edge = km(pt[0], pt[1], ed["cont_e"][:, 0], ed["cont_e"][:, 1]).min()
                    if ed["path_e"].contains_point(pt):
                        edge = -edge
                    if best is None or edge < best[0]:
                        best = (edge, km(*pt, ed["lon"], ed["lat"]), ed["track"])
                p = pol[0]
                row[f"nearest_{p}_edge_km"] = round(best[0], 1) if best else np.nan
                row[f"nearest_{p}_centre_km"] = round(best[1], 1) if best else np.nan
                row[f"nearest_{p}_track"] = best[2] if best else ""
            out.append(row)
    df = pd.DataFrame(out)
    df.to_csv(OUT / "site_eddy_daily.csv", index=False, float_format="%.3f")
    print(f"wrote {OUT / 'site_eddy_daily.csv'}: {len(df)} rows, {df.date.nunique()} days")

    # Per cruise, per site
    rows = []
    for c, (t0, t1) in cfg["cruises"].items():
        w = df[(df.date >= t0) & (df.date <= t1)]
        for s, g in w.groupby("site", sort=False):
            rob = g[g.in_robust]
            rows.append(dict(
                cruise=c, site=s, kind=g.kind.iloc[0], depth_m=g.depth_m.iloc[0], days=len(g),
                days_in_robust_anticyclone=int((rob.inside_e == "Anticyclonic").sum()),
                days_in_robust_cyclone=int((rob.inside_e == "Cyclonic").sum()),
                tracks_inside=";".join(sorted(set(rob.in_track) - {""})),
                min_edge_km_anticyclone=g.nearest_A_edge_km.min(),
                min_edge_km_cyclone=g.nearest_C_edge_km.min()))
    cs = pd.DataFrame(rows)
    cs.to_csv(OUT / "cruise_site_summary.csv", index=False, float_format="%.1f")
    print(f"wrote {OUT / 'cruise_site_summary.csv'}")

    # Timeline figure: rows = sites (deep to shallow), colour = inside robust eddy
    order = sites.sort_values("Depth", ascending=False).Name.tolist()
    piv = df.assign(v=np.where(~df.in_robust, 0, np.where(df.inside_e == "Anticyclonic", 1, -1)))
    piv = piv.pivot(index="site", columns="date", values="v").reindex(order)
    fig, ax = plt.subplots(figsize=(14, 7), constrained_layout=True)
    cmap = matplotlib.colors.ListedColormap(["#2166ac", "#f2f2f2", "#b2182b"])
    xedges = list(piv.columns) + [piv.columns[-1] + pd.Timedelta(days=1)]   # one more edge than days
    ax.pcolormesh(xedges, np.arange(len(order) + 1), piv.values, cmap=cmap, vmin=-1.5, vmax=1.5)
    ax.set_yticks(np.arange(len(order)) + 0.5)
    dep = sites.set_index("Name").Depth
    ax.set_yticklabels([f"{s} ({dep[s]:.0f} m)" for s in order], fontsize=7)
    ax.invert_yaxis()
    for c, (t0, t1) in cfg["cruises"].items():
        ax.axvspan(pd.Timestamp(t0), pd.Timestamp(t1) + pd.Timedelta(days=1), color="k", alpha=0.15)
        ax.text(pd.Timestamp(t0), -0.3, c, fontsize=7)
    ax.set_title("Site inside a robust DUACS eddy (effective contour): red = anticyclone, "
                 "blue = cyclone; grey bands = cruises. Sites ordered deep to shallow.",
                 fontsize=9)
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / "eddy_sites_timeline.png", dpi=130)
    print(f"wrote {FIG / 'eddy_sites_timeline.png'}")


if __name__ == "__main__":
    main()
