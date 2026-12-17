"""py-eddy-tracker detections for each REACH cruise, zoomed on the sampling area.

Run in the `pet` conda environment, after detect_eddies.py and track_eddies.py:
    conda run -n pet python scripts/cruise_eddy_maps.py [REACH3 ...]

Each map shows, for the cruise window (config.yaml: cruises):
  - window-mean DUACS ADT contours (every 5 cm) and geostrophic currents
  - the PET effective contour (outermost closed SSH contour) of every eddy on each
    cruise day (thin lines) and on the middle day of the cruise (bold / shaded);
    red = anticyclone (warm), blue = cyclone (cold)
      solid   robust (config eddies.robust_*) and confirmed
      dashed  robust but unconfirmed: centre shallower than eddies.shelf_depth_m, or
              listed in eddies.unconfirmed_tracks (see scripts/shelf_check.py)
      dotted  weak (below the robust thresholds), not labelled
  - the centre path of each labelled eddy over the window
  - stations (green circles) and moorings (stars: purple surface, amber subsurface), labelled
Writes figures/cruise_eddy_maps/<cruise>.png and figures/cruise_eddy_maps/all_cruises.png.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.lines import Line2D

from common import ROOT, RAW, load_cfg, load_duacs, load_sites, plot_moorings
from eddy_sites import DET, load_day, track_lookup

OUT = ROOT / "figures" / "cruise_eddy_maps"
EXT = (-88.4, -83.2, 27.0, 30.6)          # lon_min, lon_max, lat_min, lat_max
COL = {"Anticyclonic": "#c0392b", "Cyclonic": "#1f5fa8"}


def cruise_eddies(t0, t1, cfg, look, topo):
    e = cfg["eddies"]
    days = pd.date_range(t0, t1)
    rows = []
    for d in days:
        for pol in ("Anticyclonic", "Cyclonic"):
            f = DET / f"{pol}_{d:%Y%m%d}.nc"
            if f.exists():
                for ed in load_day(f, pol, look):
                    ed["date"] = d
                    rows.append(ed)
    for ed in rows:
        c = ed["cont_e"]
        ed["in_view"] = ((c[:, 0] > EXT[0]) & (c[:, 0] < EXT[1]) & (c[:, 1] > EXT[2]) & (c[:, 1] < EXT[3])).any()
        ed["robust"] = ed["amp_cm"] >= 100 * e["robust_amplitude_m"] and ed["radius_e_km"] >= e["robust_radius_km"]
        z = -float(topo.altitude.sel(latitude=ed["lat"], longitude=ed["lon"], method="nearest"))
        ed["depth"] = z
        ed["unconfirmed"] = z < e["shelf_depth_m"] or ed["track"] in e["unconfirmed_tracks"]
    return [ed for ed in rows if ed["in_view"]], days[len(days) // 2]


def draw(ax, name, t0, t1, cfg, look, topo, st, mo, big=True):
    eds, mid = cruise_eddies(t0, t1, cfg, look, topo)
    du = load_duacs(t0, t1).mean("time")
    sub = du.sel(longitude=slice(EXT[0] - 0.5, EXT[1] + 0.5), latitude=slice(EXT[2] - 0.5, EXT[3] + 0.5))

    lon, lat, z = topo.longitude, topo.latitude, topo.altitude
    ax.contourf(lon, lat, z, levels=[0, 1e4], colors=["0.82"], zorder=3)
    ax.contour(lon, lat, z, levels=[0], colors="k", linewidths=0.6, zorder=4)
    cs = ax.contour(lon, lat, z, levels=[-1000, -200, -50], colors="0.55", linewidths=0.5,
                    linestyles=["-", "--", ":"], zorder=1)
    if big:
        ax.clabel(cs, fmt=lambda v: f"{-v:.0f} m", fontsize=6)
    ax.contour(sub.longitude, sub.latitude, sub.adt, levels=np.arange(-1, 1.5, 0.05), colors="0.35",
               linewidths=0.4, zorder=2)
    sk = 2
    ax.quiver(sub.longitude[::sk], sub.latitude[::sk], sub.ugos.values[::sk, ::sk], sub.vgos.values[::sk, ::sk],
              scale=10, width=0.0018, color="0.45", zorder=2)

    labelled = {}
    for ed in eds:
        c, col = ed["cont_e"], COL[ed["polarity"]]
        if ed["date"] != mid:
            if ed["robust"]:
                ax.plot(*c.T, color=col, lw=0.5, alpha=0.35, zorder=5)
            continue
        if not ed["robust"]:
            ax.plot(*c.T, color=col, lw=0.8, ls=":", zorder=5)
            continue
        ls = "--" if ed["unconfirmed"] else "-"
        ax.fill(*c.T, color=col, alpha=0.08 if ed["unconfirmed"] else 0.18, zorder=5)
        ax.plot(*c.T, color=col, lw=2.0, ls=ls, zorder=6)
        if ed["track"]:
            labelled[ed["track"]] = ed
    # centre paths and labels of the robust eddies present on the middle day
    for tr, ed in labelled.items():
        path = sorted((x for x in eds if x["track"] == tr), key=lambda x: x["date"])
        ax.plot([p["lon"] for p in path], [p["lat"] for p in path], "-", color=COL[ed["polarity"]],
                lw=1.0, zorder=7)
        ax.plot(ed["lon"], ed["lat"], "o", ms=4, color=COL[ed["polarity"]], mec="w", mew=0.6, zorder=8)
        pos = (ed["lon"], ed["lat"])
        if not (EXT[0] < pos[0] < EXT[1] and EXT[2] < pos[1] < EXT[3]):
            c = ed["cont_e"]       # centre out of view: label at the mean of the visible contour
            v = (c[:, 0] > EXT[0] + 0.2) & (c[:, 0] < EXT[1] - 0.2) & (c[:, 1] > EXT[2] + 0.1) & (c[:, 1] < EXT[3] - 0.1)
            pos = tuple(c[v].mean(0)) if v.any() else None
        if pos is not None:
            txt = f"{tr}{'?' if ed['unconfirmed'] else ''}\n{ed['amp_cm']:.0f} cm, R {ed['radius_e_km']:.0f} km"
            ax.annotate(txt if big else tr + ("?" if ed["unconfirmed"] else ""), pos,
                        xytext=(-75, -4) if pos[0] > EXT[1] - 0.8 else (5, -4), textcoords="offset points", fontsize=7 if big else 6,
                        color="k", zorder=10,
                        bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.75))

    ax.plot(st.Longitude, st.Latitude, "o", ms=7 if big else 4.5, mfc="#1a9641", mec="k", mew=0.5, zorder=11)
    plot_moorings(ax, mo, ms=11 if big else 7, zorder=12)
    if big:
        for _, s in pd.concat([st, mo]).iterrows():
            dy = -9 if s.kind == "mooring" else 3
            ax.annotate(s.Name, (s.Longitude, s.Latitude), xytext=(4, dy), textcoords="offset points",
                        fontsize=6.5, zorder=12, color="0.1")
    ax.set_xlim(EXT[0], EXT[1])
    ax.set_ylim(EXT[2], EXT[3])
    ax.set_aspect(1 / np.cos(np.deg2rad(0.5 * (EXT[2] + EXT[3]))))
    ax.tick_params(labelsize=7)
    ax.set_title(f"{name}  {t0} to {t1}   (bold: {mid:%Y-%m-%d})", fontsize=10 if big else 8)
    return labelled


def legend(ax, fs=7):
    h = [Line2D([], [], color=COL["Anticyclonic"], lw=2, label="anticyclone (warm), robust"),
         Line2D([], [], color=COL["Cyclonic"], lw=2, label="cyclone (cold), robust"),
         Line2D([], [], color="0.3", lw=2, ls="--", label="robust but unconfirmed (shelf / checked)"),
         Line2D([], [], color="0.3", lw=0.8, ls=":", label="weak (< 2 cm or R < 40 km)"),
         Line2D([], [], color="0.3", lw=0.5, alpha=0.5, label="other cruise days"),
         Line2D([], [], color="0.35", lw=0.4, label="DUACS ADT, 5 cm"),
         Line2D([], [], marker="o", ls="", ms=7, mfc="#1a9641", mec="k", mew=0.5, label="station"),
         *plot_moorings(ax, pd.DataFrame(columns=["Longitude", "Latitude", "mooring_type"]))]
    ax.legend(handles=h, loc="upper right", fontsize=fs, framealpha=0.9).set_zorder(20)


def main():
    cfg = load_cfg()
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    look = track_lookup()
    OUT.mkdir(parents=True, exist_ok=True)
    names = sys.argv[1:] or list(cfg["cruises"])
    for n in names:
        t0, t1 = cfg["cruises"][n]
        fig, ax = plt.subplots(figsize=(11, 8.4), constrained_layout=True)
        lab = draw(ax, n, t0, t1, cfg, look, topo, st, mo)
        legend(ax)
        fig.suptitle("py-eddy-tracker eddies on DUACS (0.125°, daily); effective contours", fontsize=9)
        fig.savefig(OUT / f"{n}.png", dpi=150)
        plt.close(fig)
        print(n, ", ".join(f"{k}{'?' if v['unconfirmed'] else ''} ({v['amp_cm']:.1f} cm)" for k, v in lab.items()))
    if not sys.argv[1:]:
        fig, axs = plt.subplots(2, 3, figsize=(17, 9.5), constrained_layout=True)
        for ax, n in zip(axs.ravel(), cfg["cruises"]):
            draw(ax, n, *cfg["cruises"][n], cfg, look, topo, st, mo, big=False)
        legend(axs[0, 0], fs=6)
        fig.suptitle("REACH cruises: py-eddy-tracker eddies on DUACS; red anticyclone, blue cyclone; "
                     "dashed = unconfirmed, ? = unconfirmed track", fontsize=10)
        fig.savefig(OUT / "all_cruises.png", dpi=130)
        plt.close(fig)


if __name__ == "__main__":
    main()
