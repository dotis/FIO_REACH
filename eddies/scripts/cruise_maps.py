"""Exploratory 4-panel map per REACH cruise: what can we see?

Usage:
    python scripts/cruise_maps.py [REACH3 REACH4 ...]      (default: all cruises in config)

For each cruise window (dates in config.yaml: cruises):
  A  SST: median over the window of night SST, MODIS SST4 + VIIRS-SNPP merged
     (VIIRS - 0.20 C bias removed). Real pixels only, no gap filling.
  B  Chl: same for log10(chlor_a), MODIS + VIIRS-SNPP (VIIRS - 0.015 in log10).
  C  DUACS: window-mean absolute dynamic topography, geostrophic currents, and
     the Okubo-Weiss eddy-core contour W = -0.2 sigma_W (sigma over the box).
  D  SWOT KaRIn passes in the window: SSHA = ssha_karin_2 + height_cor_xover
     (both quality flags 0, >= 10 km from coast), same colour scale as DUACS SLA.
All panels: coastline, 50/200/1000 m isobaths, stations (dots), moorings (stars: purple surface, amber subsurface),
and window-mean DUACS ADT contours (every 5 cm) on A and B.

Writes figures/cruise_maps/<cruise>.png and figures/cruise_maps/summary.csv.
Exploratory only: thresholds and composites are first guesses, not final products.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from common import (ROOT, RAW, plot_moorings, fetch_box, load_cfg, load_duacs, load_sites, okubo_weiss,
                    swot_passes, swot_ssha)

SST_BIAS_VIIRS = 0.20      # C, VIIRS-SNPP minus MODIS SST4 (docs/LOG.md 2026-12-17)
CHL_BIAS_VIIRS = 0.015     # log10, VIIRS-SNPP minus MODIS
OUT = ROOT / "figures" / "cruise_maps"


def merged_median(parts):
    """Per-day mean across sensors, then median over days. Returns (median, n_days_valid)."""
    parts = [p.assign_coords(time=p.time.dt.floor("D")) for p in parts if p is not None]
    if not parts:
        return None, None
    stack = xr.concat(parts, dim="sensor", join="outer").mean("sensor", skipna=True)
    return stack.median("time", skipna=True), stack.notnull().sum("time")


def base(ax, topo, r, st, mo, labels=True):
    lon, lat, z = topo.longitude, topo.latitude, topo.altitude
    ax.contourf(lon, lat, z, levels=[0, 1e4], colors=["0.8"], zorder=3)
    ax.contour(lon, lat, z, levels=[0], colors="k", linewidths=0.6, zorder=4)
    cs = ax.contour(lon, lat, z, levels=[-1000, -200, -50], colors="0.35",
                    linewidths=0.5, linestyles=["-", "--", ":"], zorder=4)
    ax.clabel(cs, fmt=lambda v: f"{-v:.0f} m", fontsize=6)
    ax.plot(st.Longitude, st.Latitude, "o", ms=2.5, mfc="w", mec="k", mew=0.6, zorder=6)
    plot_moorings(ax, mo, ms=9, zorder=7)
    if labels:
        for _, s in st.iterrows():
            ax.annotate(s.Name, (s.Longitude, s.Latitude), xytext=(2, 2),
                        textcoords="offset points", fontsize=5, zorder=8)
    ax.set_xlim(r["lon_min"], r["lon_max"])
    ax.set_ylim(r["lat_min"], r["lat_max"])
    ax.set_aspect(1 / np.cos(np.deg2rad(0.5 * (r["lat_min"] + r["lat_max"]))))
    ax.tick_params(labelsize=7)


def cruise_map(name, t0, t1, cfg, topo, st, mo):
    r = cfg["region"]
    sst, n_sst = merged_median([fetch_box("sst_modis", t0, t1, cfg=cfg),
                                (lambda a: None if a is None else a - SST_BIAS_VIIRS)(
                                    fetch_box("sst_viirs", t0, t1, cfg=cfg))])
    chl_parts = []
    for key, bias in (("chl_modis", 0.0), ("chl_viirs_snpp", CHL_BIAS_VIIRS)):
        a = fetch_box(key, t0, t1, cfg=cfg)
        if a is not None:
            chl_parts.append(np.log10(a.where(a > 0)) - bias)
    lchl, n_chl = merged_median(chl_parts)

    du = load_duacs(t0, t1).mean("time")
    adt, u, v = du.adt, du.ugos, du.vgos
    W = okubo_weiss(u.values, v.values, du.latitude.values, du.longitude.values)
    inbox = ((du.latitude >= r["lat_min"]) & (du.latitude <= r["lat_max"])
             & (du.longitude >= r["lon_min"]) & (du.longitude <= r["lon_max"])).values
    sigW = np.nanstd(np.where(inbox, W, np.nan))
    passes = swot_passes(t0, t1)

    fig, axs = plt.subplots(2, 2, figsize=(13, 9.5), constrained_layout=True)
    fig.suptitle(f"{name}: {t0} to {t1}  (exploratory; real pixels only, no gap filling)",
                 fontsize=11)
    adt_levels = np.arange(-1.0, 1.5, 0.05)

    ax = axs[0, 0]
    if sst is not None and sst.notnull().any():
        vmin, vmax = np.nanpercentile(sst, [2, 98])
        m = ax.pcolormesh(sst.longitude, sst.latitude, sst, cmap="RdYlBu_r",
                          vmin=vmin, vmax=vmax, shading="auto")
        fig.colorbar(m, ax=ax, shrink=0.8, label="SST (°C)")
    ax.contour(adt.longitude, adt.latitude, adt, levels=adt_levels, colors="k",
               linewidths=0.4, alpha=0.6, zorder=5)
    base(ax, topo, r, st, mo)
    ax.set_title("A  Night SST, window median (MODIS SST4 + VIIRS); DUACS ADT contours 5 cm",
                 fontsize=8)

    ax = axs[0, 1]
    if lchl is not None and lchl.notnull().any():
        m = ax.pcolormesh(lchl.longitude, lchl.latitude, lchl, cmap="viridis",
                          vmin=-1.5, vmax=1.0, shading="auto")
        cb = fig.colorbar(m, ax=ax, shrink=0.8, label="chlor_a (mg m$^{-3}$)")
        cb.set_ticks([-1.5, -1, -0.5, 0, 0.5, 1])
        cb.set_ticklabels(["0.03", "0.1", "0.3", "1", "3", "10"])
    ax.contour(adt.longitude, adt.latitude, adt, levels=adt_levels, colors="w",
               linewidths=0.4, alpha=0.8, zorder=5)
    base(ax, topo, r, st, mo, labels=False)
    ax.set_title("B  Chlorophyll-a, window median (MODIS + VIIRS); DUACS ADT contours",
                 fontsize=8)

    ax = axs[1, 0]
    m = ax.pcolormesh(adt.longitude, adt.latitude, adt, cmap="RdBu_r", shading="auto",
                      vmin=float(adt.where(inbox).quantile(0.02)),
                      vmax=float(adt.where(inbox).quantile(0.98)))
    fig.colorbar(m, ax=ax, shrink=0.8, label="ADT (m)")
    ax.contour(du.longitude, du.latitude, W / sigW, levels=[-0.2], colors="lime",
               linewidths=1.0, zorder=5)
    sk = 2
    ax.quiver(du.longitude[::sk], du.latitude[::sk], u.values[::sk, ::sk], v.values[::sk, ::sk],
              scale=8, width=0.0025, zorder=5)
    base(ax, topo, r, st, mo, labels=False)
    ax.set_title("C  DUACS window-mean ADT, geostrophic currents; green: Okubo-Weiss W = -0.2σ",
                 fontsize=8)

    ax = axs[1, 1]
    ax.set_facecolor("0.95")
    for t, f in passes:
        with xr.open_dataset(f, decode_times=False) as p:
            h = swot_ssha(p)
            if not h.notnull().any():
                continue
            sc = ax.scatter(p.longitude.values.ravel(), p.latitude.values.ravel(),
                            c=h.values.ravel(), s=1.5, cmap="RdBu_r", vmin=-0.3, vmax=0.3,
                            linewidths=0, zorder=2)
    if passes:
        fig.colorbar(sc, ax=ax, shrink=0.8, label="SWOT SSHA (m)")
    base(ax, topo, r, st, mo, labels=False)
    ax.set_title(f"D  SWOT KaRIn passes in window: {len(passes)}  (ssha_karin_2 + height_cor_xover, qual 0)",
                 fontsize=8)

    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.png", dpi=150)
    plt.close(fig)

    def frac(a):
        return np.nan if a is None else float(a.notnull().mean())
    return dict(cruise=name, start=t0, end=t1,
                box_frac_with_sst=round(frac(sst), 2),
                box_frac_with_chl=round(frac(lchl), 2),
                swot_passes=len(passes),
                adt_range_box_cm=round(100 * float(adt.where(inbox).max() - adt.where(inbox).min()), 1),
                max_speed_box_ms=round(float(np.hypot(u, v).where(inbox).max()), 2))


def main():
    cfg = load_cfg()
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    names = sys.argv[1:] or list(cfg["cruises"])
    rows = []
    for n in names:
        t0, t1 = cfg["cruises"][n]
        print("map", n, t0, t1)
        rows.append(cruise_map(n, t0, t1, cfg, topo, st, mo))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "summary.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
