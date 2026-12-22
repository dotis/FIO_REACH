"""8-day chlorophyll anomaly ("plume") images against the MODIS mission climatology.

    python scripts/chl_plume_8day.py

Needs data/products/chl/modis_chl_mission_clim.nc and the 2025+ daily chunks kept by
chl_mission_clim.py in data/raw/modis_chl_daily/.

8-day periods follow the NASA standard: each year, periods start on day-of-year 1, 9,
17, ..., 361 (the last one is 5 or 6 days).
Composite = mean of log10(daily chl) over the valid days of the period (chl > 0 and
STRAYLIGHT_MASK in config plume.straylight_keep), i.e. a geometric mean, consistent with
the climatology's mean_log10 for the same screening.
Until 8-day composites are on the IMaRS ERDDAP, they are built here from the daily files.
When they are, check how they are averaged (arithmetic means are biased high relative to
geometric means) before switching.

Anomaly = composite log10(chl) - mission mean_log10 (one value per pixel, no seasonal
cycle removed: the seasonal plume shows up as a positive anomaly). +0.3 = 2x, +1 = 10x.

Writes:
  data/products/chl/modis_chl_8day_anom.nc        composite, anomaly, n valid days
  data/products/chl/site_chl_anom_8day.csv        anomaly at every station / mooring
                                                  (median of the 3x3 pixels around it)
  figures/chl_plume/8day/<start>.png              four panels per period: (a) chl, (b) linear chl
                                                  anomaly (mg m-3), (c) 8-day mean night SST
                                                  (moda_sst4, 1/48 deg) with robust eddies,
                                                  (d) DUACS ADT, currents, LC-water edge and PET
                                                  eddies on the middle day of the period
  figures/chl_plume/cruises.png                   linear anomaly in the period at each cruise middle
  figures/chl_plume/site_timeline.png             station x period linear anomaly

Maps show the anomaly on a linear scale (PI request 2026-12-22): chl - mission mean, both
geometric means, in mg m-3, colour range +-LMAX. The netCDF anomaly and the plume mask stay
in log10. The site CSV carries both (anom_log10, anom_mg_m3).
Eddy panels need data/products/eddies/contours_daily.csv (export_eddy_contours.py, pet env).
SST is cached by common.fetch_box in data/raw/box/.
    python scripts/chl_plume_8day.py 20260306 ...   redraw only these periods
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from matplotlib.lines import Line2D

from common import ROOT, RAW, fetch_box, load_cfg, load_duacs, load_sites, plot_moorings

PROD = ROOT / "data" / "products" / "chl"
DAILY = RAW / "modis_chl_daily"
FIG = ROOT / "figures" / "chl_plume"
START = pd.Timestamp("2025-01-01")
VMAX = 1.0       # colour range of the log10 anomaly (site timeline of the log anomaly is not drawn)
LMAX = 0.5       # colour range of the linear anomaly, mg m-3 (saturates at the coast)
EDDY = ROOT / "data" / "products" / "eddies" / "contours_daily.csv"
COL = {"Anticyclonic": "#c0392b", "Cyclonic": "#1f5fa8"}


def periods(t_end):
    out = []
    for y in range(START.year, t_end.year + 1):
        for d in range(1, 367, 8):
            a = pd.Timestamp(year=y, month=1, day=1) + pd.Timedelta(days=d - 1)
            if a.year != y:
                break
            b = min(a + pd.Timedelta(days=7), pd.Timestamp(year=y, month=12, day=31))
            if a <= t_end:
                out.append((a, min(b, t_end)))
    return out


def base(ax, topo, r, st, mo, labels=True):
    lon, lat, z = topo.longitude, topo.latitude, topo.altitude
    ax.contourf(lon, lat, z, levels=[0, 1e4], colors=["0.82"], zorder=3)
    ax.contour(lon, lat, z, levels=[0], colors="k", linewidths=0.6, zorder=4)
    ax.contour(lon, lat, z, levels=[-1000, -200, -50], colors="0.35", linewidths=0.5,
               linestyles=["-", "--", ":"], zorder=4)
    ax.plot(st.Longitude, st.Latitude, "o", ms=5 if labels else 3.5, mfc="#1a9641", mec="k",
            mew=0.5, zorder=6)
    plot_moorings(ax, mo, ms=9 if labels else 6, zorder=7)
    if labels:
        for _, s in st.iterrows():
            ax.annotate(s.Name, (s.Longitude, s.Latitude), xytext=(3, 3),
                        textcoords="offset points", fontsize=6, zorder=8)
    ax.set_xlim(r["lon_min"], r["lon_max"])
    ax.set_ylim(r["lat_min"], r["lat_max"])
    ax.set_aspect(1 / np.cos(np.deg2rad(0.5 * (r["lat_min"] + r["lat_max"]))))
    ax.tick_params(labelsize=7)


def load_contours():
    """Daily PET effective contours (export_eddy_contours.py), grouped by day."""
    if not EDDY.exists():
        print(f"no {EDDY}: run export_eddy_contours.py in the pet env; eddy panel left empty")
        return {}
    df = pd.read_csv(EDDY, parse_dates=["date"])
    return {d: g for d, g in df.groupby("date")}


def draw_eddies(ax, day, eddies, topo, cfg, full=True):
    """Effective contours on `day`. Robust: solid (dashed if unconfirmed), filled when full;
    weak: dotted, only when full. Returns the robust tracks drawn."""
    e = cfg["eddies"]
    g = eddies.get(pd.Timestamp(day))
    out = []
    if g is None:
        return out
    for _, c in g.groupby("eid", sort=False):
        h = c.iloc[0]
        col = COL[h.polarity]
        if not h.robust:
            if full:
                ax.plot(c.lon, c.lat, color=col, lw=0.7, ls=":", zorder=5)
            continue
        z = -float(topo.altitude.sel(latitude=h.lat_c, longitude=h.lon_c, method="nearest"))
        trk = h.track if isinstance(h.track, str) else ""
        unc = z < e["shelf_depth_m"] or trk in e["unconfirmed_tracks"]
        if full:
            ax.fill(c.lon, c.lat, color=col, alpha=0.08 if unc else 0.18, zorder=5)
        ax.plot(c.lon, c.lat, color=col, lw=1.8 if full else 1.2, ls="--" if unc else "-", zorder=6)
        out.append((trk + ("?" if unc else ""), h))
    return out


def period_fig(k, a, b, comp, lin, sst, duacs, eddies, topo, cfg, st, mo, keep):
    """Four panels for one 8-day period: chl, linear chl anomaly, SST, ADT and eddies."""
    r = cfg["region"]
    mid = a + (b - a) / 2
    mid = pd.Timestamp(mid.date())
    fig, axs = plt.subplots(2, 2, figsize=(13, 10.6), constrained_layout=True)
    (ac, aa), (asst, ae) = axs

    cmap = plt.get_cmap("viridis").copy(); cmap.set_bad("0.9")
    m = ac.pcolormesh(comp.longitude, comp.latitude, comp[k], cmap=cmap, vmin=-1.5, vmax=1.0, shading="auto")
    cb = fig.colorbar(m, ax=ac, shrink=0.85, label="chlor_a (mg m$^{-3}$)")
    cb.set_ticks([-1.5, -1, -0.5, 0, 0.5, 1]); cb.set_ticklabels(["0.03", "0.1", "0.3", "1", "3", "10"])
    base(ac, topo, r, st, mo, labels=False)
    ac.set_title("(a) 8-day chl, geometric mean of daily MODIS-Aqua", fontsize=8)

    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("0.9")
    m = aa.pcolormesh(lin.longitude, lin.latitude, lin[k], cmap=cmap, vmin=-LMAX, vmax=LMAX, shading="auto")
    fig.colorbar(m, ax=aa, shrink=0.85, extend="both", label="chl − mission mean (mg m$^{-3}$)")
    base(aa, topo, r, st, mo)
    aa.set_title(f"(b) chl anomaly from the MODIS mission mean (2002–2026), linear; straylight kept {keep}",
                 fontsize=8)

    cmap = plt.get_cmap("inferno").copy(); cmap.set_bad("0.9")
    if sst is not None and np.isfinite(sst.values).any():
        s = sst.mean("time")
        lo, hi = np.nanpercentile(s, [2, 98])
        lo, hi = np.floor(lo * 2) / 2, np.ceil(hi * 2) / 2
        m = asst.pcolormesh(s.longitude, s.latitude, s, cmap=cmap, vmin=lo, vmax=hi, shading="auto")
        fig.colorbar(m, ax=asst, shrink=0.85, extend="both", label="SST (°C)")
    base(asst, topo, r, st, mo, labels=False)
    draw_eddies(asst, mid, eddies, topo, cfg, full=False)
    asst.set_title(f"(c) 8-day mean night SST (MODIS-Aqua SST4, 1/48°); robust eddies on {mid:%Y-%m-%d}",
                   fontsize=8)

    # (d) DUACS ADT, currents, Loop Current water and PET eddies on the middle day
    adt = duacs.sel(time=slice(a, b + pd.Timedelta("23h59m"))).load()
    deep = topo.altitude.interp(latitude=adt.latitude, longitude=adt.longitude, method="nearest") < -200
    rel = (adt.adt - adt.adt.where(deep).median(["latitude", "longitude"])).mean("time")
    um, vm, am = adt.ugos.mean("time"), adt.vgos.mean("time"), adt.adt.mean("time")
    ae.contour(am.longitude, am.latitude, am, levels=np.arange(-1, 1.5, 0.05), colors="0.55",
               linewidths=0.4, zorder=2)
    ae.contour(rel.longitude, rel.latitude, rel, levels=[cfg["regimes"]["lc_adt_rel_m"]], colors="k",
               linewidths=1.6, zorder=3)
    sk = 2
    ae.quiver(um.longitude[::sk], um.latitude[::sk], um.values[::sk, ::sk], vm.values[::sk, ::sk],
              scale=10, width=0.0018, color="0.4", zorder=2)
    drawn = draw_eddies(ae, mid, eddies, topo, cfg)
    base(ae, topo, r, st, mo, labels=False)
    for trk, h in drawn:
        if trk and r["lon_min"] < h.lon_c < r["lon_max"] and r["lat_min"] < h.lat_c < r["lat_max"]:
            ae.annotate(f"{trk}\n{h.amp_cm:.0f} cm, R {h.radius_e_km:.0f} km", (h.lon_c, h.lat_c),
                        xytext=(4, -4), textcoords="offset points", fontsize=6.5, zorder=10,
                        bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.75))
    hd = [Line2D([], [], color=COL["Anticyclonic"], lw=1.8, label="anticyclone, robust"),
          Line2D([], [], color=COL["Cyclonic"], lw=1.8, label="cyclone, robust"),
          Line2D([], [], color="0.3", lw=1.8, ls="--", label="robust, unconfirmed"),
          Line2D([], [], color="0.3", lw=0.7, ls=":", label="weak"),
          Line2D([], [], color="0.55", lw=0.4, label="ADT, 5 cm"),
          Line2D([], [], color="k", lw=1.6, label=f"LC water edge (ADT +{cfg['regimes']['lc_adt_rel_m']:.2f} m)")]
    ae.legend(handles=hd, loc="lower right", fontsize=6, framealpha=0.9).set_zorder(20)
    ae.set_title(f"(d) DUACS ADT and geostrophic currents (8-day mean); PET eddies on {mid:%Y-%m-%d}",
                 fontsize=8)

    fig.suptitle(f"8-day period {a:%Y-%m-%d} to {b:%Y-%m-%d}   (green dots: stations; stars: moorings; "
                 "grey: no data)", fontsize=10)
    fig.savefig(FIG / "8day" / f"{a:%Y%m%d}.png", dpi=110)
    plt.close(fig)


def main():
    cfg = load_cfg()
    r = cfg["region"]
    keep = sorted(cfg["plume"]["straylight_keep"])
    suf = {(0, 1, 2): "_all", (0, 1): "_no2", (0,): "_clean"}[tuple(keep)]
    clim = xr.open_dataset(PROD / "modis_chl_mission_clim.nc")
    ref = clim[f"mean_log10{suf}"]
    daily = xr.open_mfdataset(sorted(DAILY.glob("modis_chl_*.nc")), combine="by_coords").drop_duplicates("time")
    daily = daily.sel(time=slice(START, None))
    t_end = pd.Timestamp(daily.time.values[-1])

    comps, ns, starts = [], [], []
    for a, b in periods(t_end):
        d = daily.sel(time=slice(a, b + pd.Timedelta("23h59m"))).load()
        ok = (d.chlor_a > 0) & d.STRAYLIGHT_MASK.isin(keep)
        lg = np.log10(d.chlor_a.where(ok))
        comps.append(lg.mean("time"))
        ns.append(ok.sum("time"))
        starts.append(a)
    comp = xr.concat(comps, dim=pd.Index(starts, name="time"))
    nval = xr.concat(ns, dim=pd.Index(starts, name="time"))
    comp = comp.assign_coords(latitude=ref.latitude, longitude=ref.longitude)
    anom = comp - ref
    lin = 10 ** comp - 10 ** ref          # linear anomaly, mg m-3 (geometric means)
    out = xr.Dataset(dict(log10_chl_8day=comp.astype("f4"), anom_log10=anom.astype("f4"),
                          n_valid_days=nval.astype("i2")),
                     attrs=dict(reference="mission mean_log10, " + clim.attrs.get("period", ""),
                                composite=f"mean of log10 daily chl, STRAYLIGHT_MASK in {keep}",
                                created_by="FIO_REACH/eddies/scripts/chl_plume_8day.py"))
    out.to_netcdf(PROD / "modis_chl_8day_anom.nc")
    print(f"wrote {PROD / 'modis_chl_8day_anom.nc'}: {len(starts)} periods to {t_end:%Y-%m-%d}")

    # anomaly at the sites: median of the 3x3 pixels around each site
    st, mo = load_sites()
    sites = pd.concat([st, mo], ignore_index=True)
    rows = []
    for _, s in sites.iterrows():
        i = int(np.abs(anom.latitude.values - s.Latitude).argmin())
        j = int(np.abs(anom.longitude.values - s.Longitude).argmin())
        win = dict(latitude=slice(i - 1, i + 2), longitude=slice(j - 1, j + 2))
        v = anom.isel(**win).median(["latitude", "longitude"])
        w = lin.isel(**win).median(["latitude", "longitude"])
        for t, x, y in zip(starts, v.values, w.values):
            rows.append(dict(period_start=t.date(), site=s.Name, kind=s.kind, lat=s.Latitude,
                             lon=s.Longitude, depth_m=s.Depth, anom_log10=round(float(x), 3),
                             anom_mg_m3=round(float(y), 3)))
    sdf = pd.DataFrame(rows)
    sdf.to_csv(PROD / "site_chl_anom_8day.csv", index=False)

    topo = xr.open_dataset(RAW / "etopo1.nc")
    eddies = load_contours()
    # open DUACS once: reopening it for every period segfaults netCDF4 after ~10 periods
    duacs = load_duacs(START, t_end).sel(latitude=slice(22, 31), longitude=slice(-92, -81))[["adt", "ugos", "vgos"]].load()
    (FIG / "8day").mkdir(parents=True, exist_ok=True)
    only = set(sys.argv[1:])       # optional: period start dates (YYYYMMDD) to redraw
    for k, (a, b) in enumerate(periods(t_end)):
        if only and f"{a:%Y%m%d}" not in only:
            continue
        sst = fetch_box("sst_modis", a, b, stride=2, cfg=cfg)
        period_fig(k, a, b, comp, lin, sst, duacs, eddies, topo, cfg, st, mo, keep)

    cmap_a = plt.get_cmap("RdBu_r").copy()
    cmap_a.set_bad("0.9")
    # cruise overview: the period containing each cruise middle
    fig, axs = plt.subplots(2, 3, figsize=(17, 9), constrained_layout=True)
    for ax, (c, (t0, t1)) in zip(axs.ravel(), cfg["cruises"].items()):
        mid = pd.Timestamp(t0) + (pd.Timestamp(t1) - pd.Timestamp(t0)) / 2
        k = max(i for i, s in enumerate(starts) if s <= mid)
        m = ax.pcolormesh(lin.longitude, lin.latitude, lin[k], cmap=cmap_a, vmin=-LMAX, vmax=LMAX, shading="auto")
        base(ax, topo, r, st, mo, labels=False)
        ax.set_title(f"{c} {t0} to {t1}; 8-day period from {starts[k]:%Y-%m-%d}", fontsize=8)
    fig.colorbar(m, ax=axs, shrink=0.6, extend="both", label="chl − mission mean (mg m$^{-3}$)")
    fig.suptitle("MODIS-Aqua 8-day chlorophyll anomaly (linear, mg m$^{-3}$) from the mission mean during REACH cruises "
                 "(green dots: stations; stars: moorings; grey: no data)", fontsize=10)
    fig.savefig(FIG / "cruises.png", dpi=120)
    plt.close(fig)

    # station timeline, north to south
    order = sites.sort_values("Latitude", ascending=False).Name.tolist()
    piv = sdf.pivot(index="site", columns="period_start", values="anom_mg_m3").reindex(order)
    x = [pd.Timestamp(t) for t in piv.columns] + [pd.Timestamp(piv.columns[-1]) + pd.Timedelta(days=8)]
    fig, ax = plt.subplots(figsize=(14, 7), constrained_layout=True)
    m = ax.pcolormesh(x, np.arange(len(order) + 1), np.ma.masked_invalid(piv.values), cmap=cmap_a,
                      vmin=-LMAX, vmax=LMAX)
    ax.set_facecolor("0.9")
    dep = sites.set_index("Name")
    ax.set_yticks(np.arange(len(order)) + 0.5)
    ax.set_yticklabels([f"{s} ({dep.Latitude[s]:.2f}N, {dep.Depth[s]:.0f} m)" for s in order], fontsize=7)
    ax.invert_yaxis()
    for c, (t0, t1) in cfg["cruises"].items():
        ax.axvspan(pd.Timestamp(t0), pd.Timestamp(t1) + pd.Timedelta(days=1), fill=False, ec="k", lw=1.2)
    top = ax.secondary_xaxis("top")
    mids = [pd.Timestamp(t0) + (pd.Timestamp(t1) - pd.Timestamp(t0)) / 2 for t0, t1 in cfg["cruises"].values()]
    top.set_xticks(mids, [c.replace("REACH", "R") for c in cfg["cruises"]], fontsize=7)
    fig.colorbar(m, ax=ax, extend="both", label="chl − mission mean (mg m$^{-3}$)")
    ax.set_title("8-day MODIS-Aqua chl anomaly (linear) from the mission mean at each site (3×3 pixel median); "
                 "sites north to south; boxes = cruises; grey = no data", fontsize=9)
    fig.savefig(FIG / "site_timeline.png", dpi=130)
    print("figures in", FIG)


if __name__ == "__main__":
    main()
