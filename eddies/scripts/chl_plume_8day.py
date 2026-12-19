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
  figures/chl_plume/8day/<start>.png              composite and anomaly, one per period
  figures/chl_plume/cruises.png                   the 8-day period at each cruise middle
  figures/chl_plume/site_timeline.png             station x period anomaly
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from common import ROOT, RAW, load_cfg, load_sites, plot_moorings

PROD = ROOT / "data" / "products" / "chl"
DAILY = RAW / "modis_chl_daily"
FIG = ROOT / "figures" / "chl_plume"
START = pd.Timestamp("2025-01-01")
VMAX = 1.0       # colour range of the anomaly, log10 units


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
        v = anom.isel(latitude=slice(i - 1, i + 2), longitude=slice(j - 1, j + 2)).median(["latitude", "longitude"])
        for t, x in zip(starts, v.values):
            rows.append(dict(period_start=t.date(), site=s.Name, kind=s.kind, lat=s.Latitude,
                             lon=s.Longitude, depth_m=s.Depth, anom_log10=round(float(x), 3)))
    sdf = pd.DataFrame(rows)
    sdf.to_csv(PROD / "site_chl_anom_8day.csv", index=False)

    topo = xr.open_dataset(RAW / "etopo1.nc")
    (FIG / "8day").mkdir(parents=True, exist_ok=True)
    cmap_a = plt.get_cmap("RdBu_r").copy()
    cmap_a.set_bad("0.9")
    cmap_c = plt.get_cmap("viridis").copy()
    cmap_c.set_bad("0.9")
    for k, (a, b) in enumerate(periods(t_end)):
        fig, axs = plt.subplots(1, 2, figsize=(13, 5.4), constrained_layout=True)
        m = axs[0].pcolormesh(comp.longitude, comp.latitude, comp[k], cmap=cmap_c, vmin=-1.5, vmax=1.0, shading="auto")
        cb = fig.colorbar(m, ax=axs[0], shrink=0.8, label="chlor_a (mg m$^{-3}$)")
        cb.set_ticks([-1.5, -1, -0.5, 0, 0.5, 1]); cb.set_ticklabels(["0.03", "0.1", "0.3", "1", "3", "10"])
        base(axs[0], topo, r, st, mo, labels=False)
        axs[0].set_title(f"8-day chl (geometric mean of daily MODIS-Aqua) {a:%Y-%m-%d} to {b:%Y-%m-%d}", fontsize=8)
        m = axs[1].pcolormesh(anom.longitude, anom.latitude, anom[k], cmap=cmap_a, vmin=-VMAX, vmax=VMAX, shading="auto")
        cb = fig.colorbar(m, ax=axs[1], shrink=0.8, label="anomaly, log10(chl / mission mean)")
        cb.set_ticks([-1, -0.5, -0.3, 0, 0.3, 0.5, 1]); cb.set_ticklabels(["0.1×", "0.3×", "0.5×", "1×", "2×", "3×", "10×"])
        base(axs[1], topo, r, st, mo)
        axs[1].set_title(f"Anomaly from the MODIS mission mean (2002–2026; straylight levels kept: {keep})", fontsize=8)
        fig.savefig(FIG / "8day" / f"{a:%Y%m%d}.png", dpi=110)
        plt.close(fig)

    # cruise overview: the period containing each cruise middle
    fig, axs = plt.subplots(2, 3, figsize=(17, 9), constrained_layout=True)
    for ax, (c, (t0, t1)) in zip(axs.ravel(), cfg["cruises"].items()):
        mid = pd.Timestamp(t0) + (pd.Timestamp(t1) - pd.Timestamp(t0)) / 2
        k = max(i for i, s in enumerate(starts) if s <= mid)
        m = ax.pcolormesh(anom.longitude, anom.latitude, anom[k], cmap=cmap_a, vmin=-VMAX, vmax=VMAX, shading="auto")
        base(ax, topo, r, st, mo, labels=False)
        ax.set_title(f"{c} {t0} to {t1}; 8-day period from {starts[k]:%Y-%m-%d}", fontsize=8)
    cb = fig.colorbar(m, ax=axs, shrink=0.6, label="anomaly, log10(chl / mission mean)")
    cb.set_ticks([-1, -0.5, -0.3, 0, 0.3, 0.5, 1]); cb.set_ticklabels(["0.1×", "0.3×", "0.5×", "1×", "2×", "3×", "10×"])
    fig.suptitle("MODIS-Aqua 8-day chlorophyll anomaly from the mission mean during REACH cruises "
                 "(green dots: stations; stars: moorings; grey: no data)", fontsize=10)
    fig.savefig(FIG / "cruises.png", dpi=120)
    plt.close(fig)

    # station timeline, north to south
    order = sites.sort_values("Latitude", ascending=False).Name.tolist()
    piv = sdf.pivot(index="site", columns="period_start", values="anom_log10").reindex(order)
    x = [pd.Timestamp(t) for t in piv.columns] + [pd.Timestamp(piv.columns[-1]) + pd.Timedelta(days=8)]
    fig, ax = plt.subplots(figsize=(14, 7), constrained_layout=True)
    m = ax.pcolormesh(x, np.arange(len(order) + 1), np.ma.masked_invalid(piv.values), cmap=cmap_a,
                      vmin=-VMAX, vmax=VMAX)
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
    cb = fig.colorbar(m, ax=ax, label="anomaly, log10(chl / mission mean)")
    cb.set_ticks([-1, -0.5, -0.3, 0, 0.3, 0.5, 1]); cb.set_ticklabels(["0.1×", "0.3×", "0.5×", "1×", "2×", "3×", "10×"])
    ax.set_title("8-day MODIS-Aqua chl anomaly from the mission mean at each site (3×3 pixel median); "
                 "sites north to south; boxes = cruises; grey = no data", fontsize=9)
    fig.savefig(FIG / "site_timeline.png", dpi=130)
    print("figures in", FIG)


if __name__ == "__main__":
    main()
