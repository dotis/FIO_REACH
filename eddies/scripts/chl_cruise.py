"""MODIS-Aqua chl during each REACH cruise: a cruise composite and daily images, as chl and as
"plume anomaly" against the mission climatology.

    python scripts/chl_cruise.py

Needs the 2025+ daily files (data/raw/modis_chl_daily/, from chl_mission_clim.py) and
data/products/chl/modis_chl_mission_clim.nc. Main env.

Composite = mean of log10 daily chl over the cruise days (first to last day, inclusive),
STRAYLIGHT_MASK in plume.straylight_keep, i.e. a geometric mean. Anomaly = composite minus
the mission mean (same screening), in log10 (+0.2 = 1.6x, the plume threshold, outlined).
Daily images cover the cruise plus DAYS_AROUND days before and after.

Writes
  data/products/chl/cruise_composites.nc         composite, anomaly, n valid days per cruise
  figures/chl_cruise/composites.png              all cruises: composite and anomaly
  figures/chl_cruise/<cruise>_composite.png      one cruise, larger, with station labels
  figures/chl_cruise/<cruise>_daily_anom.png     daily anomaly maps
  figures/chl_cruise/<cruise>_daily_chl.png      daily chl maps
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from common import ROOT, RAW, load_cfg, load_sites
from chl_plume_8day import base

PROD = ROOT / "data" / "products" / "chl"
DAILY = RAW / "modis_chl_daily"
FIG = ROOT / "figures" / "chl_cruise"
DAYS_AROUND = 3
VMAX = 1.0
ATICKS = ([-1, -0.5, -0.3, 0, 0.3, 0.5, 1], ["0.1×", "0.3×", "0.5×", "1×", "2×", "3×", "10×"])
CTICKS = ([-1.5, -1, -0.5, 0, 0.5, 1], ["0.03", "0.1", "0.3", "1", "3", "10"])


def cmaps():
    a = plt.get_cmap("RdBu_r").copy(); a.set_bad("0.9")
    c = plt.get_cmap("viridis").copy(); c.set_bad("0.9")
    return a, c


def main():
    cfg = load_cfg()
    r, thr = cfg["region"], cfg["plume"]["anom_threshold"]
    keep = sorted(cfg["plume"]["straylight_keep"])
    suf = {(0, 1, 2): "_all", (0, 1): "_no2", (0,): "_clean"}[tuple(keep)]
    ref = xr.open_dataset(PROD / "modis_chl_mission_clim.nc")[f"mean_log10{suf}"]
    daily = xr.open_mfdataset(sorted(DAILY.glob("modis_chl_*.nc")), combine="by_coords").drop_duplicates("time")
    daily = daily.assign_coords(latitude=ref.latitude, longitude=ref.longitude)
    st, mo = load_sites()
    topo = xr.open_dataset(RAW / "etopo1.nc")
    cmap_a, cmap_c = cmaps()
    FIG.mkdir(parents=True, exist_ok=True)
    ocean = ref.notnull()

    def cover(x):
        return float((x.notnull() & ocean).sum() / ocean.sum())

    comps = {}
    for c, (t0, t1) in cfg["cruises"].items():
        t0, t1 = pd.Timestamp(t0), pd.Timestamp(t1)
        win = daily.sel(time=slice(t0 - pd.Timedelta(days=DAYS_AROUND),
                                   t1 + pd.Timedelta(days=DAYS_AROUND, hours=23))).load()
        ok = (win.chlor_a > 0) & win.STRAYLIGHT_MASK.isin(keep)
        lg = np.log10(win.chlor_a.where(ok))
        days = pd.DatetimeIndex(win.time.values).normalize()
        on = (days >= t0) & (days <= t1)
        comp = lg.isel(time=on).mean("time")
        anom = comp - ref
        comps[c] = (comp, anom, ok.isel(time=on).sum("time"), t0, t1)
        print(f"{c}: {on.sum()} cruise days, composite coverage {cover(comp):.0%}")

        # one cruise, larger
        fig, axs = plt.subplots(1, 2, figsize=(14, 5.6), constrained_layout=True)
        m = axs[0].pcolormesh(ref.longitude, ref.latitude, comp, cmap=cmap_c, vmin=-1.5, vmax=1, shading="auto")
        cb = fig.colorbar(m, ax=axs[0], shrink=0.8, label="chlor_a (mg m$^{-3}$)"); cb.set_ticks(CTICKS[0], labels=CTICKS[1])
        base(axs[0], topo, r, st, mo, labels=False)
        axs[0].set_title(f"{c}: MODIS-Aqua chl, geometric mean of {on.sum()} daily images "
                         f"{t0:%Y-%m-%d} to {t1:%Y-%m-%d} (coverage {cover(comp):.0%})", fontsize=8)
        m = axs[1].pcolormesh(ref.longitude, ref.latitude, anom, cmap=cmap_a, vmin=-VMAX, vmax=VMAX, shading="auto")
        axs[1].contour(ref.longitude, ref.latitude, anom.fillna(-9), [thr], colors="k", linewidths=0.7)
        cb = fig.colorbar(m, ax=axs[1], shrink=0.8, label="anomaly, log10(chl / mission mean)"); cb.set_ticks(ATICKS[0], labels=ATICKS[1])
        base(axs[1], topo, r, st, mo)
        axs[1].set_title(f"{c}: anomaly from the MODIS mission mean (black line: plume threshold, "
                         f"{10 ** thr:.1f}×)", fontsize=8)
        fig.savefig(FIG / f"{c}_composite.png", dpi=120)
        plt.close(fig)

        # daily images
        n = len(days)
        ncol = 5
        nrow = int(np.ceil(n / ncol))
        for kind in ("anom", "chl"):
            fig, axs = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.6 * nrow + 0.6), constrained_layout=True)
            for ax in axs.ravel()[n:]:
                ax.set_visible(False)
            for k, ax in enumerate(axs.ravel()[:n]):
                x = lg.isel(time=k)
                if kind == "anom":
                    x = x - ref
                    m = ax.pcolormesh(ref.longitude, ref.latitude, x, cmap=cmap_a, vmin=-VMAX, vmax=VMAX, shading="auto")
                else:
                    m = ax.pcolormesh(ref.longitude, ref.latitude, x, cmap=cmap_c, vmin=-1.5, vmax=1, shading="auto")
                base(ax, topo, r, st, mo, labels=False)
                tag = f"cruise day {(days[k] - t0).days + 1}" if on[k] else ("before" if days[k] < t0 else "after")
                ax.set_title(f"{days[k]:%a %Y-%m-%d} ({tag}) {cover(x):.0%}", fontsize=7,
                             fontweight="bold" if on[k] else "normal")
                ax.tick_params(labelsize=5)
            if kind == "anom":
                cb = fig.colorbar(m, ax=axs, shrink=0.6, label="anomaly, log10(chl / mission mean)"); cb.set_ticks(ATICKS[0], labels=ATICKS[1])
                what = "chl anomaly from the mission mean"
            else:
                cb = fig.colorbar(m, ax=axs, shrink=0.6, label="chlor_a (mg m$^{-3}$)"); cb.set_ticks(CTICKS[0], labels=CTICKS[1])
                what = "chl"
            fig.suptitle(f"{c} ({t0:%Y-%m-%d} to {t1:%Y-%m-%d}): daily MODIS-Aqua {what}, {DAYS_AROUND} days "
                         f"either side (bold: cruise days; % = clear-sky coverage; straylight levels {keep})", fontsize=9)
            fig.savefig(FIG / f"{c}_daily_{kind}.png", dpi=100)
            plt.close(fig)

    # all cruises
    names = list(comps)
    fig, axs = plt.subplots(len(names), 2, figsize=(11, 3.9 * len(names)), constrained_layout=True)
    for row, c in zip(axs, names):
        comp, anom, n, t0, t1 = comps[c]
        m1 = row[0].pcolormesh(ref.longitude, ref.latitude, comp, cmap=cmap_c, vmin=-1.5, vmax=1, shading="auto")
        m2 = row[1].pcolormesh(ref.longitude, ref.latitude, anom, cmap=cmap_a, vmin=-VMAX, vmax=VMAX, shading="auto")
        row[1].contour(ref.longitude, ref.latitude, anom.fillna(-9), [thr], colors="k", linewidths=0.6)
        for ax in row:
            base(ax, topo, r, st, mo, labels=False)
        row[0].set_title(f"{c} {t0:%Y-%m-%d} to {t1:%Y-%m-%d}: chl composite ({cover(comp):.0%} clear)", fontsize=8)
        row[1].set_title(f"{c}: anomaly from the mission mean", fontsize=8)
    cb = fig.colorbar(m1, ax=axs[:, 0], shrink=0.4, label="chlor_a (mg m$^{-3}$)"); cb.set_ticks(CTICKS[0], labels=CTICKS[1])
    cb = fig.colorbar(m2, ax=axs[:, 1], shrink=0.4, label="anomaly, log10(chl / mission mean)"); cb.set_ticks(ATICKS[0], labels=ATICKS[1])
    fig.suptitle(f"MODIS-Aqua chl over each REACH cruise (geometric mean of daily images, straylight levels {keep}); "
                 f"black line: plume threshold {10 ** thr:.1f}×", fontsize=9)
    fig.savefig(FIG / "composites.png", dpi=110)
    plt.close(fig)

    ds = xr.Dataset({f"{v}_{c}": x for c, (comp, anom, n, *_ ) in comps.items()
                     for v, x in (("log10_chl", comp), ("anom_log10", anom), ("n_valid_days", n))})
    ds.attrs.update(cruises=str(cfg["cruises"]), composite=f"mean log10 daily chl, STRAYLIGHT_MASK in {keep}",
                    reference=f"mission mean_log10{suf}", created_by="FIO_REACH/eddies/scripts/chl_cruise.py")
    ds.to_netcdf(PROD / "cruise_composites.nc")
    print("figures in", FIG)


if __name__ == "__main__":
    main()
