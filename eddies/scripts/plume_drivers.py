"""Plume metrics from the 8-day chl anomalies, and their relation to river discharge and wind.

Needs: chl_plume_8day.py, get_rivers.py, get_wind.py outputs. Main env.

Plume pixel: 8-day anomaly >= plume.anom_threshold (log10; 0.2 = 1.6x the mission mean).
Regions (depth from ETOPO1):
  WFS        West Florida Shelf, 10-200 m, east of plume.wfs_west_lon (Cape San Blas)
  NW shelf   10-200 m, west of that longitude (Panhandle, Mississippi Bight)
  offshore   deeper than 200 m
Metrics per 8-day period and region: share of valid (cloud-free) area that is plume, plume
area, cloud-free share. For the WFS also the southern extent: the southernmost latitude
reached by any plume patch that starts north of plume.wfs_source_lat (i.e. connected to the
Big Bend / Apalachicola source), patches found with 8-connectivity.

Drivers per period (same 8-day windows):
  discharge  mean m3/s for each river, and log10 ratio to the 2003-2024 day-of-year
             climatology (31-day smoothed)
  wind       daily mean over the WFS shelf box, rotated so "along-shelf" points toward
             plume.wfs_alongshelf_deg (downcoast, SSE: the direction that drives
             upwelling and southward shelf flow); also eastward wind over the NW shelf

Outputs
  data/products/chl/plume_metrics_8day.csv
  data/products/chl/plume_driver_lagcorr.csv
  figures/chl_plume/drivers_timeline.png
  figures/chl_plume/plume_frequency.png
  figures/chl_plume/driver_lagcorr.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

from common import HURR_C, ROOT, RAW, load_cfg, load_hurricanes, load_sites, mark_hurricanes

PROD = ROOT / "data" / "products"
FIG = ROOT / "figures" / "chl_plume"
GROUPS = {   # rivers west to east; plotted in this order
    "Mississippi": "Mississippi", "Pearl": "Mississippi Bight", "Pascagoula": "Mississippi Bight",
    "Tombigbee": "Mobile Bay", "Alabama": "Mobile Bay", "Escambia": "Panhandle",
    "Choctawhatchee": "Panhandle", "Apalachicola": "Apalachicola", "Suwannee": "Big Bend"}
LAGS = range(0, 7)   # in 8-day periods (0-48 days), driver leading the plume


def regions(anom, cfg):
    p = cfg["plume"]
    topo = xr.open_dataset(RAW / "etopo1.nc").altitude
    z = topo.interp(latitude=anom.latitude, longitude=anom.longitude, method="nearest")
    lon = anom.longitude.broadcast_like(z)
    shelf = (z <= -10) & (z >= -200)
    return {"WFS": shelf & (lon >= p["wfs_west_lon"]),
            "NW shelf": shelf & (lon < p["wfs_west_lon"]),
            "offshore": z < -200}, z


def southern_extent(mask, lat, src_lat):
    lab, n = ndimage.label(mask, structure=np.ones((3, 3)))
    if n == 0:
        return np.nan
    keep = np.unique(lab[(lat[:, None] >= src_lat) & (lab > 0)])
    if keep.size == 0:
        return np.nan
    rows = np.where(np.isin(lab, keep).any(axis=1))[0]
    return float(lat[rows].min())


def river_periods(starts, cfg):
    q = pd.read_csv(PROD / "rivers" / "discharge_daily.csv", index_col=0, parse_dates=True)
    base = q.loc["2003":"2024"]
    clim = base.groupby(base.index.day_of_year).mean()
    clim = pd.concat([clim.iloc[-15:], clim, clim.iloc[:15]]).rolling(31, center=True).mean().iloc[15:-15]
    rows = []
    for s in starts:
        w = q.loc[s:s + pd.Timedelta(days=7)]
        doy = w.index.day_of_year
        c = clim.reindex(doy).mean()
        rows.append(pd.concat([w.mean().add_prefix("Q_"), np.log10(w.mean() / c).add_prefix("Qanom_")]))
    return pd.DataFrame(rows, index=starts), q, clim


def wind_periods(starts, cfg):
    p = cfg["plume"]
    w = xr.open_dataset(RAW / "wind" / "wind_daily.nc")
    b = p["wfs_wind_box"]
    sh = w.sel(latitude=slice(b["lat_min"], b["lat_max"]), longitude=slice(b["lon_min"], b["lon_max"]))
    u, v = sh.eastward_wind.mean(["latitude", "longitude"]), sh.northward_wind.mean(["latitude", "longitude"])
    th = np.deg2rad(p["wfs_alongshelf_deg"])          # compass direction the "along-shelf" axis points to
    along = (u * np.sin(th) + v * np.cos(th)).to_series()
    across = (u * np.cos(th) - v * np.sin(th)).to_series()   # positive = 90 deg clockwise (offshore, WSW)
    b = p["nw_wind_box"]
    nw = w.sel(latitude=slice(b["lat_min"], b["lat_max"]), longitude=slice(b["lon_min"], b["lon_max"]))
    nwu = nw.eastward_wind.mean(["latitude", "longitude"]).to_series()
    spd = sh.speed.mean(["latitude", "longitude"]).to_series()
    daily = pd.DataFrame(dict(wfs_along=along, wfs_across=across, wfs_speed=spd, nw_east=nwu))
    rows = [daily.loc[s:s + pd.Timedelta(days=7)].mean() for s in starts]
    return pd.DataFrame(rows, index=starts), daily


def lagcorr(x, y, lags):
    out = []
    for L in lags:
        xs = x.shift(L)            # driver L periods earlier
        ok = xs.notna() & y.notna()
        r = xs[ok].rank().corr(y[ok].rank()) if ok.sum() > 8 else np.nan
        out.append((L, r, int(ok.sum())))
    return out


def main():
    cfg = load_cfg()
    p = cfg["plume"]
    st, mo = load_sites()
    ds = xr.open_dataset(PROD / "chl" / "modis_chl_8day_anom.nc")
    anom = ds.anom_log10
    starts = pd.DatetimeIndex(ds.time.values)
    reg, z = regions(anom.isel(time=0), cfg)
    lat = anom.latitude.values
    cell = (111.195 / 96) ** 2 * np.cos(np.deg2rad(anom.latitude)).broadcast_like(z).values  # km2

    rows, freq_n, freq_p = [], 0, 0
    for k, s in enumerate(starts):
        a = anom.isel(time=k).values
        valid, plume = np.isfinite(a), a >= p["anom_threshold"]
        freq_n, freq_p = freq_n + valid, freq_p + plume
        row = dict(period_start=s.date())
        for name, m in reg.items():
            m = m.values
            va, pa, tot = cell[m & valid].sum(), cell[m & plume].sum(), cell[m].sum()
            row[f"{name}_clear"] = round(va / tot, 3)
            row[f"{name}_plume_km2"] = round(pa)
            row[f"{name}_plume_frac"] = round(pa / va, 3) if va / tot >= p["min_clear"] else np.nan
        sx = southern_extent(plume & reg["WFS"].values, lat, p["wfs_source_lat"])
        row["WFS_south_lat"] = round(sx, 3) if row["WFS_plume_frac"] == row["WFS_plume_frac"] else np.nan
        rows.append(row)
    met = pd.DataFrame(rows).set_index(pd.DatetimeIndex(starts))

    rv, qd, qclim = river_periods(starts, cfg)
    wd, wdaily = wind_periods(starts, cfg)
    allv = pd.concat([met, rv, wd], axis=1)
    allv.to_csv(PROD / "chl" / "plume_metrics_8day.csv", index_label="period_start_ts")

    # lag correlations (Spearman), driver leading
    targets = ["WFS_plume_frac", "WFS_south_lat", "NW shelf_plume_frac", "offshore_plume_frac"]
    drivers = [f"Q_{r}" for r in GROUPS] + ["wfs_along", "wfs_across", "wfs_speed", "nw_east"]
    lc = [dict(target=t, driver=d, lag_periods=L, lag_days=8 * L, spearman_r=round(r, 2), n=n)
          for t in targets for d in drivers for L, r, n in lagcorr(allv[d], allv[t], LAGS)]
    lc = pd.DataFrame(lc)
    lc.to_csv(PROD / "chl" / "plume_driver_lagcorr.csv", index=False)

    # ---- figures
    FIG.mkdir(parents=True, exist_ok=True)
    cruises = {c: (pd.Timestamp(a), pd.Timestamp(b) + pd.Timedelta(days=1)) for c, (a, b) in cfg["cruises"].items()}

    def shade(ax, text=False):
        for c, (a, b) in cruises.items():
            ax.axvspan(a, b, color="0.85", zorder=0)
        mark_hurricanes(ax, starts[0], label=False)
        if text:
            for c, (a, b) in cruises.items():
                ax.text(a + (b - a) / 2, 1.01, c.replace("REACH", "R"), transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=9)
            hz = load_hurricanes()
            for _, h in hz[hz.closest_time >= starts[0]].iterrows():
                ax.text(h.closest_time, 1.01, f"{h['name']} (Cat {h.peak_cat_in_region})", color=HURR_C,
                        transform=ax.get_xaxis_transform(), ha="left", va="bottom", fontsize=9)

    t8 = starts + pd.Timedelta(days=4)
    fig, axs = plt.subplots(5, 1, figsize=(13, 13), sharex=True, constrained_layout=True,
                            gridspec_kw=dict(height_ratios=[1.1, 0.9, 1.6, 1.0, 0.9]))
    ax = axs[0]; shade(ax, True)
    for name, c in [("WFS", "#c0392b"), ("NW shelf", "#2471a3"), ("offshore", "#7f8c8d")]:
        ax.plot(t8, met[f"{name}_plume_frac"], "-o", ms=3, lw=1.5, color=c, label=name)
    ax.set_ylabel("share of clear area\nwith anomaly ≥ 1.6×")
    ax.legend(loc="upper left", fontsize=8, ncol=3, frameon=False)
    ax.set_ylim(0, None)
    ax = axs[1]; shade(ax)
    ax.plot(t8, met.WFS_south_lat, "-o", ms=3, lw=1.5, color="#c0392b")
    ax.set_ylabel("WFS plume\nsouthern extent (°N)")
    ax.set_ylim(26, p["wfs_source_lat"] + 0.5)
    ax = axs[2]; shade(ax)
    rel = 100 * (qd.loc[starts[0]:starts[-1] + pd.Timedelta(days=7)]
                 / qclim.reindex(qd.loc[starts[0]:starts[-1] + pd.Timedelta(days=7)].index.day_of_year).values - 1)
    xe = rel.index.append(pd.DatetimeIndex([rel.index[-1] + pd.Timedelta(days=1)]))
    m = ax.pcolormesh(xe, np.arange(len(GROUPS) + 1), rel[list(GROUPS)].T.values,
                      cmap="BrBG", vmin=-100, vmax=100, shading="flat")
    ax.set_yticks(np.arange(len(GROUPS)) + 0.5)
    ax.set_yticklabels([f"{r} ({qd[r].loc['2003':'2024'].mean():.0f})" for r in GROUPS], fontsize=8)
    ax.invert_yaxis()
    ax.set_ylabel("daily discharge vs\nday-of-year mean\n(river, mean m³/s)")
    fig.colorbar(m, ax=ax, pad=0.01, aspect=15, extend="max", label="% vs day-of-year mean")
    ax = axs[3]; shade(ax)
    for r, c in [("Apalachicola", "#1e8449"), ("Suwannee", "#b9770e"), ("Mississippi", "#2c3e50")]:
        ax.plot(qd.loc[starts[0]:].index, qd.loc[starts[0]:, r] / qd[r].loc["2003":"2024"].mean(), lw=1.2, color=c, label=r)
    ax.axhline(1, color="0.5", lw=0.8)
    ax.set_ylim(0, None)
    ax.set_ylabel("discharge / long-term\nmean")
    ax.legend(loc="upper left", fontsize=8, ncol=3, frameon=False)
    ax = axs[4]; shade(ax)
    ax.plot(wdaily.index, wdaily.wfs_along, lw=0.6, color="0.6", label="daily")
    ax.bar(starts, wd.wfs_along, width=8, align="edge", color=np.where(wd.wfs_along > 0, "#2471a3", "#c0392b"),
           alpha=0.8, label="8-day mean")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_ylabel(f"WFS along-shelf wind (m/s)\n+ toward {p['wfs_alongshelf_deg']}° (SSE, downcoast)")
    ax.legend(loc="upper left", fontsize=8, ncol=2, frameon=False)
    ax.set_xlim(starts[0], starts[-1] + pd.Timedelta(days=8))
    fig.suptitle("West Florida Shelf chlorophyll plume vs. river discharge and wind, 2025–2026 "
                 "(grey bands: REACH cruises; purple: major hurricane; plume = 8-day chl ≥ 1.6× the mission mean)", fontsize=10)
    fig.savefig(FIG / "drivers_timeline.png", dpi=120)
    plt.close(fig)

    # plume frequency map
    from chl_plume_8day import base
    topo = xr.open_dataset(RAW / "etopo1.nc")
    r = cfg["region"]
    fig, ax = plt.subplots(figsize=(8.5, 6), constrained_layout=True)
    f = np.where(freq_n >= 10, freq_p / np.maximum(freq_n, 1), np.nan)
    mm = ax.pcolormesh(anom.longitude, anom.latitude, f, cmap="magma_r", vmin=0, vmax=0.5, shading="auto")
    base(ax, topo, r, st, mo, labels=False)
    ax.contour(anom.longitude, anom.latitude, reg["WFS"].astype(int), [0.5], colors="#2471a3", linewidths=1)
    fig.colorbar(mm, ax=ax, shrink=0.85, label="share of clear 8-day periods with anomaly ≥ 1.6×")
    ax.set_title("Plume frequency, Jan 2025 – Nov 2026 (blue outline: WFS region, 10–200 m)", fontsize=9)
    fig.savefig(FIG / "plume_frequency.png", dpi=120)
    plt.close(fig)

    # lag correlation heat maps
    fig, axs = plt.subplots(1, len(targets), figsize=(15, 5), constrained_layout=True, sharey=True)
    for ax, t in zip(axs, targets):
        piv = lc[lc.target == t].pivot(index="driver", columns="lag_days", values="spearman_r").reindex(drivers)
        mm = ax.pcolormesh(np.arange(piv.shape[1] + 1), np.arange(piv.shape[0] + 1), piv.values,
                           cmap="RdBu_r", vmin=-0.7, vmax=0.7)
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                v = piv.values[i, j]
                if np.isfinite(v) and abs(v) >= 0.3:
                    ax.text(j + 0.5, i + 0.5, f"{v:.2f}", ha="center", va="center", fontsize=6.5)
        ax.set_xticks(np.arange(piv.shape[1]) + 0.5, piv.columns, fontsize=8)
        ax.set_yticks(np.arange(piv.shape[0]) + 0.5, [d.replace("Q_", "Q ") for d in drivers], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("driver leads by (days)")
        n = lc[(lc.target == t) & (lc.lag_periods == 0)].n.max()
        ax.set_title(f"{t} (n ≈ {n} periods)", fontsize=9)
    fig.colorbar(mm, ax=axs, shrink=0.8, label="Spearman r")
    fig.suptitle("Lagged rank correlation, 8-day periods 2025–2026 (|r| ≥ 0.3 printed; periods are "
                 "autocorrelated, so the effective n is much smaller)", fontsize=10)
    fig.savefig(FIG / "driver_lagcorr.png", dpi=120)
    plt.close(fig)

    best = lc.loc[lc.groupby(["target", "driver"]).spearman_r.apply(lambda s: s.abs().idxmax()).dropna()]
    print(best.sort_values("spearman_r", key=abs, ascending=False).head(20).to_string(index=False))
    print("figures in", FIG)


if __name__ == "__main__":
    main()
