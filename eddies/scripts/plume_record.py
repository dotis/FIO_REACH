"""Plume metrics over the full MODIS record (2002-07 to now), their seasonal cycle and year-to-year
changes, and their relation to river discharge and wind with the seasonal cycle removed.

    python scripts/plume_record.py

Needs chl_8day_record.py (2002-2024), chl_plume_8day.py (2025+), get_rivers.py and
get_wind_record.py outputs. Metrics and regions are those of plume_drivers.py (same config).

Season removed: for each metric and driver, the median over all years of the same 8-day
period of the year (period index 0-45) is subtracted (discharge: log10 ratio to the
day-of-year mean). Correlations are Spearman between these anomalies, driver leading by
0-48 days, for all months and for the spring plume season (Feb-May, Gilbes et al. 1996).

Writes
  data/products/chl/plume_metrics_record.csv
  data/products/chl/plume_record_lagcorr.csv
  data/products/chl/plume_spring_index.csv
  figures/chl_plume/record/seasonal_cycle.png      median and spread by period; 2025 and 2026 on top
  figures/chl_plume/record/year_by_period.png      year x period: WFS, NW shelf, Apalachicola, Mississippi
  figures/chl_plume/record/lagcorr_deseason.png
  figures/chl_plume/record/spring_index.png        Feb-May WFS plume vs discharge and wind, per year
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from common import ROOT, load_cfg
from plume_drivers import GROUPS, regions, southern_extent

PROD = ROOT / "data" / "products"
FIG = ROOT / "figures" / "chl_plume" / "record"
LAGS = range(0, 7)
SPRING = [2, 3, 4, 5]
REG = ["WFS", "NW shelf", "offshore"]


def anomaly_files():
    files = sorted((PROD / "chl" / "8day_record").glob("modis_chl_8day_*.nc"))
    return files + [PROD / "chl" / "modis_chl_8day_anom.nc"]


def metrics(cfg):
    p = cfg["plume"]
    rows, reg, cell = [], None, None
    for f in anomaly_files():
        with xr.open_dataset(f) as ds:
            anom = ds.anom_log10.load()
        if reg is None:
            reg, z = regions(anom.isel(time=0), cfg)
            reg = {k: v.values for k, v in reg.items()}
            lat = anom.latitude.values
            cell = (111.195 / 96) ** 2 * np.cos(np.deg2rad(anom.latitude)).broadcast_like(z).values
        for k, t in enumerate(pd.DatetimeIndex(anom.time.values)):
            a = anom.values[k]
            valid, plume = np.isfinite(a), a >= p["anom_threshold"]
            row = dict(period_start=t)
            for name in REG:
                m = reg[name]
                va, pa, tot = cell[m & valid].sum(), cell[m & plume].sum(), cell[m].sum()
                row[f"{name}_clear"] = va / tot
                row[f"{name}_plume_km2"] = pa
                row[f"{name}_plume_frac"] = pa / va if va / tot >= p["min_clear"] else np.nan
            ok = np.isfinite(row["WFS_plume_frac"])
            row["WFS_south_lat"] = southern_extent(plume & reg["WFS"], lat, p["wfs_source_lat"]) if ok else np.nan
            rows.append(row)
        print(f.name, "done", flush=True)
    met = pd.DataFrame(rows).set_index("period_start")
    return met[~met.index.duplicated()]


def drivers(starts, cfg):
    q = pd.read_csv(PROD / "rivers" / "discharge_daily.csv", index_col=0, parse_dates=True)
    base = q.loc["2003":"2024"]
    clim = base.groupby(base.index.day_of_year).mean()
    clim = pd.concat([clim.iloc[-15:], clim, clim.iloc[:15]]).rolling(31, center=True).mean().iloc[15:-15]
    qr = np.log10(q / clim.reindex(q.index.day_of_year).values)
    w = pd.read_csv(PROD / "wind" / "wind_boxes_daily.csv", index_col=0, parse_dates=True)
    th = np.deg2rad(cfg["plume"]["wfs_alongshelf_deg"])
    w["wfs_along"] = w.wfs_u * np.sin(th) + w.wfs_v * np.cos(th)
    w["wfs_across"] = w.wfs_u * np.cos(th) - w.wfs_v * np.sin(th)
    w["nw_east"] = w.nw_u
    rows = []
    for s in starts:
        e = s + pd.Timedelta(days=7)
        r = pd.concat([q.loc[s:e].mean().add_prefix("Q_"), qr.loc[s:e].mean().add_prefix("Qanom_"),
                       w.loc[s:e, ["wfs_along", "wfs_across", "wfs_speed", "nw_east"]].mean()])
        rows.append(r)
    return pd.DataFrame(rows, index=starts)


def deseason(df, cols):
    pidx = (df.index.day_of_year - 1) // 8
    out = pd.DataFrame(index=df.index)
    for c in cols:
        if c.startswith("Qanom_"):
            out[c] = df[c]                       # already relative to the day-of-year mean
        else:
            out[c] = df[c] - df[c].groupby(pidx).transform("median")
    return out


def lagcorr(x, y, lags, mask=None):
    res = []
    for L in lags:
        xs = x.shift(L)
        ok = xs.notna() & y.notna()
        if mask is not None:
            ok &= mask
        r = xs[ok].corr(y[ok], method="spearman") if ok.sum() > 15 else np.nan
        res.append((L, r, int(ok.sum())))
    return res


def main():
    cfg = load_cfg()
    FIG.mkdir(parents=True, exist_ok=True)
    met = metrics(cfg)
    drv = drivers(met.index, cfg)
    df = pd.concat([met, drv], axis=1)
    df.round(4).to_csv(PROD / "chl" / "plume_metrics_record.csv")
    pidx = (df.index.day_of_year - 1) // 8
    years = sorted(set(df.index.year))

    # ---- seasonal cycle
    fig, axs = plt.subplots(2, 2, figsize=(13, 8), constrained_layout=True, sharex=True)
    for ax, col, lab in [(axs[0, 0], "WFS_plume_frac", "WFS plume fraction"),
                         (axs[0, 1], "NW shelf_plume_frac", "NW shelf plume fraction"),
                         (axs[1, 0], "offshore_plume_frac", "offshore plume fraction"),
                         (axs[1, 1], "WFS_south_lat", "WFS plume southern extent (°N)")]:
        clim_years = df[df.index.year <= 2024]
        g = clim_years[col].groupby((clim_years.index.day_of_year - 1) // 8)
        x = g.median().index * 8 + 4
        ax.fill_between(x, g.quantile(0.1), g.quantile(0.9), color="0.85", label="2002–2024, 10–90%")
        ax.fill_between(x, g.quantile(0.25), g.quantile(0.75), color="0.7", label="25–75%")
        ax.plot(x, g.median(), color="k", lw=1.5, label="median")
        for y, c in [(2025, "#2471a3"), (2026, "#c0392b")]:
            s = df.loc[str(y), col]
            ax.plot(s.index.day_of_year + 3, s.values, "-o", ms=3, lw=1.2, color=c, label=str(y))
        ax.set_title(lab, fontsize=9)
        ax.set_xlim(1, 366)
    for ax in axs[1]:
        ax.set_xticks([1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335],
                      ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
    axs[0, 0].legend(fontsize=7, loc="upper right", frameon=False)
    fig.suptitle("Seasonal cycle of the chlorophyll plume (8-day MODIS-Aqua anomaly ≥ 1.6× the mission mean)",
                 fontsize=10)
    fig.savefig(FIG / "seasonal_cycle.png", dpi=120)
    plt.close(fig)

    # ---- year x period
    def grid(series):
        g = pd.DataFrame(dict(y=series.index.year, p=(series.index.day_of_year - 1) // 8, v=series.values))
        return g.pivot_table(index="y", columns="p", values="v").reindex(index=years, columns=range(46))

    panels = [("WFS_plume_frac", "WFS plume fraction", "magma_r", 0, 0.6, None),
              ("NW shelf_plume_frac", "NW shelf plume fraction", "magma_r", 0, 0.6, None),
              ("Qanom_Apalachicola", "Apalachicola discharge vs day-of-year mean (%)", "BrBG", -100, 100, "x"),
              ("Qanom_Mississippi", "Mississippi discharge vs day-of-year mean (%)", "BrBG", -100, 100, "x"),
              ("wfs_along", "WFS along-shelf wind (m/s, + downcoast SSE)", "PuOr_r", -5, 5, None)]
    fig, axs = plt.subplots(1, len(panels), figsize=(22, 8), constrained_layout=True, sharey=True)
    for ax, (col, lab, cm, lo, hi, kind) in zip(axs, panels):
        G = grid(100 * (10 ** df[col] - 1) if kind == "x" else df[col])   # discharge: linear % difference
        m = ax.pcolormesh(np.arange(47) * 8 + 1, np.arange(len(years) + 1), G.values, cmap=cm, vmin=lo, vmax=hi)
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.02, aspect=30, extend="max" if kind == "x" else "neither")
        ax.set_title(lab, fontsize=9)
        ax.set_xticks([1, 60, 121, 182, 244, 305], ["Jan", "Mar", "May", "Jul", "Sep", "Nov"], fontsize=8)
    axs[0].set_yticks(np.arange(len(years)) + 0.5, years, fontsize=8)
    axs[0].invert_yaxis()
    fig.suptitle("Plume, river discharge and wind by year and 8-day period (blank: cloudy or no data)", fontsize=10)
    fig.savefig(FIG / "year_by_period.png", dpi=110)
    plt.close(fig)

    # ---- de-seasoned lag correlations
    targets = ["WFS_plume_frac", "WFS_south_lat", "NW shelf_plume_frac", "offshore_plume_frac"]
    drvs = [f"Qanom_{r}" for r in GROUPS] + ["wfs_along", "wfs_across", "wfs_speed", "nw_east"]
    an = deseason(df, targets + drvs)
    spring = pd.Series(df.index.month.isin(SPRING), index=df.index)
    rows = []
    for season, mask in (("all", None), ("Feb-May", spring)):
        for t in targets:
            for d in drvs:
                for L, r, n in lagcorr(an[d], an[t], LAGS, mask):
                    rows.append(dict(season=season, target=t, driver=d, lag_days=8 * L, spearman_r=r, n=n))
    lc = pd.DataFrame(rows)
    lc.round(3).to_csv(PROD / "chl" / "plume_record_lagcorr.csv", index=False)
    fig, axs = plt.subplots(2, len(targets), figsize=(17, 9), constrained_layout=True, sharey=True)
    for i, season in enumerate(("all", "Feb-May")):
        for ax, t in zip(axs[i], targets):
            piv = lc[(lc.season == season) & (lc.target == t)].pivot(index="driver", columns="lag_days",
                                                                       values="spearman_r").reindex(drvs)
            m = ax.pcolormesh(np.arange(piv.shape[1] + 1), np.arange(piv.shape[0] + 1), piv.values,
                              cmap="RdBu_r", vmin=-0.5, vmax=0.5)
            for a in range(piv.shape[0]):
                for b in range(piv.shape[1]):
                    v = piv.values[a, b]
                    if np.isfinite(v) and abs(v) >= 0.15:
                        ax.text(b + 0.5, a + 0.5, f"{v:.2f}", ha="center", va="center", fontsize=6.5)
            ax.set_xticks(np.arange(piv.shape[1]) + 0.5, piv.columns, fontsize=8)
            ax.set_yticks(np.arange(piv.shape[0]) + 0.5, [d.replace("Qanom_", "Q ") for d in drvs], fontsize=8)
            ax.invert_yaxis()
            n = lc[(lc.season == season) & (lc.target == t) & (lc.lag_days == 0)].n.max()
            ax.set_title(f"{t}, {season} (n = {n})", fontsize=9)
            if i == 1:
                ax.set_xlabel("driver leads by (days)")
    fig.colorbar(m, ax=axs, shrink=0.6, label="Spearman r of de-seasoned anomalies")
    fig.suptitle("Plume vs drivers with the seasonal cycle removed, 2002–2026 (|r| ≥ 0.15 printed; "
                 "8-day periods are autocorrelated, so judge by consistency, not by n)", fontsize=10)
    fig.savefig(FIG / "lagcorr_deseason.png", dpi=110)
    plt.close(fig)

    # ---- spring index per year
    sp = df[df.index.month.isin(SPRING)]
    yr = pd.DataFrame({
        "WFS_plume_frac": sp.WFS_plume_frac.groupby(sp.index.year).mean(),
        "n_periods": sp.WFS_plume_frac.notna().groupby(sp.index.year).sum(),
        "Q_Apalachicola": sp.Q_Apalachicola.groupby(sp.index.year).mean(),
        "Q_Suwannee": sp.Q_Suwannee.groupby(sp.index.year).mean(),
        "Q_Mississippi": sp.Q_Mississippi.groupby(sp.index.year).mean(),
        "wfs_along": sp.wfs_along.groupby(sp.index.year).mean()})
    yr = yr[yr.n_periods >= 6]
    yr.round(3).to_csv(PROD / "chl" / "plume_spring_index.csv")
    fig, axs = plt.subplots(1, 4, figsize=(17, 4.4), constrained_layout=True, sharey=True)
    for ax, col, lab in [(axs[0], "Q_Apalachicola", "Apalachicola discharge (m³/s)"),
                         (axs[1], "Q_Suwannee", "Suwannee discharge (m³/s)"),
                         (axs[2], "Q_Mississippi", "Mississippi discharge (m³/s)"),
                         (axs[3], "wfs_along", "WFS along-shelf wind (m/s, + SSE)")]:
        ax.scatter(yr[col], yr.WFS_plume_frac, s=28, color="#555", zorder=3)
        for y, v in yr.iterrows():
            hot = y >= 2025
            ax.annotate(str(y)[2:], (v[col], v.WFS_plume_frac), xytext=(3, 2), textcoords="offset points",
                        fontsize=8 if hot else 6.5, color="#c0392b" if hot else "0.3",
                        fontweight="bold" if hot else "normal")
        r = yr[col].corr(yr.WFS_plume_frac, method="spearman")
        ax.set_title(f"{lab}\nSpearman r = {r:.2f}, n = {len(yr)} years", fontsize=9)
        ax.set_xlabel("Feb–May mean", fontsize=8)
    axs[0].set_ylabel("Feb–May mean WFS plume fraction")
    fig.suptitle("Spring West Florida Shelf plume vs river discharge and wind, one point per year", fontsize=10)
    fig.savefig(FIG / "spring_index.png", dpi=120)
    plt.close(fig)

    best = lc.loc[lc.groupby(["season", "target", "driver"]).spearman_r.apply(lambda s: s.abs().idxmax()).dropna()]
    print(best.sort_values("spearman_r", key=abs, ascending=False).head(25).round(2).to_string(index=False))
    print(yr.round(2).to_string())


if __name__ == "__main__":
    main()
