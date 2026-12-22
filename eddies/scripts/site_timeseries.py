"""MODIS chl and SST time series at the REACH stations, 2002-2026: context for the cruises and trends.

    python scripts/site_timeseries.py

Input (get_site_series.py): 8-day log10 chl at each site (from the 1 km 8-day composites,
straylight 0+1), daily chl 2025+, and daily night SST4. SST is averaged into the same NASA 8-day
periods (DOY 1, 9, ...). Moorings sit on stations (C23 = S09, C24 = S16, C25 = S10, C26 = S17),
so only the 23 stations are used.

Climatology: per station and 8-day period, from the 2003-2024 8-day values: median and 10th/90th
percentiles (the periods either side included, +-1, for robustness).
Anomaly = 8-day value - climatological median.

Cruise context: per station and cruise, the mean of the 8-day values of the periods overlapping
the cruise, its anomaly, and its percentile among the 2003-2024 8-day values of the same periods.

Trends: monthly mean anomalies (chl linear, mg m-3) -> annual means (years with >= 8 months), Theil-Sen slope per
decade with its 95% interval and the Mann-Kendall (Kendall tau) p-value, for 2003-2025 and for
2003-2021 (before Aqua's orbit drift: its crossing time has been drifting later since 2022, which
can bias night SST and chl). chl slopes are given in % per decade.

Station groups by depth: shelf (< 100 m), shelf break (100-300 m), upper slope (300-600 m),
deep (> 1000 m).

Writes
  data/products/sites/site_8day.csv (8-day chl and SST with anomalies), site_cruise_context.csv, site_trends.csv
  figures/site_timeseries/record_chl.png, record_sst.png         2002-2026 by group
  figures/site_timeseries/recent_chl.png, recent_sst.png         2025-2026 by group vs climatology
  figures/site_timeseries/stations_chl.png, stations_sst.png     2025-2026, every station
  figures/site_timeseries/cruise_context.png                     percentile at each station and cruise
  figures/site_timeseries/trends.png                             trend per station
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np
import pandas as pd
from scipy import stats

from common import HURR_C, ROOT, load_cfg, load_hurricanes, mark_hurricanes

PROD = ROOT / "data" / "products" / "sites"
FIG = ROOT / "figures" / "site_timeseries"
GROUPS = [("shelf (< 100 m)", 0, 100), ("shelf break (100-300 m)", 100, 300),
          ("upper slope (300-600 m)", 300, 600), ("deep (> 1000 m)", 1000, 1e5)]
CLIM = (2003, 2024)
VARS = {"log10_chl": dict(name="chl", unit="mg m$^{-3}$", log=True),
        "sst": dict(name="SST", unit="°C", log=False)}
CRUISE_C = "#d1495b"
plt.rcParams.update({"font.size": 12})


def period(d):
    return (d.dt.dayofyear - 1) // 8


def climatology(df, var):
    """Per site and 8-day period: median, p10, p90 of daily values (2003-2024), periods +-1 pooled."""
    base = df[(df.date.dt.year >= CLIM[0]) & (df.date.dt.year <= CLIM[1])].dropna(subset=[var])
    rows = []
    for s, g in base.groupby("site"):
        p = period(g.date).values
        v = g[var].values
        for k in range(46):
            m = np.isin(p, [(k - 1) % 46, k, (k + 1) % 46])
            if m.sum() >= 10:
                rows.append(dict(site=s, p=k, med=np.median(v[m]), p10=np.percentile(v[m], 10),
                                 p90=np.percentile(v[m], 90), n=int(m.sum()),
                                 mean_lin=np.mean(10 ** v[m]) if var == "log10_chl" else np.mean(v[m])))
    return pd.DataFrame(rows, columns=["site", "p", "med", "p10", "p90", "n", "mean_lin"])


def main():
    cfg = load_cfg()
    FIG.mkdir(parents=True, exist_ok=True)
    meta = (pd.read_csv(ROOT / "data" / "products" / "eddies" / "site_eddy_daily.csv")
            .drop_duplicates("site")[["site", "kind", "depth_m"]])
    meta = meta[meta.kind == "station"]
    meta["group"] = [next(g for g, lo, hi in GROUPS if lo <= d < hi) for d in meta.depth_m]
    c8 = pd.read_csv(PROD / "site_chl_8day.csv", parse_dates=["period_start"]).rename(columns={"period_start": "date"})
    sd = pd.read_csv(PROD / "site_sst_daily.csv", parse_dates=["date"])
    sd["date"] = pd.to_datetime([f"{y}-01-01" for y in sd.date.dt.year]) + pd.to_timedelta(8 * period(sd.date), unit="D")
    s8 = sd.groupby(["site", "date"]).sst.mean().reset_index()
    df = c8[["site", "date", "log10_chl"]].merge(s8, on=["site", "date"], how="outer")
    df = df[df.site.isin(meta.site)].merge(meta[["site", "depth_m", "group"]], on="site")
    daily = {"log10_chl": pd.read_csv(PROD / "site_chl_daily.csv", parse_dates=["date"]),
             "sst": pd.read_csv(PROD / "site_sst_daily.csv", parse_dates=["date"])}
    df["p"] = period(df.date)
    cruises = {k: (pd.Timestamp(a), pd.Timestamp(b)) for k, (a, b) in cfg["cruises"].items()}

    clim, ctx, trends = {}, [], []
    for var in VARS:
        c = climatology(df, var)
        clim[var] = c
        df = df.merge(c[["site", "p", "med", "mean_lin"]].rename(columns={"med": f"{var}_clim", "mean_lin": f"{var}_clim_mean"}),
                      on=["site", "p"], how="left")
        df[f"{var}_anom"] = df[var] - df[f"{var}_clim"]
        if var == "log10_chl":     # linear chl anomaly, mg m-3 (PI: all anomalies linear)
            df["chl_lin_anom"] = 10 ** df.log10_chl - df.log10_chl_clim_mean    # vs seasonal mean
        avar = "chl_lin_anom" if var == "log10_chl" else f"{var}_anom"
        base = df[(df.date.dt.year >= CLIM[0]) & (df.date.dt.year <= CLIM[1])]
        # cruise context
        for cr, (t0, t1) in cruises.items():
            w = df[(df.date <= t1) & (df.date + pd.Timedelta(days=7) >= t0)]
            ps = set(period(pd.Series(pd.date_range(t0, t1))))
            ps |= {(q - 1) % 46 for q in ps} | {(q + 1) % 46 for q in ps}
            for s, g in w.groupby("site"):
                v = g[var].dropna()
                ref = base[(base.site == s) & base.p.isin(ps)][var].dropna()
                ctx.append(dict(cruise=cr, site=s, var=VARS[var]["name"], n_periods=len(v),
                                value=v.mean() if len(v) else np.nan,
                                anom=g[avar].mean() if len(v) else np.nan,
                                percentile=stats.percentileofscore(ref, v.mean()) if len(v) and len(ref) else np.nan))
        # trends on annual means of monthly anomalies
        mon = (df.set_index("date").groupby("site")[avar].resample("MS").mean().reset_index())
        mon["year"] = mon.date.dt.year
        ann = mon.groupby(["site", "year"])[avar].agg(["mean", "count"]).reset_index()
        ann = ann[ann["count"] >= 8]
        for s, g in ann.groupby("site"):
            for lab, y1 in (("2003-2025", 2025),):
                gg = g[(g.year >= 2003) & (g.year <= y1)]
                if len(gg) < 10:
                    continue
                sl, ic, lo, hi = stats.theilslopes(gg["mean"], gg.year)
                tau, pv = stats.kendalltau(gg.year, gg["mean"])
                lvl = 10 ** base[base.site == s][var].median() if var == "log10_chl" else np.nan
                trends.append(dict(site=s, var=VARS[var]["name"], period=lab, n_years=len(gg),
                                   slope_per_decade=sl * 10, lo=lo * 10, hi=hi * 10, tau=tau, p=pv,
                                   pct_of_median_per_decade=100 * sl * 10 / lvl if var == "log10_chl" else np.nan))
    ctx = pd.DataFrame(ctx).merge(meta[["site", "depth_m", "group"]], on="site")
    trends = pd.DataFrame(trends).merge(meta[["site", "depth_m", "group"]], on="site")
    ctx.round(3).to_csv(PROD / "site_cruise_context.csv", index=False)
    df.round(4).to_csv(PROD / "site_8day.csv", index=False)
    trends.round(4).to_csv(PROD / "site_trends.csv", index=False)

    summary(ctx, trends, df)
    for var in VARS:
        record_fig(df, var, cruises, trends)
        recent_fig(df, daily[var], clim[var], var, cruises, meta)
        stations_fig(df, daily[var], clim[var], var, cruises, meta)
    context_fig(ctx, meta, cruises)
    trend_fig(trends, meta)


def summary(ctx, trends, df):
    pd.set_option("display.width", 200)
    print("\nCruise context: median over stations in each group of the cruise-mean percentile")
    print(ctx.pivot_table(index=["var", "group"], columns="cruise", values="percentile", aggfunc="median")
          .round(0).to_string())
    print("\nchl anomaly (mg m-3) median per group and cruise")
    print(ctx[ctx["var"] == "chl"].pivot_table(index="group", columns="cruise", values="anom", aggfunc="median").round(2).to_string())
    print("\nSST anomaly (°C) median per group and cruise")
    print(ctx[ctx["var"] == "SST"].pivot_table(index="group", columns="cruise", values="anom", aggfunc="median").round(2).to_string())
    print("\nTrends per decade (chl mg m-3, SST °C): median over stations [n significant at p<0.05 / n]")
    g = trends.groupby(["var", "period", "group"])
    print(pd.DataFrame({"median": g.slope_per_decade.median().round(3),
                        "pct": g.pct_of_median_per_decade.median().round(1),
                        "sig": g.p.apply(lambda x: f"{(x < 0.05).sum()}/{len(x)}")}).to_string())


def group_monthly(df, var):
    m = df.set_index("date").groupby(["group", "site"])[var].resample("MS").mean().reset_index()
    return m.groupby(["group", "date"])[var].median().reset_index()


def tr(var, y):
    return 10 ** y if VARS[var]["log"] else y


def logaxis(ax):
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def shade_cruises(ax, cruises, label=False, ymax=None):
    for k, (t0, t1) in cruises.items():
        ax.axvspan(t0, t1 + pd.Timedelta(days=1), color=CRUISE_C, alpha=0.25, lw=0)
        if label:
            ax.text(t0 + (t1 - t0) / 2, 1.0, k.replace("REACH", "R"), transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=10, color=CRUISE_C)


def record_fig(df, var, cruises, trends):
    """Monthly anomalies (linear) by station group, 12-month running mean, 2003-2025 trend,
    cruises and major hurricanes. Anomalies remove the seasonal cycle, so the running mean
    shows only year-to-year change (a running mean of raw SST keeps a residue of the
    10 degree seasonal cycle)."""
    v = VARS[var]
    avar = "chl_lin_anom" if v["log"] else f"{var}_anom"
    unit = v["unit"]
    anom = group_monthly(df, avar)
    hur = load_hurricanes()
    fig, axs = plt.subplots(len(GROUPS), 1, figsize=(15, 3.2 * len(GROUPS)), sharex=True)
    for ax, (g, _, _) in zip(axs, GROUPS):
        a = anom[anom.group == g].set_index("date")[avar].asfreq("MS")
        run = a.rolling(12, center=True, min_periods=9).mean()
        ax.bar(a.index, a.values, width=25, color=np.where(a.values > 0, "#e8a29a", "#9cbfdc"), lw=0,
               label="monthly anomaly (median of stations)")
        ax.plot(run.index, run.values, color="#1f3b57", lw=2.2, label="12-month running mean")
        t = trends[(trends["var"] == v["name"]) & (trends.group == g)]
        yy = a[(a.index.year >= 2003) & (a.index.year <= 2025)].groupby(lambda d: d.year).mean()
        sl, ic, *_ = stats.theilslopes(yy.values, yy.index)
        xs = pd.to_datetime(["2003-07-01", "2025-07-01"])
        nsig = int((t.p < 0.05).sum())
        ax.plot(xs, ic + sl * np.array([2003.5, 2025.5]), color="k", lw=1.4, ls=(0, (4, 2)),
                label="trend 2003-2025 (Theil-Sen)")
        ax.text(0.01, 0.04, f"trend {10 * sl:+.2f} {unit} per decade; significant at {nsig} of {len(t)} stations",
                transform=ax.transAxes, fontsize=11, ha="left", va="bottom",
                bbox=dict(fc="w", ec="none", alpha=0.8, pad=1.5))
        ax.axhline(0, color="0.4", lw=0.8)
        for k, (t0, t1) in cruises.items():
            ax.axvspan(t0, t1 + pd.Timedelta(days=1), color=CRUISE_C, alpha=0.5, lw=0)
        mark_hurricanes(ax, label=(ax is axs[0]), fontsize=9, hur=hur)
        ax.set_ylabel(f"{v['name']} anomaly\n({unit})")
        ax.set_title(g, loc="left", fontsize=13)
        ax.grid(alpha=0.3, lw=0.5)
        if v["log"]:
            lim = np.nanpercentile(np.abs(a.values), 99) * 1.1
            ax.set_ylim(-lim, lim)
    h, l = axs[0].get_legend_handles_labels()
    h += [plt.Rectangle((0, 0), 1, 1, color=CRUISE_C, alpha=0.5),
          plt.Line2D([], [], color=HURR_C, ls="--", lw=1.1)]
    l += ["REACH cruises", "major hurricane (Cat 3+) in the study area"]
    axs[-1].xaxis.set_major_locator(mdates.YearLocator(2))
    axs[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    box = "3 × 3 km" if v["log"] else "about 7 × 7 km"
    what = "chl − seasonal mean" if v["log"] else "SST − seasonal median"
    fig.suptitle(f"MODIS-Aqua {v['name']} anomaly at the REACH stations, 2002-2026 ({what}; {box} around each station)",
                 fontsize=14)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=11, frameon=False)
    fig.savefig(FIG / f"record_{v['name'].lower()}.png", dpi=130)
    plt.close(fig)


def clim_series(clim, sites, dates):
    """Group median of the station climatologies (med, p10, p90) on the given dates."""
    p = ((dates.dayofyear - 1) // 8).values
    c = clim[clim.site.isin(sites)].groupby("p")[["med", "p10", "p90"]].median()
    return c.reindex(p).set_index(dates)


def recent_fig(df, dly, clim, var, cruises, meta):
    v = VARS[var]
    t0, t1 = pd.Timestamp("2025-01-01"), df.date.max()
    dates = pd.date_range(t0, t1)
    fig, axs = plt.subplots(len(GROUPS), 1, figsize=(13, 2.4 * len(GROUPS)), sharex=True)
    for ax, (g, _, _) in zip(axs, GROUPS):
        sites = meta[meta.group == g].site
        d = dly[dly.site.isin(sites) & (dly.date >= t0)]
        e = df[(df.group == g) & (df.date >= t0)].groupby("date")[var].median()
        c = clim_series(clim, sites, dates)
        ax.fill_between(c.index, tr(var, c.p10), tr(var, c.p90), color="#c9d3dd", lw=0,
                        label=f"8-day climatology {CLIM[0]}-{CLIM[1]}: 10-90%")
        ax.plot(c.index, tr(var, c.med), color="#6b7b8c", lw=1.2, label="climatological median")
        ax.scatter(d.date, tr(var, d[var]), s=4, color="#1f3b57", alpha=0.25, lw=0, label="daily, each station")
        ax.plot(e.index + pd.Timedelta(days=4), tr(var, e), color="#1f3b57", lw=1.8, marker="o", ms=2.5,
                label="8-day, median of stations")
        shade_cruises(ax, cruises, label=(ax is axs[0]))
        mark_hurricanes(ax, t0, t1, label=(ax is axs[0]))
        if v["log"]:
            logaxis(ax)
        ax.set_ylabel(f"{v['name']} ({v['unit']})", fontsize=11)
        ax.set_title(f"{g}: {', '.join(sites)}", loc="left", fontsize=11.5)
        ax.grid(alpha=0.3, lw=0.5)
    axs[-1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=4, fontsize=10.5, frameon=False)
    axs[-1].xaxis.set_major_locator(mdates.MonthLocator(bymonth=[1, 4, 7, 10]))
    axs[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    fig.suptitle(f"MODIS-Aqua {v['name']} at the REACH stations, 2025-2026, against the station climatology "
                 f"(red: cruises)", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / f"recent_{v['name'].lower()}.png", dpi=150)
    plt.close(fig)


def stations_fig(df, dly, clim, var, cruises, meta):
    v = VARS[var]
    t0 = pd.Timestamp("2025-01-01")
    dates = pd.date_range(t0, df.date.max())
    order = meta.sort_values("depth_m")
    n = len(order)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(16, 1.9 * nrow), sharex=True, sharey=True)
    for ax, (_, s) in zip(axs.flat, order.iterrows()):
        d = dly[(dly.site == s.site) & (dly.date >= t0)]
        e = df[(df.site == s.site) & (df.date >= t0)].set_index("date")[var]
        c = clim_series(clim, [s.site], dates)
        ax.fill_between(c.index, tr(var, c.p10), tr(var, c.p90), color="#c9d3dd", lw=0)
        ax.plot(c.index, tr(var, c.med), color="#6b7b8c", lw=0.9)
        ax.scatter(d.date, tr(var, d[var]), s=3, color="#1f3b57", alpha=0.3, lw=0)
        ax.plot(e.index + pd.Timedelta(days=4), tr(var, e), color="#1f3b57", lw=1.1)
        shade_cruises(ax, cruises)
        mark_hurricanes(ax, t0, label=False)
        if v["log"]:
            logaxis(ax)
        ax.set_title(f"{s.site} ({s.depth_m:.0f} m)", fontsize=11, loc="left", pad=2)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3, lw=0.4)
    for ax in axs.flat[n:]:
        ax.set_visible(False)
    axs.flat[0].xaxis.set_major_locator(mdates.MonthLocator(bymonth=[1, 7]))
    axs.flat[0].xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
    fig.suptitle(f"MODIS-Aqua {v['name']} ({v['unit']}) at each REACH station, 2025-2026 (dots: daily; line: 8-day; gray: "
                 f"{CLIM[0]}-{CLIM[1]} 8-day median and 10-90%; red: cruises), shallow to deep", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / f"stations_{v['name'].lower()}.png", dpi=140)
    plt.close(fig)


def context_fig(ctx, meta, cruises):
    order = meta.sort_values("depth_m").site.tolist()
    fig, axs = plt.subplots(1, 2, figsize=(11, 0.32 * len(order) + 2), sharey=True)
    for ax, var in zip(axs, ("chl", "SST")):
        m = ctx[ctx["var"] == var].pivot(index="site", columns="cruise", values="percentile").reindex(index=order, columns=list(cruises))
        n = ctx[ctx["var"] == var].pivot(index="site", columns="cruise", values="n_periods").reindex(index=order, columns=list(cruises))
        im = ax.imshow(m.values, cmap="RdBu_r" if var == "SST" else "PRGn", vmin=0, vmax=100, aspect="auto")
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                val = m.values[i, j]
                ax.text(j, i, "–" if np.isnan(val) else f"{val:.0f}",
                        ha="center", va="center", fontsize=10, color="black" if np.isnan(val) or 20 < val < 80 else "white")
        ax.set_xticks(range(len(cruises)), list(cruises), fontsize=11)
        ax.set_yticks(range(len(order)), [f"{s} ({meta.set_index('site').depth_m[s]:.0f} m)" for s in order], fontsize=10.5)
        ax.set_title(f"{var}: percentile of the cruise mean\namong {CLIM[0]}-{CLIM[1]} values of the same season", fontsize=9)
        cb = fig.colorbar(im, ax=ax, shrink=0.6)
        cb.set_label(("lower than usual  ←  percentile  →  higher than usual"), fontsize=10)
    fig.text(0.5, 0.005, "8-day periods overlapping each cruise; – no clear data", ha="center", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(FIG / "cruise_context.png", dpi=150)
    plt.close(fig)


def trend_fig(trends, meta):
    order = meta.sort_values("depth_m").site.tolist()
    fig, axs = plt.subplots(1, 2, figsize=(13, 0.38 * len(order) + 2.2), sharey=True)
    for ax, var, unit in zip(axs, ("chl", "SST"), ("mg m$^{-3}$ per decade", "°C per decade")):
        col = "#1f3b57"
        t = trends[(trends["var"] == var) & (trends.period == "2003-2025")].set_index("site").reindex(order)
        y = np.arange(len(order))
        ax.hlines(y, t.lo, t.hi, color=col, lw=1.4, alpha=0.7)
        sig = (t.p < 0.05).values
        ax.scatter(t.slope_per_decade[sig], y[sig], color=col, s=40, zorder=3, label="significant (p < 0.05)")
        ax.scatter(t.slope_per_decade[~sig], y[~sig], facecolor="white", edgecolor=col, s=40, zorder=3,
                   label="not significant")
        ax.axvline(0, color="k", lw=0.8)
        ax.set_yticks(y, [f"{s} ({meta.set_index('site').depth_m[s]:.0f} m)" for s in order], fontsize=11)
        ax.invert_yaxis()
        ax.set_xlabel(unit)
        ax.set_title(f"{var} trend 2003-2025\n(Theil-Sen slope, bar = 95% interval)", fontsize=13)
        ax.grid(alpha=0.3, lw=0.5, axis="x")
    h, l = axs[0].get_legend_handles_labels()
    fig.suptitle("Trends in annual mean anomalies at the REACH stations (MODIS-Aqua), shallow to deep", fontsize=14)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.legend(h, l, loc="lower center", ncol=2, fontsize=11, frameon=False)
    fig.savefig(FIG / "trends.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
