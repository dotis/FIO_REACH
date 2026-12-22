"""Shape-based detection of the West Florida Shelf spring plume "tongue" (Gilbes et al. 1996) in
every 8-day plume-anomaly image, 2002-07 to now, and its relation to discharge and wind.

    python scripts/plume_tongue.py

Plume pixel: 8-day anomaly >= plume.anom_threshold. Settings in plume.tongue (config):
  mid-shelf band    depth 20-100 m, east of west_lon (just west of Cape San Blas)
  tongue            a connected (8-neighbour) plume patch in the mid-shelf band that
                    reaches north of source_lat, extends >= min_length_km along the shelf
                    (north-south extent / cos 20 deg, the shelf axis points to 160 deg), and is
                    elongated (major/minor axis of the pixel cloud >= min_elongation), and
                    narrower than the band: in each latitude row it fills a share of the
                    cloud-free band width, and the median share must be <= max_fill;
                    centred offshore of the coastal band: median depth of its pixels
                    >= min_median_depth_m, and detached from it: it touches the inshore
                    (20 m) edge of the band in at most max_coast_contact of its rows;
                    "long" if >= long_length_km (the Gilbes size, > 250 km)
  coastal/shelf-wide event  a patch as long that fails the width or depth rule (e.g. the
                    autumn 2005 bloom, winter shelf-wide highs): counted separately
  inner shelf       10-20 m: plume share reported separately (winter coastal band)
A period is usable when >= plume.min_clear of the mid-shelf band is cloud-free. Clouds
can cut a tongue in two, so detection is conservative.

Writes
  data/products/chl/plume_tongue_record.csv        per period: band shares, tongue metrics, drivers
  data/products/chl/plume_tongue_lagcorr.csv
  figures/chl_plume/tongue/seasonal_cycle.png       tongue occurrence by period, 2002-2024 vs 2025, 2026
  figures/chl_plume/tongue/year_by_period.png       tongue length and inner-shelf share, year x period
  figures/chl_plume/tongue/examples.png             the longest tongues, for checking by eye
  figures/chl_plume/tongue/reach_periods.png        the detection at each REACH cruise
  figures/chl_plume/tongue/spring_index.png         Feb-May tongue occurrence vs drivers, per year
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

from common import ROOT, RAW, LIN_MAX, anom_cbar, lin_anom, load_cfg, load_sites
from plume_record import anomaly_files, deseason, drivers, lagcorr, LAGS
from plume_drivers import GROUPS

PROD = ROOT / "data" / "products"
FIG = ROOT / "figures" / "chl_plume" / "tongue"
KM = 111.195
COS20 = np.cos(np.deg2rad(20))


def bands(lat, lon, cfg):
    t = cfg["plume"]["tongue"]
    topo = xr.open_dataset(RAW / "etopo1.nc").altitude
    z = topo.interp(latitude=lat, longitude=lon, method="nearest").values
    LON = np.broadcast_to(lon.values[None, :], z.shape)
    east = LON >= t["west_lon"]
    mid = east & (z <= -t["depth_m"][0]) & (z >= -t["depth_m"][1])
    inner = east & (z <= -t["inner_depth_m"][0]) & (z > -t["inner_depth_m"][1])
    return mid, inner, z


def find_tongue(plume, band_valid, edge, lat, lon, z, t):
    """Return (best narrow tongue, best shelf-wide patch); each a dict or None."""
    lab, n = ndimage.label(plume, structure=np.ones((3, 3)))
    if n == 0:
        return None, None
    best, broad = None, None
    rowv = band_valid.sum(1)
    for k in np.unique(lab[(lat[:, None] >= t["source_lat"]) & (lab > 0)]):
        ii, jj = np.nonzero(lab == k)
        la, lo = lat[ii], lon[jj]
        length = (la.max() - la.min()) * KM / COS20
        if length < t["min_length_km"]:
            continue
        xy = np.c_[(lo - lo.mean()) * KM * np.cos(np.deg2rad(la.mean())), (la - la.mean()) * KM]
        ev = np.sort(np.linalg.eigvalsh(np.cov(xy.T)))
        elong = np.sqrt(ev[1] / max(ev[0], 1e-6))
        rows, cnt = np.unique(ii, return_counts=True)
        fill = float(np.median(cnt / np.maximum(rowv[rows], 1)))
        depth = float(-np.median(z[ii, jj]))
        touch = np.isin(rows, np.unique(ii[edge[ii, jj]]))
        contact = float(touch.mean())
        cand = dict(label=k, length_km=length, south_lat=la.min(), elong=elong, fill=fill, depth=depth, contact=contact,
                    area_km2=len(ii) * (KM / 96) ** 2 * np.cos(np.deg2rad(la.mean())))
        if fill <= t["max_fill"] and depth >= t["min_median_depth_m"] and contact <= t["max_coast_contact"]:
            if elong >= t["min_elongation"] and (best is None or length > best["length_km"]):
                best = cand
        elif broad is None or length > broad["length_km"]:
            broad = cand
    for c in (best, broad):
        if c is not None:
            c["mask"] = lab == c["label"]
    return best, broad


def main():
    cfg = load_cfg()
    p, t = cfg["plume"], cfg["plume"]["tongue"]
    FIG.mkdir(parents=True, exist_ok=True)
    rows, keep_maps = [], {}
    mid = inner = None
    for f in anomaly_files():
        with xr.open_dataset(f) as ds:
            anom = ds.anom_log10.load()
            lin = lin_anom(ds.log10_chl_8day, ds.log10_chl_8day - ds.anom_log10).values   # mg m-3, display
        if mid is None:
            mid, inner, z = bands(anom.latitude, anom.longitude, cfg)
            shallow = z > -t["depth_m"][0]                      # inshore of the band, incl. land
            edge = mid & ndimage.binary_dilation(shallow, iterations=2)
            lat, lon = anom.latitude.values, anom.longitude.values
        for k, s in enumerate(pd.DatetimeIndex(anom.time.values)):
            a = anom.values[k]
            valid, plume = np.isfinite(a), a >= p["anom_threshold"]
            clear = (mid & valid).sum() / mid.sum()
            row = dict(period_start=s, mid_clear=clear,
                       mid_frac=(mid & plume).sum() / max((mid & valid).sum(), 1),
                       inner_frac=(inner & plume).sum() / max((inner & valid).sum(), 1),
                       inner_clear=(inner & valid).sum() / inner.sum())
            if clear < p["min_clear"]:
                row.update(mid_frac=np.nan, tongue=np.nan, shelfwide=np.nan)
            else:
                tg, br = find_tongue(plume & mid, mid & valid, edge, lat, lon, z, t)
                row["tongue"] = float(tg is not None)
                row["shelfwide"] = float(br is not None)
                if br is not None:
                    row.update(shelfwide_length_km=br["length_km"], shelfwide_fill=br["fill"])
                if tg is not None:
                    row.update(tongue_length_km=tg["length_km"], tongue_south_lat=tg["south_lat"],
                               tongue_area_km2=tg["area_km2"], tongue_elong=tg["elong"],
                               tongue_fill=tg["fill"], tongue_depth=tg["depth"], tongue_contact=tg["contact"], tongue_long=float(tg["length_km"] >= t["long_length_km"]))
                    keep_maps[s] = (lin[k], tg["mask"])
                else:
                    row["tongue_long"] = 0.0
            if row["inner_clear"] < p["min_clear"]:
                row["inner_frac"] = np.nan
            rows.append(row)
        print(f.name, "done", flush=True)
    met = pd.DataFrame(rows).set_index("period_start")
    met = met[~met.index.duplicated()]
    df = pd.concat([met, drivers(met.index, cfg)], axis=1)
    df.round(4).to_csv(PROD / "chl" / "plume_tongue_record.csv")
    years = sorted(set(df.index.year))
    pidx = (df.index.day_of_year - 1) // 8

    # ---- seasonal cycle of tongue occurrence and band shares
    base = df[df.index.year <= 2024]
    bp = (base.index.day_of_year - 1) // 8
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.5), constrained_layout=True)
    x = np.arange(46) * 8 + 4
    occ = base.tongue.groupby(bp).mean().reindex(range(46))
    lng = base.tongue_long.groupby(bp).mean().reindex(range(46))
    nn = base.tongue.groupby(bp).count().reindex(range(46))
    axs[0].bar(x, occ, width=7, color="#e59866", label="tongue ≥ %d km" % t["min_length_km"])
    axs[0].bar(x, lng, width=7, color="#a04000", label="tongue ≥ %d km" % t["long_length_km"])
    axs[0].step(x, base.shelfwide.groupby(bp).mean().reindex(range(46)), where="mid", color="k", lw=1.2,
                label="coastal or shelf-wide event (not a tongue)")
    for y, c in [(2025, "#2471a3"), (2026, "#c0392b")]:
        s = df.loc[str(y)]
        hit = s[s.tongue == 1]
        axs[0].plot(hit.index.day_of_year + 3, np.full(len(hit), 0.97 if y == 2025 else 0.92), "v",
                    color=c, ms=6, label=f"{y}: periods with a tongue")
    axs[0].set_ylim(0, 1)
    axs[0].set_ylabel("share of usable years with a tongue")
    axs[0].set_title(f"Tongue occurrence by 8-day period, 2002–2024 (usable years per period: "
                     f"{int(nn.min())}–{int(nn.max())})", fontsize=9)
    axs[0].legend(fontsize=7, frameon=False, loc="upper center")
    for ax, col, lab in [(axs[1], "mid_frac", "mid-shelf (20–100 m) plume share"),
                         (axs[2], "inner_frac", "inner-shelf (10–20 m) plume share")]:
        g = base[col].groupby(bp)
        xx = g.median().index * 8 + 4
        ax.fill_between(xx, g.quantile(0.25), g.quantile(0.75), color="0.75", label="2002–2024, 25–75%")
        ax.plot(xx, g.median(), "k", lw=1.5, label="median")
        for y, c in [(2025, "#2471a3"), (2026, "#c0392b")]:
            s = df.loc[str(y), col]
            ax.plot(s.index.day_of_year + 3, s.values, "-o", ms=3, lw=1, color=c, label=str(y))
        ax.set_title(lab, fontsize=9)
        ax.set_ylim(0, 1)
        ax.legend(fontsize=7, frameon=False)
    for ax in axs:
        ax.set_xlim(1, 366)
        ax.set_xticks([1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335],
                      ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
    fig.suptitle("West Florida Shelf: mid-shelf tongue (Gilbes-type plume) vs inner-shelf band", fontsize=10)
    fig.savefig(FIG / "seasonal_cycle.png", dpi=120)
    plt.close(fig)

    # ---- year x period
    def grid(series):
        g = pd.DataFrame(dict(y=series.index.year, p=(series.index.day_of_year - 1) // 8, v=series.values))
        return g.pivot_table(index="y", columns="p", values="v", dropna=False).reindex(index=years, columns=range(46))

    tl = df.tongue_length_km.where(df.tongue == 1, 0).where(df.tongue.notna())
    panels = [(tl, "tongue length (km; 0 = none; blank = cloudy)", "YlOrBr", 0, 450),
              (df.mid_frac, "mid-shelf plume share", "magma_r", 0, 0.8),
              (df.inner_frac, "inner-shelf plume share", "magma_r", 0, 0.8),
              (100 * (10 ** df.Qanom_Apalachicola - 1), "Apalachicola discharge vs day-of-year mean (%)", "BrBG", -100, 100),
              (df.wfs_along, "WFS along-shelf wind (m/s, + SSE)", "PuOr_r", -5, 5)]
    fig, axs = plt.subplots(1, len(panels), figsize=(22, 8), constrained_layout=True, sharey=True)
    for ax, (s, lab, cm, lo, hi) in zip(axs, panels):
        m = ax.pcolormesh(np.arange(47) * 8 + 1, np.arange(len(years) + 1), grid(s).values, cmap=cm, vmin=lo, vmax=hi)
        fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.02, aspect=30)
        ax.set_title(lab, fontsize=9)
        ax.set_xticks([1, 60, 121, 182, 244, 305], ["Jan", "Mar", "May", "Jul", "Sep", "Nov"], fontsize=8)
    axs[0].set_yticks(np.arange(len(years)) + 0.5, years, fontsize=8)
    axs[0].invert_yaxis()
    fig.suptitle("WFS tongue, mid- and inner-shelf plume, discharge and wind by year and 8-day period", fontsize=10)
    fig.savefig(FIG / "year_by_period.png", dpi=110)
    plt.close(fig)

    # ---- example maps: the longest tongues, and the REACH periods
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    from chl_plume_8day import base as basemap
    r = cfg["region"]
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("0.9")

    def panel(ax, s, a, msk, title):
        m = ax.pcolormesh(lon, lat, a, cmap=cmap, vmin=-LIN_MAX, vmax=LIN_MAX, shading="auto")
        ax.contour(lon, lat, mid.astype(int), [0.5], colors="0.3", linewidths=0.6, linestyles="--")
        if msk is not None:
            ax.contour(lon, lat, msk.astype(int), [0.5], colors="k", linewidths=1.4)
        basemap(ax, topo, r, st, mo, labels=False)
        ax.set_title(title, fontsize=9)
        return m

    from matplotlib.lines import Line2D
    leg = [Line2D([], [], color="k", lw=1.4, label="detected tongue (plume patch ≥ 1.6× mean passing the shape rules)"),
           Line2D([], [], color="0.3", lw=0.6, ls="--", label="mid-shelf band searched (20–100 m)")]

    top = df[df.tongue == 1].sort_values("tongue_length_km", ascending=False)
    picks = list(top.index[:12])
    fig, axs = plt.subplots(3, 4, figsize=(17, 11), constrained_layout=True)
    for ax, s in zip(axs.ravel(), picks):
        a, msk = keep_maps[s]
        m = panel(ax, s, a, msk, f"{s:%Y-%m-%d}: {top.tongue_length_km[s]:.0f} km to {top.tongue_south_lat[s]:.2f}N\n"
                                 f"fill {top.tongue_fill[s]:.0%}, {top.tongue_depth[s]:.0f} m, coast {top.tongue_contact[s]:.0%}")
    anom_cbar(fig, m, axs, shrink=0.5)
    fig.legend(handles=leg, loc="lower center", ncol=2, fontsize=10, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("The 12 longest detected tongues; colours: 8-day chl anomaly from the mission mean (linear)",
                 fontsize=12)
    fig.savefig(FIG / "examples.png", dpi=100, bbox_inches="tight")
    plt.close(fig)

    fig, axs = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    dn = xr.open_dataset(PROD / "chl" / "modis_chl_8day_anom.nc")
    anom_now = lin_anom(dn.log10_chl_8day, dn.log10_chl_8day - dn.anom_log10)
    for ax, (c, (t0, t1)) in zip(axs.ravel(), cfg["cruises"].items()):
        mid_day = pd.Timestamp(t0) + (pd.Timestamp(t1) - pd.Timestamp(t0)) / 2
        s = max(x for x in df.index if x <= mid_day)
        a = keep_maps[s][0] if s in keep_maps else anom_now.sel(time=s).values
        msk = keep_maps[s][1] if s in keep_maps else None
        row = df.loc[s]
        what = (f"tongue {row.tongue_length_km:.0f} km" if row.tongue == 1 else
                "no tongue" if row.tongue == 0 else "too cloudy")
        m = panel(ax, s, a, msk, f"{c}: 8-day period from {s:%Y-%m-%d}: {what}")
    anom_cbar(fig, m, axs, shrink=0.6)
    fig.legend(handles=leg, loc="lower center", ncol=2, fontsize=10, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Tongue detection at the REACH cruises; colours: 8-day chl anomaly from the mission mean (linear)",
                 fontsize=12)
    fig.savefig(FIG / "reach_periods.png", dpi=100, bbox_inches="tight")
    plt.close(fig)

    # ---- de-seasoned correlations and spring index
    targets = ["tongue", "tongue_length_km", "shelfwide", "mid_frac", "inner_frac"]
    df["tongue_length_km"] = tl
    drvs = [f"Qanom_{g}" for g in GROUPS] + ["wfs_along", "wfs_across", "wfs_speed", "nw_east"]
    an = deseason(df, targets + drvs)
    spring = pd.Series(df.index.month.isin([2, 3, 4, 5]), index=df.index)
    lc = [dict(season=sea, target=tg, driver=d, lag_days=8 * L, spearman_r=rr, n=n)
          for sea, msk in (("all", None), ("Feb-May", spring)) for tg in targets for d in drvs
          for L, rr, n in lagcorr(an[d], an[tg], LAGS, msk)]
    lc = pd.DataFrame(lc)
    lc.round(3).to_csv(PROD / "chl" / "plume_tongue_lagcorr.csv", index=False)

    sp = df[df.index.month.isin([2, 3, 4, 5])]
    g = sp.groupby(sp.index.year)
    yr = pd.DataFrame(dict(tongue_share=g.tongue.mean(), shelfwide_share=g.shelfwide.mean(), n_usable=g.tongue.count(),
                           inner_frac=g.inner_frac.mean(), mid_frac=g.mid_frac.mean(),
                           Q_Apalachicola=g.Q_Apalachicola.mean(), Q_Suwannee=g.Q_Suwannee.mean(),
                           Q_Mississippi=g.Q_Mississippi.mean(), wfs_along=g.wfs_along.mean()))
    yr = yr[yr.n_usable >= 6]
    yr.round(3).to_csv(PROD / "chl" / "plume_tongue_spring_index.csv")
    fig, axs = plt.subplots(1, 4, figsize=(17, 4.4), constrained_layout=True, sharey=True)
    for ax, col, lab in [(axs[0], "Q_Apalachicola", "Apalachicola discharge (m³/s)"),
                         (axs[1], "Q_Suwannee", "Suwannee discharge (m³/s)"),
                         (axs[2], "Q_Mississippi", "Mississippi discharge (m³/s)"),
                         (axs[3], "wfs_along", "WFS along-shelf wind (m/s, + SSE)")]:
        ax.scatter(yr[col], yr.tongue_share, s=28, color="#555", zorder=3)
        for y, v in yr.iterrows():
            hot = y >= 2025
            ax.annotate(str(y)[2:], (v[col], v.tongue_share), xytext=(3, 2), textcoords="offset points",
                        fontsize=8 if hot else 6.5, color="#c0392b" if hot else "0.3",
                        fontweight="bold" if hot else "normal")
        rr = yr[col].corr(yr.tongue_share, method="spearman")
        ax.set_title(f"{lab}\nSpearman r = {rr:.2f}, n = {len(yr)} years", fontsize=9)
        ax.set_xlabel("Feb–May mean", fontsize=8)
    axs[0].set_ylabel("share of usable Feb–May periods with a tongue")
    fig.suptitle("Spring WFS tongue vs river discharge and wind, one point per year", fontsize=10)
    fig.savefig(FIG / "spring_index.png", dpi=120)
    plt.close(fig)

    best = lc.loc[lc.groupby(["season", "target", "driver"]).spearman_r.apply(lambda s: s.abs().idxmax()).dropna()]
    print(best.sort_values("spearman_r", key=abs, ascending=False).head(20).round(2).to_string(index=False))
    print(yr.round(2).to_string())
    print("tongue periods 2025-26:", [f"{s:%Y-%m-%d} {v:.0f} km" for s, v in
                                       df.loc["2025":, "tongue_length_km"].items() if v > 0])


if __name__ == "__main__":
    main()
