"""Figures for the project report (docs/report/index.html), with large type and a colour bar on
every colour panel. Reads the products of the other scripts; run them first.

    python scripts/make_report_figs.py

Writes figures/report/*.png. The report also uses, as they are:
  figures/site_timeseries/{record_chl,record_sst,recent_chl,cruise_context,trends}.png
  figures/station_regimes.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from common import (HURR_C, LIN_LABEL, LIN_MAX, RAW, ROOT, fetch_box, lin_anom, load_cfg, load_duacs,
                    load_sites, plot_moorings)

OUT = ROOT / "figures" / "report"
PROD = ROOT / "data" / "products"
COL = {"Anticyclonic": "#c0392b", "Cyclonic": "#1f5fa8"}
plt.rcParams.update({"font.size": 13, "axes.titlesize": 14, "axes.labelsize": 13,
                     "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12})


def cmap(name):
    c = plt.get_cmap(name).copy()
    c.set_bad("0.88")
    return c


def basemap(ax, topo, ext, st, mo, labels=False, iso=True, fs=9):
    lon, lat, z = topo.longitude, topo.latitude, topo.altitude
    ax.contourf(lon, lat, z, levels=[0, 1e4], colors=["0.80"], zorder=3)
    ax.contour(lon, lat, z, levels=[0], colors="k", linewidths=0.6, zorder=4)
    if iso:
        ax.contour(lon, lat, z, levels=[-1000, -200, -50], colors="0.3", linewidths=0.6,
                   linestyles=["-", "--", ":"], zorder=4)
    ax.plot(st.Longitude, st.Latitude, "o", ms=5, mfc="#1a9641", mec="k", mew=0.5, zorder=6)
    plot_moorings(ax, mo, ms=9, zorder=7)
    if labels:
        for _, s in st.iterrows():
            ax.annotate(s.Name, (s.Longitude, s.Latitude), xytext=(3, 3), textcoords="offset points",
                        fontsize=fs, zorder=8)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_aspect(1 / np.cos(np.deg2rad(0.5 * (ext[2] + ext[3]))))


def contours_day(day):
    df = pd.read_csv(PROD / "eddies" / "contours_daily.csv", parse_dates=["date"])
    return df[df.date == pd.Timestamp(day)]


def draw_eddies(ax, g, topo, cfg, labels=True):
    e = cfg["eddies"]
    for _, c in g.groupby("eid", sort=False):
        h = c.iloc[0]
        if not h.robust:
            continue
        z = -float(topo.altitude.sel(latitude=h.lat_c, longitude=h.lon_c, method="nearest"))
        trk = h.track if isinstance(h.track, str) else ""
        unc = z < e["shelf_depth_m"] or trk in e["unconfirmed_tracks"]
        col = COL[h.polarity]
        ax.fill(c.lon, c.lat, color=col, alpha=0.08 if unc else 0.2, zorder=5)
        ax.plot(c.lon, c.lat, color=col, lw=2.2, ls="--" if unc else "-", zorder=6)
        if labels and trk and not unc:
            ax.annotate(trk, (h.lon_c, h.lat_c), fontsize=11, ha="center", va="center", zorder=9,
                        fontweight="bold", color=col, bbox=dict(fc="w", ec="none", alpha=0.7, pad=1))


# ---------------------------------------------------------------- study area
NE = RAW / "naturalearth"     # Natural Earth 10 m river centerlines (public domain), GeoJSON
# REACH rivers: Natural Earth name -> label, and the latitude where the label goes
REACH_RIVERS = {"Mississippi": ("Mississippi", 30.45), "Pearl": ("Pearl", 30.75), "Pascagoula": ("Pascagoula", 30.55),
                "Tombigbee": ("Tombigbee", 31.4), "Alabama": ("Alabama", 31.0), "Escambia": ("Escambia", 30.8),
                "Choctawhatchee": ("Choctawhatchee", 30.75), "Chattahoochee": ("Apalachicola", 30.2),
                "Suwannee": ("Suwannee", 30.2)}


def rivers():
    """Yield (name, [N x 2 arrays]) for every river line in the Natural Earth files."""
    import json
    for f in ("ne_10m_rivers_lake_centerlines", "ne_10m_rivers_north_america"):
        p = NE / f"{f}.geojson"
        if not p.exists():
            import urllib.request
            NE.mkdir(parents=True, exist_ok=True)
            urllib.request.urlretrieve("https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/"
                                       f"geojson/{f}.geojson", p)
        for ft in json.loads(p.read_text())["features"]:
            g = ft["geometry"]
            if not g:
                continue
            cs = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
            yield ft["properties"].get("name"), [np.asarray(c) for c in cs]


def study_area(cfg, topo, st, mo):
    r = cfg["region"]
    ext = (-91.6, -81.0, 26.0, 31.5)
    fig, ax = plt.subplots(figsize=(13, 8.2), constrained_layout=True)
    # the bathymetry file stops at 31 N; everything north of it in this view is land
    ax.fill_between([ext[0], -81.45], float(topo.latitude.max()), ext[3], color="0.80", zorder=3, lw=0)  # Atlantic east of -81.45
    z = topo.altitude.where(topo.altitude < 0)
    m = ax.pcolormesh(topo.longitude, topo.latitude, -z, cmap=cmap("Blues"), vmin=0, vmax=3200, shading="auto")
    fig.colorbar(m, ax=ax, shrink=0.75, label="water depth (m)")
    basemap(ax, topo, ext, st, mo, labels=True, iso=False, fs=10)
    # isobaths, each labelled once where the contours are well apart (West Florida slope, ~27.2 N)
    for lev, ls, pos in [(-50, ":", (-83.05, 27.0)), (-100, ":", (-83.6, 26.9)), (-200, "--", (-84.25, 27.15)),
                         (-1000, "-", (-84.75, 26.75)), (-2000, "-", (-85.4, 27.05))]:
        cs = ax.contour(topo.longitude, topo.latitude, topo.altitude, levels=[lev], colors="0.2", linewidths=0.8,
                        linestyles=ls, zorder=4)
        t = ax.clabel(cs, fmt=lambda v: f"{-v:.0f} m", fontsize=11, inline=True, inline_spacing=4, manual=[pos])
        for x in t:
            x.set_fontweight("bold")
            if lev == -2000:          # sits on dark blue
                x.set_color("w")
    labelled = {}
    for name, lines in rivers():
        main = name in REACH_RIVERS
        for c in lines:
            if not ((c[:, 0] > ext[0] - 1) & (c[:, 0] < ext[1] + 1) & (c[:, 1] > ext[2]) & (c[:, 1] < ext[3] + 1)).any():
                continue
            ax.plot(c[:, 0], c[:, 1], color="#1f6fb2", lw=1.8 if main else 0.6, alpha=1 if main else 0.6,
                    zorder=4.5, solid_capstyle="round")
            if main:
                lab, ly = REACH_RIVERS[name]
                ok = (c[:, 0] > ext[0]) & (c[:, 0] < ext[1]) & (c[:, 1] < ext[3])
                if ok.any():
                    k = np.where(ok)[0][np.argmin(np.abs(c[ok, 1] - ly))]
                    if name not in labelled or abs(c[k, 1] - ly) < abs(labelled[name][1] - ly):
                        labelled[name] = (c[k, 0], c[k, 1], lab)
    for name, (x, y, lab) in labelled.items():
        ax.annotate(lab, (x, y), xytext=(-5, 0) if lab == "Tombigbee" else (5, 0), textcoords="offset points",
                    ha="right" if lab == "Tombigbee" else "left", fontsize=11, color="#0b3954",
                    fontweight="bold", va="center", zorder=9,
                    bbox=dict(fc="w", ec="none", alpha=0.75, pad=1))
    ax.plot([r["lon_min"], r["lon_max"], r["lon_max"], r["lon_min"], r["lon_min"]],
            [r["lat_min"], r["lat_min"], r["lat_max"], r["lat_max"], r["lat_min"]],
            color="k", lw=1.6, ls=(0, (6, 3)), zorder=8)
    # mooring names below the star, opposite the station labels (stations are labelled up-right)
    for _, m_ in mo.iterrows():
        left = m_.Name == "C26"          # below C26 is the S18 label
        ax.annotate(m_.Name, (m_.Longitude, m_.Latitude), xytext=(-7, 0) if left else (0, -7),
                    textcoords="offset points", ha="right" if left else "center", va="center" if left else "top",
                    fontsize=10, fontweight="bold",
                    color="#6c3483" if m_.mooring_type == "surface" else "#9a6700", zorder=9,
                    bbox=dict(fc="w", ec="none", alpha=0.7, pad=0.5))
    wl = cfg["plume"]["wfs_west_lon"]
    ax.plot([wl, wl], [29.4, 30.3], color="#c8371e", lw=2, ls="-.", zorder=8)
    ax.text(-83.85, 28.9, "West Florida\nShelf", fontsize=14, color="#7b241c", ha="center", zorder=9, fontweight="bold")
    ax.text(-88.05, 29.95, "NW shelf", fontsize=14, color="#7b241c", ha="center", zorder=9, fontweight="bold")
    ax.text(-87.25, 29.62, "DeSoto\nCanyon", fontsize=11, color="#1b2631", ha="center", zorder=9, style="italic")
    ax.text(-86.9, 26.55, "Gulf of Mexico", fontsize=14, color="w", ha="center", zorder=9, style="italic")
    h = [Line2D([], [], marker="o", ls="", ms=7, mfc="#1a9641", mec="k", mew=0.5, label="REACH biological sampling"),
         *plot_moorings(ax, pd.DataFrame(columns=["Longitude", "Latitude", "mooring_type"])),
         Line2D([], [], color="#1f6fb2", lw=1.8, label="river with a REACH gauge"),
         Line2D([], [], color="k", lw=1.6, ls=(0, (6, 3)), label="analysis box (26–31°N, 89–81.5°W)"),
         Line2D([], [], color="#c8371e", lw=2, ls="-.", label="WFS / NW shelf divide (85.4°W)")]
    ax.legend(handles=h, loc="lower left", fontsize=11, framealpha=0.92).set_zorder(20)
    ax.set_title("Study area, NE Gulf of Mexico: REACH stations, moorings, rivers and isobaths")
    fig.savefig(OUT / "study_area.png", dpi=125)
    plt.close(fig)


# ---------------------------------------------------------------- cruise maps
def cruise_rows(cfg, topo, st, mo, names, fname):
    r = cfg["region"]
    ext = (r["lon_min"], r["lon_max"], r["lat_min"], r["lat_max"])
    cc = xr.open_dataset(PROD / "chl" / "cruise_composites.nc")
    lc_thr = cfg["regimes"]["lc_adt_rel_m"]
    fig, axs = plt.subplots(len(names), 3, figsize=(19, 5.4 * len(names)), constrained_layout=True)
    for row, name in zip(np.atleast_2d(axs), names):
        t0, t1 = (pd.Timestamp(x) for x in cfg["cruises"][name])
        mid = pd.Timestamp((t0 + (t1 - t0) / 2).date())
        lc, la = cc[f"log10_chl_{name}"], cc[f"anom_log10_{name}"]
        ax = row[0]
        m = ax.pcolormesh(lc.longitude, lc.latitude, lin_anom(lc, lc - la), cmap=cmap("RdBu_r"),
                          vmin=-LIN_MAX, vmax=LIN_MAX, shading="auto")
        ax.contour(lc.longitude, lc.latitude, la.fillna(-9), [cfg["plume"]["anom_threshold"]], colors="k",
                   linewidths=0.8, zorder=5)
        fig.colorbar(m, ax=ax, shrink=0.85, extend="both", label=LIN_LABEL)
        basemap(ax, topo, ext, st, mo)
        ax.set_title(f"{name} ({t0:%d %b} – {t1:%d %b %Y})\nchl anomaly; black line: plume (≥ 1.6× mean)",
                     loc="left")
        ax = row[1]
        sst = fetch_box("sst_modis", t0, t1, cfg=cfg)
        s = sst.median("time")
        lo, hi = np.nanpercentile(s, [2, 98])
        m = ax.pcolormesh(s.longitude, s.latitude, s, cmap=cmap("inferno"), vmin=np.floor(lo * 2) / 2,
                          vmax=np.ceil(hi * 2) / 2, shading="auto")
        fig.colorbar(m, ax=ax, shrink=0.85, extend="both", label="SST (°C)")
        basemap(ax, topo, ext, st, mo)
        draw_eddies(ax, contours_day(mid), topo, cfg, labels=False)
        ax.set_title("night SST, cruise median (MODIS-Aqua)\nwith the eddies of the middle day", loc="left")
        ax = row[2]
        du = load_duacs(t0, t1).sel(latitude=slice(22, 31), longitude=slice(-92, -81)).load()
        deep = topo.altitude.interp(latitude=du.latitude, longitude=du.longitude, method="nearest") < -200
        rel = (du.adt - du.adt.where(deep).median(["latitude", "longitude"])).mean("time")
        m = ax.pcolormesh(rel.longitude, rel.latitude, 100 * rel, cmap=cmap("PuOr_r"), vmin=-40, vmax=40,
                          shading="auto")
        fig.colorbar(m, ax=ax, shrink=0.85, extend="both", label="sea level vs deep-Gulf median (cm)")
        ax.contour(rel.longitude, rel.latitude, rel, [lc_thr], colors="k", linewidths=2.2, zorder=6)
        u, v = du.ugos.mean("time"), du.vgos.mean("time")
        ax.quiver(u.longitude[::2], u.latitude[::2], u.values[::2, ::2], v.values[::2, ::2], scale=10,
                  width=0.0022, color="0.2", zorder=6)
        draw_eddies(ax, contours_day(mid), topo, cfg)
        basemap(ax, topo, ext, st, mo, iso=False)
        ax.set_title(f"sea level and currents (DUACS), eddies on {mid:%d %b}\nbold black: Loop Current water edge",
                     loc="left")
    leg = [Patch(fc=COL["Anticyclonic"], alpha=0.5, label="anticyclone (warm core)"),
           Patch(fc=COL["Cyclonic"], alpha=0.5, label="cyclone (cold core)"),
           Line2D([], [], color="0.3", lw=2.2, ls="--", label="detected on the shelf, not confirmed"),
           Line2D([], [], color="k", lw=2.2, label=f"Loop Current water edge (+{100 * lc_thr:.0f} cm)"),
           Line2D([], [], marker="o", ls="", ms=7, mfc="#1a9641", mec="k", label="REACH station")]
    fig.legend(handles=leg, loc="lower center", ncol=5, fontsize=13, frameon=False, bbox_to_anchor=(0.5, -0.025))
    fig.savefig(OUT / fname, dpi=100, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- plume seasonal cycle
def seasonal_cycle(cfg, topo, st, mo):
    """Plume seasonal cycle per region, with a map of the regions (same masks as plume_drivers.regions)."""
    from matplotlib.colors import ListedColormap
    from plume_drivers import regions
    df = pd.read_csv(PROD / "chl" / "plume_metrics_record.csv", parse_dates=["period_start"]).set_index("period_start")
    df["p"] = (df.index.dayofyear - 1) // 8
    base = df[(df.index.year >= 2002) & (df.index.year <= 2024)]
    regs = [("WFS", "WFS_plume_frac", "West Florida Shelf (10–200 m, east of 85.4°W)", "#e59866"),
            ("NW shelf", "NW shelf_plume_frac", "NW shelf (10–200 m, west of 85.4°W)", "#76d7c4"),
            ("offshore", "offshore_plume_frac", "offshore (deeper than 200 m)", "#a9cce3")]
    g = xr.open_dataset(PROD / "chl" / "modis_chl_8day_anom.nc").anom_log10.isel(time=0)
    reg, _ = regions(g, cfg)
    lab = np.full(g.shape, np.nan)
    for k, (key, *_r, c) in enumerate(regs):
        lab[reg[key].values] = k
    fig, axs = plt.subplots(2, 2, figsize=(17, 11.5), constrained_layout=True)
    ax = axs[0, 0]
    ax.pcolormesh(g.longitude, g.latitude, lab, cmap=ListedColormap([r[3] for r in regs]), vmin=-0.5, vmax=2.5,
                  shading="auto")
    r = cfg["region"]
    basemap(ax, topo, (r["lon_min"], r["lon_max"], r["lat_min"], r["lat_max"]), st, mo)
    ax.legend(handles=[Patch(fc=c, label=t) for _, _, t, c in regs] +
              [Patch(fc="0.80", label="land; water shallower than 10 m is not used")],
              loc="lower left", fontsize=11, framealpha=0.95).set_zorder(20)
    ax.set_title("Regions averaged for the plume statistics", loc="left")
    x = np.arange(46) * 8 + 4
    for ax, (key, col, title, c) in zip([axs[0, 1], axs[1, 0], axs[1, 1]], regs):
        q = base.groupby("p")[col].quantile([0.1, 0.25, 0.5, 0.75, 0.9]).unstack().reindex(range(46))
        ax.fill_between(x, q[0.1], q[0.9], color="0.88", label="2002–2024: 10–90%")
        ax.fill_between(x, q[0.25], q[0.75], color="0.7", label="25–75%")
        ax.plot(x, q[0.5], color="k", lw=2, label="median")
        for y, cc in ((2025, "#2471a3"), (2026, "#c0392b")):
            s_ = df[df.index.year == y]
            ax.plot(s_.p * 8 + 4, s_[col], "-o", ms=4, lw=1.6, color=cc, label=str(y))
        ax.set_title(title, loc="left")
        ax.add_patch(plt.Rectangle((0.0, 1.015), 0.025, 0.05, transform=ax.transAxes, color=c, clip_on=False))
        ax.set_title(title, loc="left", x=0.035)
        ax.set_xticks([1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335], list("JFMAMJJASOND"))
        ax.set_ylim(0, 0.9)
        ax.set_ylabel("share of clear area with\nchl ≥ 1.6× the mission mean")
        ax.grid(alpha=0.3)
    axs[0, 1].legend(loc="upper center", fontsize=11, ncol=2)
    fig.savefig(OUT / "plume_seasonal_cycle.png", dpi=105)
    plt.close(fig)


# ---------------------------------------------------------------- example maps
def anom_8day(t):
    d = xr.open_dataset(PROD / "chl" / "modis_chl_8day_anom.nc") if t >= pd.Timestamp("2025-01-01") else \
        xr.open_dataset(PROD / "chl" / "8day_record" / f"modis_chl_8day_{t.year}.nc")
    d = d.sel(time=t)
    return lin_anom(d.log10_chl_8day, d.log10_chl_8day - d.anom_log10), d.anom_log10


def wfs_vs_nw(cfg, topo, st, mo):
    r = cfg["region"]
    ext = (r["lon_min"], r["lon_max"], r["lat_min"], r["lat_max"])
    picks = [("2026-02-26", "Winter: West Florida Shelf plume and tongue\n(8-day period from 26 Feb 2026, REACH4)"),
             ("2026-07-12", "Summer: NW shelf plume of Mississippi water\n(8-day period from 12 Jul 2026)"),
             ("2026-08-05", "Late summer: Mississippi water over the slope\n(8-day period from 5 Aug 2026, REACH6)")]
    fig, axs = plt.subplots(1, 3, figsize=(20, 6.4), constrained_layout=True)
    for ax, (t, title) in zip(axs, picks):
        lin, lg = anom_8day(pd.Timestamp(t))
        m = ax.pcolormesh(lin.longitude, lin.latitude, lin, cmap=cmap("RdBu_r"), vmin=-LIN_MAX, vmax=LIN_MAX,
                          shading="auto")
        ax.contour(lg.longitude, lg.latitude, lg.fillna(-9), [cfg["plume"]["anom_threshold"]], colors="k",
                   linewidths=0.7, zorder=5)
        basemap(ax, topo, ext, st, mo)
        ax.set_title(title, loc="left", fontsize=13)
    fig.colorbar(m, ax=axs, shrink=0.8, extend="both", label=LIN_LABEL)
    fig.savefig(OUT / "plume_examples.png", dpi=105)
    plt.close(fig)


def tongue_examples(cfg, topo, st, mo):
    from scipy import ndimage
    from plume_tongue import bands, find_tongue
    r = cfg["region"]
    ext = (r["lon_min"], r["lon_max"], r["lat_min"], r["lat_max"])
    p, t = cfg["plume"], cfg["plume"]["tongue"]
    rec = pd.read_csv(PROD / "chl" / "plume_tongue_record.csv", parse_dates=["period_start"]).set_index("period_start")
    picks = ["2026-02-26", "2013-03-22", "2017-03-14", "2003-02-18"]
    fig, axs = plt.subplots(2, 2, figsize=(15, 12), constrained_layout=True)
    mid = None
    for ax, s in zip(axs.ravel(), picks):
        s = pd.Timestamp(s)
        lin, lg = anom_8day(s)
        if mid is None:
            mid, inner, z = bands(lg.latitude, lg.longitude, cfg)
            shallow = z > -t["depth_m"][0]
            edge = mid & ndimage.binary_dilation(shallow, iterations=2)
            lat, lon = lg.latitude.values, lg.longitude.values
        a = lg.values
        tg, _ = find_tongue((a >= p["anom_threshold"]) & mid, mid & np.isfinite(a), edge, lat, lon, z, t)
        m = ax.pcolormesh(lon, lat, lin, cmap=cmap("RdBu_r"), vmin=-LIN_MAX, vmax=LIN_MAX, shading="auto")
        ax.contour(lon, lat, mid.astype(int), [0.5], colors="0.25", linewidths=0.8, linestyles="--", zorder=5)
        if tg is not None:
            ax.contour(lon, lat, tg["mask"].astype(int), [0.5], colors="k", linewidths=2, zorder=6)
        basemap(ax, topo, ext, st, mo, iso=False)
        L = rec.tongue_length_km.get(s, np.nan)
        ax.set_title(f"8-day period from {s:%d %b %Y}: tongue {L:.0f} km" + ("  (REACH4)" if s.year == 2026 else ""),
                     loc="left")
    fig.colorbar(m, ax=axs, shrink=0.6, extend="both", label=LIN_LABEL)
    leg = [Line2D([], [], color="k", lw=2, label="detected tongue (plume patch passing the shape rules)"),
           Line2D([], [], color="0.25", lw=0.8, ls="--", label="mid-shelf band searched (20–100 m)")]
    fig.legend(handles=leg, loc="lower center", ncol=2, fontsize=13, frameon=False, bbox_to_anchor=(0.45, -0.03))
    fig.savefig(OUT / "tongue_examples.png", dpi=100, bbox_inches="tight")
    plt.close(fig)


def tongue_stats():
    rec = pd.read_csv(PROD / "chl" / "plume_tongue_record.csv", parse_dates=["period_start"]).set_index("period_start")
    fig, axs = plt.subplots(1, 2, figsize=(17, 5.4), constrained_layout=True, gridspec_kw=dict(width_ratios=[1, 1.6]))
    b = rec[(rec.index.year <= 2024)]
    occ = b.groupby(b.index.month).tongue.mean()
    ax = axs[0]
    ax.bar(occ.index, occ.values, color="#2e86c1")
    ax.set_xticks(range(1, 13), list("JFMAMJJASOND"))
    ax.set_ylabel("share of usable 8-day periods\nwith a tongue (2002–2024)")
    ax.set_title("Tongue season: winter to early spring")
    ax.grid(alpha=0.3, axis="y")
    ax = axs[1]
    yr = rec.groupby(rec.index.year).agg(n=("tongue", "sum"), long=("tongue_long", "sum"))
    ax.bar(yr.index, yr.n, color=["#c0392b" if y >= 2025 else "#7fb3d5" for y in yr.index],
           label="periods with a tongue")
    ax.bar(yr.index, yr.long, color="#1b4f72", width=0.5, label="of which ≥ 250 km (Gilbes size)")
    ax.set_ylabel("8-day periods per year")
    ax.set_title("Tongues per year (red: the REACH years)")
    ax.legend(loc="upper left")
    ax.grid(alpha=0.3, axis="y")
    fig.savefig(OUT / "tongue_stats.png", dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------- drivers
def drivers():
    sp = pd.read_csv(PROD / "chl" / "plume_spring_index.csv").rename(columns={"period_start": "year"})
    tg = pd.read_csv(PROD / "chl" / "plume_tongue_spring_index.csv").rename(columns={"period_start": "year"})
    panels = [(sp, "Q_Suwannee", "WFS_plume_frac", "Suwannee discharge (m³/s)", "WFS plume share"),
              (tg, "Q_Suwannee", "inner_frac", "Suwannee discharge (m³/s)", "inner-shelf (10–20 m) plume share"),
              (tg, "Q_Apalachicola", "tongue_share", "Apalachicola discharge (m³/s)", "share of periods with a tongue"),
              (tg, "wfs_along", "tongue_share", "along-shelf wind (m/s, + toward SSE)", "share of periods with a tongue")]
    fig, axs = plt.subplots(1, 4, figsize=(21, 5.6), constrained_layout=True)
    for ax, (d, x, y, xl, yl) in zip(axs, panels):
        rr = d[x].corr(d[y], method="spearman")
        ax.scatter(d[x], d[y], s=45, color="#566573", zorder=3)
        for _, v in d.iterrows():
            hot = v.year >= 2025
            ax.annotate(f"{int(v.year) % 100:02d}", (v[x], v[y]), xytext=(4, 3), textcoords="offset points",
                        fontsize=13 if hot else 10, color="#c0392b" if hot else "0.35",
                        fontweight="bold" if hot else "normal")
        ax.set_xlabel(f"Feb–May mean {xl}")
        ax.set_ylabel(f"Feb–May {yl}")
        ax.set_title(f"Spearman r = {rr:.2f} (n = {d[[x, y]].dropna().shape[0]} years)")
        ax.grid(alpha=0.3)
    fig.suptitle("Spring (Feb–May) plume and tongue vs rivers and wind, one point per year (labels: year; "
                 "red: 2025–2026)", fontsize=15)
    fig.savefig(OUT / "drivers_spring.png", dpi=105)
    plt.close(fig)

    lc = pd.read_csv(PROD / "chl" / "plume_record_lagcorr.csv")
    lc = lc[lc.season == "all"]
    drv = [("Qanom_Suwannee", "Suwannee"), ("Qanom_Apalachicola", "Apalachicola"),
           ("Qanom_Alabama", "Alabama (Mobile)"), ("Qanom_Mississippi", "Mississippi"),
           ("wfs_along", "WFS along-shelf wind"), ("wfs_speed", "WFS wind speed")]
    tgt = [("WFS_plume_frac", "West Florida Shelf", "#c0392b"), ("NW shelf_plume_frac", "NW shelf", "#2471a3"),
           ("offshore_plume_frac", "offshore", "#7f8c8d")]
    fig, ax = plt.subplots(figsize=(13, 6), constrained_layout=True)
    w = 0.27
    for k, (t, lab, c) in enumerate(tgt):
        vals, lags = [], []
        for d, _ in drv:
            s = lc[(lc.target == t) & (lc.driver == d) & (lc.lag_days >= 0)]
            i = s.spearman_r.abs().idxmax() if len(s) else None
            vals.append(s.spearman_r[i] if i is not None else np.nan)
            lags.append(s.lag_days[i] if i is not None else np.nan)
        x = np.arange(len(drv)) + (k - 1) * w
        ax.bar(x, vals, width=w, color=c, label=lab)
        for xi, v, L in zip(x, vals, lags):
            if np.isfinite(v):
                ax.text(xi, v + (0.01 if v >= 0 else -0.01), f"{L:.0f} d", ha="center",
                        va="bottom" if v >= 0 else "top", fontsize=10)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(range(len(drv)), [d[1] for d in drv])
    ax.set_ylabel("Spearman r, seasonal cycle removed\n(best lag, driver leading)")
    ax.set_title("What moves the plume from one 8-day period to the next, 2002–2026 (label: lag in days)")
    ax.legend(title="plume share in", loc="upper right")
    ax.grid(alpha=0.3, axis="y")
    fig.savefig(OUT / "drivers_lagcorr.png", dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------- optics
def optics():
    o = pd.read_csv(PROD / "chl" / "plume_optics_summary.csv")
    regions = o.region.unique()
    seasons = ["DJF", "MAM", "JJA", "SON"]
    names = {"DJF": "winter", "MAM": "spring", "JJA": "summer", "SON": "autumn"}
    cols = ["#2e86c1", "#28b463", "#f39c12", "#a04000"]
    fig, axs = plt.subplots(1, 2, figsize=(18, 6), constrained_layout=True)
    w = 0.2
    for k, (sea, c) in enumerate(zip(seasons, cols)):
        s = o[o.season == sea].set_index("region").reindex(regions)
        x = np.arange(len(regions)) + (k - 1.5) * w
        axs[0].bar(x, s.R_median, width=w, color=c, label=names[sea])
        axs[0].errorbar(x, s.R_median, yerr=[s.R_median - s.R_q25, s.R_q75 - s.R_median], fmt="none",
                        ecolor="0.3", lw=1)
        axs[1].bar(x, s.rrs667_ratio, width=w, color=c, label=names[sea])
    axs[0].axhspan(0.5, 2.0, color="#d5f5e3", zorder=0, label="phytoplankton-like (R ≈ 1)")
    axs[0].axhline(0, color="k", lw=0.8)
    axs[0].set_ylabel("fluorescence ratio R\n(observed / expected nFLH rise)")
    axs[0].set_title("Is a chl high backed by fluorescence?\n(R near 1: phytoplankton; near 0 or below: CDOM or sediment)")
    axs[1].axhline(1, color="k", lw=0.8)
    axs[1].axhline(1.2, color="#a04000", lw=1, ls="--", label="sediment flag (1.2×)")
    axs[1].set_ylabel("red reflectance Rrs(667)\n/ its mission mean")
    axs[1].set_title("Is it turbid?\n(red reflectance well above normal: suspended sediment)")
    for ax in axs:
        short = {r: ("tongue\n(when present)" if r.startswith("tongue") else r.replace(" (", "\n(")) for r in regions}
        ax.set_xticks(range(len(regions)), [short[r] for r in regions])
        ax.grid(alpha=0.3, axis="y")
        ax.legend(fontsize=11, ncol=2)
    fig.savefig(OUT / "optics.png", dpi=110)
    plt.close(fig)


# ---------------------------------------------------------------- eddies at stations
def eddy_occupancy(cfg):
    d = pd.read_csv(PROD / "eddies" / "site_eddy_daily.csv", parse_dates=["date"])
    d = d[d.kind == "station"]
    unc = set(cfg["eddies"]["unconfirmed_tracks"])
    ok = d.in_robust.fillna(False).astype(bool) & ~d.in_track.isin(unc) & (d.depth_m >= 100)
    occ = pd.DataFrame({"A": (ok & (d.inside_e == "Anticyclonic")).groupby(d.site).mean() * 100,
                        "C": (ok & (d.inside_e == "Cyclonic")).groupby(d.site).mean() * 100,
                        "depth": d.groupby("site").depth_m.first()}).sort_values("depth")
    fig, ax = plt.subplots(figsize=(15, 5.8), constrained_layout=True)
    x = np.arange(len(occ))
    ax.bar(x, occ.A, color=COL["Anticyclonic"], label="inside an anticyclone (warm core)")
    ax.bar(x, occ.C, bottom=occ.A, color=COL["Cyclonic"], label="inside a cyclone (cold core)")
    ax.set_xticks(x, [f"{s}\n{dp:.0f} m" for s, dp in zip(occ.index, occ.depth)], fontsize=10)
    ax.set_ylabel("% of days, Jan 2025 – Dec 2026")
    ax.set_title("How often each station sat inside a robust, confirmed eddy (stations shallow to deep; "
                 "shelf detections excluded)")
    ax.legend(loc="upper left")
    ax.grid(alpha=0.3, axis="y")
    fig.savefig(OUT / "eddy_occupancy.png", dpi=110)
    plt.close(fig)


def main():
    cfg = load_cfg()
    OUT.mkdir(parents=True, exist_ok=True)
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    study_area(cfg, topo, st, mo)
    cruise_rows(cfg, topo, st, mo, ["REACH2", "REACH3", "REACH4"], "cruises_2025_2026a.png")
    cruise_rows(cfg, topo, st, mo, ["REACH5", "REACH6", "REACH7"], "cruises_2025_2026b.png")
    seasonal_cycle(cfg, topo, st, mo)
    wfs_vs_nw(cfg, topo, st, mo)
    tongue_examples(cfg, topo, st, mo)
    tongue_stats()
    drivers()
    optics()
    eddy_occupancy(cfg)
    print("figures in", OUT)


if __name__ == "__main__":
    main()
