"""Check the eddies that py-eddy-tracker puts over the shelf / upper slope during cruises.

Run in the `pet` conda environment, after eddy_sites.py:
    conda run -n pet python scripts/shelf_check.py [CL398 CL511 ...]

Default targets: every robust tracked eddy (config eddies.robust_*) whose effective
contour covers a site shallower than MAX_SITE_DEPTH during a cruise
(from data/products/eddies/site_eddy_daily.csv).

DUACS is a smoothed (~100-150 km, ~2 week) map built from a few nadir tracks and is
least reliable near the coast. Each target is tested against independent data:

  err    DUACS formal mapping error (err_sla) inside the contour vs the PET amplitude.
  SWOT   KaRIn passes within the cruise window +/- SWOT_PAD days. For each pass that
         crosses the eddy: median SSHA inside the effective contour minus the median in
         a ring R..2R from the centre (outside the contour), with R = effective radius.
         The same difference from DUACS SLA on the same pixels and day, and the
         pixel correlation SWOT vs DUACS within 2R. A real cyclone gives a negative
         inside-minus-ring difference, an anticyclone a positive one.
  SST    window-median night SST (MODIS SST4 + VIIRS - 0.20 C), as an anomaly from the
  chl    median of all box pixels at the same depth (removes the cross-shelf gradient),
         inside minus ring. Expected: cyclone colder / higher chl, anticyclone warmer /
         lower chl. On a shelf the surface signal can be weak or absent even for a real
         eddy, so these are supporting evidence only.

Writes figures/shelf_check/<track>.png and data/products/eddies/shelf_check.csv.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.path import Path
from py_eddy_tracker.observations.observation import EddiesObservations

from common import ROOT, RAW, fetch_box, load_cfg, load_duacs, load_sites, swot_passes, swot_ssha

TRK = ROOT / "data" / "products" / "eddies" / "tracks"
PROD = ROOT / "data" / "products" / "eddies"
FIG = ROOT / "figures" / "shelf_check"
EPOCH = pd.Timestamp("1950-01-01")
MAX_SITE_DEPTH = 300          # m
SWOT_PAD = 3                  # days either side of the cruise window
MIN_PIX = 100                 # SWOT pixels needed inside and in the ring
SST_BIAS_VIIRS, CHL_BIAS_VIIRS = 0.20, 0.015
DEPTH_BINS = [0, 20, 30, 40, 50, 75, 100, 150, 200, 300, 500, 1000, 2000, 5000]


def wrap(lon):
    return (np.asarray(lon) + 180.0) % 360.0 - 180.0


def km(lon1, lat1, lon2, lat2):
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dl = np.deg2rad(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def targets(cfg):
    d = pd.read_csv(PROD / "site_eddy_daily.csv", parse_dates=["date"])
    rows = []
    for c, (t0, t1) in cfg["cruises"].items():
        w = d[(d.date >= t0) & (d.date <= t1) & d.in_robust & (d.depth_m < MAX_SITE_DEPTH)
              & d.in_track.str.contains("L", na=False)]
        for tr, g in w.groupby("in_track"):
            rows.append((tr, c, t0, t1, ",".join(sorted(set(g.site)))))
    return rows


def track_obs(tid):
    """All observations of a long track, as a list of dicts sorted by date."""
    pol = "Anticyclonic" if tid[0] == "A" else "Cyclonic"
    o = EddiesObservations.load_file(str(TRK / f"{pol}.nc"))
    idx = np.where(o.track == int(tid[2:]))[0]
    out = []
    for k in idx:
        out.append(dict(date=EPOCH + pd.Timedelta(days=int(o.time[k])),
                        lon=float(wrap(o.lon[k])), lat=float(o.lat[k]),
                        amp_cm=100 * float(o.amplitude[k]), R_km=float(o.radius_e[k]) / 1e3,
                        cont=np.c_[wrap(o.contour_lon_e[k]), o.contour_lat_e[k]]))
    return sorted(out, key=lambda r: r["date"])


def nearest_obs(obs, t):
    return min(obs, key=lambda r: abs(r["date"] - t))


def inside_ring(ob, lon, lat):
    """Boolean masks (inside effective contour, ring R..2R outside the contour)."""
    ins = Path(ob["cont"]).contains_points(np.c_[lon.ravel(), lat.ravel()]).reshape(lon.shape)
    r = km(ob["lon"], ob["lat"], lon, lat)
    ring = (~ins) & (r >= ob["R_km"]) & (r <= 2 * ob["R_km"])
    return ins, ring


def merged_median(parts):
    parts = [p.assign_coords(time=p.time.dt.floor("D")) for p in parts if p is not None]
    if not parts:
        return None
    return xr.concat(parts, dim="sensor", join="outer").mean("sensor", skipna=True).median("time", skipna=True)


def depth_anomaly(field, depth):
    """field minus the median of all box pixels in the same depth bin."""
    v, z = field.values, depth
    out = np.full_like(v, np.nan)
    b = np.digitize(z, DEPTH_BINS)
    for k in np.unique(b):
        m = (b == k) & np.isfinite(v)
        if m.sum() > 50:
            out[m] = v[m] - np.median(v[m])
    return xr.DataArray(out, coords=field.coords, dims=field.dims)


def check(tid, cruise, t0, t1, sites, cfg, topo, st, mo):
    obs = track_obs(tid)
    win = [r for r in obs if pd.Timestamp(t0) <= r["date"] <= pd.Timestamp(t1)]
    mid = win[len(win) // 2]
    cyc = tid[0] == "C"
    sign = -1 if cyc else 1
    res = dict(track=tid, cruise=cruise, sites=sites, polarity="cyclone" if cyc else "anticyclone",
               track_start=obs[0]["date"].date(), track_end=obs[-1]["date"].date(),
               track_days=len(obs), amp_cm_window=round(np.mean([r["amp_cm"] for r in win]), 1),
               R_km_window=round(np.mean([r["R_km"] for r in win]), 0))

    # DUACS mapping error inside the contour
    du = load_duacs(pd.Timestamp(t0) - pd.Timedelta(days=SWOT_PAD), pd.Timestamp(t1) + pd.Timedelta(days=SWOT_PAD))
    LON, LAT = np.meshgrid(du.longitude.values, du.latitude.values)
    errs = []
    for r in win:
        ins, _ = inside_ring(r, LON, LAT)
        errs.append(float(du.err_sla.sel(time=r["date"]).values[ins].mean()) if ins.any() else np.nan)
    res["duacs_err_cm"] = round(100 * np.nanmean(errs), 1)

    # SWOT passes
    sw_rows, sw_plot = [], []
    for t, f in swot_passes(pd.Timestamp(t0) - pd.Timedelta(days=SWOT_PAD), pd.Timestamp(t1) + pd.Timedelta(days=SWOT_PAD)):
        with xr.open_dataset(f, decode_times=False) as p:
            h = swot_ssha(p).values
            lon, lat = wrap(p.longitude.values), p.latitude.values
        ok = np.isfinite(h) & np.isfinite(lon) & np.isfinite(lat)
        ob = nearest_obs(obs, t.floor("D"))
        near = ok & (km(ob["lon"], ob["lat"], lon, lat) <= 2.5 * ob["R_km"])
        if near.sum() == 0:
            continue
        sw_plot.append((t, lon[near], lat[near], h[near]))
        ins, ring = inside_ring(ob, lon, lat)
        ins, ring = ins & ok, ring & ok
        if ins.sum() < MIN_PIX or ring.sum() < MIN_PIX:
            continue
        day = min(max(t.floor("D"), du.time.values[0]), du.time.values[-1])
        sla = du.sla.sel(time=day, method="nearest")
        pts = ins | ring
        d_sla = sla.interp(latitude=xr.DataArray(lat[pts]), longitude=xr.DataArray(lon[pts])).values
        dmap = np.full(h.shape, np.nan)
        dmap[pts] = d_sla
        both = pts & np.isfinite(dmap)
        sw_rows.append(dict(
            time=t, n_in=int(ins.sum()), n_ring=int(ring.sum()),
            swot_cm=100 * (np.median(h[ins]) - np.median(h[ring])),
            duacs_cm=100 * (np.nanmedian(dmap[ins]) - np.nanmedian(dmap[ring])),
            r=np.corrcoef(h[both], dmap[both])[0, 1] if both.sum() > 10 else np.nan))
    res["swot_passes_crossing"] = len(sw_rows)
    if sw_rows:
        s = pd.DataFrame(sw_rows)
        res["swot_in_minus_ring_cm"] = ";".join(f"{v:+.1f}" for v in s.swot_cm)
        res["duacs_same_pixels_cm"] = ";".join(f"{v:+.1f}" for v in s.duacs_cm)
        res["swot_duacs_corr"] = ";".join(f"{v:.2f}" for v in s.r)
        res["swot_sign_agrees"] = int((np.sign(s.swot_cm) == sign).sum())
        print(s.round(2).to_string(index=False))

    # SST and chl, depth-adjusted anomalies
    sst = merged_median([fetch_box("sst_modis", t0, t1, cfg=cfg),
                         (lambda a: None if a is None else a - SST_BIAS_VIIRS)(fetch_box("sst_viirs", t0, t1, cfg=cfg))])
    chl_parts = []
    for key, bias in (("chl_modis", 0.0), ("chl_viirs_snpp", CHL_BIAS_VIIRS)):
        a = fetch_box(key, t0, t1, cfg=cfg)
        if a is not None:
            chl_parts.append(np.log10(a.where(a > 0)) - bias)
    lchl = merged_median(chl_parts)
    z = -topo.altitude.interp(latitude=sst.latitude, longitude=sst.longitude, method="nearest").values
    z = np.where(z > 0, z, np.nan)
    sLON, sLAT = np.meshgrid(sst.longitude.values, sst.latitude.values)
    ins, ring = inside_ring(mid, sLON, sLAT)
    fields = {}
    for name, fld, unit, fac in (("sst", sst, "C", 1), ("chl", lchl, "log10", 1)):
        an = depth_anomaly(fld, z)
        fields[name] = an
        a = an.values
        fi, fr = np.isfinite(a) & ins, np.isfinite(a) & ring
        res[f"{name}_cover_in"] = round(fi.sum() / max(ins.sum(), 1), 2)
        res[f"{name}_in_minus_ring"] = round(float(np.median(a[fi]) - np.median(a[fr])), 3) if fi.sum() > 50 and fr.sum() > 50 else np.nan

    # Figure
    pad = 1.2
    xs = np.r_[mid["cont"][:, 0], st.Longitude]
    ys = np.r_[mid["cont"][:, 1], st.Latitude]
    ext = (mid["lon"] - 2.2 * mid["R_km"] / 100 - 0.3, mid["lon"] + 2.2 * mid["R_km"] / 100 + 0.3,
           mid["lat"] - 2.2 * mid["R_km"] / 111 - 0.2, mid["lat"] + 2.2 * mid["R_km"] / 111 + 0.2)
    fig, axs = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    fig.suptitle(f"{tid} ({res['polarity']}) during {cruise} {t0} to {t1}; sites inside: {sites}\n"
                 f"PET amplitude {res['amp_cm_window']} cm, radius {res['R_km_window']:.0f} km; "
                 f"DUACS mapping error inside {res['duacs_err_cm']} cm", fontsize=10)

    def deco(ax):
        lon, lat, zz = topo.longitude, topo.latitude, topo.altitude
        ax.contourf(lon, lat, zz, levels=[0, 1e4], colors=["0.8"], zorder=3)
        ax.contour(lon, lat, zz, levels=[0], colors="k", linewidths=0.6, zorder=4)
        cs = ax.contour(lon, lat, zz, levels=[-1000, -200, -50], colors="0.35",
                        linewidths=0.5, linestyles=["-", "--", ":"], zorder=4)
        ax.clabel(cs, fmt=lambda v: f"{-v:.0f} m", fontsize=6)
        for r in win:
            ax.plot(*r["cont"].T, color="k", lw=0.5, alpha=0.4, zorder=5)
        ax.plot(*mid["cont"].T, color="k", lw=1.8, zorder=6)
        th = np.linspace(0, 2 * np.pi, 200)
        ax.plot(mid["lon"] + 2 * mid["R_km"] / (111 * np.cos(np.deg2rad(mid["lat"]))) * np.cos(th),
                mid["lat"] + 2 * mid["R_km"] / 111 * np.sin(th), "k:", lw=0.8, zorder=6)
        ax.plot(st.Longitude, st.Latitude, "o", ms=3, mfc="w", mec="k", mew=0.6, zorder=7)
        ax.plot(mo.Longitude, mo.Latitude, "*", ms=9, mfc="m", mec="k", mew=0.5, zorder=8)
        for _, s in pd.concat([st, mo]).iterrows():
            if ext[0] < s.Longitude < ext[1] and ext[2] < s.Latitude < ext[3]:
                ax.annotate(s.Name, (s.Longitude, s.Latitude), xytext=(3, 3),
                            textcoords="offset points", fontsize=6, zorder=9)
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        ax.set_aspect(1 / np.cos(np.deg2rad(mid["lat"])))
        ax.tick_params(labelsize=7)

    ax = axs[0, 0]
    sl = du.sla.sel(time=slice(t0, t1)).mean("time")
    m = ax.pcolormesh(sl.longitude, sl.latitude, 100 * sl, cmap="RdBu_r", vmin=-15, vmax=15, shading="auto")
    fig.colorbar(m, ax=ax, shrink=0.8, label="DUACS SLA (cm)")
    ax.contour(sl.longitude, sl.latitude, 100 * sl, levels=np.arange(-30, 31, 2), colors="0.3", linewidths=0.3)
    deco(ax)
    ax.set_title("A  DUACS SLA, window mean; PET effective contour each day (thin), mid-cruise (bold), 2R ring (dotted)", fontsize=7)

    ax = axs[0, 1]
    ax.set_facecolor("0.95")
    for t, lo, la, h in sw_plot:
        ob = nearest_obs(obs, t.floor("D"))
        ins_p, ring_p = inside_ring(ob, lo, la)
        ref = np.median(h[ring_p]) if ring_p.sum() >= MIN_PIX else np.median(h)
        sc = ax.scatter(lo, la, c=100 * (h - ref), s=2, cmap="RdBu_r", vmin=-15, vmax=15, linewidths=0, zorder=2)
        ax.annotate(f"{t:%m-%d}", (np.median(lo), np.median(la)), fontsize=7, color="g", zorder=9)
    if sw_plot:
        fig.colorbar(sc, ax=ax, shrink=0.8, label="SWOT SSHA minus ring median (cm)")
    deco(ax)
    ax.set_title(f"B  SWOT KaRIn passes {t0} - {t1} ±{SWOT_PAD} d (pass date in green)", fontsize=7)

    ax = axs[1, 0]
    m = ax.pcolormesh(fields["sst"].longitude, fields["sst"].latitude, fields["sst"], cmap="RdBu_r",
                      vmin=-1, vmax=1, shading="auto")
    fig.colorbar(m, ax=ax, shrink=0.8, label="SST anomaly from same-depth median (°C)")
    deco(ax)
    ax.set_title("C  Night SST window median, minus median of all box pixels at the same depth", fontsize=7)

    ax = axs[1, 1]
    m = ax.pcolormesh(fields["chl"].longitude, fields["chl"].latitude, fields["chl"], cmap="PuOr_r",
                      vmin=-0.4, vmax=0.4, shading="auto")
    fig.colorbar(m, ax=ax, shrink=0.8, label="log10 chl anomaly from same-depth median")
    deco(ax)
    ax.set_title("D  Chlorophyll-a window median, minus median at the same depth", fontsize=7)

    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{tid}_{cruise}.png", dpi=140)
    plt.close(fig)
    return res


def main():
    cfg = load_cfg()
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    tg = targets(cfg)
    if sys.argv[1:]:
        tg = [t for t in tg if t[0] in sys.argv[1:]]
    rows = []
    for tid, c, t0, t1, sites in tg:
        print(f"== {tid} {c} {sites}")
        rows.append(check(tid, c, t0, t1, sites, cfg, topo, st, mo))
    df = pd.DataFrame(rows)
    df.to_csv(PROD / "shelf_check.csv", index=False)
    pd.set_option("display.width", 250)
    print(df.T.to_string())


if __name__ == "__main__":
    main()
