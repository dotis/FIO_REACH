"""Shared helpers: config, ERDDAP box downloads, sampling sites, SWOT and DUACS readers."""
import pathlib
import urllib.request

import numpy as np
import pandas as pd
import xarray as xr
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]      # .../FIO_REACH/eddies
REPO = ROOT.parent                                       # .../FIO_REACH
RAW = ROOT / "data" / "raw"
EPS = 0.001   # nudge box bounds inward; box edges sit exactly on 1/96 deg cell edges


def load_cfg():
    return yaml.safe_load((ROOT / "config.yaml").read_text())


def _q(s):
    return s.replace("[", "%5B").replace("]", "%5D")


def fetch_box(key, start, end, stride=1, cfg=None):
    """Daily ERDDAP grid for config dataset `key` over the study box, start..end inclusive.

    One request per call, cached in data/raw/box/<id>_<var>_<start>_<end>_s<stride>.nc.
    Keep windows short (weeks); use coverage_check.py's chunked download for years.
    Returns a DataArray, or None if the server has no time steps in the window.
    """
    cfg = cfg or load_cfg()
    ds, r = cfg["erddap"]["datasets"][key], cfg["region"]
    t0, t1 = pd.Timestamp(start), pd.Timestamp(end)
    out = RAW / "box" / f"{ds['id']}_{ds['var']}_{t0:%Y%m%d}_{t1:%Y%m%d}_s{stride}.nc"
    if not out.exists():
        out.parent.mkdir(parents=True, exist_ok=True)
        sel = (f"{ds['var']}[({t0:%Y-%m-%d}T00:00:00Z):1:({t1:%Y-%m-%d}T00:00:00Z)]"  # ERDDAP snaps to the NEAREST step: end on the last day itself
               f"[({r['lat_max'] - EPS}):{stride}:({r['lat_min'] + EPS})]"
               f"[({r['lon_min'] + EPS}):{stride}:({r['lon_max'] - EPS})]")
        url = f"{cfg['erddap']['base_url']}/griddap/{ds['id']}.nc?{_q(sel)}"
        tmp = out.with_suffix(".part")
        try:
            urllib.request.urlretrieve(url, tmp)
        except urllib.error.HTTPError as e:
            if e.code == 404:          # ERDDAP: no data in the requested window
                return None
            raise
        tmp.rename(out)
    return xr.open_dataset(out)[ds["var"]].load()


def load_sites():
    """REACH stations and moorings from the repo spreadsheets."""
    st = pd.read_excel(REPO / "REACH_station_locations_vDB.xlsx")
    mo = pd.read_excel(REPO / "REACH_buoy_locations_vDB.xlsx")
    st["kind"], mo["kind"] = "station", "mooring"
    sub = load_cfg().get("moorings", {}).get("subsurface", [])
    mo["mooring_type"] = ["subsurface" if n in sub else "surface" for n in mo.Name]
    return st, mo


def load_duacs(start, end):
    """DUACS daily fields (download domain) for start..end, from get_altimetry.py output."""
    ds = xr.open_dataset(RAW / "altimetry" / "duacs_daily_merged.nc")
    return ds.sel(time=slice(pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta("23h59m")))


def swot_passes(start, end):
    """SWOT subset files whose pass starts within start..end (time from the file name).

    PO.DAAC can hold more than one version of a pass (product counter _01, _02, ...,
    after reprocessing). Only the highest counter is returned for each cycle/pass.
    """
    t0, t1 = pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta(days=1)
    best = {}
    for f in sorted((RAW / "swot").glob("*_subset.nc")):
        parts = f.name.split("_")      # SWOT_L2_LR_SSH_Basic_<cyc>_<pass>_<t0>_<t1>_<crid>_<ctr>_swot_subset.nc
        key, ctr, t = (parts[5], parts[6]), parts[10], pd.Timestamp(parts[7])
        if t0 <= t < t1 and (key not in best or ctr > best[key][0]):
            best[key] = (ctr, t, f)
    return sorted((t, f) for _, t, f in best.values())


def swot_ssha(ds, min_coast_km=10.0):
    """Usable SWOT KaRIn L2 SSHA (m): ssha_karin_2 + height_cor_xover.

    ssha_karin_2 alone carries cross-swath tilts of order 1 m. height_cor_xover is the
    crossover calibration correction that removes them. Pixels are kept only where both
    quality flags are 0 and the pixel is at least min_coast_km from the coast.
    """
    ok = (ds.ssha_karin_2_qual == 0) & (ds.height_cor_xover_qual == 0)
    if "distance_to_coast" in ds:
        ok = ok & (ds.distance_to_coast >= 1e3 * min_coast_km)
    return (ds.ssha_karin_2 + ds.height_cor_xover).where(ok)


def okubo_weiss(u, v, lat, lon):
    """Okubo-Weiss W = sn^2 + ss^2 - w^2 (s^-2) on a regular lat/lon grid (u, v in m/s)."""
    R = 6371e3
    dy = np.deg2rad(np.gradient(lat)) * R
    dx = np.deg2rad(np.gradient(lon))[None, :] * R * np.cos(np.deg2rad(lat))[:, None]
    du_dy, du_dx = np.gradient(u, axis=0) / dy[:, None], np.gradient(u, axis=1) / dx
    dv_dy, dv_dx = np.gradient(v, axis=0) / dy[:, None], np.gradient(v, axis=1) / dx
    sn, ss, w = du_dx - dv_dy, dv_dx + du_dy, dv_dx - du_dy
    return sn**2 + ss**2 - w**2


MOORING_COLOR = {"surface": "#8e44ad", "subsurface": "#ffb000"}   # purple, amber


def plot_moorings(ax, mo, ms=9, zorder=8):
    """Moorings as stars: purple = surface, amber = subsurface. Returns legend handles."""
    from matplotlib.lines import Line2D
    for typ, col in MOORING_COLOR.items():
        m = mo[mo.mooring_type == typ]
        ax.plot(m.Longitude, m.Latitude, "*", ms=ms, mfc=col, mec="k", mew=0.5, zorder=zorder)
    return [Line2D([], [], marker="*", ls="", ms=10, mfc=col, mec="k", mew=0.5, label=f"{typ} mooring")
            for typ, col in MOORING_COLOR.items()]


# ---- linear chl anomaly for display (PI, 2026-12-22: "all anoms should be in linear scale").
# Analyses and the plume mask stay in log10 (plume = composite >= 1.6x the mission mean).
LIN_MAX = 0.5                                  # colour range, mg m-3 (saturates on the inner shelf)
LIN_LABEL = "chl − mission mean (mg m$^{-3}$)"


def lin_anom(log_chl, log_ref):
    """Linear chl anomaly in mg m-3 from log10 composite and log10 reference (geometric means)."""
    return 10 ** log_chl - 10 ** log_ref


def anom_cbar(fig, m, ax, **kw):
    """Colour bar for a linear chl anomaly panel."""
    return fig.colorbar(m, ax=ax, extend="both", label=LIN_LABEL, **kw)


# ---- major hurricanes (get_hurricanes.py): Category 3+ inside the study region
HURR_C = "#6c3483"


def load_hurricanes():
    f = ROOT / "data" / "products" / "hurricanes.csv"
    if not f.exists():
        return pd.DataFrame(columns=["name", "year", "closest_time", "peak_cat_in_region"])
    return pd.read_csv(f, parse_dates=["closest_time"])


def mark_hurricanes(ax, t0=None, t1=None, label=True, fontsize=9, hur=None, merge_days=60):
    """Dashed purple line at each major hurricane's closest approach to the stations. Storms
    within merge_days of each other share one label (e.g. "Helene, Milton 2024")."""
    hur = load_hurricanes() if hur is None else hur
    hur = hur[[(t0 is None or t >= pd.Timestamp(t0)) and (t1 is None or t <= pd.Timestamp(t1))
               for t in hur.closest_time]].sort_values("closest_time")
    groups = []
    for _, h in hur.iterrows():
        ax.axvline(h.closest_time, color=HURR_C, lw=1.1, ls="--", alpha=0.8, zorder=1)
        if groups and (h.closest_time - groups[-1][-1].closest_time).days <= merge_days:
            groups[-1].append(h)
        else:
            groups.append([h])
    if label:
        for g in groups:
            txt = ", ".join(h["name"] for h in g) + f" {g[0].year}"
            ax.text(g[-1].closest_time, 1.01, txt, transform=ax.get_xaxis_transform(), rotation=60,
                    va="bottom", ha="left", fontsize=fontsize, color=HURR_C, rotation_mode="anchor")
