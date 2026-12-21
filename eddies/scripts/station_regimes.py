"""Station-by-cruise regime table: one row per REACH site (stations and moorings) per cruise.

    python scripts/station_regimes.py

Everything is evaluated over the cruise window (config `cruises`), because the sampling date of
each station is not yet in the repo. The `sampled` column is left blank for the PI to fill.

Columns
  Eddy (site_eddy_daily.csv, DUACS + py-eddy-tracker):
    frac_days_anticyclone / frac_days_cyclone  share of cruise days inside a robust eddy (effective contour)
    eddy_tracks                                 tracks the site was inside during the cruise
    min_edge_km_anticyclone / _cyclone          closest approach to the nearest eddy edge (negative = inside)
  Loop Current water (DUACS ADT):
    adt_rel_m   mean ADT at the site minus the same day's median ADT over the deep Gulf (> 200 m,
                22-31 N, 92-81 W); lc_water = adt_rel_m >= regimes.lc_adt_rel_m. Approximate: Loop
                Current and Loop Current eddy water stand about 0.2-0.5 m above the Gulf interior.
  Plume (chl_cruise.py cruise composite, 1 km; 3 x 3 pixel median):
    log10_chl, chl_mg_m3, anom_log10, n_valid_days, in_plume (anom >= plume.anom_threshold)
    low_coverage  fewer than regimes.min_valid_days clear days at the site in the cruise window
    tongue      the site is inside the Gilbes tongue found on the cruise composite (plume_tongue.py rules)
    plume_days_before  days the site had been in the 8-day plume before the cruise (consecutive
                8-day periods with anomaly >= threshold; cloudy periods do not break the run)
  Optics (chl_optics_record.py, 1/48 deg, 8-day periods overlapping the cruise):
    R           fluorescence support (plume_optics.py definition; 1 phytoplankton-like, 0 none)
    rrs667_ratio  Rrs_667 / its mission mean
    R is computed when the 8-day chl anomaly at 1/48 deg is >= regimes.r_min_rise (it can be below
    the plume threshold where the 1 km composite crosses it).
    optics_class  in plume only: phytoplankton (R >= regimes.r_phyto), else sediment/turbid
                (rrs667_ratio >= regimes.rrs667_sediment) or CDOM/other
  SST (moda_sst4 night SST4, cruise mean, 3 x 3 median): sst_c
  regime      label, e.g. "anticyclone", "cyclone + plume (phytoplankton)", "eddy edge",
              "ambient shelf" (< 200 m) or "ambient slope"

Writes
  data/products/station_regimes.csv
  figures/station_regimes.png     cruise x site matrix of the regime labels
  docs/station_regimes.md         the label matrix and the rules (documentation)
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

from common import ROOT, RAW, fetch_box, load_cfg, load_duacs
from plume_optics import SEASON
from plume_tongue import bands, find_tongue

PROD = ROOT / "data" / "products"


def px(da_or_arr, lat, lon, la, lo, h=1):
    """Median of the (2h+1)^2 pixels around (la, lo)."""
    i, j = np.abs(lat - la).argmin(), np.abs(lon - lo).argmin()
    a = np.asarray(da_or_arr)[max(i - h, 0):i + h + 1, max(j - h, 0):j + h + 1]
    return float(np.nanmedian(a)) if np.isfinite(a).any() else np.nan


def main():
    cfg = load_cfg()
    p, rg = cfg["plume"], cfg["regimes"]
    keep = sorted(p["straylight_keep"])
    suf = {(0, 1, 2): "_all", (0, 1): "_no2", (0,): "_clean"}[tuple(keep)]
    eddy = pd.read_csv(PROD / "eddies" / "site_eddy_daily.csv", parse_dates=["date"])
    sites = eddy.drop_duplicates("site")[["site", "kind", "lon", "lat", "depth_m"]].reset_index(drop=True)
    comp = xr.open_dataset(PROD / "chl" / "cruise_composites.nc")
    clat, clon = comp.latitude.values, comp.longitude.values
    mid, _, zc = bands(comp.latitude, comp.longitude, cfg)
    edge = mid & ndimage.binary_dilation(zc > -cfg["plume"]["tongue"]["depth_m"][0], iterations=2)
    site8 = pd.read_csv(PROD / "chl" / "site_chl_anom_8day.csv", parse_dates=["period_start"])
    site8 = site8.pivot_table(index="period_start", columns="site", values="anom_log10")

    # optics: 8-day chl, nFLH, Rrs_667 at 1/48 deg and their mission references
    ofiles = sorted((PROD / "chl" / "optics_record").glob("modis_optics_8day_*.nc"))
    opt = xr.open_mfdataset(ofiles, combine="by_coords").load()
    opt = opt.sel(time=~pd.DatetimeIndex(opt.time.values).duplicated())
    olat, olon = opt.latitude.values, opt.longitude.values
    ref = xr.open_dataset(PROD / "chl" / "modis_chl_mission_clim.nc")[f"mean_log10{suf}"]
    ref = ref.isel(latitude=slice(0, None, 2), longitude=slice(0, None, 2)).values
    nref, rref = opt.nflh.mean("time").values, opt.Rrs_667.mean("time").values
    fit = pd.read_csv(PROD / "chl" / "plume_optics_nflh_fit.csv", index_col=0)

    def f(logc, se):
        return fit.loc[se, "intercept"] + fit.loc[se, "slope"] * 10 ** logc

    topo = xr.open_dataset(RAW / "etopo1.nc").altitude
    rows = []
    for cr, (d0, d1) in cfg["cruises"].items():
        t0, t1 = pd.Timestamp(d0), pd.Timestamp(d1)
        ed = eddy[(eddy.date >= t0) & (eddy.date <= t1)]
        # Loop Current water: ADT relative to the deep-Gulf median of the same day
        adt = load_duacs(t0, t1).adt.sel(latitude=slice(22, 31), longitude=slice(-92, -81)).load()
        deep = topo.interp(latitude=adt.latitude, longitude=adt.longitude, method="nearest") < -200
        adt_rel = (adt - adt.where(deep).median(["latitude", "longitude"])).mean("time")
        # chl composite and tongue on it
        a = comp[f"anom_log10_{cr}"].values
        lc = comp[f"log10_chl_{cr}"].values
        nv = comp[f"n_valid_days_{cr}"].values
        tg, _ = find_tongue((a >= p["anom_threshold"]) & mid, mid & np.isfinite(a), edge,
                            clat, clon, zc, cfg["plume"]["tongue"])
        tmask = tg["mask"] if tg is not None else np.zeros_like(mid)
        if tg is not None:
            print(f"{cr}: tongue on the cruise composite, {tg['length_km']:.0f} km")
        # SST
        sst = fetch_box("sst_modis", t0, t1, cfg=cfg)
        sst_mean = sst.mean("time").values if sst is not None else None
        slat = sst.latitude.values if sst is not None else None
        slon = sst.longitude.values if sst is not None else None
        # optics periods overlapping the cruise
        ot = pd.DatetimeIndex(opt.time.values)
        ok = (ot <= t1) & (ot + pd.Timedelta(days=7) >= t0)
        o = opt.isel(time=np.flatnonzero(ok))
        se = SEASON[(t0 + (t1 - t0) / 2).month]
        lco, nfo, rro = (o.log10_chl.mean("time").values, o.nflh.mean("time").values,
                         o.Rrs_667.mean("time").values)
        # 8-day run up to the cruise
        prior = site8[site8.index < t0]

        for _, s in sites.iterrows():
            e = ed[ed.site == s.site]
            inside = e.inside_e.notna() & e.in_robust
            fa = float((inside & (e.inside_e == "Anticyclonic")).mean()) if len(e) else np.nan
            fc = float((inside & (e.inside_e == "Cyclonic")).mean()) if len(e) else np.nan
            tracks = ",".join(sorted(e.loc[inside, "in_track"].dropna().unique()))
            r = dict(cruise=cr, start=d0, end=d1, site=s.site, kind=s.kind, lon=s.lon, lat=s.lat,
                     depth_m=s.depth_m, sampled="",
                     frac_days_anticyclone=fa, frac_days_cyclone=fc, eddy_tracks=tracks,
                     min_edge_km_anticyclone=e.nearest_A_edge_km.min(), min_edge_km_cyclone=e.nearest_C_edge_km.min())
            r["adt_rel_m"] = float(adt_rel.interp(latitude=s.lat, longitude=s.lon, method="nearest"))
            r["lc_water"] = bool(r["adt_rel_m"] >= rg["lc_adt_rel_m"])
            r["log10_chl"] = px(lc, clat, clon, s.lat, s.lon)
            r["chl_mg_m3"] = 10 ** r["log10_chl"]
            r["anom_log10"] = px(a, clat, clon, s.lat, s.lon)
            r["n_valid_days"] = px(nv.astype(float), clat, clon, s.lat, s.lon)
            r["in_plume"] = bool(r["anom_log10"] >= p["anom_threshold"])
            r["low_coverage"] = bool(r["n_valid_days"] < rg["min_valid_days"])
            r["tongue"] = bool(px(tmask.astype(float), clat, clon, s.lat, s.lon, h=0) > 0)
            run = 0
            if s.site in prior:
                for v in prior[s.site].iloc[::-1]:
                    if np.isnan(v):
                        continue
                    if v < p["anom_threshold"]:
                        break
                    run += 1
            r["plume_days_before"] = run * 8
            lcs, nfs, rrs = (px(x, olat, olon, s.lat, s.lon) for x in (lco, nfo, rro))
            lr, nr, rr0 = (px(x, olat, olon, s.lat, s.lon) for x in (ref, nref, rref))
            dexp = f(lcs, se) - f(lr, se)
            r["optics_chl_rise"] = lcs - lr        # 8-day chl anomaly at the optics resolution
            r["R"] = (nfs - nr) / dexp if r["optics_chl_rise"] >= rg["r_min_rise"] and dexp > 0.02 else np.nan
            r["rrs667_ratio"] = rrs / rr0 if rr0 > 0 else np.nan
            if r["in_plume"]:
                if np.isfinite(r["R"]) and r["R"] >= rg["r_phyto"]:
                    r["optics_class"] = "phytoplankton"
                elif np.isfinite(r["R"]):
                    r["optics_class"] = "sediment/turbid" if r["rrs667_ratio"] >= rg["rrs667_sediment"] else "CDOM/other"
                else:
                    r["optics_class"] = "not testable"   # expected nFLH rise below its ~0.02 noise
            else:
                r["optics_class"] = ""
            r["sst_c"] = px(sst_mean, slat, slon, s.lat, s.lon) if sst_mean is not None else np.nan
            rows.append(r)
    df = pd.DataFrame(rows)
    df["regime"] = df.apply(label, axis=1, rg=rg)
    df.round(3).to_csv(PROD / "station_regimes.csv", index=False)
    print("wrote", PROD / "station_regimes.csv", df.shape)
    print(df.pivot(index="site", columns="cruise", values="regime").to_string())
    figure(df, cfg)
    write_md(df, cfg)


def label(r, rg):
    parts = []
    if r.frac_days_anticyclone >= 0.5:
        parts.append("anticyclone")
    elif r.frac_days_cyclone >= 0.5:
        parts.append("cyclone")
    elif min(r.min_edge_km_anticyclone, r.min_edge_km_cyclone) <= rg["edge_km"]:
        parts.append("eddy edge")
    if r.lc_water:
        parts.append("LC water")
    if r.in_plume:
        kind = "tongue" if r.tongue else "plume"
        parts.append(f"{kind} ({r.optics_class})" if r.optics_class not in ("", "not testable") else kind)
    if not parts:
        parts.append("ambient shelf" if r.depth_m < 200 else "ambient slope")
    return " + ".join(parts)


CORE = {"anticyclone": "#c0392b", "cyclone": "#2e6fb7", "eddy edge": "#b9a7d6", "ambient shelf": "#e9e4d8",
        "ambient slope": "#d5dde3"}


def figure(df, cfg):
    cr = list(cfg["cruises"])
    site_order = df.drop_duplicates("site").sort_values(["kind", "site"], ascending=[False, True]).site.tolist()
    fig, ax = plt.subplots(figsize=(1.9 * len(cr) + 2, 0.36 * len(site_order) + 1.6))
    for i, s in enumerate(site_order):
        for j, c in enumerate(cr):
            r = df[(df.site == s) & (df.cruise == c)].iloc[0]
            core = r.regime.split(" + ")[0]
            if core not in CORE:      # plume or LC water only: background by depth
                core = "ambient shelf" if r.depth_m < 200 else "ambient slope"
            col = CORE[core]
            ax.add_patch(plt.Rectangle((j, i), 1, 1, fc=col, ec="white", lw=2))
            if r.in_plume:   # plume: green hatching; phytoplankton solid outline
                ax.add_patch(plt.Rectangle((j + 0.04, i + 0.08), 0.92, 0.84, fill=False, hatch="///",
                                           ec="#2a8a3e", lw=0, alpha=0.7))
            txt = r.regime.replace("anticyclone", "A").replace("cyclone", "C").replace("eddy edge", "edge")
            txt = txt.replace("phytoplankton", "phyto").replace("ambient ", "")
            txt = txt.replace("sediment/turbid", "turbid").replace("CDOM/other", "CDOM")
            ax.text(j + 0.5, i + 0.5, txt + (" *" if r.low_coverage else ""), ha="center", va="center", fontsize=6.5)
    ax.set_xlim(0, len(cr)); ax.set_ylim(len(site_order), 0)
    ax.set_xticks(np.arange(len(cr)) + 0.5, [f"{c}\n{cfg['cruises'][c][0][5:]}–{cfg['cruises'][c][1][5:]}" for c in cr], fontsize=8)
    ax.set_yticks(np.arange(len(site_order)) + 0.5, site_order, fontsize=8)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=v, label=k) for k, v in CORE.items()]
    handles.append(plt.Rectangle((0, 0), 1, 1, fc="white", ec="#2a8a3e", hatch="///", lw=0, label="in plume"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.06 * 23 / len(site_order)),
              ncol=6, fontsize=7.5, frameon=False)
    ax.set_title("REACH station regimes over each cruise window (A anticyclone, C cyclone, LC Loop Current;\n* fewer than 2 clear MODIS days)", fontsize=10)
    fig.tight_layout()
    out = ROOT / "figures" / "station_regimes.png"
    fig.savefig(out, dpi=150)
    print("figure", out)


def write_md(df, cfg):
    df = df.assign(cell=df.regime + np.where(df.low_coverage, " *", ""))
    mat = df.pivot(index="site", columns="cruise", values="cell")[list(cfg["cruises"])]
    mat = mat.loc[df.drop_duplicates("site").sort_values(["kind", "site"], ascending=[False, True]).site]
    rg = cfg["regimes"]
    lines = ["# Station-by-cruise regimes", "",
             "Generated by `scripts/station_regimes.py`; full columns in `data/products/station_regimes.csv`",
             "(not in git). Evaluated over each cruise window, since station sampling dates are not yet in the repo.", "",
             "Rules:",
             "- **anticyclone / cyclone**: inside a robust DUACS eddy (effective contour) on at least half the cruise days.",
             f"- **eddy edge**: otherwise within {rg['edge_km']} km of an eddy edge during the cruise.",
             f"- **LC water**: ADT at least {rg['lc_adt_rel_m']} m above the deep-Gulf median (approximate).",
             f"- **plume**: cruise-composite chl anomaly ≥ {cfg['plume']['anom_threshold']} log10 against the mission mean;",
             "  **tongue** if inside the Gilbes tongue found on the composite.",
             f"- optics class in brackets: phytoplankton if fluorescence support R ≥ {rg['r_phyto']}; else sediment if",
             f"  Rrs_667 ≥ {rg['rrs667_sediment']}× its mission mean (sediment/turbid), otherwise CDOM/other.",
             "  A plume with no class: the chl rise is too small for the fluorescence test (expected nFLH",
             "  rise below its ~0.02 W m⁻² µm⁻¹ sr⁻¹ noise), typical of offshore plumes at chl 0.2-0.6 mg m⁻³.",
             f"- `*` marks sites with fewer than {rg['min_valid_days']} clear MODIS days in the cruise window.",
             "- **ambient shelf / slope**: none of the above (shallower / deeper than 200 m).", "",
             "| Site | " + " | ".join(mat.columns) + " |", "|---|" + "---|" * len(mat.columns)]
    lines += [f"| {s} | " + " | ".join(mat.loc[s]) + " |" for s in mat.index]
    (ROOT / "docs" / "station_regimes.md").write_text("\n".join(lines) + "\n")
    print("wrote docs/station_regimes.md")


if __name__ == "__main__":
    main()
