"""Are the plume chl highs phytoplankton?  Test with nFLH (fluorescence) and Rrs_667 (sediment).

    python scripts/plume_optics.py

Needs chl_optics_record.py output (8-day chl, nflh, Rrs_667 at 1/48 deg, 2002+), the mission
climatology, plume_tongue_record.csv (tongue periods) and ETOPO1.

Idea. OC3 chlor_a rises with phytoplankton but also with CDOM and suspended sediment (common
on the shallow WFS in winter and near river mouths). nFLH rises with phytoplankton
fluorescence and is largely blind to CDOM. Rrs_667 rises with sediment.

Expected nFLH. In deep water (> 200 m, little CDOM or sediment) the median nFLH in bins of
chl, fitted linearly over 0.2-1.3 mg m-3 for each season, gives f(chl) = a + b chl, the
nFLH that phytoplankton chl produces here in that season (fluorescence per chl changes
with light). Shelf regions are therefore judged against offshore water of the same season. For a plume
pixel (8-day chl anomaly >= plume.anom_threshold against the mission mean):
    R = (nFLH - nFLH_ref) / (f(chl) - f(chl_ref))
where *_ref are the pixel's mission means. R ~ 1: the chl rise is matched by fluorescence
(phytoplankton). R ~ 0: chl rose without fluorescence (CDOM/sediment, or OC3 error).
Rrs_667 ratio = Rrs_667 / its mission mean (> 1: more scattering, e.g. resuspension).
Caveats: fluorescence per chl varies with light and species (non-photochemical quenching
lowers nFLH under bright sun); nFLH can be raised by very high sediment; fluorescence per
chl falls at high biomass, so R is biased low for very high chl.

Regions: inner shelf 10-20 m, mid-shelf 20-100 m (tongue band), offshore > 200 m, all east of
plume.tongue.west_lon for the shelf bands; offshore over the whole box.
"Tongue" pixels: mid-shelf plume pixels at >= 30 m in periods where plume_tongue.py found a tongue.

Writes
  data/products/chl/plume_optics_summary.csv        median R and Rrs_667 ratio by region and season
  data/products/chl/plume_optics_periods.csv        per period and region
  figures/chl_plume/optics/fluorescence_support.png
  figures/chl_plume/optics/maps_by_season.png
  figures/chl_plume/optics/inner_shelf_by_year.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from common import ROOT, RAW, load_cfg, load_sites
from plume_drivers import GROUPS

PROD = ROOT / "data" / "products"
FIG = ROOT / "figures" / "chl_plume" / "optics"
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM",
          6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}
BINS = np.arange(-1.6, 1.21, 0.1)      # log10 chl bins for f(chl)


def main():
    cfg = load_cfg()
    p, t = cfg["plume"], cfg["plume"]["tongue"]
    FIG.mkdir(parents=True, exist_ok=True)
    keep = sorted(p["straylight_keep"])
    suf = {(0, 1, 2): "_all", (0, 1): "_no2", (0,): "_clean"}[tuple(keep)]
    opt = xr.open_mfdataset(sorted((PROD / "chl" / "optics_record").glob("modis_optics_8day_*.nc")),
                            combine="by_coords").load()
    opt = opt.sel(time=~pd.DatetimeIndex(opt.time.values).duplicated())
    ref = xr.open_dataset(PROD / "chl" / "modis_chl_mission_clim.nc")[f"mean_log10{suf}"]
    ref = ref.isel(latitude=slice(0, None, 2), longitude=slice(0, None, 2))
    assert np.allclose(ref.latitude, opt.latitude, atol=1e-3) and np.allclose(ref.longitude, opt.longitude, atol=1e-3)
    ref = ref.assign_coords(latitude=opt.latitude, longitude=opt.longitude)
    nflh_ref = opt.nflh.mean("time")
    rrs_ref = opt.Rrs_667.mean("time")
    lat, lon = opt.latitude.values, opt.longitude.values
    z = xr.open_dataset(RAW / "etopo1.nc").altitude.interp(latitude=opt.latitude, longitude=opt.longitude,
                                                            method="nearest").values
    LON = np.broadcast_to(lon[None, :], z.shape)
    east = LON >= t["west_lon"]
    reg = {"inner shelf (10-20 m)": east & (z <= -10) & (z > -20),
           "mid-shelf (20-100 m)": east & (z <= -20) & (z >= -100),
           "offshore (>200 m)": z < -200}

    # f(chl) per season: median nFLH in log-chl bins in deep water, fitted linearly over 0.2-1.3 mg m-3
    # (flat below ~0.2: nFLH noise floor; unreliable above ~1.5: few deep pixels, often CDOM-rich river
    # water). Per season because fluorescence per chl changes with light (non-photochemical quenching
    # under bright summer sun, higher yield in dim winter light).
    L, N = opt.log10_chl.values, opt.nflh.values
    seas_of = np.array([SEASON[m] for m in pd.DatetimeIndex(opt.time.values).month])
    centers = 0.5 * (BINS[1:] + BINS[:-1])
    fit = {}
    for se in ("DJF", "MAM", "JJA", "SON"):
        Ls, Ns = L[seas_of == se], N[seas_of == se]
        deep = np.broadcast_to(reg["offshore (>200 m)"], Ls.shape)
        ok = deep & np.isfinite(Ls) & np.isfinite(Ns)
        idx = np.digitize(Ls[ok], BINS)
        fmed = np.array([np.median(Ns[ok][idx == k]) if (idx == k).sum() > 200 else np.nan
                         for k in range(1, len(BINS))])
        good = np.isfinite(fmed) & (centers >= -0.7) & (centers <= 0.1)
        fit[se] = np.polyfit(10 ** centers[good], fmed[good], 1)
        print(f"{se} deep-water fit: nFLH = {fit[se][1]:.3f} + {fit[se][0]:.3f} * chl  (chl 0.2-1.3 mg m-3)")
    pd.DataFrame({k: dict(slope=v[0], intercept=v[1]) for k, v in fit.items()}).T.round(4).to_csv(
        PROD / "chl" / "plume_optics_nflh_fit.csv")

    def f(logc, se):
        return fit[se][1] + fit[se][0] * 10 ** logc

    tong = pd.read_csv(PROD / "chl" / "plume_tongue_record.csv", index_col=0, parse_dates=True).tongue
    starts = pd.DatetimeIndex(opt.time.values)
    refv, nref, rref = ref.values, nflh_ref.values, rrs_ref.values
    rows = []
    sumR = {s: np.zeros(z.shape) for s in ("DJF", "MAM", "JJA", "SON")}
    cntR = {s: np.zeros(z.shape) for s in ("DJF", "MAM", "JJA", "SON")}
    samples = {}
    for k, s in enumerate(starts):
        lc, nf, rr = L[k], N[k], opt.Rrs_667.values[k]
        anom = lc - refv
        plume = (anom >= p["anom_threshold"]) & np.isfinite(nf)
        sea = SEASON[s.month]
        dexp = f(lc, sea) - f(refv, sea)
        with np.errstate(invalid="ignore", divide="ignore"):
            R = np.where(plume & (dexp > 0.02), (nf - nref) / dexp, np.nan)
            rratio = np.where(plume, rr / rref, np.nan)
        m = np.isfinite(R)
        sumR[sea][m] += np.clip(R[m], -1, 3)
        cntR[sea][m] += 1
        masks = dict(reg)
        if tong.get(s, 0) == 1:
            masks["tongue (mid-shelf >= 30 m, tongue periods)"] = reg["mid-shelf (20-100 m)"] & (z <= -30)
        for name, msk in masks.items():
            mm = msk & np.isfinite(R)
            if mm.sum() < 20:
                continue
            rows.append(dict(period_start=s, season=sea, region=name, n_pix=int(mm.sum()),
                             R_median=np.median(R[mm]), rrs667_ratio=np.nanmedian(rratio[msk & plume]),
                             anom_median=np.median(anom[mm])))
            sp = samples.setdefault((name, sea), [])
            if sum(len(a) for a, _ in sp) < 200000:
                sel = np.flatnonzero(mm)[:: max(1, mm.sum() // 400)]
                sp.append((anom.ravel()[sel], (nf - nref).ravel()[sel]))
    per = pd.DataFrame(rows)
    per.round(4).to_csv(PROD / "chl" / "plume_optics_periods.csv", index=False)
    summ = (per.groupby(["region", "season"])
               .agg(periods=("R_median", "size"), R_median=("R_median", "median"),
                    R_q25=("R_median", lambda x: x.quantile(0.25)), R_q75=("R_median", lambda x: x.quantile(0.75)),
                    rrs667_ratio=("rrs667_ratio", "median"))
               .round(2))
    summ.to_csv(PROD / "chl" / "plume_optics_summary.csv")
    print(summ.to_string())

    # ---- figure 1: Δlog chl vs ΔnFLH by region and season, with the phytoplankton expectation
    regs = ["inner shelf (10-20 m)", "mid-shelf (20-100 m)", "tongue (mid-shelf >= 30 m, tongue periods)", "offshore (>200 m)"]
    seas = ["DJF", "MAM", "JJA", "SON"]
    fig, axs = plt.subplots(len(regs), len(seas), figsize=(15, 13), constrained_layout=True, sharex=True, sharey=True)
    da = np.linspace(0.2, 1.2, 50)
    for i, rg in enumerate(regs):
        for j, se in enumerate(seas):
            ax = axs[i, j]
            sp = samples.get((rg, se))
            if sp:
                a = np.concatenate([x for x, _ in sp]); b = np.concatenate([y for _, y in sp])
                ax.hexbin(a, b, gridsize=40, extent=(0.2, 1.2, -0.3, 1.0), bins="log", cmap="Greys", mincnt=1)
            for base_chl, ls in [(0.2, ":"), (0.5, "--"), (1.0, "-")]:
                lb = np.log10(base_chl)
                ax.plot(da, f(lb + da, se) - f(lb, se), color="#c0392b", ls=ls, lw=1.2,
                        label=f"phytoplankton expectation, mean chl {base_chl}" if (i == 0 and j == 0) else None)
            ax.axhline(0, color="0.5", lw=0.6)
            row = summ.loc[(rg, se)] if (rg, se) in summ.index else None
            ttl = f"{rg.split(' (')[0]}, {se}"
            if row is not None:
                ttl += f": R = {row.R_median:.2f}, Rrs667 ×{row.rrs667_ratio:.2f} ({int(row.periods)} periods)"
            ax.set_title(ttl, fontsize=8)
            if i == len(regs) - 1:
                ax.set_xlabel("chl anomaly (log10; 0.2 = 1.6×)")
            if j == 0:
                ax.set_ylabel("nFLH − mean nFLH\n(W m⁻² µm⁻¹ sr⁻¹)")
    axs[0, 0].legend(fontsize=6.5, loc="upper left", frameon=False)
    fig.suptitle("Plume pixels: does fluorescence rise with chl? Red: nFLH rise expected for phytoplankton "
                 "(deep-water nFLH–chl relation); R = observed / expected (1 = phytoplankton-like, 0 = no fluorescence)",
                 fontsize=10)
    fig.savefig(FIG / "fluorescence_support.png", dpi=110)
    plt.close(fig)

    # ---- figure 2: maps of mean R by season
    from chl_plume_8day import base as basemap
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    fig, axs = plt.subplots(2, 2, figsize=(13, 9.5), constrained_layout=True)
    for ax, se in zip(axs.ravel(), seas):
        with np.errstate(invalid="ignore"):
            mR = np.where(cntR[se] >= 5, sumR[se] / cntR[se], np.nan)
        m = ax.pcolormesh(lon, lat, mR, cmap="PiYG", vmin=-0.5, vmax=1.5, shading="auto")
        basemap(ax, topo, cfg["region"], st, mo, labels=False)
        ax.set_title(f"{se}: mean R over plume periods (≥ 5)", fontsize=9)
    fig.colorbar(m, ax=axs, shrink=0.6, label="R: observed / phytoplankton-expected nFLH rise (green ≥ 1, pink ≤ 0)")
    fig.suptitle("Where are the plume chl highs supported by fluorescence? (2002–2026)", fontsize=10)
    fig.savefig(FIG / "maps_by_season.png", dpi=110)
    plt.close(fig)

    # ---- figure 3: inner shelf spring R vs discharge, per year
    tr = pd.read_csv(PROD / "chl" / "plume_tongue_record.csv", index_col=0, parse_dates=True)
    ins = per[(per.region == "inner shelf (10-20 m)") & (per.period_start.dt.month.isin([2, 3, 4, 5]))]
    yr = ins.groupby(ins.period_start.dt.year).agg(R=("R_median", "median"), rrs=("rrs667_ratio", "median"),
                                                   n=("R_median", "size"))
    sp = tr[tr.index.month.isin([2, 3, 4, 5])]
    yr["Q_Suwannee"] = sp.Q_Suwannee.groupby(sp.index.year).mean()
    yr["inner_frac"] = sp.inner_frac.groupby(sp.index.year).mean()
    yr = yr[yr.n >= 3]
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
    for ax, (x, y, xl, yl) in zip(axs, [("Q_Suwannee", "inner_frac", "Suwannee discharge, Feb–May (m³/s)", "inner-shelf plume share"),
                                        ("Q_Suwannee", "R", "Suwannee discharge, Feb–May (m³/s)", "inner-shelf plume R (fluorescence support)"),
                                        ("Q_Suwannee", "rrs", "Suwannee discharge, Feb–May (m³/s)", "inner-shelf plume Rrs667 / mean")]):
        ax.scatter(yr[x], yr[y], s=26, color="#555")
        for yy, v in yr.iterrows():
            ax.annotate(str(yy)[2:], (v[x], v[y]), xytext=(3, 2), textcoords="offset points", fontsize=7,
                        color="#c0392b" if yy >= 2025 else "0.3")
        ax.set_xlabel(xl, fontsize=8); ax.set_ylabel(yl, fontsize=8)
        ax.set_title(f"Spearman r = {yr[x].corr(yr[y], method='spearman'):.2f} (n = {len(yr)} years)", fontsize=9)
    fig.suptitle("Inner-shelf spring plume: tied to river discharge; is it fluorescing phytoplankton?", fontsize=10)
    fig.savefig(FIG / "inner_shelf_by_year.png", dpi=120)
    plt.close(fig)
    print(yr.round(2).to_string())


if __name__ == "__main__":
    main()
