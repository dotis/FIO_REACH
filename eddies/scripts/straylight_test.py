"""Test of the IMaRS STRAYLIGHT_MASK on MODIS-Aqua chl, for the plume analysis.

    python scripts/straylight_test.py

STRAYLIGHT_MASK: 0 clean, 1 mixed (some L2 pixels in the cell straylight-flagged),
2 straylight only. The daily product keeps all three; screening is the user's choice.
Three screenings are compared: keep [0] ("clean"), [0, 1] ("no2"), [0, 1, 2] ("all").

Needs chl_mission_clim.py to have finished (per-level climatology and the 2025+ daily
files in data/raw/modis_chl_daily/).

Tests
 1. Occurrence: fraction of valid observations at each level, per pixel, whole mission
    (from the climatology's per-level counts).
 2. Coverage, 2025+: fraction of ocean pixels with data, per day and per 8-day period,
    for each screening.
 3. Paired bias, 2025+: in each 8-day period and pixel that has days at level L and days
    at level 0, mean log10(chl) of the level-L days minus mean of the level-0 days.
    Same pixel, same 8 days, so geography and season cancel; what is left is the
    straylight effect (plus day-to-day change within 8 days, which averages out).
    Summarised for shelf (< 200 m) and offshore, and mapped.
 4. Climatology: mission mean_log10 for "all" and "no2" minus "clean".
 5. Cruise anomaly maps for the three screenings side by side.
Writes data/products/chl/straylight_test_summary.csv and figures/chl_plume/straylight_test/.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from chl_plume_8day import base, periods
from common import ROOT, RAW, load_cfg, load_sites

PROD = ROOT / "data" / "products" / "chl"
DAILY = RAW / "modis_chl_daily"
FIG = ROOT / "figures" / "chl_plume" / "straylight_test"
START = pd.Timestamp("2025-01-01")
SCREENS = {"clean": [0], "no2": [0, 1], "all": [0, 1, 2]}


def main():
    cfg = load_cfg()
    r = cfg["region"]
    FIG.mkdir(parents=True, exist_ok=True)
    clim = xr.open_dataset(PROD / "modis_chl_mission_clim.nc")
    topo = xr.open_dataset(RAW / "etopo1.nc")
    st, mo = load_sites()
    depth = -topo.altitude.interp(latitude=clim.latitude, longitude=clim.longitude, method="nearest").values
    shelf = depth < 200
    ocean = clim.n_days_all.values > 0
    rows = []

    # 1. occurrence of each level over the mission
    n0 = clim.n_days_clean.values
    n01 = clim.n_days_no2.values
    nall = clim.n_days_all.values
    with np.errstate(invalid="ignore", divide="ignore"):
        f1, f2 = (n01 - n0) / nall, (nall - n01) / nall
    for name, f in (("frac_level1", f1), ("frac_level2", f2)):
        for zone, m in (("shelf", shelf & ocean), ("offshore", ~shelf & ocean)):
            rows.append(dict(test="1 occurrence, mission", metric=name, zone=zone,
                             value=round(float(np.nansum(np.where(m, f * nall, 0)) / nall[m].sum()), 3)))

    # 2 and 3: 2025+ daily data
    daily = xr.open_mfdataset(sorted(DAILY.glob("modis_chl_*.nc")), combine="by_coords").drop_duplicates("time").sel(time=slice(START, None))
    t_end = pd.Timestamp(daily.time.values[-1])
    cov_day = {k: [] for k in SCREENS}
    cov_8d = {k: [] for k in SCREENS}
    bias = {1: [], 2: []}
    bias_sum = {L: np.zeros(ocean.shape) for L in (1, 2)}
    bias_n = {L: np.zeros(ocean.shape) for L in (1, 2)}
    per = periods(t_end)
    for a, b in per:
        d = daily.sel(time=slice(a, b + pd.Timedelta("23h59m"))).load()
        chl, sl = d.chlor_a.values, d.STRAYLIGHT_MASK.values
        valid = np.isfinite(chl) & (chl > 0)
        lg = np.log10(np.where(valid, chl, 1.0))
        for k, levs in SCREENS.items():
            ok = valid & np.isin(sl, levs)
            cov_day[k] += list(ok[:, ocean].mean(1))
            cov_8d[k].append(ok.any(0)[ocean].mean())
        m0 = valid & (sl == 0)
        mean0 = np.where(m0.sum(0) > 0, (lg * m0).sum(0) / np.maximum(m0.sum(0), 1), np.nan)
        for L in (1, 2):
            mL = valid & (sl == L)
            meanL = np.where(mL.sum(0) > 0, (lg * mL).sum(0) / np.maximum(mL.sum(0), 1), np.nan)
            dif = meanL - mean0
            ok = np.isfinite(dif)
            bias[L].append(np.c_[dif[ok], shelf[ok]])
            bias_sum[L][ok] += dif[ok]
            bias_n[L][ok] += 1
    for k in SCREENS:
        rows.append(dict(test="2 coverage, 2025+", metric=f"daily median ({k})", zone="box",
                         value=round(float(np.median(cov_day[k])), 3)))
        rows.append(dict(test="2 coverage, 2025+", metric=f"8-day median ({k})", zone="box",
                         value=round(float(np.median(cov_8d[k])), 3)))
    for L in (1, 2):
        B = np.vstack(bias[L])
        for zone, m in (("shelf", B[:, 1] == 1), ("offshore", B[:, 1] == 0), ("box", np.ones(len(B), bool))):
            v = B[m, 0]
            q25, q50, q75 = np.percentile(v, [25, 50, 75])
            rows.append(dict(test="3 paired bias, 2025+", metric=f"level {L} minus level 0, log10 median",
                             zone=zone, value=round(q50, 3), iqr=f"{q25:.3f} to {q75:.3f}",
                             factor=round(10 ** q50, 2), n_pixel_periods=len(v)))

    # 4. climatology differences
    for suf in ("all", "no2"):
        dif = (clim[f"mean_log10_{suf}"] - clim.mean_log10_clean).values
        for zone, m in (("shelf", shelf & ocean), ("offshore", ~shelf & ocean)):
            v = dif[m & np.isfinite(dif)]
            rows.append(dict(test="4 mission mean vs clean", metric=f"{suf} minus clean, log10 median",
                             zone=zone, value=round(float(np.median(v)), 3),
                             iqr=f"{np.percentile(v, 25):.3f} to {np.percentile(v, 75):.3f}"))
    out = pd.DataFrame(rows)
    out.to_csv(PROD / "straylight_test_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False))

    # Figures: occurrence and paired-bias maps
    cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("0.9")
    cs = plt.get_cmap("magma_r").copy(); cs.set_bad("0.9")
    fig, axs = plt.subplots(2, 2, figsize=(13, 9.5), constrained_layout=True)
    for ax, f, t in ((axs[0, 0], f1, "level 1 (mixed)"), (axs[0, 1], f2, "level 2 (straylight only)")):
        m = ax.pcolormesh(clim.longitude, clim.latitude, np.where(ocean, f, np.nan), cmap=cs, vmin=0, vmax=0.5, shading="auto")
        fig.colorbar(m, ax=ax, shrink=0.8, label="fraction of valid observations")
        base(ax, topo, r, st, mo, labels=False)
        ax.set_title(f"Mission: fraction of valid MODIS chl observations at {t}", fontsize=8)
    for ax, L in ((axs[1, 0], 1), (axs[1, 1], 2)):
        with np.errstate(invalid="ignore"):
            mp = np.where(bias_n[L] >= 3, bias_sum[L] / bias_n[L], np.nan)
        m = ax.pcolormesh(clim.longitude, clim.latitude, mp, cmap=cm, vmin=-0.3, vmax=0.3, shading="auto")
        fig.colorbar(m, ax=ax, shrink=0.8, label="log10 difference (0.1 = 1.26×)")
        base(ax, topo, r, st, mo, labels=False)
        ax.set_title(f"2025+: mean paired difference, level {L} days minus level 0 days (same pixel, same 8-day period)", fontsize=8)
    fig.savefig(FIG / "occurrence_and_bias.png", dpi=120)
    plt.close(fig)

    # 5. cruise anomaly maps, three screenings
    fig, axs = plt.subplots(len(cfg["cruises"]), 3, figsize=(15, 4.2 * len(cfg["cruises"])), constrained_layout=True)
    starts = [a for a, _ in per]
    for i, (c, (t0, t1)) in enumerate(cfg["cruises"].items()):
        mid = pd.Timestamp(t0) + (pd.Timestamp(t1) - pd.Timestamp(t0)) / 2
        a, b = per[max(k for k, s in enumerate(starts) if s <= mid)]
        d = daily.sel(time=slice(a, b + pd.Timedelta("23h59m"))).load()
        for j, (k, levs) in enumerate(SCREENS.items()):
            ok = (d.chlor_a > 0) & d.STRAYLIGHT_MASK.isin(levs)
            an = np.log10(d.chlor_a.where(ok)).mean("time").values - clim[f"mean_log10_{k}"].values
            ax = axs[i, j]
            m = ax.pcolormesh(clim.longitude, clim.latitude, an, cmap=cm, vmin=-1, vmax=1, shading="auto")
            base(ax, topo, r, st, mo, labels=False)
            ax.set_title(f"{c}, 8-day from {a:%Y-%m-%d}: keep levels {levs} "
                         f"(coverage {np.isfinite(an)[ocean].mean():.0%})", fontsize=8)
    cb = fig.colorbar(m, ax=axs, shrink=0.3, label="anomaly, log10(chl / mission mean)")
    cb.set_ticks([-1, -0.5, -0.3, 0, 0.3, 0.5, 1])
    cb.set_ticklabels(["0.1×", "0.3×", "0.5×", "1×", "2×", "3×", "10×"])
    fig.savefig(FIG / "cruise_anomaly_by_screening.png", dpi=90)
    print("figures in", FIG)


if __name__ == "__main__":
    main()
