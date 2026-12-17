# Data inventory

What is available for the NE Gulf, 2025–2026, as checked on **2026-12-14**.
Redo the ocean color checks when the rebuilt IMaRS ERDDAP is live:
`python scripts/coverage_check.py <dataset_key>` (keys are in `config.yaml`).

## Study box and period
- Box for all products: **26–31 N, 89–81.5 W**. The 89 W western edge is a project
  decision, matching `../Eddy_detection_notes.md`.
- Altimetry download domain: 22–31 N, 92–80 W. This is larger than the box so
  that eddies on the box edges are detected whole. Products are clipped to the box.
- Period: 2025-01-01 to 2026-12-31. Cruises REACH2–7 run from Oct 2025 to Sep 2026
  (`config.yaml: cruises`).

## 0. New IMaRS pipeline (`moda_v2`, Dec 2026): replaces the legacy products below

### Grid (from `moda_sst4_1d_gom`; expected to be shared by all new products)
- Plate carrée, **1/96° (0.0104167°, about 1.16 km N–S)**, whole Gulf, 18–31 N, 98–78.5 W.
- Cell **centres** at edge + 1/192°: longitudes −97.99479 … −78.50521 (1872 columns),
  latitudes 30.99479 … 18.00521 (1248 rows, **north to south**).
- Cell **edges** fall exactly on 89 W, 81.5 W, 26 N and 31 N, so the box is exactly
  **720 columns × 480 rows**: longitude centres −88.99479 … −81.50521, latitude centres
  30.99479 … 26.00521.
- ERDDAP rounds a constraint to the nearest centre, and a box edge is equally close to
  two centres. The scripts therefore nudge each bound inward by 0.001°.
- This grid does **not** line up with the legacy 0.00909° grids. Products from the two
  cannot be mixed without regridding.

### Datasets
| Dataset ID | What | Time | Notes |
|---|---|---|---|
| `moda_sst4_1d_gom` | MODIS-Aqua daily **night** SST4, °C, variable `sst4` | 2025-01-01 → 2026-12-14, 711 of 713 days | OB.DAAC L2 SST4 (R2019.0), binned with l2bin and mapped with l3mapgen (area interpolation). Pixels kept if `qual_sst4` ≤ 1 (best and good) and not land; **no separate quality variable**. Date is the UTC date of the night passes (about 06–11 UTC), so each day is the local night ending on that date. |
| `moda_oc_1d_gom` | MODIS-Aqua daily ocean color: `chlor_a`, Kd_490, Rrs_667, nflh, par, ABI, with `_clim`/`_anom` (and `chlor_a_anom_log`) | 2002 → 2026-12-16 | OB.DAAC L2 OC R2022.0; l2bin flags LAND, CLDICE, HIGLINT |
| `vsnpp_oc_1d_gom` | VIIRS-SNPP daily ocean color: `chlor_a`, Kd_490, Rrs_671, par, with `_clim`/`_anom` | 2012 → 2026-11-01 | OB.DAAC L2 OC R2022.0 |
| `vsnpp_sstn_1d_gom` | VIIRS-SNPP daily **night** SST, 11 µm NASA SST, `sst` with `_clim`/`_anom` | 2012 → 2026-11-02 | `qual_sst` ≤ 1; L2 SST version 2016.2 |

Note: `moda_sst4_1d_gom` now also has `sst4_clim` and `sst4_anom`, and goes back to 2002.

### Coverage of the new datasets over the box, 2025+ (stride 4)
| | MODIS chl | VIIRS chl | MODIS+VIIRS chl | MODIS SST4 | VIIRS SST | MODIS+VIIRS SST |
|---|---|---|---|---|---|---|
| Daily median | 0.23 | 0.50 | 0.62 | 0.45 | 0.48 | 0.61 |
| Daily mean | 0.31 | 0.49 | 0.56 | 0.44 | 0.46 | 0.57 |
| Days < 5% | 191 / 710 | 48 / 657 | 28 / 654 | 54 / 714 | 33 / 654 | 17 / 654 |
| 8-day median (10th pct) | 0.96 (0.78) | 0.98 (0.91) | — | 0.94 (0.82) | 0.94 (0.86) | — |

Sensor agreement on matched pixels:
- Chl: log10(VIIRS/MODIS) median +0.015, IQR 0.113.
- SST: VIIRS − MODIS median +0.20 °C, IQR 0.57 °C.


### Coverage: `moda_sst4_1d_gom` over the box (stride 4, checked 2026-12-15)
- Daily valid fraction: median 0.45, mean 0.44. 54 of 711 days under 5%.
- 8-day composite: median 0.94 (10th percentile 0.82). 7-day: 0.94 (0.81).
- Per pixel, median fraction of days valid: 0.47.
- Cloudiest months: Nov–Jan (0.21–0.38). Clearest: Mar–Apr and Sep (about 0.5–0.6).
- During the cruises (daily valid fraction min / median / max, and the fraction valid
  at least once over the cruise):

| Cruise | Days | Daily min / median / max | Valid at least once |
|---|---|---|---|
| REACH2 | 8 | 0.08 / 0.43 / 0.65 | 0.92 |
| REACH3 | 7 | 0.40 / 0.69 / 0.87 | 0.94 |
| REACH4 | 7 | 0.33 / 0.64 / 0.79 | 0.95 |
| REACH5 | 10 | 0.13 / 0.41 / 0.82 | 0.94 |
| REACH6 | 5 | 0.63 / 0.70 / 0.85 | 0.95 |
| REACH7 | 9 | 0.22 / 0.46 / 0.67 | 0.94 |

## 1. Ocean color: old IMaRS ERDDAP (legacy; being replaced) (`https://erddap.marine.usf.edu/erddap`)

| Dataset ID | Sensor | Grid | 2025+ time steps | Status |
|---|---|---|---|---|
| `moda_oc_1d_fl` | MODIS-Aqua, 1-day | 0.00909° (~1 km), 24–31 N, 88.99–78.51 W | 564 of 581 days, to 2026-08-04 | use |
| `vsnpp_oc_1d_fl` | VIIRS-SNPP, 1-day | same grid as MODIS | 557, to 2026-08-02 | use |
| `pace_oc_bgc_1d_fl` | PACE-OCI BGC, 1-day (preliminary) | 0.00898°, 24–31 N, 89–79 W: **slightly different grid** | 545, to 2026-08-03 | use; regrid to MODIS grid |
| `s3a_olci_1d_sfl`, `s3b_olci_1d_sfl` | Sentinel-3A/B OLCI, 300 m | **South Florida only** (24–26.25 N, 83.25–79.75 W) | — | does not reach the box; needs an NE Gulf product on the new server |
| `jplMURSST41` | MUR SST L4, 0.01° | global | to 2026-12-13 | context only: already gap-filled and smooth |

Not yet on the server: **1 km SST from MODIS and VIIRS**. These are expected in the new scheme.
Daily ocean color on the old server ends in early Aug 2026, so cruises REACH6 and
REACH7 (Aug–Sep 2026) are not covered yet.

### Measured coverage, 26–31 N, 89–81.5 W (stride-4 subsample, about 4 km)
Fraction of water pixels with valid chlor_a (water = valid at least once in the period):

| | MODIS-Aqua | VIIRS-SNPP | PACE-OCI | MODIS+VIIRS | MODIS+VIIRS+PACE |
|---|---|---|---|---|---|
| Daily, median | 0.20 | 0.40 | 0.46 | 0.50 | **0.63** |
| Daily, mean | 0.27 | 0.41 | 0.45 | 0.48 | 0.57 |
| Days under 5% (dropped before DINEOF) | 162 of 564 | 59 of 557 | 24 of 545 | 31 of 513 | **14 of 513** |
| 8-day composite, median (10th pct) | 0.92 (0.71) | 0.97 (0.83) | 0.97 (0.83) | — | — |
| 7-day composite, median (10th pct) | 0.89 (0.60) | 0.97 (0.73) | 0.96 (0.78) | — | — |

- Sensor agreement on matched pixels, as median log10 ratio vs MODIS (interquartile range):
  - VIIRS-SNPP: +0.026 (0.105)
  - PACE: −0.010 (0.104)
  
  Small enough to merge after a simple log-space bias correction.
- Cloudiest months are May–Aug, the clearest are Nov and Feb.
- MODIS-Aqua has about half the daily coverage of the other sensors here.

## 2. Altimetry: Copernicus Marine DUACS L4 (`scripts/get_altimetry.py`)

| Dataset ID | Stream | Grid | Range used |
|---|---|---|---|
| `cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D` | reprocessed (MY) | 0.125°, daily | 2025-01-01 to 2026-05-15 |
| `cmems_obs-sl_glo_phy-ssh_nrt_allsat-l4-duacs-0.125deg_P1D` | near-real-time (NRT) | 0.125°, daily | 2026-05-16 onward |

- Variables: `adt`, `sla`, `ugos`, `vgos`, `ugosa`, `vgosa`, `err_sla`.
- Output: `data/raw/altimetry/duacs_daily_merged.nc`, with a `source` variable
  marking MY or NRT for each day. Downloaded 2026-12-14: 713 days (2025-01-01 to
  2026-12-14) on a 72 × 96 grid.
- The MY end date moves forward over time. Rerunning the script re-splits the period automatically.
- To check later: `cmems_obs-sl_glo_phy-ssh_nrt_demo-allsat-swos-l4-duacs-0.125deg_P1D-i`
  (demo, from 2025-10-28). It may be an experimental map that includes SWOT.
- Note: `cmems_altimetry` on the old IMaRS ERDDAP is **model** output (Global Ocean
  Physics Analysis and Forecast), not altimetry.

## 3. SWOT KaRIn: NASA PO.DAAC (`scripts/get_swot.py`)

- Collection: `SWOT_L2_LR_SSH_BASIC_D` (KaRIn L2 low-rate SSH, version D, 2 km grid
  along the swath, two swaths of 69 pixels across with a gap at nadir).
- 534 passes intersect the product box in 2025–2026, along 17 different ground tracks,
  and 802 intersect the larger download domain (which is what the script fetches).
  The script keeps only the lines inside the download domain, so each saved file is
  under 1 MB.
- Times are stored undecoded (seconds since 2000-01-01, as in the source files),
  because some passes have all-NaN times. Decode with `xr.decode_cf` when reading.
  Passes that fail are listed in `data/raw/swot/failed_granules.txt`; rerunning the
  script retries them.
- Saved per pass to `data/raw/swot/<granule>_subset.nc`. Variables are listed in
  `config.yaml: swot.variables`.
- Credentials: NASA Earthdata login in `~/.netrc`.
- **To decide before using it:** which height variable to use (`ssha_karin_2` or
  `ssha_karin`), whether to add `height_cor_xover` and `internal_tide_hret`, and how to
  apply the quality flags. Follow the SWOT L2 LR SSH product user handbook for
  version D.
- The AVISO/CNES Level-3 SWOT product (cross-calibrated and denoised) needs a separate
  AVISO account. It is not on PO.DAAC.
