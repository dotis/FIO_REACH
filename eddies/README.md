# FIO-REACH: NE Gulf eddy detection (2025–2026)

Detect eddies in the northeastern Gulf (26–31 N, 89–81.5 W) using:
- 1 km satellite ocean color (MODIS, VIIRS, PACE, OLCI) and SST (MODIS, VIIRS),
  with gaps filled by DINEOF
- DUACS altimetry (0.125°, daily)
- SWOT KaRIn wide-swath altimetry (2 km)

**Status (2026-12-17):**
- New-pipeline (1/96° grid) MODIS and VIIRS-SNPP ocean color and night SST are live on
  ERDDAP and in `config.yaml`. PACE and OLCI are still pending.
- DUACS and SWOT are downloaded.
- VIIRS-SNPP is deprecated; NOAA-20/21 will follow PACE and OLCI.
- First-look cruise maps done (`scripts/cruise_maps.py`).
- MODIS mission chl climatology (2002-07-04 to 2026-12-16) and 8-day plume anomalies for
  2025–2026 done; straylight test done (`docs/LOG.md`, 2026-12-17 latest).
- py-eddy-tracker detection, tracking and per-site eddy tables done; see LOG
- Shelf check: PET eddies over the shelf are not confirmed; per-cruise PET maps done
  2026-12-17 (evening).

**Start with [`docs/LOG.md`](docs/LOG.md)**: it holds decisions, the reasoning behind
them, open questions and next steps.

## Layout
| Path | Contents |
|---|---|
| `config.yaml` | Box, period, cruises, ERDDAP and dataset IDs, altimetry and SWOT settings. **Edit this first when the new server is live.** |
| `docs/eddy_primer.md` | Plain-language guide to the methods, results, data sources and acronyms (start here if new) |
| `docs/roadmap_publication.md` | Recommended improvements, validation plan and paper options |
| `docs/LOG.md` | Dated decision and progress log |
| `docs/data_inventory.md` | Data sources, coverage statistics, and gaps to close |
| `scripts/common.py` | Shared helpers: config, ERDDAP box fetch, sites, DUACS and SWOT readers (`swot_ssha` applies the crossover correction), Okubo-Weiss |
| `scripts/cruise_maps.py` | Exploratory 4-panel map per REACH cruise (SST, chl, DUACS + Okubo-Weiss, SWOT) with stations and moorings, saved to `figures/cruise_maps/` |
| `scripts/get_bathymetry.py` | ETOPO1 topography for the coastline and isobaths |
| `scripts/detect_eddies.py` | **[pet env]** Daily eddy detection with py-eddy-tracker on DUACS ADT, written to `data/products/eddies/detect/` |
| `scripts/track_eddies.py` | **[pet env]** Link detections into tracks, written to `data/products/eddies/tracks/` |
| `scripts/eddy_sites.py` | **[pet env]** Daily eddy occupancy and distances at every station and mooring; per-cruise summary; timeline figure |
| `scripts/shelf_check.py` | **[pet env]** Test PET eddies over the shelf against SWOT, SST, chl and DUACS error |
| `scripts/cruise_eddy_maps.py` | **[pet env]** PET eddy map for each REACH cruise, zoomed on the sites |
| `scripts/chl_mission_clim.py` | Per-pixel MODIS-Aqua mission mean of log10 chl from every daily image, kept separately per straylight level (about 2.5 h; resumable) |
| `scripts/get_hurricanes.py` | Category 3+ hurricanes crossing the study box, 2002 on (NOAA HURDAT2 + NHC 2026 best tracks) → `data/products/hurricanes.csv` |
| `scripts/make_report_figs.py` | Large-type figures for the project report (`docs/report/index.html`) → `figures/report/` |
| `scripts/export_eddy_contours.py` | **[pet env]** Daily PET effective contours to a plain CSV (`contours_daily.csv`) for drawing eddies in the main env |
| `scripts/chl_plume_8day.py` | 8-day composites and anomalies from the mission mean for 2025+; four-panel image per period (chl, linear chl anomaly, SST with eddies, ADT and PET eddies), cruise overview, site timeline |
| `scripts/straylight_test.py` | Straylight-mask test: occurrence, coverage, paired bias, climatology shift, cruise maps per screening |
| `scripts/get_rivers.py` | USGS daily discharge (new Water Data API) for the nine dashboard rivers, 2002+, on the PI's REACH gauges; gaps filled from long-record gauges (`rivers.fill_gauges`) |
| `scripts/get_wind.py` | Copernicus Marine L4 hourly wind for the box, 2025+, and daily means |
| `scripts/plume_drivers.py` | Plume metrics (WFS, NW shelf, offshore; WFS southern extent) vs discharge and wind; lag correlations |
| `scripts/chl_cruise.py` | Per REACH cruise: MODIS chl composite and plume anomaly over the cruise days, plus daily chl and anomaly maps (cruise ±3 days), in `figures/chl_cruise/` |
| `scripts/chl_8day_record.py` | 8-day composites and plume anomalies for 2002–2024 from the daily images (about 2.5 h; resumable by year) |
| `scripts/get_wind_record.py` | Daily wind box means 2002+ (Copernicus Marine L4: 0.25° MY before 2007, 0.125° MY, then NRT) |
| `scripts/plume_record.py` | Full-record plume metrics: seasonal cycle, year × period, de-seasoned lag correlations, spring index |
| `scripts/plume_tongue.py` | Shape-based mask for the Gilbes spring tongue (mid-shelf, long, narrow, detached) and shelf-wide events, 2002–2026; drivers, REACH periods |
| `scripts/chl_optics_record.py` | Half-resolution 8-day chl, nFLH and Rrs_667 record 2002–2026 (about 75 min; resumable by year) |
| `scripts/plume_optics.py` | Fluorescence and red-reflectance test of plume chl highs by region and season |
| `scripts/station_regimes.py` | Station-by-cruise regime table (eddy, Loop Current water, plume/tongue, optics class, SST): `data/products/station_regimes.csv`, `docs/station_regimes.md` |
| `scripts/get_site_series.py` | 8-day and daily MODIS chl and daily night SST4 at every REACH site, 2002+ (SST: ERDDAP box at 1/48°, about 1.5 h, resumable) |
| `scripts/site_timeseries.py` | chl and SST time series at the stations vs climatology, cruise percentiles, trends 2003–2025/2003–2021, figures in `figures/site_timeseries/` |
| `environment-pet.yml` | How to build the separate `pet` conda environment for py-eddy-tracker |
| `scripts/coverage_check.py` | Daily, monthly and 7/8-day valid-pixel coverage of an ERDDAP dataset over the box |
| `scripts/get_altimetry.py` | Download DUACS L4 from Copernicus Marine (MY + NRT), merged into one daily file |
| `scripts/get_swot.py` | Download SWOT KaRIn L2 passes from PO.DAAC and keep only the part over the domain |
| `requirements.txt` | Python packages, including the boto3/botocore pin |
| `data/`, `figures/` | Downloads, products and figures. **Not in git**; regenerate with the scripts. |

## Credentials (never commit these)
- Copernicus Marine: run `copernicusmarine login` once. This creates
  `~/.copernicusmarine/.copernicusmarine-credentials`.
- NASA Earthdata (PO.DAAC): add `machine urs.earthdata.nasa.gov login <user> password <pw>`
  to `~/.netrc`.

## Reproduce the data
```bash
cd eddies
pip install -r requirements.txt
python scripts/coverage_check.py chl_modis    # also chl_viirs_snpp, chl_pace
python scripts/get_altimetry.py                # about 1 min, about 140 MB
python scripts/get_swot.py                     # about 800 passes; streams about 7 GB, keeps about 0.56 GB
python scripts/get_bathymetry.py
python scripts/cruise_maps.py                  # all cruises, or e.g. REACH3 REACH4
# eddy detection: separate env, see environment-pet.yml
conda run -n pet python scripts/detect_eddies.py   # about 12 min for 716 days
conda run -n pet python scripts/track_eddies.py    # about 30 s
conda run -n pet python scripts/eddy_sites.py      # about 20 s
conda run -n pet python scripts/shelf_check.py     # about 1 min (needs the box SST/chl downloads)
conda run -n pet python scripts/cruise_eddy_maps.py
conda run -n pet python scripts/export_eddy_contours.py   # for the 8-day eddy panels
python scripts/chl_mission_clim.py     # about 2.5 h; keeps 2025+ daily files
python scripts/straylight_test.py      # after the climatology
python scripts/chl_plume_8day.py       # uses plume.straylight_keep in config.yaml
python scripts/get_rivers.py; python scripts/get_wind.py   # about 1 min and 5 min
python scripts/plume_drivers.py
python scripts/chl_cruise.py
python scripts/chl_8day_record.py; python scripts/get_wind_record.py; python scripts/plume_record.py
python scripts/plume_tongue.py
python scripts/chl_optics_record.py; python scripts/plume_optics.py
python scripts/station_regimes.py
python scripts/get_site_series.py; python scripts/site_timeseries.py
```

## Switching to the new ERDDAP
1. In `config.yaml`, set `erddap.base_url` and every dataset `id` and `var`, including
   the SST datasets and OLCI.
2. Delete the old `data/raw/coverage_*.nc` files.
3. Rerun `coverage_check.py` for each dataset, and update `docs/data_inventory.md`.
4. Add a dated entry to `docs/LOG.md`.
