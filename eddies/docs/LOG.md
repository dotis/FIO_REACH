# Decision and progress log

Newest entries at the top. Record what was decided, why, and what is still open.

---

## 2026-12-22 (later): punch list: linear anomalies, hurricanes, report

The PI's `PunchList.md` (repo, eddies/) tracks the tasks and their status.
- **Linear anomalies everywhere they are shown** (`common.lin_anom`, `LIN_MAX` 0.5 mg m⁻³): cruise
  composites and daily maps, tongue figures, cruise maps, straylight cruise maps. River anomalies
  are now % vs the day-of-year mean. The plume definition (≥ 1.6×) and analyses stay in log10.
- **Station series** (`site_timeseries.py`): chl anomaly = chl − seasonal *mean* (mg m⁻³; vs the
  median it was skewed positive). Trends in mg m⁻³ per decade, 2003–2025 only. Results unchanged:
  SST +0.43 / +0.41 / +0.38 / +0.31 °C per decade (shelf, break, upper slope, deep), significant at
  23/23; chl −0.02 to +0.003 mg m⁻³ per decade (−4% to +2%), 0/23 significant.
  `record_*.png` now show monthly anomalies with a 12-month running mean and the trend line. The
  13-month running mean of raw SST leaked the seasonal cycle.
- **Hurricanes** (`get_hurricanes.py`): Category 3+ fix inside the study box; 11 storms 2004–2026.
  Isaias (2026, Cat 3, 105 kt at 27.0N 87.6W → 28.5N 87.1W on 9 Oct) is from the NHC working best
  track (ATCF b-deck), not yet in HURDAT2. Shelf chl after storms: +0.84 mg m⁻³ in the month after
  Michael (Oct 2018), about +0.2 after Idalia and Helene/Milton, back to normal within a month.
- `cruise_maps.py`: SWOT panel replaced by the cruise chl anomaly. Tongue figures: legend says the
  black outline is the detected tongue; colour bars added.
- **Report**: `docs/report/index.html`, figures by `make_report_figs.py` (+ site series figures and
  `station_regimes.png`). Draft checked against the data: 2026 had 8 tongue periods (2008 and 2013
  had 9); spring 2026 eastern-river discharge was second lowest after 2012.

---

## 2026-12-22: 8-day panels get SST and eddies; chl anomaly maps on a linear scale

PI request. `chl_plume_8day.py` now draws four panels per 8-day period (`figures/chl_plume/8day/`, 88
periods 2025-01-01 to 2026-11-25):
- (a) 8-day chl (unchanged).
- (b) chl anomaly on a **linear scale**: chl − mission mean in mg m⁻³ (both geometric means),
  colour range ±0.5 mg m⁻³. Offshore anomalies are mostly within ±0.1; on the inner shelf they
  reach +2 to +9 and saturate. The plume mask, the netCDF and all analyses stay in log10.
  `site_chl_anom_8day.csv` gains `anom_mg_m3`; `cruises.png` and `site_timeline.png` are linear too.
- (c) 8-day mean night SST (moda_sst4, qual ≤ 1, 1/48°, fetched per period and cached in
  data/raw/box/), colour range from the 2–98 percentiles of the period, with robust eddy contours.
- (d) DUACS ADT (5 cm) and geostrophic currents (8-day mean), the Loop Current water edge
  (ADT 0.20 m above the deep-Gulf median, as in the regime table), and PET eddies on the middle
  day of the period, drawn as on the cruise eddy maps (robust solid, unconfirmed dashed, weak dotted).
- Eddy contours come from `export_eddy_contours.py` (pet env; 8,042 contours on 716 days in the
  region), so the figure script runs in the main env.

---

## 2026-12-21 (later): chl and SST time series at the REACH stations, 2002-2026

Scripts: `get_site_series.py` (data), `site_timeseries.py` (analysis, figures in `figures/site_timeseries/`).
- chl: 8-day 1 km composites (straylight 0+1), 3 × 3-pixel median at each station; daily chl 2025+
  from the local daily files.
- SST: MODIS-Aqua night SST4, 2002-07 to 2026-12. Per-site ERDDAP requests over years time out
  (504), so a box around all sites was downloaded at 1/48° in 3-month chunks (about 1 min each,
  about 1.5 h in all). Station value = 3 × 3 median at 1/48° (about 7 × 7 km).
- Moorings sit on stations (C23 = S09, C24 = S16, C25 = S10, C26 = S17), so only the 23 stations are
  used, grouped by depth: shelf < 100 m, shelf break 100–300 m, upper slope 300–600 m, deep > 1000 m.
- Climatology per station and 8-day period from 2003–2024 (periods either side pooled). Cruise
  context = percentile of the cruise-period mean among the same-season 8-day values.
- Trends: Theil-Sen slope and Mann-Kendall p on annual means of monthly anomalies (years with
  ≥ 8 months). Run for 2003–2025 and for 2003–2021, which ends before Aqua's orbit drift (later
  crossing time since 2022).

Cruise context (median over the stations of each group, percentile of the cruise mean):

| | REACH2 | REACH3 | REACH4 | REACH5 | REACH6 | REACH7 |
|---|---|---|---|---|---|---|
| chl shelf | 25 | 10 | 57 | 4 | 56 | 51 |
| chl shelf break | 5 | 24 | 17 | 5 | 34 | 65 |
| chl upper slope | 7 | 25 | 14 | 10 | 62 | 81 |
| chl deep | 27 | 44 | 27 | 8 | 80 | 86 |
| SST shelf | 47 | 71 | 83 | 65 | 69 | 84 |
| SST shelf break | 44 | 65 | 85 | 70 | 58 | 75 |
| SST upper slope | 38 | 49 | 82 | 58 | 68 | 79 |
| SST deep | 30 | 51 | 74 | 61 | 80 | 89 |

- **chl was low on REACH2–5.** It was below the seasonal median at most stations, and REACH5
  (late April 2026) was in the lowest 10% at almost every station: the start of an unusually low
  Apr–Jun 2026 at the shelf-break, slope and deep stations. Exceptions: S01 on REACH5, S10 on REACH3.
- **chl was high on REACH6–7 at the slope and deep stations** (percentile 60–90), after a July 2026
  bloom of Mississippi water (8-day values above 1 mg m⁻³ at the deep stations, well over their 90th
  percentile). Shelf stations were near normal.
- **SST was warm on most cruises**: REACH4 (Mar 2026) was 1.0–1.3 °C above the seasonal median
  (percentiles 72–93 at all but S01 and S11); REACH7 0.5–0.9 °C above. Only REACH2 was near or below normal.

Trends per decade (median over the stations; significant at p < 0.05 / number of stations):

| | SST 2003–2025 | SST 2003–2021 | chl 2003–2025 | chl 2003–2021 |
|---|---|---|---|---|
| shelf | +0.43 °C (7/7) | +0.41 °C (5/7) | −3.6% (0/7) | −1.4% (0/7) |
| shelf break | +0.41 °C (6/6) | +0.40 °C (4/6) | −3.4% (0/6) | −5.6% (0/6) |
| upper slope | +0.38 °C (6/6) | +0.30 °C (3/6) | −3.3% (0/6) | −3.8% (0/6) |
| deep | +0.31 °C (4/4) | +0.21 °C (0/4) | −2.7% (0/4) | +4.1% (0/4) |

- **SST warmed about 0.3–0.4 °C per decade** at every station. Shelf and shelf-break slopes are the
  same with or without the post-2021 years, so the warming is not an orbit-drift artifact.
- **No significant chl trend at any station**: year-to-year swings (low 2007 and 2012, high
  2009–2010 and 2019) dominate.
- Caveat: one sensor (MODIS-Aqua). A multi-sensor check (VIIRS 2012+) of the SST trend is a later task.

## 2026-12-21: station-by-cruise regime table (`scripts/station_regimes.py`)

One row per site (23 stations, 4 moorings) per cruise (REACH2–7): 162 rows in
`data/products/station_regimes.csv`, the label matrix and rules in `docs/station_regimes.md`, and
`figures/station_regimes.png`. Rules and thresholds are in `config.yaml: regimes`. Everything is
evaluated over the cruise window, because the station sampling dates are not in the repo yet;
the `sampled` column is blank for the PI.

- **Eddy**: share of cruise days inside a robust DUACS eddy (effective contour), track IDs, and the
  closest approach to an eddy edge; "eddy edge" is within 25 km.
- **Loop Current water**: ADT relative to the deep-Gulf median of the same day, threshold +0.20 m.
  **No site had LC water on any cruise**: site values are −0.20 to +0.07 m, while the LC itself
  stood 0.4–0.8 m above the Gulf interior during the cruises.
- **Plume**: from the 1 km cruise composite (3 × 3 median); "tongue" if inside the Gilbes tongue found
  on the composite (REACH4: 211 km); `plume_days_before` from the 8-day record.
- **Optics class** (plume sites only): phytoplankton (R ≥ 0.5), sediment/turbid (Rrs_667 ≥ 1.2×) or
  CDOM/other. R is only defined where the expected nFLH rise exceeds its ~0.02 noise. That fails for
  most offshore plumes (chl 0.2–0.6 mg m⁻³), so they stay unclassed.
- **SST**: cruise-mean MODIS night SST4.
- `low_coverage`: fewer than 2 clear MODIS days in the cruise window. That is 11–52% of sites per
  cruise (REACH4 worst). A low-coverage "ambient" cell can hide a plume that clouds covered.

What it shows:
- **REACH2–5 were the eddy cruises**: anticyclones at S10–S13 and C25; on REACH4 cyclone CL511 covered
  S14, S16, S17, C24 and C26 for 4 of 7 days, and a second cyclone (CL545) sat on S11.
- **REACH4 sampled the Gilbes tongue** at S02 and S08 (fluorescence-supported phytoplankton at S08).
- **REACH6 and REACH7 were plume cruises on the slope**: on REACH6 the Mississippi-water plume covered
  S12–S14 and S17–S21 and C26 (turbid at S18 and S20, CDOM-like at S19 and S21); on REACH7 it covered
  S04–S06, S13, S14, S18 and S19.
- The inner and mid-shelf stations (S03, S07, S15, S16, S22, S23, C23) were mostly ambient shelf.

## 2026-12-19 (night): PI's REACH gauges adopted, gaps filled

The PI provided the gauges used for REACH (dashboard download commands). They replace mine
for Pearl (same), Pascagoula 02479310 (Graham Ferry), Tombigbee 02469525 (Nanafalia),
Apalachicola 02358754 (above Chipola Cutoff), Suwannee 02323592 (above Gopher River);
Alabama, Escambia and Choctawhatchee were already the same. Mississippi is not on the PI list;
Baton Rouge 07374000 is kept.

Several PI gauges have short or broken records for the 2002–2024 analysis: Apalachicola is
missing 2002-07 and 2012-15, Suwannee 2016-20, Tombigbee everything before 2014-10, Pascagoula
most of 2005-06. `get_rivers.py` now fills those days from the old long-record gauge on the
same river (`config.yaml: rivers.fill_gauges`) with a log10-log10 fit over the overlap:

| River | Fill gauge | Fit (log Q = a + b log Qref) | r (log) | Days filled |
|---|---|---|---|---|
| Pascagoula | 02479000 Merrill | 0.326 + 0.919 | 0.96 | 473 |
| Tombigbee | 02469761 Coffeeville | 0.432 + 0.839 | 0.94 | 4532 |
| Apalachicola | 02358000 Chattahoochee | 0.764 + 0.703 | 0.92 | 3883 |
| Suwannee | 02323500 Wilcox | 0.239 + 0.911 | 0.95 | 2181 |

`discharge_filled.csv` flags filled days.

Mississippi: Baton Rouge confirmed by the PI (2026-12-19); it is below the Old River diversion,
so it is the Mississippi share only, which is what we want. Its USGS daily record starts
2004-03-17, so 2002-07 to 2004-03 is blank. Filling from Tarbert Landing (07295100, also below
Old River) was tried and is not possible by API: USGS serves no daily discharge there (USACE
measures it) and the USACE CWMS data API has no Tarbert series. Vicksburg (07289000) is above
the diversion and starts 2008. Left blank: PI agreed (2026-12-19) that Mississippi analyses start 2004-03.

2025–2026 (the REACH years) are measured PI-gauge
values throughout, apart from a few short gaps.

Re-ran plume_drivers, plume_record, plume_tongue and plume_optics. Conclusions unchanged:
- de-seasoned WFS plume vs Suwannee r 0.35 (lag 0), Apalachicola 0.29 (16 d), downcoast wind 0.24;
  NW shelf vs Mississippi 0.34 (8 d);
- Feb–May index (Spearman, all years): WFS plume vs Suwannee 0.49 (was 0.46), Apalachicola
  0.30 (was 0.39), wind 0.39; inner shelf vs Suwannee 0.92 (was 0.94), Apalachicola 0.76;
  tongue vs discharge about 0, vs wind 0.24.

## 2026-12-19 (later): Gilbes spring tongue, and fluorescence test of the shelf highs

### Shape-based tongue mask (`scripts/plume_tongue.py`)
Gilbes et al. (1996) describe a chl tongue from off Cape San Blas running south along the
~40 m isobath for more than 250 km, Feb–May, lasting 1–6 weeks. Rules on the 8-day plume mask
(anomaly ≥ 0.2 log10; settings in `config.yaml: plume.tongue`):
- search band: mid-shelf 20–100 m, east of 85.6W; the patch must reach north of 29N;
- length ≥ 150 km (N–S extent / cos 20°), elongation ≥ 2; "long" means ≥ 250 km;
- narrow: median fill of the clear band width ≤ 0.6; offshore: median depth ≥ 30 m;
- detached: contact with the 10–20 m inner-shelf edge ≤ 0.5.
- Patches that pass the length test but fail the shape rules count as "shelfwide" events.

Results (2002–2026):
- The tongue is a winter–early-spring feature: monthly occurrence (2002–2024) Jan 0.16,
  Feb 0.20, Mar 0.13, Apr 0.06, May 0. About 3.6 periods per year; 2025 had 3, 2026 had 8.
- Tongue occurrence is not related to river discharge (r ≈ 0); along-shelf (downcoast)
  wind r 0.24–0.29.
- REACH4 coincided with a 260 km tongue.
- The inner-shelf (10–20 m) spring plume share does follow the rivers between years:
  Suwannee r 0.94, Apalachicola r 0.76.
- Limitation: inside broad winter highs the detector picks whatever part crosses the
  threshold, so some "tongues" are the edge of a shelf-wide event. `examples.png` shows the
  12 longest for checking.

### Fluorescence test (`scripts/chl_optics_record.py`, `scripts/plume_optics.py`)
- Half-resolution (1/48°) 8-day record 2002–2026 of chlor_a, nFLH and Rrs_667 (straylight 0+1).
- Expected nFLH rise for phytoplankton: a linear deep-water (> 200 m) nFLH–chl fit over
  0.2–1.3 mg m⁻³, **per season** because fluorescence yield changes with light (NPQ):
  DJF 0.063 + 0.143·chl, MAM 0.048 + 0.075·chl, JJA 0.050 + 0.053·chl, SON 0.058 + 0.074·chl.
- R = observed nFLH rise / expected rise, on plume pixels. R ≈ 1 phytoplankton-like;
  R ≈ 0 chl rise with no fluorescence (CDOM or sediment raising OC3).
- Rrs_667 ratio to its mission mean indicates sediment.

| Region | DJF R | DJF Rrs667 | MAM R | MAM Rrs667 | JJA R | SON R |
|---|---|---|---|---|---|---|
| Inner shelf 10–20 m | 0.14 | ×1.40 | −0.24 | ×0.62 | 0.17 | 0.61 |
| Mid-shelf 20–100 m | 1.22 | ×1.24 | −0.31 | ×0.93 | 0.17 | 1.93 |
| Tongue (≥ 30 m) | 1.30 | ×1.23 | 1.30 | ×1.11 | (9 periods) | 2.50 |
| Offshore > 200 m | 1.47 | ×1.05 | 0.43 | ×1.14 | 0.39 (Rrs667 ×1.41) | 0.99 |

Interpretation:
- **Winter inner-shelf highs are mostly not phytoplankton**: little fluorescence and Rrs_667
  up 40%, i.e. resuspended sediment (winter fronts) raising OC3.
- **Winter mid-shelf highs and the tongue are fluorescence-supported**: real phytoplankton.
- **Spring shelf highs (MAM) have no fluorescence and low red reflectance**: consistent
  with CDOM-rich river water inflating OC3. R is negative in spring in every year on the
  inner shelf, regardless of discharge. So the spring river link of the OC3 plume is
  probably at least partly a CDOM signal, not biomass. Matters for paper C.
- **Autumn mid-shelf R ≈ 2** (fluorescence well above the phytoplankton expectation) along
  the WFS: the signature used for *Karenia brevis* detection (nFLH high for its chl).
  A hypothesis to check against FWC red-tide counts.
- Offshore summer Rrs_667 ×1.41 with low R: Mississippi water reaching offshore.
- Caveats: nFLH is noisy and can be biased low in CDOM-rich or very turbid water; the
  deep-water fit is an empirical reference, not a calibrated yield. In-situ pigments
  (REACH HPLC, when available) are the real test.

## 2026-12-19: plume over the full MODIS record (2002-07 to 2026-11)

Inputs:
- 8-day composites for 2002–2024 from the daily images (`chl_8day_record.py`, 1,056
  periods), plus 2025+.
- Daily wind box means for 2002 on (`get_wind_record.py`): 0.25° MY to 2007-01, then
  0.125° MY, then NRT after 2026-07-21.
- USGS discharge (Mississippi Baton Rouge has no data before 2003-10).

Analysis: `plume_record.py`; figures in `figures/chl_plume/record/`.

**Seasonal cycle (2002–2024).**
- WFS plume fraction (share of the clear 10–200 m shelf with anomaly ≥ 1.6×) peaks in
  Dec–Feb, with a median of about 0.4–0.5. It is near zero from April to August and rises
  again from September.
- NW shelf peaks in July (median about 0.45), the Mississippi summer season.
- Offshore peaks in winter, with a second peak in Jul–Sep (Mississippi water over the
  slope).
- So, against a single mission mean, the WFS metric mostly measures the known winter
  chlorophyll maximum on the shelf. The spring tongue described by Gilbes et al. (1996) is
  one part of that. To isolate the tongue, the metric needs a shape criterion (a mid-shelf,
  along-shelf elongated patch), or the WFS needs splitting into inner and mid shelf.
  This is still open.

**2025 and 2026 in context.**
- 2025 had the lowest annual WFS plume fraction of the record (0.08; the mean of the
  other years is 0.2). Its autumn plume was far below normal, while its NW shelf plume in
  May–Aug was among the largest.
- 2026 had a WFS plume at or above normal in Feb–Mar (REACH4) and well above normal in
  Sep–Nov, even though Apalachicola and Suwannee discharge in spring 2026 was the lowest
  of the record.

**Drivers, with the seasonal cycle removed** (Spearman, 8-day periods, driver leading):
- WFS plume fraction:
  - Suwannee discharge, lag 0: r = 0.35.
  - Apalachicola, lag 24 d: r = 0.32.
  - Downcoast (SSE) wind, lag 0: r = 0.24. Wind speed: r = 0.21.
- WFS southern extent: farther south with downcoast wind (r = −0.20 to −0.25).
- NW shelf plume fraction:
  - Mississippi, lag 8 d: r = 0.34.
  - Apalachicola, lag 16 d: r = 0.33.
  - The Mobile rivers, lag 24 d: about 0.3.
  - In Feb–May these rise to 0.37–0.41.
- Spring (Feb–May) index, one value per year, n = 24:
  - WFS plume vs Suwannee discharge: r = 0.46.
  - vs Apalachicola: 0.39.
  - vs along-shelf wind: 0.39.
  - vs Mississippi: −0.19.
  - The largest spring plumes were in 2010 (wet, with strong downcoast wind), 2003 and 2005
    (wet).
- Reading: the eastern rivers (Suwannee, Apalachicola) and downcoast wind both enlarge
  the WFS plume, and neither explains much on its own. 2026 is an example of wind
  without river input.

**Caveats.**
- Shallow-shelf winter highs may partly be resuspension or CDOM (OC3 chl).
- Periods are autocorrelated, so the effective n is much lower than the count.
- Four gauges still await the PI's numbers.

---

## 2026-12-18 (evening): ERDDAP end-time bug fixed; cruise composites

**Bug.** ERDDAP griddap picks the *nearest* time step, so a request ending at
`<last day>T23:59:59Z` also returned the next day's 00:00 image. Every 30-day chunk of
the mission climatology therefore counted its following chunk's first day twice: 296
days, about 3%. The same happened to the 2025+ daily files and to the cached box
windows in `common.fetch_box`.

Fixes:
- Requests now end at `<last day>T00:00:00Z`.
- `chl_mission_clim.py --fix-duplicates` re-downloaded the 296 boundary days and
  subtracted them once from the accumulators. The backup is
  `mission_clim_accum_before_dupfix.npz`. The effect on the mission mean is negligible:
  99% of pixels changed by less than ±0.002 log10 (0.5%).
- Loaders of the daily files drop duplicate times.
- The box cache was cleared, and cruise_maps.py and shelf_check.py were re-run. The
  shelf-check conclusions are unchanged.
- The 8-day anomalies and plume_drivers.py were re-run.
- Copernicus Marine subsets select strictly inside the range and are not affected
  (checked: no duplicated times in the DUACS and wind files).

**Cruise composites** (`scripts/chl_cruise.py`, `figures/chl_cruise/`). For each cruise:
- the geometric-mean chl over the cruise days, and its anomaly from the mission mean,
  with the 1.6× plume threshold outlined;
- daily chl and anomaly maps for the cruise ±3 days.

Composite coverage was 79–96%. The daily maps show the plume dynamics. For example, during
REACH4 the mid-shelf plume (84–85W) was strongest on 26 Feb and 1 Mar, moved west
toward 85W by 3 Mar, and had weakened by 6 Mar.

**Started:** `chl_8day_record.py` (2002–2024 8-day composites) and `get_wind_record.py`
(daily wind box means 2002+) for the full-record plume analysis (`plume_record.py`).

---

## 2026-12-18 (later): rivers, wind and plume drivers, first look

**Rivers.** The nine rivers are the ones on the REACH Grafana dashboard (InfluxDB `disch`,
region REACH; the PI loaded them by hand from USGS). They are now pulled straight from
the USGS Water Data OGC API (`scripts/get_rivers.py`; no key). Gauge numbers are my
choice, pending the PI's list. Over the last 2 years against the dashboard series:

- Mississippi 07374000, Pearl 02489500, Alabama 02428400, Escambia 02375500 and
  Choctawhatchee 02366500 match exactly (r = 1.00).
- Apalachicola 02358000 (ratio 0.91, r 0.84), Pascagoula 02479000 (0.69, 0.89),
  Suwannee 02323500 (0.98, 0.97) and Tombigbee 02469761 (1.09, 0.97) do not. The
  dashboard probably uses other gauges for these; to be replaced with the PI's numbers.

**Wind.** Copernicus Marine L4 hourly wind, 0.125° (`cmems_obs-wind_glo_phy_nrt_l4_0.125deg_PT1H`,
from 2024-06-13), downloaded for the box with `scripts/get_wind.py`, then averaged to daily
means. The product has values over land, so the averaging boxes are open water only. The
WFS along-shelf component points toward 160° (SSE, downcoast).

**Plume metrics** (`scripts/plume_drivers.py`). A plume pixel is an 8-day anomaly ≥ 0.2. For
each region the metric is the share of the cloud-free area that is plume, computed when at
least 50% of the region is clear. The regions are WFS (10–200 m, east of 85.4W), NW shelf
(10–200 m, west of 85.4W) and offshore (deeper than 200 m). The WFS southern extent is the
southernmost latitude of plume patches that reach north of 29N.

First look (Jan 2025 to Nov 2026; `figures/chl_plume/drivers_timeline.png`):

- **NW shelf.** The plume was large in May–Aug 2025, a wet year: the Mississippi and the
  Mobile rivers were 1.5–3× normal in Mar–Jul 2025. It was large again in Jun–Aug 2026,
  after a June 2026 pulse in the Pearl, Pascagoula and Mississippi. NW shelf plume fraction
  is correlated with Mississippi discharge 3 periods (24 d) earlier (Spearman 0.69), and
  with the Mobile and Panhandle rivers 5–6 periods (40–48 d) earlier.
- **WFS.** Plume events occurred in Jan–Feb 2025, Jan–Mar 2026 (REACH4) and Oct–Nov 2026,
  during the winter cold-front season. Downcoast (SSE) winds were frequent, and discharge
  was low. In 2026 all the eastern rivers were 0.25–0.5× normal from Oct 2025 to May 2026.
  So in these two years the WFS anomalies follow wind and season more than river
  discharge. WFS plume fraction is correlated with WFS wind speed (0.47, lag 0) and
  negatively with discharge.
- **Caveats.**
  - Winter WFS highs on the shallow shelf may partly be resuspension or CDOM affecting OC3
    chl. This should be checked with Rrs 667/671, Kd and in-situ pigments.
  - The southern-extent metric jumps when the inshore coastal band connects southward;
    treat it as indicative.
  - All drivers and metrics share the seasonal cycle, and 88 periods give few
    independent samples. The correlations are descriptive, not a test.
- Next: run the plume metrics over the full MODIS record (2002–2026). That gives enough
  years to separate discharge from wind and season, and to place 2025–2026 among other
  years. It needs the 8-day composites, either from ERDDAP once they are posted or
  rebuilt from the daily files (about 2.5 h).

---

## 2026-12-18: straylight and plume threshold decided

- PI decision: keep STRAYLIGHT_MASK levels 0 and 1 (`plume.straylight_keep: [0, 1]`).
- PI decision: plume mask threshold 0.2 in log10 anomaly (1.6× the mission mean),
  `plume.anom_threshold`.
- Next: compare the plume with wind and river discharge. The PI has a dashboard listing
  the rivers of interest along the Gulf coast.

---

## 2026-12-17 (latest): mission climatology, straylight test, first plume images

**Mission climatology** (`scripts/chl_mission_clim.py`): every daily MODIS-Aqua image on
ERDDAP (`moda_oc_1d_gom`, 2002-07-04 to 2026-12-16, 8,898 days), REACH box. Per pixel the
mean of log10(chl) is kept separately for STRAYLIGHT_MASK 0, 1 and 2, so the three screenings
(clean [0], no2 [0,1], all [0,1,2]) come from one download. Run time about 2.5 h.
File: `data/products/chl/modis_chl_mission_clim.nc` (not in git).

**Straylight test** (`scripts/straylight_test.py`; table
`data/products/chl/straylight_test_summary.csv`; figures in
`figures/chl_plume/straylight_test/`):

| Test | Shelf | Offshore |
|---|---|---|
| Share of valid obs. at level 1 (mixed), mission | 18% | 21% |
| Share at level 2 (straylight only), mission | 19% | 30% |
| Paired bias, level 1 − level 0 (same pixel, same 8 days), 2025+ | −0.010 (−2%) | −0.014 (−3%) |
| Paired bias, level 2 − level 0 | −0.023 (−5%) | −0.016 (−4%) |
| Mission mean shift, no2 − clean | −0.005 | −0.011 |
| Mission mean shift, all − clean | −0.012 | −0.016 |

Box coverage in 2025+ (median share of box pixels with data): daily 10% (clean), 16% (no2),
23% (all); 8-day 77%, 89%, 96%.

Reading:
- The biases are small (a few percent) compared with plume anomalies of 2× or more,
  and the interquartile range of the paired differences (about ±0.1) is the same as
  ordinary day-to-day variability.
- Level 2 is most common offshore and to the south (up to about 45% near 26N). In clear
  water it adds isolated high and low pixels (speckle), visible in the REACH2 and REACH7
  "all" maps. Level 1 shows no such pattern.
- The large-scale anomaly patterns are the same under all three screenings.
- Dropping level 1 costs a lot of coverage: the REACH7 8-day period falls from 78% to 57%.

**Provisional choice: keep levels 0 and 1** (`plume.straylight_keep: [0, 1]`). This is the
same rule as the pipeline's own climatology. It is left for the PI to confirm, and changing
it means a one-line edit and a 2 min re-run.

**First plume images** (`scripts/chl_plume_8day.py`; 88 periods, 2025-01-01 to 2026-11-25;
`figures/chl_plume/`):
- REACH4 (Mar 2026): a band of 2–3× chl on the mid-shelf, around 84–85W, from about 29.3N
  south to 27.5N, with lower chl inshore. This is the shape of the spring plume (Gilbes et al.).
- REACH5 (late Apr 2026): chl below the mean almost everywhere (0.3–0.5×). Spring 2026 stayed
  low until June.
- REACH6 (Aug 2026): high chl (over 5×) in the northwest and along the shelf edge from the
  DeSoto Canyon to the south, reaching S18–S21. This is probably water from the Mississippi
  side, which needs checking with salinity and CDOM.
- REACH7 (Sep 2026): patchy highs, including the Big Bend.
- REACH2 and REACH3 (autumn 2025): weakly below the mean.
- Still open: the plume mask threshold, and the link to river discharge and wind.

---

## 2026-12-17 (late): direction for publications

- PI decision: papers focus on the REACH project. Targets are paper A (physical-biological
  setting of the REACH stations) and paper C (biological response). No stand-alone
  methods paper; eddy-detection checks go into supporting material.
- New theme: the West Florida Shelf chlorophyll plume (Gilbes et al. 1996, 2002; PDFs in
  the repo root). Detect it from 8-day chl composites minus a mission (2002–present MODIS)
  climatology, as the PI already does, and record when it covers REACH stations.
- REACH will have CTD casts at every station, phytoplankton absorption and pigments,
  zooplankton taxonomy and acoustics. Moorings have ADCP and CTD for 2025–2026.
- Plan and open questions: `docs/roadmap_publication.md`.

---

## 2026-12-17 (night): shelf check of PET eddies, and PET maps for each cruise

### Shelf check (`scripts/shelf_check.py`, pet env)
Targets: every robust tracked eddy whose effective contour covered a site shallower
than 300 m during a cruise: CL398 (REACH3), AL468 and CL511 (REACH4), CL627 (REACH5).
Tests, per eddy, over the cruise window:
- DUACS mapping error (`err_sla`) inside the contour, against the PET amplitude.
- SWOT KaRIn passes (cruise ± 3 days): median SSHA inside the contour minus a ring at
  R–2R; the same difference from DUACS SLA on those pixels; pixel correlation.
- SST and chl window medians as anomalies from the median of all box pixels at the same
  depth (removes the cross-shelf gradient), inside minus ring.
Output: `data/products/eddies/shelf_check.csv`, `figures/shelf_check/<track>_<cruise>.png`.

| Track | Window amplitude | DUACS error | SWOT in−ring (cm) | SST in−ring | log chl in−ring | Verdict |
|---|---|---|---|---|---|---|
| CL398 cyclone, REACH3 (C24, S15, S16) | 1.4 cm, R 35 km | 2.3 cm | no usable pass | −0.15 °C | −0.01 | not supported |
| AL468 anticyclone, REACH4 (C25, S10) | 3.3 cm, R 68 km | 1.5 cm | −9.8, +2.5 (r −0.02, 0.82) | +0.29 °C | −0.03 | not an eddy: banana-shaped warm band wrapped round cyclone CL545 |
| CL511 cyclone, REACH4 (C24, C26, S14–S17) | 2.0 cm, R 46 km | 1.4 cm | +6.6, −3.6 (r 0.19, 0.44) | −0.48 °C | +0.02 | not supported |
| CL627 cyclone, REACH5 (S01, S02) | 1.2 cm, R 40 km | 1.2 cm | +2.0 (r −0.49) | +0.12 °C | +0.12 | not supported |

Findings:
- Over the cruise windows these eddies are 1–3 cm, the same size as the DUACS mapping
  error. They pass the robust threshold on some days only.
- SWOT over the shelf has pass-to-pass offsets and cross-swath gradients of ±10 cm
  (residual tides, wind set-up, barotropic signals), so it cannot confirm or refute a
  1–3 cm feature. The SWOT signs disagree between passes.
- The SST and chl patterns follow the isobaths (cross-shelf bands), not the PET contours.
  The −0.48 °C under CL511 is part of a cold band along the 50–200 m isobaths that
  extends well outside the contour.
- Conclusion: treat PET detections over the shelf as unconfirmed. Deep-water eddies
  (AL279, AL538, CL545, the Loop Current eddy AL573) are clear in SST/chl and DUACS.
- Config: `eddies.shelf_depth_m: 200` (eddy centre shallower = unconfirmed) and
  `eddies.unconfirmed_tracks: [CL398, CL511, CL627, AL468]`. Site statistics in
  `site_eddy_daily.csv` are not yet changed by this; filter on these when using them.

### Cruise maps (`scripts/cruise_eddy_maps.py`, pet env)
`figures/cruise_eddy_maps/<cruise>.png` and `all_cruises.png`, zoomed to 27–30.6 N,
88.4–83.2 W: window-mean DUACS ADT and currents, PET effective contours each cruise day
(thin) and on the middle day (bold), centre paths, stations and moorings.
Robust eddies on the middle day:
- REACH2: AL279 (12 cm) over S11/S12; cyclone CL317 (14 cm) in the SW corner.
- REACH3: AL279 (16 cm, larger, moved NW over S11/S12/S19); CL317 (17 cm) SW.
- REACH4: cyclone CL545 (7 cm) over S11; cyclone CL436 (18 cm) to the west;
  unconfirmed AL468, CL511, CL524.
- REACH5: AL538 (5 cm on the middle day) over S11–S13.
- REACH6: Loop Current eddy AL573 (38 cm, R 143 km) in the SW corner, west of all sites;
  unconfirmed AL637 on the WFS edge.
- REACH7: AL573 (53 cm) SW; cyclones CL785 (11 cm) and CL788 (6 cm) on its NE flank,
  CL788 near S19/S20.

---

## 2026-12-17 (evening): py-eddy-tracker detection, tracks, and eddies at the sites

### Set-up
- **Separate conda environment `pet`** for py-eddy-tracker (PET), described in
  `environment-pet.yml`.
  - The PyPI release (3.6.1, 2022) pins numpy < 1.23 and would have downgraded numpy,
    matplotlib, SciPy, netCDF4 and numba in the main environment.
  - Instead, PET is installed from GitHub commit `229543f` with `--no-deps`, on top of
    conda-forge packages (numpy 1.26.4, numba 0.68.1, matplotlib 3.7.3, netCDF4 1.7.5).
  - The main environment is unchanged.
  - Note: cartopy in the main environment was already broken (built for numpy 1.x,
    while numpy 2.4.6 was installed 2026-11-05). Not touched.
- **Altimetry domain widened** to 15–31 N, 98–75 W (whole Gulf, Yucatán Channel, NW
  Caribbean), because the 700 km high-pass filter needs room. DUACS was re-downloaded:
  716 days to 2026-12-17, 128 × 184 grid. SWOT keeps its own domain (22–31 N, 92–80 W,
  `config.yaml: swot.domain`); no SWOT re-download was needed.

### Method (`config.yaml: eddies`; META3.2-like)
- `scripts/detect_eddies.py`:
  - DUACS ADT, Bessel high-pass at 700 km.
  - Closed contours every 0.2 cm, shape error ≤ 70%, 5–2000 grid cells.
  - The speed contour comes from DUACS `ugos`/`vgos`.
  - Writes 716 days × 2 polarities to `data/products/eddies/detect/` (179 MB).
  - About 1 s per day.
- `scripts/track_eddies.py`:
  - PET tracking (the code behind `EddyTracking`), minimum 10 days, up to 3 missed
    days bridged.
  - Result: 775 anticyclone and 932 cyclone tracks of ≥ 10 days, median length about
    21–22 days, longest 396 days (anticyclone) and 321 days (cyclone).
  - PET logs "High number of conflict" warnings (several candidate matches between
    days). This is common in PET; not yet investigated.
- **PET longitudes are 0–360°.** Scripts convert them to −180–180°.
- `scripts/eddy_sites.py`, for every day and every site (23 stations + 4 moorings):
  - Whether the site is inside an eddy's effective contour and its speed contour.
  - That eddy's polarity, track, amplitude, radius and speed.
  - The nearest robust eddy of each polarity.
  - "Robust" = amplitude ≥ 2 cm **and** effective radius ≥ 40 km. Smaller or weaker
    DUACS detections are likely artefacts (Remote Sens. 17:1665).
  - Outputs (git-ignored, regenerate with the script):
    `data/products/eddies/site_eddy_daily.csv` (19,332 rows),
    `data/products/eddies/cruise_site_summary.csv`, and
    `figures/eddy_sites_timeline.png`.
- Check on 2025-11-22 (REACH3): PET finds the anticyclone at 27.73 N, 86.70 W
  (amplitude 16 cm, effective radius 96 km, speed radius 54 km, speed 0.38 m/s) and the
  cyclone at 26.80 N, 88.30 W (17 cm). Both match the cruise maps. Weak (0.5–1.6 cm),
  small (15–56 km) detections over the shelf are kept, but flagged as not robust.

### Results
- Fraction of 2025–2026 days a site is inside a robust eddy rises with depth:
  - Shelf sites (< 60 m): 0–4% of days.
  - Shelf break and upper slope (150–270 m): 2–9%.
  - Slope and deep sites: S11 (557 m) 15% anticyclone + 12% cyclone; S12 (3029 m) 23%
    anticyclone; S19 (1125 m) 18% anticyclone.
- **Cruises with stations inside robust eddies:**

| Cruise | Sites inside | Eddy (track) |
|---|---|---|
| REACH2 | S11, S12 (all 8 days) | Anticyclone **AL279** |
| REACH3 | S12 (7/7 days), S11 (3), S19 (1) | Same **AL279**. It lasted 96 days (2025-09-08 to 12-12), formed near 26.7 N, 85.8 W, drifted NW to 27.8 N, 86.5 W, amplitude up to 19 cm, typical effective radius 82 km. |
| REACH3 | S15, S16, C24 (2 days) | Shelf cyclone CL398 (≤ 3 cm, radius about 34 km): marginal, treat with caution |
| REACH4 | S13 (7), S10/C25 (4), S18 (1) | Anticyclone AL468 (31 days, ≤ 4 cm, radius about 43 km): weak |
| REACH4 | S11 (7 days) | Cyclone CL545 (24 days, ≤ 8 cm) |
| REACH4 | S14, S16, S17, C24, C26 (4), S15 (1) | Shelf/upper-slope cyclone CL511 (53 days, ≤ 4 cm, radius about 36 km): marginal |
| REACH4 | S05 (3 days) | Anticyclone AL470 (≤ 6 cm) |
| REACH5 | S11, S12, S13 (8 of 10 days) | Anticyclone **AL538**: 73 days (2026-04-24 to 07-05), ≤ 14 cm, radius about 69 km |
| REACH5 | S18, S21 (3); S01, S02 (1) | Cyclones CL606 (≤ 5 cm), CL627 (≤ 2 cm): weak |
| REACH6 | S05 (1 day) | Cyclone CL747 |
| REACH7 | S20 (3 days) | Cyclone CL788 |

- The REACH6/7 Loop Current eddy (about 27 N, 88 W) stayed **west of all sites**. No
  station was inside it.
- Caveat: DUACS (0.125°, with coastal altimetry issues) is least reliable over the
  shelf. The marginal shelf cyclones (CL398, CL511, CL627) need checking against SWOT,
  SST and chlorophyll before being believed. The mooring data, if available, would be
  the best test.

### Next steps (proposal)
1. Check the shelf and upper-slope detections (CL398, CL511, AL468) against SWOT
   passes and daily SST and chlorophyll.
2. Add PET eddy outlines (effective and speed contours) to the cruise maps.
3. Optionally run the same detection on SWOT swaths, to find smaller eddies.

---

## 2026-12-17 (later): First look: cruise maps; sensors, sites, SWOT corrections

### Updates from the PI
- **VIIRS-SNPP is deprecated.** NOAA-20 and NOAA-21 VIIRS ocean color and SST will be
  added to ERDDAP after PACE and OLCI. SNPP data through Nov 2026 is still used for
  these tests.
- Sampling sites are now in the repo:
  - `REACH_station_locations_vDB.xlsx`: 23 stations, S01–S23.
  - `REACH_buoy_locations_vDB.xlsx`: 4 moorings, C23–C26. They sit at stations S09,
    S16, S10 and S17.
  - There are 2 surface and 2 subsurface moorings. Which is which is not in the file.
    Mooring data belongs to others; the PI will ask about access.
- The PI noted that much of the study area is West Florida Shelf, where fewer eddies are
  expected. By station depth:
  - 10 of 23 stations are on the shelf (< 200 m): S01, S02, S03, S07, S08, S09, S15,
    S16, S22, S23.
  - 13 are on the slope or in deep water (209–3029 m, around DeSoto Canyon): S04, S05,
    S06, S10–S14, S17–S21. Slope and deep stations can be reached by mesoscale eddies,
    including Loop Current eddies.
- The PI has no strong view on MGET/Okubo-Weiss. The 2026-12-17 proposal stands:
  closed SSH contours as primary, Okubo-Weiss as a diagnostic.

### New code
- `scripts/common.py`: shared helpers.
  - `fetch_box` (one ERDDAP request for a short window at full resolution, cached in
    `data/raw/box/`)
  - `load_sites`, `load_duacs`
  - `swot_passes`: keeps only the newest version of each pass (`_02` over `_01`).
  - `swot_ssha`
  - `okubo_weiss`
- `scripts/get_bathymetry.py`: ETOPO1 (NOAA CoastWatch ERDDAP `etopo180`) to
  `data/raw/etopo1.nc`.
- `scripts/cruise_maps.py`: one 4-panel map per cruise, written to
  `figures/cruise_maps/<cruise>.png` plus `summary.csv`.
  - A: night SST median over the cruise window
  - B: log chlorophyll median
  - C: DUACS ADT, currents and Okubo-Weiss
  - D: SWOT passes
  - All panels: isobaths, stations and moorings.
  - Real pixels only. VIIRS bias removed before merging: −0.20 °C for SST, −0.015 in
    log10 chlorophyll.
- `figures/` is git-ignored; regenerate with the scripts.

### SWOT L2 lessons (important)
- **`ssha_karin_2` on its own is not usable.** With quality flag 0 it still spans
  ±1.8 m (2–98th percentile), because of cross-swath tilts. Add **`height_cor_xover`**
  (crossover calibration correction, flag 0). The result spans about ±0.3 m, which is
  realistic. This is implemented in `common.swot_ssha`, which also drops pixels within
  10 km of the coast.
- **Duplicate passes:** 23 of 769 cycle/pass pairs have two files (`_01` and `_02`
  product counter, i.e. reprocessed). The reader keeps the highest counter.
- Remaining issue: offsets of about 0.1–0.3 m between neighbouring swaths, especially
  over the shelf (e.g. REACH2, REACH7). Likely leftover calibration error plus
  differences in pass time. Some may be real seasonal steric height (high in Sep–Oct).
  Treat swath-to-swath level differences with caution. Gradients within a swath are
  more reliable. SWOT L3 would mostly fix this.

### What the maps show (exploratory)
| Cruise | SWOT passes | ADT range in box | Notes |
|---|---|---|---|
| REACH2 (Oct–Nov 2025) | 9 | 83 cm | Anticyclone at about 27.7 N, 86.3 W, between S11/S12 and S05/S06. Seen in DUACS, SST (warm core), low chlorophyll and a SWOT high. Cyclone to its west. |
| REACH3 (Nov 2025) | 5 | 41 cm | Same anticyclone near 27.7 N, 86.7 W, with S12 on its edge. Warm SST core and a SWOT positive over it. Cyclone at about 27 N, 88.3 W. |
| REACH4 (Mar 2026) | 9 | 76 cm | Loop Current or a large eddy along the SW corner (26–27 N, 88–87 W). Cyclone at 28 N, 88 W. Smaller features around S11–S13. Strong winter SST front along the shelf break. |
| REACH5 (Apr–May 2026) | 12 | 60 cm | Cyclone at about 26.3 N, 85.7 W, seen in DUACS, SWOT (strong negative) and SST (cool core). Small anticyclone near S12. |
| REACH6 (Aug 2026) | 3 (barely in box) | 109 cm | Large Loop Current eddy at about 27.3 N, 88 W (ADT > 1.1 m), west of S19/S20 and S12. Very clear low-chlorophyll core. SST contrast is weak in summer (about 1 °C range). |
| REACH7 (Sep 2026) | 8 | 112 cm | Same Loop Current eddy at about 27 N, 88.5 W. Clear in chlorophyll. Weak SST contrast. |

- **Mesoscale eddies reach the slope and deep stations in every cruise.** S11, S12,
  S19 and S20 are the most often affected. Over the shelf, DUACS shows only weak
  currents, and the Okubo-Weiss contours there are scattered small blobs, i.e. noise.
  This confirms the noise concern from 2026-12-17.
- **Chlorophyll** shows eddy cores best in summer, when SST contrast vanishes. **SST**
  shows them best in winter and spring.
- **DUACS and SWOT agree** on the large features (REACH2/3 anticyclone, REACH5
  cyclone, REACH6/7 Loop Current eddy).

### Next steps (proposal)
1. Run py-eddy-tracker on DUACS (daily, 2025–2026, download domain) to get eddy
   outlines and tracks. Report distance from each eddy to each station and mooring.
2. Look for smaller features in SWOT (smoothed, within each swath) and in daily SST and
   chlorophyll fronts on the slope and shelf break.
3. DINEOF later, once NOAA-20/21, PACE and OLCI are available.

---

## 2026-12-17: New MODIS + VIIRS ocean color and SST live; eddy detection method

### New datasets (all `moda_v2`, 1/96° whole-Gulf grid, with `_clim` and `_anom` layers, back to 2002/2012)
| config key | Dataset ID | Variable | 2025+ on server |
|---|---|---|---|
| `chl_modis` | `moda_oc_1d_gom` | `chlor_a` (also `chlor_a_anom_log`, Kd_490, nflh, ...) | 710 days, to 2026-12-16 |
| `chl_viirs_snpp` | `vsnpp_oc_1d_gom` | `chlor_a` | 657 days, to 2026-11-01 |
| `sst_modis` | `moda_sst4_1d_gom` | `sst4` (night, 4 µm) | 714 days, to 2026-12-16 |
| `sst_viirs` | `vsnpp_sstn_1d_gom` | `sst` (night, 11 µm NASA SST, `qual_sst` ≤ 1) | 654 days, to 2026-11-02 |

- `coverage_check.py` now downloads in 60-day chunks. A two-year request for the ocean
  color datasets returned HTTP 504. Chunks are cached, so an interrupted run resumes.
- PACE and OLCI have no new-pipeline products yet. `chl_pace` still points at the
  legacy grid as a placeholder.

### Coverage over the box (stride 4; full table in `docs/data_inventory.md`)
| | MODIS | VIIRS-SNPP | MODIS + VIIRS |
|---|---|---|---|
| Chl daily median | 0.23 | 0.50 | **0.62** |
| Chl days < 5% | 191 of 710 | 48 of 657 | 28 of 654 |
| SST daily median | 0.45 | 0.48 | **0.61** |
| SST days < 5% | 54 of 714 | 33 of 654 | 17 of 654 |

- Sensor agreement on matched pixels:
  - Chl: log10(VIIRS/MODIS) median +0.015 (IQR 0.113).
  - SST: VIIRS − MODIS median **+0.20 °C** (IQR 0.57 °C). Different algorithms
    (11 µm NASA SST vs 4 µm SST4). Correct this offset before merging.
- MODIS+VIIRS daily median per cruise, Chl / SST:

| Cruise | Chl | SST |
|---|---|---|
| REACH2 | 0.71 | 0.56 |
| REACH3 | 0.82 | 0.86 |
| REACH4 | 0.74 | 0.76 |
| REACH5 | 0.52 | 0.57 |
| REACH6 | 0.65 | 0.86 |
| REACH7 | 0.41 | 0.65 |

### Colleague advice (`../Eddy_detection_notes.md`): MGET / Okubo-Weiss
- MGET (Marine Geospatial Ecology Tools) detects eddies from altimetry using the
  **Okubo-Weiss parameter** W = s_n² + s_s² − ω² (strain squared minus vorticity
  squared), computed from geostrophic velocities. Eddy cores are where W is strongly
  negative, typically W < −0.2 σ_W (Isern-Fontanet et al. 2003).
- It works on the same part of the problem as our plan, detecting eddies from altimetry,
  and from the same input: the DUACS `ugos`/`vgos` we already have.
- The paper the colleague cites (Remote Sensing 17:1665, 2025, NW Pacific, conventional
  altimetry + SWOT) does **not** use Okubo-Weiss:
  - It uses **py-eddy-tracker closed SSH contours** on conventional maps and on SWOT L3
    Expert, and criticises Okubo-Weiss in its introduction.
  - Settings: high-pass filter at 300 km, contour step 0.4 cm, minimum 8 pixels, shape
    error ≤ 70%.
  - Smallest SWOT eddies reported: radius about 2–8 km, which the authors cannot confirm
    are real. Conventional-map eddies below about 40 km radius or 1–2 cm amplitude are
    likely artefacts.
- **Decision (proposed, for PI review):**
  - Primary detection: py-eddy-tracker closed contours. Reasons:
    - Okubo-Weiss uses second derivatives of SSH, so it is noisy, especially on 2 km
      SWOT data.
    - Its threshold is arbitrary, and it tends to split eddies into pieces.
    - Closed contours give an outline, an amplitude and a track, and match the AVISO
      META atlas we will validate against.
  - **Also compute Okubo-Weiss maps** from DUACS (and from SWOT after smoothing) as a
    diagnostic layer, to compare with the closed-contour eddies and to plot on
    cruise maps.
  - Do it all in Python. MGET is an ArcGIS toolbox, and our pipeline runs in Python on
    macOS.
- The paper's use of **SWOT L3** strengthens the case for an AVISO account (open
  question from 2026-12-14).

---

## 2026-12-15: First new-pipeline product: MODIS-Aqua night SST4

- `moda_sst4_1d_gom` is live: daily night SST4 at 1/96°, whole Gulf, 2025-01-01 to
  2026-12-14. It is in `config.yaml` as `sst_modis`. VIIRS ocean color and SST are in
  process.
- **The new grid is 1/96°** (0.0104167°), with cell edges exactly on 89 W, 81.5 W, 26 N
  and 31 N. The box is 720 × 480 cells. `region.lon_min` is now −89.0 (it was −88.99,
  set for the legacy grid).
- Fixed `coverage_check.py`: each request bound is nudged inward by 0.001°, because ERDDAP
  rounds to the nearest centre and a box edge is equally close to two centres. Before
  the fix it picked the column just east of 81.5 W.
- **SST4 coverage is much better than legacy MODIS chlorophyll:** daily median 0.45
  (vs 0.20), and 54 days under 5% (vs 162). At 8 days the median is 0.94. Every REACH
  cruise has 92–95% of the box observed at least once. Details are in
  `docs/data_inventory.md` section 0.
- Notes for the pipeline team:
  - Quality is fixed at `qual_sst4` ≤ 1, and there is no quality variable. That is
    acceptable for now; a separate quality layer would let the cutoff be changed later.
  - The global attributes give the night pass time two ways: `day_definition` says about
    06–10 UTC, `summary` says about 07–11 UTC.
- Still waiting: new chlorophyll products (VIIRS in process; MODIS, PACE, OLCI) and
  VIIRS SST.

---

## 2026-12-15: Legacy products are being replaced

- The old IMaRS ERDDAP products (`moda_oc_1d_fl`, `vsnpp_oc_1d_fl`, `pace_oc_bgc_1d_fl`,
  and so on) are being **replaced, not kept alongside** the new ones. All ocean color
  and SST will come from the new pipeline on the new Gulf grid.
- The dataset IDs in `config.yaml: erddap.datasets` are placeholders until the new IDs
  exist.
- Expect the old datasets to disappear. Anything needed from them for method
  development has to be downloaded first.
- **Decision: pause ocean color and SST work until the new files exist.** No tuning set
  will be saved from the old server. DINEOF set-up and tuning will use the new products
  directly.
- **When resuming:**
  1. The PI will provide example files (a few consecutive days of each sensor, plus
     weekly and monthly composites if available) in `data/examples/`. Use them to fix
     the grid, box edges and variable names in `config.yaml`, and to write the code
     that reads, subsets and merges the files.
  2. Rerun `coverage_check.py` on the new datasets and update `docs/data_inventory.md`.
  3. Then do DINEOF set-up and tuning, starting with winter 2025 and the fake-cloud check.
- Altimetry (DUACS) and SWOT are already downloaded and do not depend on the new
  pipeline.

---

## 2026-12-15: SST format confirmed

- The new 1 km SST (MODIS, VIIRS) is in progress. It will be on the **same grid as the
  ocean color but cover the whole Gulf**, so it must be subset to the box.
- No code change is needed. The scripts request only `config.yaml: region` from ERDDAP,
  so the server returns just the box, whichever dataset is asked for.
- Grid check on the *old* server: the Florida daily grid (`moda_oc_1d_fl`) is an exact
  subset of the old whole-Gulf grid (`moda_oc_mo_gom`).
- **Correction (same day): the new Gulf grid is slightly different from the old ERDDAP
  grids.** Consequences:
  - Anything computed now on the old grid (coverage statistics, DINEOF test runs) is
    for method development only and must be rerun on the new grid.
  - Code must read coordinates from the data and never assume the old spacing or origin.
  - `region.lon_min = -88.99` was set to fit the old grid's edge. Set it to the new
    grid's first column at or east of 89 W.
  - The new grid becomes the common target. Regrid any sensor delivered on another
    grid (e.g. PACE) to it.
  - Needed from the new pipeline: the grid definition (origin, spacing, size,
    latitude order) and whether ocean color and SST share it exactly.
- When the SST is live, fill in `sst_modis` and `sst_viirs` in `config.yaml`, then
  run `coverage_check.py` for both.

---

## 2026-12-14 (later): Sensors, box, altimetry and SWOT added; moved into FIO_REACH repo

### Decisions
- **Box: 26–31 N, 89–81.5 W for all products.** This follows the area in
  `../Eddy_detection_notes.md` (western edge changed there from 89.5 W to 89 W).
- **Chlorophyll:** merge MODIS-Aqua, VIIRS (SNPP, and NOAA-20/21 when available),
  PACE-OCI, and Sentinel-3 OLCI.
- **SST:** 1 km MODIS and VIIRS SST will come from the new IMaRS scheme. VIIRS SST
  should exist but is missing from the old ERDDAP.
- **Altimetry:** Copernicus Marine DUACS L4 at 0.125° daily, using reprocessed (MY)
  data where available and near-real-time (NRT) after that.
- **SWOT:** include it. The project is NASA-funded, and SWOT is the only altimetry at
  about 2 km. Use NASA PO.DAAC `SWOT_L2_LR_SSH_BASIC_D`.

### Done
- Project moved into the repo as `FIO_REACH/eddies/`. Downloaded data stays out of
  git (`.gitignore`).
- `scripts/get_altimetry.py`: downloaded DUACS for 2025-01-01 to 2026-12-14 (713 days),
  using MY to 2026-05-15 and NRT after.
- `scripts/get_swot.py`: searches PO.DAAC, downloads each pass, keeps only the part over
  the domain, and deletes the full file. 534 passes over the box in 2025–2026.
- Re-measured chlorophyll coverage on the new box (`docs/data_inventory.md`). Merging
  MODIS, VIIRS and PACE raises median daily coverage from 0.20 (MODIS alone) to 0.63,
  and cuts the days unusable for DINEOF from 162 to 14.
- Environment: installed `earthaccess` (0.17.0). It upgraded botocore and broke
  `copernicusmarine`. Fixed by pinning `boto3==1.43.117` and `botocore==1.43.117`; see
  `requirements.txt`.

- SWOT download complete (rerun after a WiFi outage): 801 of 802 passes saved, 564 MB,
  0 failed. One pass had no lines inside the domain.
  - 19 passes have all-NaN `time`. Treat them as suspect until checked.
  - 471 passes have at least one pixel inside the product box with `ssha_karin_2`
    finite and `ssha_karin_2_qual == 0`.
  - Time units are seconds since 2000-01-01 (stored undecoded).

### Findings
- **OLCI on the old ERDDAP covers South Florida only** (24–26.25 N). It needs an NE Gulf
  product on the new server.
- The **PACE grid is 0.00898°**, not the 0.00909° of MODIS and VIIRS. Regrid PACE to the
  MODIS grid before merging.
- Ocean color on the old server ends in early Aug 2026, so REACH6 and REACH7 are not
  covered yet.

### Open questions
- How should SWOT be used: as eddy detection input on its own, as a check on the DUACS
  eddies, or blended with DUACS? Proposal: (1) detect eddies on DUACS daily; (2) on SWOT
  pass days, detect on SWOT `ssha` in the swath and match the results to DUACS eddies
  and to SST and Chl fronts; (3) report smaller eddies seen only by SWOT as a separate
  class.
- Which SWOT height variable and corrections to use. See `data_inventory.md` section 3.
- Get an AVISO account for SWOT Level 3? It is denoised and cross-calibrated, so it is
  easier to use than Level 2.

---

## 2026-12-14: Project set up, data checked, 8-day question answered

### Decisions so far (from earlier discussion)
- **Goal:** detect eddies in the NE Gulf for 2025–2026 from 1 km MODIS-Aqua SST4 and
  ocean color, served by the IMaRS ERDDAP pipeline (daily, weekly, monthly .nc).
- **No existing product is fine enough.** Existing options, kept as references and
  validation sources:
  - AVISO META4.0 / META3.2 eddy atlas: altimetry-based, ~¼° maps, 1993+
  - SWOT submesoscale eddy dataset (Hou et al., ESSD preprint essd-2026-475,
    Zenodo 10.5281/zenodo.20714410): ~2 km, 2023–2025, but 21-day revisit
  - GOMED drifter-based census (restricted license)
- **Approach (hybrid):**
  1. Front detection (Belkin–O'Reilly or Cayula–Cornillon) on *real* pixels only,
     giving front-probability maps.
  2. Eddy centers, rotation direction and tracks from altimetry using py-eddy-tracker.
  3. SST and Chl fronts refine eddy edges at 1 km. Ring-shaped fronts with no altimetry
     eddy are flagged as submesoscale candidates.
- **Gap filling: DINEOF.** Use it for eddy outlines and visualization, and never as
  the only source of a detection. Every filled file carries a real-vs-filled flag
  and the DINEOF error field. Validate by hiding real pixels with fake clouds.

### Data check (details in `docs/data_inventory.md`)
- The old ERDDAP has daily 1 km MODIS-Aqua and VIIRS-SNPP chlor_a for the box
  through early Aug 2026. **It has no SST4.**
- The daily MODIS Chl is sparse: median 20% of water pixels valid, and 163 of 564
  days under 5%.
- Merging VIIRS-SNPP raises the median daily coverage to 50% and cuts days under 5%
  to 38. The two sensors agree to about 6% in the median.

### Is an 8-day time resolution appropriate? Yes for *outputs*, not for the DINEOF *input*.
- **Run DINEOF on daily images**, after dropping days under 5% coverage. DINEOF
  rebuilds missing pixels from patterns that repeat across many images, so it
  needs many partly cloudy images rather than a few averaged ones. Averaging
  first throws away information and blurs moving features before DINEOF sees them.
- **Report products at 8 days:** composites of the DINEOF daily fields, and
  front probability computed on real pixels only. An 8-day window already gives
  a median of 92% of the box observed at least once (98% with VIIRS).
- **Scale check:** eddies here drift about 2–5 km per day, so an 8-day window smears a
  feature by roughly 15–40 km.
  - Fine for Loop Current eddies and frontal eddies of about 50 km and larger.
  - Too coarse for submesoscale features under about 20 km. For those, use the
    daily DINEOF fields and the daily front masks.
- **7-day vs 8-day:** coverage is nearly the same (median 0.90 vs 0.92). Pick
  whichever the rebuilt pipeline produces, so the products line up. 8-day matches
  NASA OBPG composites; 7-day matches the existing `vsnpp_oc_7d_gom`.
  `config.yaml: composites.window_days` holds the choice (currently 8).

### Open questions
- Will the new server provide **SST4** daily at 1 km on the same grid?
- Can the daily grid extend **west of 89 W** to include the Mississippi delta?
- Use VIIRS-SNPP (and later NOAA-20/21, PACE) alongside MODIS for Chl? This is
  recommended because MODIS-Aqua alone is sparse and the mission is ending.
- Is a Copernicus Marine account available for the DUACS altimetry? The
  `cmems_altimetry` dataset on the old ERDDAP is actually *model* output and ends 2025-05.

### Next steps
1. Download the full-resolution 2025–2026 daily Chl cube for the box
   (MODIS, plus VIIRS if approved).
2. Install DINEOF (GHER, Fortran), and run it on log10(Chl) for one test season
   (winter 2025) with fake-cloud validation.
3. Prototype front detection on real pixels, plus 8-day front probability.
4. Add the altimetry eddy detection, then the SST4 once available.
