# Improving the analysis and the path to REACH publications

*Recommendations, updated 2026-12-17 after discussion with the PI. Background and current
eddy results: [`eddy_primer.md`](eddy_primer.md). Decisions as they are made:
[`LOG.md`](LOG.md).*

## Summary

**Scope.** Every paper focuses on the REACH project: its stations, moorings, cruises and
the biological data collected on them. Satellite products provide the physical and
biological context for the samples. A stand-alone methods paper is **not** a goal; the
eddy-detection checks (e.g. the shelf check) go into supporting material.

**Two physical drivers of variability at the REACH stations:**
1. **Mesoscale eddies** and the Loop Current on the slope and outer shelf (done so far:
   detection, tracking, site timelines, cruise maps).
2. **The West Florida Shelf (WFS) chlorophyll plume**: episodic, mostly spring tongues of
   high-chlorophyll water that extend southward along the shelf from the Big Bend /
   Apalachicola region, and often cross the REACH stations (new; section 2).

Both shape the water each station sampled. The core shared product is a **regime label
for every station on every cruise** (section 4), which links the satellite context to the
CTD, mooring and biological data.

**Target papers:** A (physical-biological context of REACH) and C (biological response:
phytoplankton and zooplankton). See section 6.

**Recommended order of work**
1. Plume detection from 8-day chl anomalies against a mission climatology (section 2).
2. Station-by-cruise regime table combining eddies and plumes (section 4).
3. Long-term context: 1993–present DUACS eddy occupancy and 2002–present plume frequency
   at the REACH stations (section 5).
4. In-situ data as they become available: CTD casts, moorings, biology (section 3).
5. Add sensors (PACE, NOAA-20/21 VIIRS, OLCI, GOES-19 SST) and DINEOF gap filling.
6. Robustness tests (section 7), then write A and C.

---

## 1. The data REACH will have

| Data | Where / when | Role |
|---|---|---|
| CTD casts | every station, every cruise | Water masses (salinity identifies river-influenced plume water), mixed layer and thermocline depth (eddy signature), fluorescence profiles |
| Phytoplankton absorption | stations, cruises | Validates satellite chl and PACE; separates phytoplankton from CDOM (coloured dissolved organic matter) in river-influenced water |
| Phytoplankton pigments (HPLC, high-performance liquid chromatography) | stations, cruises | Community composition: e.g. fucoxanthin (diatoms), alloxanthin (cryptophytes), zeaxanthin (cyanobacteria) |
| Zooplankton taxonomy | stations, cruises | Community response to eddies and plumes |
| Acoustics | cruises (and possibly mooring ADCP backscatter) | Zooplankton and fish distribution in the water column |
| Moorings C23, C24 (subsurface, 45 m, 58 m) and C25, C26 (surface, 209 m, 267 m) | ADCP and CTD, deployment period 2025–2026 | Continuous currents and water properties through and between cruises |
| Satellite: DUACS, SWOT, MODIS/VIIRS SST and chl, later PACE, NOAA-20/21, OLCI | daily, 2025–2026 (and archives) | Eddies, plumes, surface context |

---

## 2. The West Florida Shelf chlorophyll plume (new)

### 2.1 Background (papers in the repo root)
- **Gilbes et al. (1996)**, from CZCS (Coastal Zone Color Scanner) imagery 1979–1986 and a
  March 1992 cruise: an episodic high-pigment plume forms mainly in **spring**, persists
  **1–6 weeks**, and extends **more than 250 km southward** along the shelf from the
  Cape San Blas area. Candidate causes: discharge from local rivers along the NW Florida
  coast; seasonal steric height differences between the shelf and the deep Gulf;
  circulation linked to the Loop Current and upwelling in the De Soto Canyon; discharge
  from the Mississippi and Mobile rivers.
- **Gilbes et al. (2002)**, from a March 1995 cruise and SeaWiFS (Sea-viewing Wide
  Field-of-view Sensor) imagery for March 1998: **diatom blooms off Apalachicola Bay are
  the precursor** of the plume; their nutrient needs, especially **silicate**, can be met
  by **Apalachicola River** discharge, whose influence reaches more than 100 km offshore.
  Evidence of succession: as silicate runs out, diatoms sink and **cryptophytes come to
  dominate offshore**.

These papers set up hypotheses that REACH can test with modern sensors and a full
biological sampling programme: diatom-to-cryptophyte succession along the plume (HPLC
pigments, absorption, PACE), river-water signature (CTD salinity), and the interaction
of the plume with slope eddies and the Loop Current.

### 2.2 Why a single mission climatology
The plume is seasonal, so anomalies from a seasonal climatology (e.g. the 8-day-of-year
`chlor_a_clim` carried in the IMaRS daily products) remove much of the very signal we
want. The PI's approach, adopted here: a **single mission climatology per pixel**, built
from every daily MODIS-Aqua image (2002-07-04 to present), with **no seasonal cycle**.
Each **8-day composite** is compared with it, so the seasonal plume appears as a positive
anomaly.

### 2.3 Implementation
- `scripts/chl_mission_clim.py`: streams the full daily MODIS-Aqua record
  (`moda_oc_1d_gom`, 1/96°, REACH box) from the IMaRS ERDDAP and accumulates, per pixel,
  the mean and standard deviation of log10(chl) over all valid days, kept separately for
  each STRAYLIGHT_MASK level so any screening can be built without downloading again.
  Done: 8,898 days, 2002-07-04 to 2026-12-16.
- Straylight screening (`scripts/straylight_test.py`, results in `docs/LOG.md`
  2026-12-17 latest): levels 1 and 2 bias chl low by only about 3–5% (median), but
  level 2 adds speckle in clear offshore water. Decided (PI, 2026-12-18): keep levels 0 and 1
  (`plume.straylight_keep: [0, 1]`). Also stores per-month
  statistics, so the effect of cloudier months being under-sampled can be checked (a
  month-balanced mean is saved alongside).
- `scripts/chl_plume_8day.py`: 8-day composites for 2025–2026 (NASA standard periods,
  starting day-of-year 1, 9, 17, ...), built from the daily files until the 8-day
  composites are on ERDDAP. Composite = mean of log10 daily chl (a geometric mean,
  consistent with the climatology). Anomaly = composite − mission mean, in log10 units
  (+0.3 = 2×). Outputs: anomaly images per period, a cruise overview, and the anomaly at
  every station and mooring (`site_chl_anom_8day.csv`, timeline figure).
- When the ERDDAP 8-day composites arrive, check whether they are arithmetic means
  (biased high relative to geometric means) before switching.
- **Plume mask** per 8-day period: connected region of anomaly above a threshold (e.g.
  > 0.2 in log10, i.e. 1.6×), attached to the Big Bend / Apalachicola source region and
  elongated along-shelf. Threshold agreed 2026-12-18: 0.2 (`plume.anom_threshold`).
- **Plume metrics** per period: area, southernmost latitude, distance offshore, mean
  anomaly, and **which REACH stations and moorings are inside**.
- **Per-cruise maps**: chl anomaly with the plume outline, PET eddy contours and the
  stations (same style as `figures/cruise_eddy_maps/`).
- **Drivers to line up with plume events**: Apalachicola, Suwannee, Mobile and
  Mississippi river discharge (USGS, U.S. Geological Survey gauges); winds (NDBC buoys);
  shelf circulation (HF radar, moorings); Loop Current position and slope eddies (DUACS).
- **Caveat: CDOM.** In river-influenced water, standard band-ratio chl overestimates
  chlorophyll because CDOM also absorbs blue light. The REACH phytoplankton absorption
  measurements, and PACE's hyperspectral data, can separate the two. This matters for
  claiming "chlorophyll plume" rather than "river water plume".
- **Sensor continuity:** MODIS-Aqua is well past its design life. For 2025–2026 and
  beyond, anomalies from VIIRS, PACE or OLCI need either their own climatologies or a
  cross-calibration to MODIS.

### 2.4 Plume–eddy interaction
The plume runs along the shelf; the eddies and the Loop Current sit offshore of it.
Where they meet, slope eddies can pull shelf water and its chlorophyll offshore (as in
the curved band of warm water wrapped round cyclone CL545 during REACH4), and De Soto
Canyon upwelling can feed nutrients onto the shelf. Showing these interactions at the
REACH stations would be a distinctive result for paper A.

---

## 3. In-situ data

### 3.1 CTD casts (every station)
- Mixed layer depth, thermocline depth and depth of the 20 °C isotherm (or similar)
  inside and outside eddies: tests the satellite eddy classification directly.
- Surface salinity: identifies river-influenced plume water.
- Fluorescence profiles: subsurface chlorophyll maxima that satellites cannot see.

### 3.2 Moorings (ADCP and CTD, 2025–2026)

| Mooring | Type | Depth | Co-located station | What it can test |
|---|---|---|---|---|
| C25 | surface | 209 m | S10 | Upper slope, where eddies come and go. ADCP: do DUACS geostrophic currents match, and does the flow rotate the right way as an eddy edge passes? CTD: thermocline displacement by eddies. |
| C26 | surface | 267 m | S17 | Same as C25. |
| C23 | subsurface | 45 m | S09 | Shelf. Plume passages (salinity, along-shelf flow); whether the shelf "eddies" flagged as unconfirmed are real. |
| C24 | subsurface | 58 m | S16 | Shelf. Cyclone CL511 covered C24 for all of REACH4 and CL398 during REACH3: direct test. |

Analyses once the data are in hand:
- Vector correlation of DUACS (and SWOT, where a pass crosses) geostrophic velocity with
  upper-layer ADCP velocity, after removing tides and inertial motion (e.g. 40-hour
  low-pass).
- Velocity and isotherm-depth composites for days inside / outside robust eddies.
- Along-shelf flow and salinity during satellite-detected plume events.
- ADCP backscatter as a continuous proxy for zooplankton (diel vertical migration),
  linking moorings to the cruise acoustics.

*To agree with the mooring owners: data access, QC (quality control) level, and
co-authorship.*

### 3.3 Public in-situ data
| Data | Source | Use |
|---|---|---|
| Argo float profiles | Argo GDACs (Global Data Assembly Centers) | Profiles inside and outside eddies between cruises |
| Surface drifters | NOAA Global Drifter Program | Surface velocity; looping tracks mark eddies |
| Gliders | GCOOS (Gulf of Mexico Coastal Ocean Observing System) and the IOOS Glider DAC | Shelf and slope sections |
| Moored buoys | NOAA NDBC (National Data Buoy Center); USF COMPS (Coastal Ocean Monitoring and Prediction System) | Winds, surface temperature, currents |
| HF radar | USF and UWF (University of West Florida) WFS HF radar, via IOOS | Hourly surface currents over the shelf: plume transport and shelf eddies |
| River discharge | USGS | Plume drivers |

---

## 4. Station-by-cruise regime table (key shared product)

For every station on every cruise, one row with:
- **Eddy**: inside a robust anticyclone / cyclone (track ID), distance to the nearest
  eddy edge, Loop Current water or not (from `site_eddy_daily.csv`).
- **Plume**: inside the plume mask, chl anomaly at the station, days since the plume
  arrived.
- **Surface context**: SST and chl (and later PACE community indices) at the station.
- **In situ**: CTD salinity, mixed-layer depth, thermocline depth (when available).
- A **regime label**, e.g. *anticyclone*, *cyclone*, *plume*, *plume + eddy edge*,
  *ambient shelf*, *ambient slope*.

This table is what the biological analyses of paper C group by, and what paper A
describes.

**Status (2026-12-21):** built over the cruise windows (`scripts/station_regimes.py`,
`docs/station_regimes.md`). Still to add: the actual sampling date of each station, which
narrows the window to the day of the visit; CTD salinity and mixed-layer depth; and PACE
community indices.

---

## 5. Long-term context

- **Eddies:** 1993–present DUACS eddy occupancy at the REACH stations, by season. Puts
  2025–2026 in context (was it a typical eddy period?).
- **Plume:** 2002–present plume frequency, timing and southward extent from the MODIS
  8-day anomalies. Was 2025 or 2026 a strong plume year? How often does the plume reach
  each REACH station? Updates the CZCS (1979–1986) statistics of Gilbes et al. (1996)
  with two decades of modern data.
- **AVISO META eddy atlas** (Mesoscale Eddy Trajectory Atlas, AVISO/CNES): free for
  research after AVISO+ registration by the PI. Matching it over the overlap period shows
  reviewers that our detection set-up is standard.

---

## 6. Target papers

### A. Physical-biological setting of the REACH stations (recommended first)
*Eddies, the Loop Current and the West Florida Shelf plume as drivers of water-mass and
chlorophyll variability across the REACH sampling grid, 2025–2026.*
- Satellite eddy and plume timelines at each station and mooring; per-cruise maps.
- CTD and mooring evidence for each regime (thermocline displacement in eddies, low
  salinity in the plume, currents).
- The main features of each cruise: anticyclone AL279 (REACH2, REACH3), cyclone CL545
  and the plume season (REACH4, March), anticyclone AL538 (REACH5), Loop Current eddy
  AL573 (REACH6, REACH7).
- Long-term context (section 5); eddy-detection checks in supporting material.
- Candidate journals: JGR Oceans, Continental Shelf Research, Frontiers in Marine Science.

### C. Biological response
*Phytoplankton and zooplankton communities across eddies and the shelf plume on the
West Florida Shelf margin.*
- Phytoplankton: HPLC pigments and absorption grouped by regime (section 4); test the
  Gilbes et al. (2002) diatom-to-cryptophyte succession along the plume; PACE community
  products validated against the REACH pigments.
- Zooplankton: taxonomy and acoustics grouped by regime; diel migration from acoustics
  and mooring ADCP backscatter.
- Eddy-centred and plume-centred composites from gap-filled (DINEOF) satellite data.
- Candidate journals: Progress in Oceanography, Limnology and Oceanography, JGR Oceans,
  Frontiers in Marine Science.

Paper C depends on the regime table from A; the two can be developed together.

---

## 7. Robustness tests reviewers will expect

| Test | Why |
|---|---|
| Sensitivity of eddy detection to the high-pass filter (e.g. 400, 700, 1000 km) and the robust thresholds | Results must not hinge on one choice |
| Sensitivity of the plume mask to the anomaly threshold and the climatology base period | Same, for the plume |
| MY vs NRT DUACS | NRT (near-real-time) maps are used after 2026-05-15; rerun with MY (multi-year, reprocessed) when available |
| Tracking conflicts | PET logs many "conflict" warnings; quantify how many tracks are affected |
| SWOT vs DUACS in deep water | Eddy-by-eddy comparison of edges and amplitudes |
| Satellite chl vs in situ (HPLC chl, absorption) | Especially in river-influenced (high-CDOM) plume water |

---

## 8. More satellite sensors
- **PACE OCI** (Plankton, Aerosol, Cloud, ocean Ecosystem; Ocean Color Instrument):
  hyperspectral; phytoplankton community composition; CDOM separation. Central to paper C
  and a strong NASA angle.
- **NOAA-20 / NOAA-21 VIIRS** (Visible Infrared Imaging Radiometer Suite) and
  **Sentinel-3A/B OLCI** (Ocean and Land Colour Instrument, 300 m): coverage, and
  continuity after MODIS-Aqua.
- **GOES-19 ABI** (Advanced Baseline Imager): hourly SST at about 2 km; large gain in
  cloud-free coverage.
- **AMSR2** (Advanced Microwave Scanning Radiometer 2): 25 km SST through clouds.
- **DINEOF** (Data Interpolating Empirical Orthogonal Functions) gap filling once these
  are on the IMaRS ERDDAP.

---

## 9. Practical points
- **Co-authorship and data terms** for mooring, CTD and biological data, agreed early.
- **Data and code availability:** archive this repository on Zenodo with a DOI at
  submission; cite CMEMS, PO.DAAC, OB.DAAC, IMaRS ERDDAP, USGS and py-eddy-tracker.
- **Funding acknowledgement:** NASA (SWOT and PACE) and FIO.

## 10. Open questions for the PI
- [ ] Mooring data access, QC status, and co-authorship terms.
- [ ] Who holds the CTD, pigment, absorption, zooplankton and acoustic data, and when will
      they be ready? (Project about halfway through, Dec 2026: analysis in progress.)
- [x] Climatology: single mission mean from all daily MODIS images (PI, 2026-12-17).
- [ ] 8-day composites on ERDDAP: when, and arithmetic or geometric mean?
- [ ] What anomaly threshold do you use to call a plume?
- [ ] Register with AVISO+ and request the META atlas?
- [ ] Timeline for NOAA-20/21, PACE and OLCI on the new ERDDAP grid.
- [ ] GOES-19 SST: add to the IMaRS pipeline, or pull directly?
- [ ] Target journals for A and C.

## References
- Gilbes, F., Tomas, C., Walsh, J. J., & Müller-Karger, F. E. (1996). An episodic
  chlorophyll plume on the West Florida Shelf. *Continental Shelf Research*, 16(9),
  1201–1224. (PDF in repo root.)
- Gilbes, F., Müller-Karger, F. E., & Del Castillo, C. E. (2002). New evidence for the
  West Florida Shelf Plume. *Continental Shelf Research*, 22, 2479–2496. (PDF in repo root.)
- Gaube, P., McGillicuddy, D. J., Chelton, D. B., Behrenfeld, M. J., & Strutton, P. G.
  (2014). Regional variations in the influence of mesoscale eddies on near-surface
  chlorophyll. *Journal of Geophysical Research: Oceans*, 119, 8195–8220.
- Pegliasco, C., et al. (2022). META3.1exp: a new global mesoscale eddy trajectory atlas
  derived from altimetry. *Earth System Science Data*, 14, 1087–1107.
- Further references: `eddy_primer.md`, section 10.


## Update 2026-12-19: plume over the full MODIS record
See `docs/LOG.md` (2026-12-19) and `figures/chl_plume/record/`.
- The WFS plume metric peaks in winter. River discharge (Suwannee, Apalachicola) and downcoast
  wind each explain part of the variability, with the seasonal cycle removed.
- 2025 was the weakest WFS plume year of the record. 2026 had above-normal WFS plumes
  despite record-low spring discharge.
- For paper A, 2025 and 2026 are good contrasting years: in 2025 the Mississippi side was wet
  and the WFS weak; in 2026 the eastern rivers were dry, the WFS was wind-driven, and the
  Mississippi water reached the deep stations during REACH6.
- Next: a shape-based plume mask to isolate the Gilbes spring tongue, and a test of the
  winter shelf highs against Rrs 667/671 and in-situ pigments.

## Update 2026-12-19 (later): tongue and optics
See `docs/LOG.md` (2026-12-19 later), `figures/chl_plume/tongue/` and `figures/chl_plume/optics/`.
- The Gilbes tongue is real but a winter (Jan–Mar) feature in this record, tied to downcoast
  wind, not discharge. 2026 had an unusually high count (8 periods); REACH4 sampled a 260 km tongue.
- Fluorescence supports the mid-shelf winter highs and the tongue (phytoplankton). Inner-shelf
  winter highs look like sediment; spring shelf highs look like CDOM.
- For paper C: use nFLH alongside OC3 chl, and treat spring OC3 river plumes as CDOM-affected
  until REACH pigments say otherwise. Autumn high-nFLH water on the WFS points at *K. brevis*.
- Next: REACH HPLC/chl and CDOM samples against the satellite classes; FWC *K. brevis* counts
  against the autumn high-R areas; confirm gauges with the PI and re-run the driver scripts.

## Update 2026-12-21: station time series
See `docs/LOG.md` (2026-12-21 later) and `figures/site_timeseries/`.
- For paper A: REACH2–5 sampled low-chl conditions (REACH5 in the lowest 10% of its season);
  REACH6–7 sampled the slope after the July 2026 Mississippi-water bloom (chl percentile 60–90).
  Most cruises were warm (REACH4 +1.0–1.3 °C).
- Long-term: SST +0.3–0.4 °C per decade at all stations (robust to Aqua's orbit drift); no
  significant chl trend.
