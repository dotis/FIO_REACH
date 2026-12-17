# Improving the eddy analysis and the path to a publication

*Recommendations as of 2026-12-17. Background and current results:
[`eddy_primer.md`](eddy_primer.md). Decisions as they are made: [`LOG.md`](LOG.md).*

## Summary

The eddy analysis now rests entirely on satellites: DUACS gridded altimetry, checked
against SWOT, SST and chlorophyll. The biggest single improvement, and the one a
reviewer will ask for first, is **independent in-situ validation**: the REACH moorings,
the REACH cruise data, and public in-situ data. More satellite sensors and a longer
altimetry record then turn a case study into statistics.

Recommended order:
1. Public in-situ data and the 1993–present DUACS climatology (no dependencies; can start now).
2. Request mooring and cruise data (needs the PI and data owners).
3. Request the AVISO META eddy atlas (needs a free AVISO+ registration by the PI).
4. Add sensors (PACE, NOAA-20/21 VIIRS, OLCI, GOES-19 SST) as they reach ERDDAP; DINEOF gap filling.
5. Robustness tests (section 4).
6. Write paper A (section 5).

---

## 1. Validation with in-situ data (highest priority)

### 1.1 REACH moorings (if access is granted)
Moorings give continuous records at fixed points, which is what the daily site-by-eddy
timeline (`data/products/eddies/site_eddy_daily.csv`) should be tested against.

| Mooring | Type | Depth | Co-located station | What it can test |
|---|---|---|---|---|
| C25 | surface | 209 m | S10 | Upper slope, where eddies come and go. ADCP: do DUACS geostrophic currents match, and does the flow rotate the right way as an eddy edge passes? Temperature at depth: thermocline pushed down by anticyclones, lifted by cyclones. |
| C26 | surface | 267 m | S17 | Same as C25. |
| C23 | subsurface | 45 m | S09 | Shelf. Tests directly whether the shelf "eddies" flagged as unconfirmed are real. |
| C24 | subsurface | 58 m | S16 | Shelf. Cyclone CL511 covered C24 for all of REACH4; CL398 during REACH3. |

**What to ask the mooring owners for:**
- Instruments on each mooring (ADCP, temperature chain, CTD, others) and depths.
- Record start and end dates, and gaps.
- Hourly or daily velocity profiles and temperature (salinity if available), from
  2025-01-01 onward.
- QC (quality control) level of the data, and the terms of use: co-authorship and
  data-sharing expectations.

**Analyses once in hand:**
- Vector correlation of DUACS (and SWOT where a pass crosses) geostrophic velocity with
  ADCP velocity averaged over the upper layer, after removing tides and inertial motion
  (e.g. a 40-hour low-pass filter).
- Composites of velocity and isotherm depth for days inside / outside robust eddies.
- For the shelf moorings: is there any rotating signal during CL398 and CL511?

### 1.2 REACH cruise data
If the cruises collected CTD profiles or shipboard ADCP, we have direct sections through
anticyclone AL279 (REACH2, REACH3), anticyclone AL538 (REACH5) and cyclone CL545 (REACH4).
These give the vertical structure (depth of the warm or cold core, thermocline
displacement, nutrients and chlorophyll at depth), which satellites cannot.
*To find out: who holds these data, and what was measured on each cruise.*

### 1.3 Public in-situ data (can start now)
| Data | Source | Use |
|---|---|---|
| Argo float profiles | Argo GDACs (Global Data Assembly Centers) | Temperature and salinity profiles inside and outside eddies |
| Surface drifters | NOAA Global Drifter Program | Surface velocity; looping tracks mark eddies |
| Gliders | GCOOS (Gulf of Mexico Coastal Ocean Observing System) and the IOOS Glider DAC | Repeated sections on the shelf and slope |
| Moored buoys | NOAA NDBC (National Data Buoy Center); USF COMPS (Coastal Ocean Monitoring and Prediction System) | Surface temperature, currents at some sites |
| HF radar | USF and UWF (University of West Florida) WFS HF radar, via IOOS | Hourly surface currents over the shelf; independent test of the shelf eddies |

---

## 2. The AVISO META eddy atlas

The standard published eddy data set is the AVISO/CNES **META** (Mesoscale Eddy
Trajectory Atlas), made with the same software (py-eddy-tracker) and similar settings.

- **Access:** free for research, but it requires an AVISO+ account and acceptance of
  their license, so the request has to come from the PI.
- **Coverage:** the reprocessed ("delayed-time") version lags real time by a year or more
  and may not cover all of 2025–2026. A near-real-time version exists.
- **Use:** in the overlap period, show that our detections match META. That tells
  reviewers our set-up is standard. Our added value is the site-level analysis, the
  multi-sensor surface signatures, SWOT, and the in-situ validation.

---

## 3. More satellite sensors

### 3.1 Ocean color
- **PACE OCI** (Plankton, Aerosol, Cloud, ocean Ecosystem; Ocean Color Instrument):
  hyperspectral, so it can estimate phytoplankton community composition, not just
  chlorophyll. *How eddies change the phytoplankton community on the WFS margin* would be
  a new result and a strong angle for a NASA-funded paper.
- **NOAA-20 and NOAA-21 VIIRS** (replacing SNPP) and **Sentinel-3A/B OLCI** (300 m):
  mainly more coverage on cloudy days, which makes DINEOF gap filling work better.

### 3.2 SST
- **GOES-19 ABI** (Advanced Baseline Imager on the geostationary weather satellite):
  hourly SST at about 2 km. It catches gaps between clouds far more often than polar
  orbiters. Probably the cheapest large gain in coverage.
- **AMSR2** (Advanced Microwave Scanning Radiometer 2) microwave SST: about 25 km, but
  sees through clouds. Useful for the large eddies in winter.

### 3.3 What the extra coverage enables
- **DINEOF** (Data Interpolating Empirical Orthogonal Functions) gap-filled daily SST and
  chl (already planned).
- **Eddy-centred composites**: average SST and chl anomalies in coordinates scaled by each
  eddy's centre and radius, as in Gaube et al. (2014). This turns individual maps into
  statistics with uncertainties.

---

## 4. Robustness tests reviewers will expect

| Test | Why |
|---|---|
| Sensitivity to the high-pass filter (e.g. 400, 700, 1000 km) and the robust thresholds (amplitude 1–3 cm, radius 30–50 km) | Show the site occupancy and cruise results do not hinge on one choice |
| MY vs NRT DUACS | NRT (near-real-time) maps are used after 2026-05-15; rerun when the MY (multi-year, reprocessed) product extends, and report the changes |
| Tracking conflicts | PET logs many "conflict" warnings; quantify how many tracks are affected |
| SWOT vs DUACS in deep water | Eddy-by-eddy comparison of edges and amplitudes; optionally run detection on the SWOT swaths themselves |
| Record length | Two years is short. Add a 1993–present DUACS climatology of eddy occupancy at the sites so 2025–2026 can be put in context |

---

## 5. Possible papers

**A. Regional observational paper (recommended).**
*Mesoscale eddy influence on the outer West Florida Shelf and slope during FIO-REACH,
2025–2026, from multi-satellite, SWOT and in-situ observations.*
Content: eddy timeline at the sites, the main eddies of each cruise (AL279, AL538,
CL545, the Loop Current eddy AL573), validation with moorings and cruise data, the
1993–present context. Candidate journals: JGR Oceans, Continental Shelf Research,
Frontiers in Marine Science.

**B. Methods paper or section.**
*Can gridded altimetry and SWOT detect eddies on a broad continental shelf?*
Core: the shelf check, plus C23/C24 mooring records and HF radar. Could be a section of
A or a short paper (Remote Sensing; Journal of Atmospheric and Oceanic Technology).

**C. Biological follow-up.**
*Eddy effects on phytoplankton biomass and community composition from PACE*, with
eddy-centred composites. Follows once PACE and DINEOF are in place.

---

## 6. Practical points

- **Co-authorship and data terms** for mooring and cruise data need agreeing before the
  analysis is written up.
- **Data and code availability** (most journals require it): archive the repository on
  Zenodo with a DOI at submission; cite CMEMS, PO.DAAC, OB.DAAC, IMaRS ERDDAP and
  py-eddy-tracker as in the data-source table of `eddy_primer.md`.
- **Funding acknowledgement:** NASA (SWOT and PACE use) and FIO.

## 7. Open questions for the PI

- [ ] Can we get the mooring data? Which instruments and dates?
- [ ] What was measured on the REACH cruises (CTD, ship ADCP, nutrients, chl), and who holds it?
- [ ] Register with AVISO+ and request the META atlas?
- [ ] Timeline for NOAA-20/21, PACE and OLCI on the new ERDDAP grid?
- [ ] Is GOES-19 SST worth adding to the IMaRS pipeline, or should we pull it directly?
- [ ] Target paper (A, B or C) and target journal?

## References
- Gaube, P., McGillicuddy, D. J., Chelton, D. B., Behrenfeld, M. J., & Strutton, P. G.
  (2014). Regional variations in the influence of mesoscale eddies on near-surface
  chlorophyll. *Journal of Geophysical Research: Oceans*, 119, 8195–8220.
- Pegliasco, C., et al. (2022). META3.1exp: a new global mesoscale eddy trajectory atlas
  derived from altimetry. *Earth System Science Data*, 14, 1087–1107.
- Further references: `eddy_primer.md`, section 10.
