# Eddies in the NE Gulf during FIO-REACH: what we did and what we found

*A guide for a graduate student in oceanography who is not a specialist in satellite
altimetry or eddy detection. Status as of 2026-12-17. Day-by-day decisions are in
[`LOG.md`](LOG.md); dataset details are in [`data_inventory.md`](data_inventory.md).*

---

## 1. The question

The FIO-REACH project (Florida Institute of Oceanography, REACH cruises 2025–2026)
samples 23 stations and 4 moorings in the northeastern Gulf of America, from the
inner West Florida Shelf out to the continental slope and deep water near the De Soto
Canyon. We want to know, for every station and every cruise:

- **Was the site inside an eddy, and what kind?**
- **Where were the eddies relative to the sampling grid during each cruise?**

The answer matters for interpreting the cruise data: a warm eddy brings warm,
nutrient-poor surface water and pushes the thermocline down; a cold eddy lifts the
thermocline and can bring nutrients into the light, raising chlorophyll.

Study box for all products: **26–31°N, 89–81.5°W**. Period: **2025-01-01 to 2026-12-31**.

## 2. Background: what an eddy looks like from space

**Mesoscale eddies** are rotating bodies of water, typically 50–300 km across, that
last weeks to months. Away from the equator their flow is close to
**geostrophic balance**: the pressure gradient from a tilted sea surface is balanced
by the Coriolis force. So a rotating eddy leaves a bump or a dip in sea-surface height:

| | **Anticyclone** | **Cyclone** |
|---|---|---|
| Rotation (Northern Hemisphere) | clockwise | counter-clockwise |
| Sea surface | raised (a bump), a few cm to >50 cm | lowered (a dip) |
| Thermocline | pushed down | lifted up |
| Typical surface signature | warm, low chlorophyll | cold, higher chlorophyll |
| Gulf example | **Loop Current eddies** (rings shed by the Loop Current) | frontal cyclones on the edges of the Loop Current and its eddies |

Satellite **altimeters** measure sea-surface height to a few centimetres, so
altimetry is the standard way to find eddies, through clouds, day and night.
Sea-surface temperature (**SST**) and chlorophyll (**chl**) show eddies too, but only
when there is a surface contrast to see and no cloud.

Two quantities you will meet:
- **SLA (sea level anomaly)**: height relative to a 20-year mean sea surface.
- **ADT (absolute dynamic topography)**: SLA plus the mean dynamic topography, i.e.
  the full height of the sea surface above the geoid. Its slope gives the total
  geostrophic current, including the mean flow (e.g. the Loop Current itself).

## 3. Data

### 3.1 Satellite altimetry: DUACS (the main eddy data set)
**DUACS** (Data Unification and Altimeter Combination System) merges all altimeters
flying at the time into a daily gridded map (a "level 4", **L4**, product) on a 0.125°
(about 13 km) grid. Each satellite only measures along a narrow line under its track,
tracks are 100–300 km apart, so DUACS fills the gaps by optimal interpolation. The
result is smooth: features smaller than roughly 100–150 km or shorter-lived than a
couple of weeks are blurred. Each map comes with a **formal mapping error** (`err_sla`)
that says how well the satellite tracks constrained each point.

We use daily ADT, SLA and the geostrophic currents (`ugos`, `vgos`), downloaded for the
whole Gulf and NW Caribbean (15–31°N, 98–75°W) so that the eddy filter has room.

### 3.2 SWOT (high-resolution altimetry, independent check)
**SWOT** (Surface Water and Ocean Topography; NASA and CNES, launched December 2022)
carries **KaRIn** (Ka-band Radar Interferometer), which measures sea-surface height
over two 50 km wide swaths at about 2 km resolution, instead of a single line. It sees
features that DUACS blurs. Its limits: each spot is revisited only every 21 days, the
swaths cover only part of the box on any day, and close to the coast and over shallow
shelves the data are noisier.

We use the "Basic" L2 product (**SSHA**, sea surface height anomaly), corrected as
`ssha_karin_2 + height_cor_xover` (the crossover correction removes swath-wide tilts
of up to a metre), keeping pixels with good quality flags and more than 10 km from the
coast. 801 passes over the region, 2025–2026, 564 MB.

### 3.3 SST and chlorophyll (surface signature)
Daily 1 km products from the USF IMaRS (Institute for Marine Remote Sensing) pipeline,
built from NASA **OB.DAAC** (Ocean Biology Distributed Active Archive Center) Level-2
data on a new 1/96° Gulf grid:
- **MODIS-Aqua** (Moderate Resolution Imaging Spectroradiometer) night SST4 (4 µm) and
  chlorophyll-a.
- **VIIRS-SNPP** (Visible Infrared Imaging Radiometer Suite on Suomi NPP) night SST and
  chlorophyll-a. SNPP is being retired; NOAA-20 and NOAA-21 VIIRS, **PACE** (Plankton,
  Aerosol, Cloud, ocean Ecosystem) and Sentinel-3 **OLCI** (Ocean and Land Colour
  Instrument) will be added.

Clouds are the problem: on a typical day only about 60% of the box has data even with
both sensors combined. For the cruise maps we use the median over the cruise days, no
gap filling. A gap-filling method, **DINEOF** (Data Interpolating Empirical Orthogonal
Functions), is planned once the new sensors are on line.

### 3.4 Bathymetry
**ETOPO1** (1 arc-minute global relief) from NOAA, for isobaths and site depths.

### 3.5 Sampling sites
`REACH_station_locations_vDB.xlsx` (stations S01–S23, 26–3029 m) and
`REACH_buoy_locations_vDB.xlsx` (moorings C23–C26, co-located with S09, S16, S10, S17). C23 and C24 are subsurface
moorings; C25 and C26 are surface moorings (`config.yaml: moorings`).

## 4. Method

### 4.1 Eddy detection: py-eddy-tracker
We used **py-eddy-tracker** (**PET**), the open-source Python code behind the
**AVISO/CNES META** eddy atlases (Mesoscale Eddy Trajectory Atlas). The idea goes back
to Chelton et al. (2011):

1. **High-pass filter** the daily ADT map (700 km cutoff) to remove the large-scale
   slope of the sea surface, leaving the eddy bumps and dips.
2. **Search for closed contours** of height, every 0.2 cm. An eddy is the outermost
   closed contour around a single extremum that is roughly circular (shape error
   ≤ 70%) and covers 5–2000 grid cells.
3. For each eddy, record:
   - **Effective contour**: the outermost closed contour (the eddy's edge as drawn on
     the maps). **Effective radius** R: radius of a circle with the same area.
   - **Speed contour**: the contour with the highest mean geostrophic speed (the
     "core" in solid-body rotation, usually smaller).
   - **Amplitude**: height difference between the extremum and the effective contour.
4. **Tracking**: link eddies day to day by overlap. Tracks shorter than 10 days are set
   aside; gaps up to 3 days are bridged.

Settings follow the META3.2 atlas. They are in `config.yaml` under `eddies:`.

**"Robust" eddies.** On a 13 km smoothed grid, very weak or small closed contours are
often noise. We count an eddy as robust if its amplitude is ≥ 2 cm and its effective
radius is ≥ 40 km. All statistics at the sites use robust eddies only.

**Track names** (our own labels, not a standard): first letter **A** (anticyclone) or
**C** (cyclone); second letter **L** (long track, ≥ 10 days) or **S** (short track);
then the track number. Example: **AL279** = long-lived anticyclone number 279. The
numbers change if tracking is re-run, so in reports describe an eddy by type, dates and
position.

### 4.2 Eddies at the sites
For every day and site we test whether the site lies inside an eddy's effective
contour and record the eddy's track, amplitude and radius, plus the distance to the
nearest robust eddy of each type (`scripts/eddy_sites.py`).

### 4.3 Checking eddies over the shelf
Altimetry is least reliable over shallow shelves and near the coast. When PET put
robust eddies over shelf sites during cruises, we tested them against independent
data (`scripts/shelf_check.py`):
- Is the amplitude larger than the DUACS mapping error?
- Do SWOT passes show a dip (cyclone) or bump (anticyclone) inside the contour relative
  to a surrounding ring?
- Do SST and chl differ inside the contour, after removing the normal cross-shelf
  gradient (each pixel compared with the median of all pixels at the same water depth)?

### 4.4 An alternative we considered: Okubo-Weiss
The **Okubo-Weiss parameter** W = (strain)² − (vorticity)² is negative where rotation
dominates (eddy cores). A colleague suggested it (via **MGET**, Marine Geospatial
Ecology Tools). On DUACS fields it was noisy and broke eddies into fragments, so we
kept it as a diagnostic only (green contours on the four-panel cruise maps).

## 5. Results

### 5.1 How often sites are inside a robust eddy (2025-01-01 to 2026-12-17)
Occupancy rises with depth:
- Shelf sites (< 60 m): 0–4% of days, and those detections are doubtful (5.2).
- Shelf break (150–270 m): 2–9%.
- Slope and deep sites: S12 inside an anticyclone 23% of days; S19 18%; S11 27%
  (anticyclones and cyclones combined).

### 5.2 Shelf check: shelf eddies are not confirmed
| Track | Cruise | Sites | Amplitude / DUACS error | Verdict |
|---|---|---|---|---|
| CL398 | REACH3 | C24, S15, S16 | 1.4 / 2.3 cm | not supported |
| CL511 | REACH4 | C24, C26, S14–S17 | 2.0 / 1.4 cm | not supported |
| CL627 | REACH5 | S01, S02 | 1.2 / 1.2 cm | not supported |
| AL468 | REACH4 | C25, S10 | 3.3 / 1.5 cm | not a closed eddy: a band of warm water wrapped round cyclone CL545 |

During the cruises these features were about as large as the DUACS error. SWOT over
the shelf varied by ±10 cm between passes (residual tides and wind set-up), too much to
confirm or refute a 1–3 cm feature. SST and chl followed the isobaths, not the eddy
outlines. We therefore treat eddies centred in water shallower than 200 m, and these
four tracks, as **unconfirmed** (dashed on the maps). The deep-water eddies are clear
in DUACS and in SST or chl.

### 5.3 Cruise by cruise
| Cruise | Dates | Eddies at or near the sites |
|---|---|---|
| REACH2 | 2025-10-27 to 11-03 | Anticyclone **AL279** (12 cm) over S11 and S12. Cyclone CL317 to the SW. |
| REACH3 | 2025-11-19 to 11-25 | AL279 (16 cm), larger and moved NW, over S11, S12, S19. AL279 lived 96 days (8 Sep–12 Dec 2025), up to 19 cm, R ≈ 80 km. |
| REACH4 | 2026-03-01 to 03-07 | Cyclone **CL545** (7 cm) over S11 all week; cyclone CL436 (18 cm) to the west. Unconfirmed features over the shelf and C25/S10. |
| REACH5 | 2026-04-22 to 05-01 | Anticyclone **AL538** over S11–S13 on 8 of 10 days (73-day track, up to 14 cm). |
| REACH6 | 2026-08-10 to 08-14 | **Loop Current eddy AL573** (38 cm, R ≈ 140 km) in the SW corner, west of all sites. |
| REACH7 | 2026-09-08 to 09-16 | AL573 grown to 53 cm; cyclones CL785 and CL788 on its NE flank, CL788 near S19/S20. |

## 6. Figures and tables

All are produced by the scripts and kept on the IMaRS Mac, not in git
(paths relative to `eddies/`).

| File | What it shows |
|---|---|
| `figures/cruise_eddy_maps/<cruise>.png`, `all_cruises.png` | PET eddies for each cruise, zoomed on the sites (see the guide below) |
| `figures/cruise_maps/<cruise>.png` | Four panels per cruise: SST, chl, DUACS ADT + currents + Okubo-Weiss, SWOT |
| `figures/shelf_check/<track>_<cruise>.png` | The shelf-check panels for each doubtful eddy |
| `figures/eddy_sites_timeline.png` | Each site (deep to shallow) against time, coloured when inside a robust eddy |
| `data/products/eddies/site_eddy_daily.csv` | One row per site per day: inside which eddy, distances to the nearest eddies |
| `data/products/eddies/cruise_site_summary.csv` | One row per cruise per site |
| `data/products/eddies/shelf_check.csv` | Shelf-check numbers |

**Reading a cruise eddy map**
- Red outline: anticyclone. Blue: cyclone. Solid bold and shaded: robust eddy on the
  middle day of the cruise. Thin lines: the same eddies on the other cruise days, so
  you can see how they moved. A thin line from the label is the path of the eddy
  centre.
- Dashed: robust but unconfirmed. Dotted: weak (below the robust thresholds).
- Label: track name, amplitude, effective radius. "?" = unconfirmed track.
- Grey lines: cruise-mean DUACS ADT every 5 cm. Arrows: cruise-mean geostrophic surface
  current from DUACS, every 0.25°. They show only the geostrophic part of the flow:
  wind-driven (Ekman), tidal and other ageostrophic currents, which often dominate on
  the shelf, are not included.
- Green dots: stations. Stars: moorings, purple = surface (C25, C26), amber = subsurface
  (C23, C24). Isobaths 50 m (dotted), 200 m (dashed),
  1000 m (solid).

## 7. Caveats
- DUACS resolves eddies larger than about 50 km in radius well; smaller ones are missed
  or blurred, and anything over the shelf is uncertain.
- The amplitude of an eddy depends on the 700 km filter and the contour rules, so treat
  it as an index, not an exact height.
- NRT (near-real-time) DUACS was used after 2026-05-15, where the delayed-time
  ("MY", multi-year) product ends. NRT maps are revised later.
- Surface SST and chl signals depend on season: chl shows eddies best in summer and
  fall, SST in winter and spring.
- Mooring data, if they become available, are the best independent test of the
  eddy timeline at C23–C26.

## 8. Data sources

| Data | Provider / product | Access |
|---|---|---|
| DUACS gridded altimetry, delayed time, daily 0.125° (to 2026-05-15) | Copernicus Marine Service (CMEMS), dataset `cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D` | https://data.marine.copernicus.eu, `copernicusmarine` toolbox (free account) |
| DUACS gridded altimetry, near-real-time (after 2026-05-15) | CMEMS, dataset `cmems_obs-sl_glo_phy-ssh_nrt_allsat-l4-duacs-0.125deg_P1D` | as above |
| SWOT KaRIn L2 low-rate SSH, Basic, version D | NASA/CNES; PO.DAAC (Physical Oceanography DAAC) collection `SWOT_L2_LR_SSH_BASIC_D` | https://podaac.jpl.nasa.gov, `earthaccess` (NASA Earthdata login) |
| MODIS-Aqua daily night SST4, 1 km | USF IMaRS ERDDAP `moda_sst4_1d_gom`, from NASA OB.DAAC L2 | https://erddap.marine.usf.edu/erddap |
| MODIS-Aqua daily ocean color (chlor_a), 1 km | IMaRS ERDDAP `moda_oc_1d_gom` | as above |
| VIIRS-SNPP daily night SST, 1 km | IMaRS ERDDAP `vsnpp_sstn_1d_gom` | as above |
| VIIRS-SNPP daily ocean color, 1 km | IMaRS ERDDAP `vsnpp_oc_1d_gom` | as above |
| ETOPO1 bathymetry | NOAA NCEI, via NOAA CoastWatch ERDDAP `etopo180` | https://coastwatch.pfeg.noaa.gov/erddap/griddap/etopo180 |
| Station and mooring positions | FIO-REACH project | repo spreadsheets `REACH_station_locations_vDB.xlsx`, `REACH_buoy_locations_vDB.xlsx` |
| Eddy detection software | py-eddy-tracker, commit `229543f` | https://github.com/AntSimi/py-eddy-tracker |

## 9. Acronyms

| Acronym | Meaning |
|---|---|
| ADT | Absolute Dynamic Topography |
| AVISO | Archiving, Validation and Interpretation of Satellite Oceanographic data (CNES) |
| chl, chlor_a | Chlorophyll-a concentration (mg m⁻³) |
| CMEMS | Copernicus Marine Environment Monitoring Service (Copernicus Marine) |
| CNES | Centre National d'Études Spatiales (French space agency) |
| DAAC | Distributed Active Archive Center (NASA) |
| DINEOF | Data Interpolating Empirical Orthogonal Functions (gap filling) |
| DUACS | Data Unification and Altimeter Combination System |
| ERDDAP | Environmental Research Division's Data Access Program (NOAA data server) |
| ETOPO1 | 1 arc-minute global relief model (NOAA) |
| FIO | Florida Institute of Oceanography |
| IMaRS | Institute for Marine Remote Sensing, University of South Florida |
| KaRIn | Ka-band Radar Interferometer (on SWOT) |
| L2, L4 | Processing levels: L2 = geophysical values at the sensor's pixels; L4 = gridded, gap-filled analysis |
| META | Mesoscale Eddy Trajectory Atlas (AVISO/CNES) |
| MGET | Marine Geospatial Ecology Tools |
| MODIS | Moderate Resolution Imaging Spectroradiometer |
| MY / NRT | Multi-year (delayed-time, reprocessed) / near-real-time |
| NASA | National Aeronautics and Space Administration |
| NOAA | National Oceanic and Atmospheric Administration |
| OB.DAAC | Ocean Biology DAAC (NASA) |
| OLCI | Ocean and Land Colour Instrument (Sentinel-3) |
| PACE | Plankton, Aerosol, Cloud, ocean Ecosystem (NASA) |
| PET | py-eddy-tracker |
| PO.DAAC | Physical Oceanography DAAC (NASA/JPL) |
| R | Effective radius of an eddy |
| SLA | Sea Level Anomaly |
| SNPP | Suomi National Polar-orbiting Partnership satellite |
| SSH, SSHA | Sea Surface Height, Sea Surface Height Anomaly |
| SST, SST4 | Sea Surface Temperature; SST4 = MODIS night SST from the 4 µm bands |
| SWOT | Surface Water and Ocean Topography |
| VIIRS | Visible Infrared Imaging Radiometer Suite |
| WFS | West Florida Shelf |

## 10. Further reading
- Chelton, D. B., Schlax, M. G., & Samelson, R. M. (2011). Global observations of
  nonlinear mesoscale eddies. *Progress in Oceanography*, 91, 167–216.
- Mason, E., Pascual, A., & McWilliams, J. C. (2014). A new sea surface height–based
  code for oceanic mesoscale eddy tracking. *J. Atmos. Oceanic Technol.*, 31, 1181–1188.
- Pegliasco, C., et al. (2022). META3.1exp: a new global mesoscale eddy trajectory atlas
  derived from altimetry. *Earth System Science Data*, 14, 1087–1107.
- Taburet, G., et al. (2019). DUACS DT2018: 25 years of reprocessed sea level altimetry
  products. *Ocean Science*, 15, 1207–1224.
- Morrow, R., et al. (2019). Global observations of fine-scale ocean surface topography
  with the Surface Water and Ocean Topography (SWOT) mission. *Frontiers in Marine
  Science*, 6, 232.
- Okubo, A. (1970). *Deep-Sea Research*, 17, 445–454; Weiss, J. (1991). *Physica D*, 48,
  273–294 (the Okubo-Weiss parameter).
- Beckers, J.-M., & Rixen, M. (2003). EOF calculations and data filling from incomplete
  oceanographic datasets. *J. Atmos. Oceanic Technol.*, 20, 1839–1856 (DINEOF).
- *Remote Sensing* 17:1665 (2025), cited in `../../Eddy_detection_notes.md`, on eddy
  detection thresholds.
