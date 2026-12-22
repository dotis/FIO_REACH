#### Tasks for Claude for FIO-REACH eddy, plume and satellite image analysis

Status key: `[x]` done · `[~]` in progress · `[ ]` not started. Notes under each item say what was
done and where. Details are in `docs/LOG.md` (2026-12-22 entries).

1. [x] All anoms should be in linear scale.
   - Chl anomaly maps now show chl − mission mean in mg m⁻³ (colour range ±0.5, saturating on the
     inner shelf): 8-day panels, cruise composites and daily maps, `cruises.png`, `site_timeline.png`,
     tongue figures, cruise maps (panel D), straylight cruise maps. Helpers: `common.lin_anom`, `anom_cbar`.
   - Station time series and trends: chl anomaly = chl − seasonal mean (mg m⁻³); trends in mg m⁻³ per decade
     (and % of the station median in `site_trends.csv`).
   - River discharge anomalies: % above or below the day-of-year mean (was a log ratio); discharge/mean
     on a linear axis.
   - Unchanged on purpose: the plume definition (chl ≥ 1.6× the mission mean) and all analyses use the
     log ratio; only displays changed. Straylight *bias* maps (sensor screening test) stay in log10.
2. [x] We need to turn this into a report to share with other people on the project.
   Report: `docs/report/index.html` (figures from `scripts/make_report_figs.py` into `figures/report/`).
   It exists as a private claude.ai page; the owner shares it from there.
   - [x] This can be in the style of a project report sharing results with a state research entity
   - [x] Tell a story of what is happening with plumes, eddies, and the context for each reach cruise
     (summary table per cruise; sections on the cruises, plumes, drivers, optics, eddies)
   - [x] Also put each location in context in terms of chl levels since 2002 and where things stand now
     (is there a trend over time?) — "Stations since 2002": SST +0.3 to +0.4 °C/decade at all 23
     stations; no significant chl trend anywhere.
   - [x] Provide figures with captions. No need to show images/maps for every location and cruise. Show
     examples and what you think is important. (16 captioned figures)
   - [x] Make font size larger and readable on a computer screen (report figures redrawn at 12–15 pt;
     site time-series figures enlarged too)
   - [x] show color bars for every false color image or panel (all report maps; tongue figures gained theirs)
   - [x] Talk about plume and tongue dynamics, drivers and the WFS vs. NW shelf plume
   - [x] Show plenty of examples (cruise rows for all 6 cruises, 3 plume types, 4 tongues)
   - [x] Provide information to interpret figures (what do the colors mean? e.g. "cruise_context.png")
     — "How to read the figures" key, and colour meaning in every caption.
   - [x] for the "record_sst.png", why is the 13-month running mean being used? Looks weird for sst.
     — A 13-month window on raw SST lets part of the ~10 °C seasonal cycle leak through (one month
     more than a full cycle), hence the wiggles. Now: monthly anomalies (seasonal cycle removed),
     12-month running mean, and the 2003–2025 trend line. Same for chl.
   - [x] We can just use 2003-2025 for "trends.png" (2003–2021 dropped)
   - [x] Why are features outlined in black on some panels on "tongue/reach_periods.png" and "examples.png"?
     — They are the detected tongue: the plume patch that passed the shape rules. Both figures now
     have a legend saying so, and colour bars.
   - [x] No need to show SWOT passes on cruise_maps (panel D is now the cruise chl anomaly)
   - [x] Add major hurricanes to relevant time series plots (e.g. Helene)
     — `scripts/get_hurricanes.py`: Category 3+ storms whose track crossed the study box (NOAA
     HURDAT2 to 2025, NHC working best track for 2026): Charley, Ivan (2004), Dennis, Katrina (2005),
     Michael (2018), Ida (2021), Ian (2022), Idalia (2023), Helene, Milton (2024), Isaias (2026, Cat 3,
     9 Oct, after REACH7). Marked on the station record, recent and per-station figures and on the
     drivers timeline.
3. [x] For figure 5, we need a map to show over what areas you extracted those time series.
   - Figure 5 (plume seasonal cycle) now has a map panel of the three regions (WFS 10–200 m east of
     85.4°W, NW shelf 10–200 m west of it, offshore > 200 m), and each panel is marked with its region's
     colour. Same masks as `plume_drivers.regions`. Caption updated in the report.
4. [x] Study area map (Fig. 1): show where the rivers lie over land, fix the stray "Mississippi", label the isobaths.
   - Map widened west to 91.6°W to show the Mississippi delta, with the 26–31°N, 89–81.5°W analysis box outlined.
   - River courses from Natural Earth 10 m (downloaded by `make_report_figs.py`); the nine REACH-gauge rivers bold and named.
   - 50, 100, 200, 1000 and 2000 m isobaths labelled. Region polygons stay in Fig. 5 (PI).
5. [x] Label the Tombigbee; legend "REACH station" → "REACH biological sampling" (Fig. 1).
   - Map extended north to 31.5°N (land shaded; bathymetry stops at 31°N) so the Tombigbee shows
     above its junction with the Alabama.
6. [x] Move the "NW shelf" label east, under Mobile Bay (Fig. 1).
7. [x] Add mooring labels (Fig. 1), opposite the station labels: C23–C26 in bold below each star
   (C26 to its left, clear of S18), coloured by mooring type.
8. [x] 2000 m isobath label in white (Fig. 1).
