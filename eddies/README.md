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
- Next: DINEOF set-up, and the eddy detection method (see the LOG entry for 2026-12-17).

**Start with [`docs/LOG.md`](docs/LOG.md)**: it holds decisions, the reasoning behind
them, open questions and next steps.

## Layout
| Path | Contents |
|---|---|
| `config.yaml` | Box, period, cruises, ERDDAP and dataset IDs, altimetry and SWOT settings. **Edit this first when the new server is live.** |
| `docs/LOG.md` | Dated decision and progress log |
| `docs/data_inventory.md` | Data sources, coverage statistics, and gaps to close |
| `scripts/coverage_check.py` | Daily, monthly and 7/8-day valid-pixel coverage of an ERDDAP dataset over the box |
| `scripts/get_altimetry.py` | Download DUACS L4 from Copernicus Marine (MY + NRT), merged into one daily file |
| `scripts/get_swot.py` | Download SWOT KaRIn L2 passes from PO.DAAC and keep only the part over the domain |
| `requirements.txt` | Python packages, including the boto3/botocore pin |
| `data/` | Downloads and products. **Not in git**; regenerate with the scripts. |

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
python scripts/get_swot.py                     # about 534 passes; streams about 5 GB, keeps about 0.3 GB
```

## Switching to the new ERDDAP
1. In `config.yaml`, set `erddap.base_url` and every dataset `id` and `var`, including
   the SST datasets and OLCI.
2. Delete the old `data/raw/coverage_*.nc` files.
3. Rerun `coverage_check.py` for each dataset, and update `docs/data_inventory.md`.
4. Add a dated entry to `docs/LOG.md`.
