"""Daily USGS discharge for the rivers in config.yaml (rivers.gauges), from the USGS Water Data
OGC API (no key needed).

Usage:
    python scripts/get_rivers.py

Writes
    data/raw/rivers/usgs_<gauge>.csv            daily mean discharge, ft3/s, as served
    data/products/rivers/discharge_daily.csv    all rivers, m3/s, one column per river
    data/products/rivers/gauges.csv             gauge number, USGS name, position, record span
    data/products/rivers/discharge_filled.csv   True where a value was filled from rivers.fill_gauges
Gaps in a gauge are filled from its rivers.fill_gauges partner by a log10-log10 linear fit over
the days both report (the fit is printed and saved in gauges.csv).
Re-running re-downloads everything (a few seconds per gauge).
"""
import json
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

from common import ROOT, RAW, load_cfg

CFS = 0.0283168   # ft3/s -> m3/s
BASE = "https://api.waterdata.usgs.gov/ogcapi/v0/collections"


def get(url):
    for k in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)
        except Exception as e:  # noqa: BLE001 - retry on any network or server error
            print("   retry", k + 1, e)
            time.sleep(5 * (k + 1))
    raise RuntimeError(url)


def daily(gauge, start):
    q = {"f": "json", "monitoring_location_id": f"USGS-{gauge}", "parameter_code": "00060",
         "statistic_id": "00003", "time": f"{start}/..", "limit": 10000,
         "properties": "time,value,unit_of_measure,approval_status"}
    url = f"{BASE}/daily/items?{urllib.parse.urlencode(q)}"
    rows = []
    while url:
        d = get(url)
        rows += [f["properties"] for f in d["features"]]
        url = next((l["href"] for l in d.get("links", []) if l.get("rel") == "next"), None)
    df = pd.DataFrame(rows)
    df["time"] = pd.to_datetime(df.time)
    df["value"] = pd.to_numeric(df.value, errors="coerce")
    return df.sort_values("time").drop_duplicates("time")


def main():
    cfg = load_cfg()["rivers"]
    raw, prod = RAW / "rivers", ROOT / "data" / "products" / "rivers"
    raw.mkdir(parents=True, exist_ok=True)
    prod.mkdir(parents=True, exist_ok=True)
    cols, meta = {}, []
    for name, g in cfg["gauges"].items():
        loc = get(f"{BASE}/monitoring-locations/items/USGS-{g}?f=json")
        df = daily(g, cfg["start"])
        df.to_csv(raw / f"usgs_{g}.csv", index=False)
        units = set(df.unit_of_measure)
        assert units == {"ft^3/s"}, units
        cols[name] = df.set_index("time").value * CFS
        lon, lat = loc["geometry"]["coordinates"]
        meta.append(dict(river=name, gauge=g, usgs_name=loc["properties"].get("monitoring_location_name"),
                         lat=lat, lon=lon, first=df.time.min().date(), last=df.time.max().date(),
                         n_days=len(df), provisional_from=df.loc[df.approval_status != "Approved", "time"].min()))
        print(f"{name:15s} {g} {meta[-1]['usgs_name']}: {len(df)} days to {meta[-1]['last']}, "
              f"last {cols[name].iloc[-1]:.0f} m3/s")
    out = pd.DataFrame(cols).rename_axis("date")
    out = out.reindex(pd.date_range(out.index.min(), out.index.max(), name="date"))
    filled = pd.DataFrame(False, index=out.index, columns=out.columns)
    for name, g in (cfg.get("fill_gauges") or {}).items():
        df = daily(g, cfg["start"])
        df.to_csv(raw / f"usgs_{g}.csv", index=False)
        ref = (df.set_index("time").value * CFS).reindex(out.index)
        ok = (out[name] > 0) & (ref > 0)
        b, a = np.polyfit(np.log10(ref[ok]), np.log10(out[name][ok]), 1)
        r = np.corrcoef(np.log10(ref[ok]), np.log10(out[name][ok]))[0, 1]
        gap = out[name].isna() & (ref > 0)
        out.loc[gap, name] = 10 ** (a + b * np.log10(ref[gap]))
        filled[name] = gap
        m = next(x for x in meta if x["river"] == name)
        m.update(fill_gauge=g, fill_a=round(a, 4), fill_b=round(b, 4), fill_r_log=round(r, 3),
                 fill_overlap_days=int(ok.sum()), n_filled=int(gap.sum()))
        print(f"   fill {name} from {g}: log Q = {a:.3f} + {b:.3f} log Qref (r {r:.2f}, "
              f"{ok.sum()} overlap days), {gap.sum()} days filled")
    out.round(1).to_csv(prod / "discharge_daily.csv")
    filled.to_csv(prod / "discharge_filled.csv")
    pd.DataFrame(meta).to_csv(prod / "gauges.csv", index=False)
    print("wrote", prod / "discharge_daily.csv", out.shape)


if __name__ == "__main__":
    main()
