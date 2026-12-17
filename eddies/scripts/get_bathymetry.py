"""Download ETOPO1 (1 arc-minute) topography for the altimetry download domain.

Source: NOAA CoastWatch ERDDAP, dataset etopo180. Used for the coastline and
isobaths on maps. Writes data/raw/etopo1.nc (altitude in m, negative = depth).
"""
import urllib.request

from common import RAW, load_cfg, _q

URL = "https://coastwatch.pfeg.noaa.gov/erddap/griddap/etopo180.nc?"


def main():
    d = load_cfg()["altimetry"]["download_domain"]
    out = RAW / "etopo1.nc"
    sel = (f"altitude[({d['lat_min']}):1:({d['lat_max']})]"
           f"[({d['lon_min']}):1:({d['lon_max']})]")
    urllib.request.urlretrieve(URL + _q(sel), out)
    print("wrote", out)


if __name__ == "__main__":
    main()
