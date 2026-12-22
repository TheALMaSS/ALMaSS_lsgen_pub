# Weather: `<ID>_era5.pre`

`fetch_almass_weather.py` writes one ALMaSS weather file (format version 3, hourly) per landscape from
ERA5-Land, at the land cell nearest the landscape centre, in true solar time (see the script's docstring for the
time reference and units). `fetch_era5_timeseries.py` is the shared fetcher for the Copernicus Climate Data
Store point time series (`reanalysis-era5-land-timeseries`; `reanalysis-era5-single-levels-timeseries` for
islands without an ERA5-Land cell). It needs the `cdsapi` package and a CDS API key (`~/.cdsapirc`).
Downloaded cells are cached in `$ERA5_CACHE` (default `./era5_cache`).

Published landscapes (2016-2025):

```
python extras/weather/fetch_almass_weather.py --polyref-dir <data>/outputs/part3 \
    --out-dir <data>/outputs/weather --start 2016 --end 2025 --workers 16
# nine small islands without an ERA5-Land cell within reach: ERA5 single levels
python extras/weather/fetch_almass_weather.py --polyref-dir <data>/outputs/part3 \
    --out-dir <data>/outputs/weather --start 2016 --end 2025 --ring-km 60 --sl-beyond-km 30 \
    --only DK_ID476 DK_ID477 DK_ID491 DK_ID492 DK_ID525 DK_ID526 DK_ID543 DK_ID544 DK_ID545
```

The result: 644 landscapes from ERA5-Land and 9 from ERA5 single levels (`weather_manifest.csv` in the output).
The published files were made with this script in several passes; a single from-scratch run has not been compared
byte for byte with them.
