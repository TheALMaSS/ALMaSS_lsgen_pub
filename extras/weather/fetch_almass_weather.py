"""
Generate ALMaSS hourly weather files (.pre) from ERA5-Land, one per landscape.

Reads landscape centroids from a folder of `*_polyref.txt`, fetches ERA5-Land
point time series through the shared base fetcher, and writes a version-3 `.pre`
per landscape.

Time reference: TRUE SOLAR TIME
-------------------------------
Every variable is shifted together by a whole-hour offset,
`round((longitude*4min + equation_of_time)/60)`, so that "hour 12" means local
solar noon everywhere.

This matters because ALMaSS hardcodes diurnal assumptions.  `Weather.cpp` takes
hour 5 as "twilight" for soil temperature, and honeybee foraging reads rain,
wind, temperature and radiation at `m_hour_in_a_day` against a temperature-
dependent radiation threshold.  Across Europe (-10.5E to 28E) hour 12 UTC spans
2.6 hours of solar position, so UTC would put those checks at the wrong time of
day outside the meridian.

Solar rather than civil local time, for two reasons: civil time has DST
discontinuities (a 23- and a 25-hour day each year, which breaks the fixed
24-rows-per-day structure ALMaSS requires), and timezone boundaries do not
follow the sun -- Spain and Poland share CET across 25 degrees of longitude.

Whole hours only, so no interpolation and no partial days.  A buffer year is
fetched either side so the shift never truncates the requested period.

Units
-----
Conversions follow the original weather-generation notebook, with one fix:
radiation is divided by 3600 to give W/m^2.  ALMaSS multiplies the file value by
3600 to obtain Joules (`Weather.cpp`: `sum_radiation += Radiation*3600`) and
compares the daily total against `c_insolation`, which is documented in MJ/m^2
and ranges 0.88-19 -- so the file must hold W/m^2.  The `/= 3600` line is
commented out in the notebook; the reference file `DK_ID300_era5.pre` does hold
W/m^2, so it was applied when that file was made.

`humidity` is written as `100 - 5*(T - Td)` and deliberately NOT clipped: the
dewpoint depression is exactly recoverable from it, which keeps VPD derivable,
but the value goes negative when the depression exceeds 20 C.

Usage
-----
    python extras/weather/fetch_almass_weather.py --polyref-dir DIR --start 2016 --end 2025 \
        --out-dir DIR [--workers 16] [--plan] [--verify] [--limit N]
"""

from __future__ import annotations

import argparse
import logging
import os
import gzip
import re
import struct
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_era5_timeseries import (  # noqa: E402
    ALL_VARIABLES, DATASET_LAND, DATASET_SL, LAND_MIN_YEAR, fetch_points,
)

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
CELL_CACHE = Path(os.environ.get("ERA5_CACHE", "era5_cache"))   # one parquet file per ERA5 grid cell, reused between runs
GRID = 0.1
# ERA5 single levels (0.25 deg) for landscapes with no ERA5-Land point nearby
# (small islands).  Its time-series product serves the atmosphere only, so soil
# and snow still come from the nearest ERA5-Land land point.
SL_CACHE = CELL_CACHE / "era5_sl"
SL_GRID = 0.25
SL_VARIABLES = ["2m_temperature", "2m_dewpoint_temperature", "skin_temperature",
                "surface_pressure", "total_precipitation",
                "surface_solar_radiation_downwards", "surface_thermal_radiation_downwards",
                "10m_u_component_of_wind", "10m_v_component_of_wind"]
SL_COLUMNS = ["t2m", "d2m", "skt", "sp", "tp", "ssrd", "strd", "u10", "v10"]
K = 273.15

# Version 3 with the layer-2 columns appended.  ALMaSS detects the two optional
# trailing columns per row, so 13- and 15-column version 3 files both read.
PRE_VERSION = 3
COLUMNS = ["year", "month", "day", "hour", "mean_temp", "wind_speed",
           "wind_direction", "precip", "soiltemp", "snowdepth", "humidity",
           "radiation", "soilwater", "soiltemp2", "soilwater2"]

log = logging.getLogger("almass_weather")


# ---------------------------------------------------------------------------
# POLYREF
# ---------------------------------------------------------------------------
_HDR = re.compile(r"Latitude\s+([-\d.]+)\s+Longitude\s+([-\d.]+)")

# The polyref header coordinate is the window ORIGIN (corner), not its centre.
# Polygon CentroidX/CentroidY run 0..~10000 m from it, and consecutive landscape
# IDs step 0.0898 deg of latitude, which is 10.0 km -- a 10 km grid anchored at
# the corner.  The weather point should be the middle of the window, so half the
# window is added in each direction.
WINDOW_M = 10000.0


def offset_latlon(lat: float, lon: float, north_m: float, east_m: float):
    """Move a lat/lon by a metre offset (local flat-earth approximation)."""
    dlat = north_m / 111320.0
    dlon = east_m / (111320.0 * np.cos(np.radians(lat)))
    return lat + dlat, lon + dlon


def read_polyrefs(folder: Path, cache: bool = True) -> pd.DataFrame:
    """Landscape name and weather point (land centre of mass) per *_polyref.txt.

    Scanning every .lsb takes about 7 minutes for 653 landscapes, so the result
    is cached beside the polyrefs and reused.
    """
    cache_path = folder / ".almass_weather_points.csv"
    if cache and cache_path.exists():
        cached = pd.read_csv(cache_path)
        n_files = len(list(folder.glob("*_polyref.txt")))
        if len(cached) == n_files:
            log.info("using cached land points (%s)", cache_path.name)
            return cached
    rows, bad = [], []
    for path in sorted(folder.glob("*_polyref.txt")):
        name = path.name.replace("_polyref.txt", "")
        with open(path) as fh:
            header = fh.readline().strip()
        m = _HDR.search(header)
        if not m:
            bad.append(name)
            continue
        c_lat, c_lon = float(m.group(1)), float(m.group(2))
        # Prefer the centre of mass of the LAND in this landscape: ERA5-Land has
        # no data over water, and many Danish windows are largely sea (DK_ID001
        # is only 36% land, with its land centred 1.5 km off the window middle).
        lp = land_point(path)
        if lp is None:
            east_m, north_m, frac = WINDOW_M / 2, WINDOW_M / 2, float("nan")
        else:
            east_m, north_m, frac = lp
        pt_lat, pt_lon = offset_latlon(c_lat, c_lon, north_m, east_m)
        rows.append({"name": name, "corner_lat": c_lat, "corner_lon": c_lon,
                     "lat": pt_lat, "lon": pt_lon,
                     "land_frac": frac, "east_m": east_m, "north_m": north_m})
    if bad:
        log.warning("%d polyref file(s) had no parseable centroid: %s",
                    len(bad), bad[:5])
    if not rows:
        raise SystemExit(f"no usable *_polyref.txt found in {folder}")
    out = pd.DataFrame(rows)
    if cache:
        try:
            out.to_csv(cache_path, index=False)
        except OSError:
            pass                      # read-only folder is fine, just slower
    return out


# ALMaSS landscape-element codes that are water, from
# LE_TypeClass::TranslateEleTypes in Landscape/Elements.cpp.  ERA5-Land has no
# data over water, so the weather point must avoid these.
WATER_TYPES = {
    80,   # tole_Saltwater
    90,   # tole_Freshwater
    96,   # tole_River
    100,  # tole_Coast
    206,  # tole_Saltmarsh
    207,  # tole_Stream
    219,  # tole_Pond
    221,  # tole_RiverBed
}


def read_lsb(path: Path, step: int = 50) -> tuple[int, int, np.ndarray]:
    """Read an ALMaSS .lsb(.gz) map: 12-byte id, width, height, then int32 polyrefs.

    Subsampled by `step`, which is ample: the map is 1 m cells over 10 km, and we
    only need the centre of mass of the land, not its exact outline.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        raw = fh.read()
    if raw[:11] != b"An LSB File":
        raise ValueError(f"{path.name}: not an LSB file")
    w, h = struct.unpack("<ii", raw[12:20])
    a = np.frombuffer(raw[20:20 + w * h * 4], dtype="<i4").reshape(h, w)
    return w, h, a[::step, ::step]


def land_point(polyref: Path, step: int = 50) -> tuple[float, float, float] | None:
    """Centre of mass of the land in a landscape, as metres from the window origin.

    Rather than guessing at candidate points, the landscape's own map says which
    cells are land: each raster value is a polygon reference, and the polyref
    table gives that polygon's type.  Returns (east_m, north_m, land_fraction),
    or None when the map cannot be read.
    """
    lsb = polyref.with_name(polyref.name.replace("_polyref.txt", ".lsb.gz"))
    if not lsb.exists():
        lsb = lsb.with_suffix("")            # uncompressed .lsb
        if not lsb.exists():
            return None
    try:
        w, h, a = read_lsb(lsb, step)
        pr = pd.read_csv(polyref, sep="\t", skiprows=2,
                         usecols=["PolyType", "PolyRefNum"])
    except Exception:                                  # noqa: BLE001
        return None

    # Map polyref -> type through a dense lookup array: the raster has millions
    # of cells and a per-cell dict lookup is far too slow.
    maxref = int(max(a.max(), pr.PolyRefNum.max())) + 1
    lut = np.full(maxref, -1, dtype=np.int32)
    lut[pr.PolyRefNum.astype(int).to_numpy()] = pr.PolyType.astype(int).to_numpy()
    tmap = lut[np.clip(a, 0, maxref - 1)]
    land = (~np.isin(tmap, list(WATER_TYPES))) & (tmap > 0)
    frac = float(land.mean())
    if not land.any():
        return None
    ys, xs = np.nonzero(land)
    # Raster row 0 is the window origin row; x east, y north, in metres.
    return float(xs.mean() * step), float(ys.mean() * step), frac


def snap(lat: float, lon: float) -> tuple[float, float]:
    return (round(round(lat / GRID) * GRID, 1), round(round(lon / GRID) * GRID, 1))


def has_data(path: Path) -> bool:
    """True when a fetched cell actually carries values (ERA5-Land land mask)."""
    try:
        d = pd.read_parquet(path, columns=["t2m"])
    except Exception:                                 # noqa: BLE001
        return False
    return len(d) > 0 and not d["t2m"].isna().all()


# ---------------------------------------------------------------------------
# SOLAR TIME
# ---------------------------------------------------------------------------
def equation_of_time(doy: np.ndarray | int) -> np.ndarray:
    """Equation of time in minutes (Spencer 1971). Range about -14 to +16."""
    b = 2 * np.pi * (np.asarray(doy, dtype=float) - 81) / 364
    return 9.87 * np.sin(2 * b) - 7.53 * np.cos(b) - 1.5 * np.sin(b)


def solar_offset_hours(lon: float) -> int:
    """Whole-hour shift from UTC to local solar time.

    The equation of time is averaged over the year: it swings +/-16 min, well
    under the half-hour that would change a whole-hour rounding, so a single
    per-landscape offset is used rather than a time-varying one.  A varying
    shift would also make days lose or gain an hour, which ALMaSS cannot take.
    """
    eot_mean = float(np.mean(equation_of_time(np.arange(1, 366))))
    return int(round((lon * 4.0 + eot_mean) / 60.0))


# ---------------------------------------------------------------------------
# CONVERSION
# ---------------------------------------------------------------------------
def to_almass(df: pd.DataFrame, offset_h: int,
              start_year: int, end_year: int) -> pd.DataFrame:
    """ERA5 hourly frame -> ALMaSS .pre columns, shifted to solar time."""
    d = df.sort_values("valid_time").reset_index(drop=True)

    # Shift the clock, not the data: relabelling timestamps moves every variable
    # together, so hour-of-day becomes solar rather than UTC.
    t = pd.to_datetime(d["valid_time"]) + pd.Timedelta(hours=offset_h)

    temp = d["t2m"] - K
    dew = d["d2m"] - K
    u, v = d["u10"], d["v10"]

    wind_dir = np.arctan2(v, u)                 # east = 0, anticlockwise
    wind_dir = np.where(wind_dir < 0, wind_dir + 2 * np.pi, wind_dir)

    out = pd.DataFrame({
        "year": t.dt.year, "month": t.dt.month,
        "day": t.dt.day, "hour": t.dt.hour,
        "mean_temp": temp,
        "wind_speed": np.sqrt(u ** 2 + v ** 2),
        "wind_direction": wind_dir,
        "precip": (d["tp"] * 1000.0).clip(lower=0.0),
        "soiltemp": d["stl1"] - K,
        "snowdepth": (d["sde"] * 1000.0).clip(lower=0.0),
        # Not clipped on purpose -- see module docstring.
        "humidity": 100.0 - 5.0 * (temp - dew),
        "radiation": (d["ssrd"] / 3600.0).clip(lower=0.0),
        "soilwater": d["swvl1"].clip(lower=0.0),
        "soiltemp2": d["stl2"] - K,
        "soilwater2": d["swvl2"].clip(lower=0.0),
    })
    out.loc[out["precip"] < 1e-4, "precip"] = 0.0
    out.loc[out["radiation"] < 0.01, "radiation"] = 0.0

    out = out[(out.year >= start_year) & (out.year <= end_year)]
    # ALMaSS skips 29 February but still indexes 24 rows per day, so leap days
    # are dropped here rather than left for it to stumble over.
    out = out[~((out.month == 2) & (out.day == 29))]
    return out.reset_index(drop=True).interpolate(
        method="linear", limit_direction="both")


def write_pre(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write(f"{PRE_VERSION}\n{len(df)}\n")
    df[COLUMNS].to_csv(path, sep="\t", index=False, header=True,
                       mode="a", float_format="%.3f")


# ---------------------------------------------------------------------------
# VERIFY
# ---------------------------------------------------------------------------
def verify_pre(path: Path, start_year: int, end_year: int) -> list[str]:
    """Structural and physical checks on one generated file."""
    problems = []
    with open(path) as fh:
        ver = fh.readline().strip()
        rows = fh.readline().strip()
    d = pd.read_csv(path, sep="\t", skiprows=2)

    if ver != str(PRE_VERSION):
        problems.append(f"header version {ver!r} != {PRE_VERSION}")
    if not rows.isdigit() or int(rows) != len(d):
        problems.append(f"header row count {rows} != {len(d)} data rows")
    if list(d.columns) != COLUMNS:
        problems.append(f"columns {list(d.columns)}")
    if len(d) % 24:
        problems.append(f"{len(d)} rows is not a whole number of days")
    if d.isna().any().any():
        problems.append(f"NaN present: {d.isna().sum().to_dict()}")

    n_years = end_year - start_year + 1
    if len(d) != n_years * 365 * 24:
        problems.append(f"{len(d)} rows, expected {n_years*365*24} "
                        f"(365-day years, leap days dropped)")

    checks = [("mean_temp", -60, 60), ("wind_speed", 0, 60),
              ("wind_direction", 0, 2 * np.pi + 1e-6), ("precip", 0, 200),
              ("soiltemp", -60, 60), ("snowdepth", 0, 10000),
              ("radiation", 0, 1400), ("soilwater", 0, 1),
              ("soiltemp2", -60, 60), ("soilwater2", 0, 1)]
    for col, lo, hi in checks:
        if col in d and (d[col].min() < lo or d[col].max() > hi):
            problems.append(f"{col} out of range: "
                            f"{d[col].min():.2f}..{d[col].max():.2f}")

    # Radiation is the field most likely to be wrong by a unit factor.
    daily_mj = d.groupby(["year", "month", "day"]).radiation.sum() * 3600 / 1e6
    if daily_mj.max() > 45:
        problems.append(f"daily radiation {daily_mj.max():.0f} MJ/m2 "
                        f"too high (c_insolation tops out near 19)")

    # Solar time check: the radiation peak should sit near midday.
    summer = d[(d.month == 6) & (d.day == 21)]
    if len(summer) == 24:
        peak = int(summer.loc[summer.radiation.idxmax(), "hour"])
        if not 10 <= peak <= 14:
            problems.append(f"radiation peaks at hour {peak}, expected 10-14")
    return problems


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--polyref-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--only", nargs="+", help="landscape names to process")
    ap.add_argument("--ring-km", type=float, default=30.0,
                    help="max distance (km) to the nearest ERA5-Land point with data")
    ap.add_argument("--sl-beyond-km", type=float,
                    help="landscapes whose ERA5-Land point is farther than this take the "
                         "atmospheric variables from ERA5 (0.25 deg) at their land centre")
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")

    lands = read_polyrefs(args.polyref_dir)
    if args.only:
        lands = lands[lands.name.isin(args.only)]
    if args.limit:
        lands = lands.head(args.limit)
    log.info("landscapes: %d", len(lands))

    lands["offset_h"] = [solar_offset_hours(v) for v in lands.lon]
    # Provisional cell: the window centre.  Sea cells are re-pointed below.
    lands["glat"], lands["glon"] = zip(*[snap(la, lo)
                                         for la, lo in zip(lands.lat, lands.lon)])
    lands["cell"] = [f"{lo:.1f}_{la:.1f}" for lo, la in zip(lands.glon, lands.glat)]
    lands["cand"] = 0

    if args.verify:
        bad = 0
        for r in lands.itertuples():
            p = args.out_dir / f"{r.name}_era5.pre"
            if not p.exists():
                print(f"  MISSING {p.name}")
                bad += 1
                continue
            probs = verify_pre(p, args.start, args.end)
            if probs:
                bad += 1
                print(f"  FAIL {p.name}")
                for x in probs:
                    print(f"        {x}")
        print(f"\n{len(lands)-bad}/{len(lands)} files OK")
        return 0 if bad == 0 else 1

    cells = (lands.groupby("cell")
                  .agg(lon=("glon", "first"), lat=("glat", "first"))
                  .reset_index().rename(columns={"cell": "id"}))
    # A buffer year each side, so shifting never truncates the wanted period.
    cells["start_year"] = max(args.start - 1, LAND_MIN_YEAR)
    cells["end_year"] = args.end + 1
    log.info("distinct 0.1deg cells: %d  (%.0f%% of landscapes)",
             len(cells), 100 * len(cells) / len(lands))
    log.info("solar offsets: %s",
             dict(sorted(lands.offset_h.value_counts().items())))

    if args.plan:
        log.info("--plan: stopping before fetch")
        return 0

    res = fetch_points(cells.to_dict("records"), out_dir=CELL_CACHE,
                       variables=ALL_VARIABLES, dataset=DATASET_LAND,
                       workers=args.workers)
    log.info("fetch: written=%d skipped=%d failed=%d",
             res["written"], res["skipped"], len(res["failed"]))
    if res["failed"]:
        log.error("cells failed; those landscapes will be skipped")

    # The land centroid can still snap to a neighbouring sea cell when the land
    # is a thin coastal strip.  Fall back to nudging within the window.
    for attempt in range(1, 9):
        dry = [r for r in lands.itertuples()
               if not has_data(CELL_CACHE / f"{r.cell}.parquet")]
        if not dry:
            break
        log.info("land search pass %d: %d landscape(s) still on sea cells",
                 attempt, len(dry))
        q = WINDOW_M / 4.0
        nudges = [(q, q), (q, -q), (-q, q), (-q, -q),
                  (0, q), (0, -q), (q, 0), (-q, 0)]
        retry, seen = [], set()
        for r in dry:
            if attempt > len(nudges):
                continue
            dn, de = nudges[attempt - 1]
            la, lo = offset_latlon(r.lat, r.lon, dn, de)
            gla, glo = snap(la, lo)
            cid = f"{glo:.1f}_{gla:.1f}"
            lands.loc[lands.name == r.name,
                      ["glat", "glon", "cell", "cand"]] = [gla, glo, cid, attempt]
            if cid not in seen and not (CELL_CACHE / f"{cid}.parquet").exists():
                seen.add(cid)
                retry.append({"id": cid, "lon": glo, "lat": gla,
                              "start_year": max(args.start - 1, LAND_MIN_YEAR),
                              "end_year": args.end + 1})
        if retry:
            fetch_points(retry, out_dir=CELL_CACHE, variables=ALL_VARIABLES,
                         dataset=DATASET_LAND, workers=args.workers)

    # A +-2.5 km nudge often stays inside the same 0.1 deg cell, so windows on a
    # fjord or belt can still be dry.  Last resort: the nearest ERA5-Land grid
    # point with data, searched outward from the land centre (<= --ring-km),
    # fetching up to RING_BATCH candidates per landscape per round. The distance used is kept
    # in the manifest (cell_km).

    def ring(r):
        g0la, g0lo = snap(r.lat, r.lon)
        out = []
        n = int(np.ceil(args.ring_km / 5.5))           # 0.1 deg lon >= 5.5 km at DK latitudes
        for i in range(-n, n + 1):
            for j in range(-n, n + 1):
                la, lo = round(g0la + 0.1 * i, 1), round(g0lo + 0.1 * j, 1)
                km = np.hypot((la - r.lat) * 111.32,
                              (lo - r.lon) * 111.32 * np.cos(np.radians(r.lat)))
                if km <= args.ring_km:
                    out.append((km, la, lo))
        return sorted(out)

    RING_BATCH = 8                                    # candidates fetched per landscape per round
    lands["cell_km"] = np.nan
    for rnd in range(1, 50):
        dry = [r for r in lands.itertuples()
               if not has_data(CELL_CACHE / f"{r.cell}.parquet")]
        if not dry:
            break
        retry, seen, progress = [], set(), False
        for r in dry:
            assigned, n_new = False, 0
            for km, gla, glo in ring(r):
                cid = f"{glo:.1f}_{gla:.1f}"
                p = CELL_CACHE / f"{cid}.parquet"
                if p.exists() and not has_data(p):
                    continue                          # known water
                if not assigned:                      # nearest not known to be water
                    lands.loc[lands.name == r.name,
                              ["glat", "glon", "cell", "cand", "cell_km"]] = \
                        [gla, glo, cid, 100 + rnd, km]
                    assigned = progress = True
                if p.exists():
                    break                             # nearest known land: stop
                if cid not in seen:
                    seen.add(cid)
                    retry.append({"id": cid, "lon": glo, "lat": gla,
                                  "start_year": max(args.start - 1, LAND_MIN_YEAR),
                                  "end_year": args.end + 1})
                n_new += 1
                if n_new >= RING_BATCH:
                    break
        log.info("nearest-land round %d: %d landscape(s) dry, %d new cell(s) to fetch",
                 rnd, len(dry), len(retry))
        if not progress:
            break
        if retry:
            fetch_points(retry, out_dir=CELL_CACHE, variables=ALL_VARIABLES,
                         dataset=DATASET_LAND, workers=args.workers)
    for r in lands.itertuples():                      # distance for every landscape
        if np.isnan(r.cell_km):
            lands.loc[lands.name == r.name, "cell_km"] = np.hypot(
                (r.glat - r.lat) * 111.32,
                (r.glon - r.lon) * 111.32 * np.cos(np.radians(r.lat)))

    still_dry = [r.name for r in lands.itertuples()
                 if not has_data(CELL_CACHE / f"{r.cell}.parquet")]
    if still_dry:
        log.error("%d landscape(s) found no land cell in-window: %s",
                  len(still_dry), still_dry[:5])
    moved = int((lands.cand > 0).sum())
    if moved:
        log.info("%d landscape(s) re-pointed off a sea cell", moved)

    lands["atmos"] = "era5_land"
    if args.sl_beyond_km is not None:
        far = lands.cell_km > args.sl_beyond_km
        sl = [(round(round(la / SL_GRID) * SL_GRID, 2), round(round(lo / SL_GRID) * SL_GRID, 2))
              for la, lo in zip(lands.lat, lands.lon)]
        lands.loc[far, "atmos"] = [f"era5_sl:{lo:.2f}_{la:.2f}"
                                   for (la, lo), f in zip(sl, far) if f]
        pts = {a.split(":")[1] for a in lands.atmos if a.startswith("era5_sl")}
        log.info("%d landscape(s) > %.0f km from ERA5-Land data: atmosphere from ERA5 "
                 "(%d point(s))", int(far.sum()), args.sl_beyond_km, len(pts))
        if pts:
            fetch_points([{"id": i, "lon": float(i.split("_")[0]), "lat": float(i.split("_")[1]),
                           "start_year": max(args.start - 1, LAND_MIN_YEAR),
                           "end_year": args.end + 1} for i in sorted(pts)],
                         out_dir=SL_CACHE, variables=SL_VARIABLES, dataset=DATASET_SL,
                         workers=args.workers)

    ok = fail = 0
    for r in lands.itertuples():
        src = CELL_CACHE / f"{r.cell}.parquet"
        if not src.exists() or not has_data(src):
            log.error("%s: no usable land data for cell %s", r.name, r.cell)
            fail += 1
            continue
        try:
            raw = pd.read_parquet(src)
            if r.atmos.startswith("era5_sl"):
                a = pd.read_parquet(SL_CACHE / f"{r.atmos.split(':')[1]}.parquet")
                raw = raw.drop(columns=SL_COLUMNS).merge(
                    a[["valid_time"] + SL_COLUMNS], on="valid_time", how="inner")
            df = to_almass(raw, r.offset_h, args.start, args.end)
            out = args.out_dir / f"{r.name}_era5.pre"
            write_pre(df, out)
            probs = verify_pre(out, args.start, args.end)
            if probs:
                log.warning("%s: %s", r.name, "; ".join(probs[:3]))
            ok += 1
        except Exception as exc:                      # noqa: BLE001
            log.error("%s: %s: %s", r.name, type(exc).__name__, exc)
            fail += 1

    manifest = args.out_dir / "weather_manifest.csv"
    lands.to_csv(manifest, index=False)
    log.info("written %d .pre files (%d failed); manifest %s", ok, fail, manifest)
    return 0 if fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
