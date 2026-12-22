"""
Base ERA5 point time-series fetcher (CDS ARCO time-series datasets).

Fetches a per-point hourly time series for a list of (lon, lat, period) points and
writes one tidy parquet per point.  Callers -- the flowering pipeline and the ALMaSS
weather generator -- supply their own point lists and post-process the output.

Why this dataset rather than the old gridded GRIB pipeline
----------------------------------------------------------
`reanalysis-era5-land-timeseries` (published 2025) is stored in ARCO format for
retrieving a long series at a single point.  The old pipeline downloaded Europe-wide
monthly GRIBs and read one grid cell out of them -- enormously more data for the same
answer.  ECMWF label the time-series product experimental; it is fine for research
but note that if it underpins anything operational.

Verified behaviour of the API (2026-09-04)
------------------------------------------
* `location` accepts ONE point.  Passing a list fails with MultiAdaptorNoDataError.
* CSV is smaller and faster than netCDF (3 vars x 1 yr: 23 s / 0.17 MB vs 39 s /
  8.2 MB) and needs no xarray/cfgrib/netCDF4.
* The response is a ZIP of per-variable-FAMILY CSVs (8 files for the 19 variables),
  each `valid_time,<vars...>,latitude,longitude`.  They are merged here on valid_time.
* Variables are near-free: 19 vars cost 35 s against 23 s for 3.  The cost is per
  REQUEST, so always take the full set -- adding a variable later means refetching
  every point.
* CDS snaps to the 0.1 deg grid: requesting 57.2004/9.8275 returns 57.19999/9.8000.
  The returned coordinates are recorded in the output.
* `ssrd` arrives already deaccumulated hourly J/m^2 (it rises and falls with the
  diurnal cycle rather than accumulating), so W/m^2 is just / 3600 -- no differencing.

Usage
-----
    from fetch_era5_timeseries import fetch_points

    pts = [{"id": "9.8_57.2", "lon": 9.8, "lat": 57.2,
            "start_year": 2016, "end_year": 2025}]
    fetch_points(pts, out_dir=Path("weather"), workers=8)

Self-test (one real request, ~40 s):
    python fetch_era5_timeseries.py --selftest
"""

from __future__ import annotations

import argparse
import io
import logging
import os
import random
import shutil
import tempfile
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
# CDS URL and API key come from ~/.cdsapirc (or CDSAPI_URL / CDSAPI_KEY), as cdsapi reads them.

DATASET_LAND = "reanalysis-era5-land-timeseries"      # 0.1 deg, 1950-
DATASET_SL   = "reanalysis-era5-single-levels-timeseries"  # 0.25 deg, 1940-

# The complete set the time-series product serves.  Probed and rejected:
# potential_evaporation, total_evaporation, leaf_area_index_*, surface_runoff,
# 2m_relative_humidity -- they exist in gridded ERA5-Land but not in this subset.
ALL_VARIABLES = [
    "2m_temperature",
    "2m_dewpoint_temperature",
    "skin_temperature",
    "surface_pressure",
    "total_precipitation",
    "surface_solar_radiation_downwards",
    "surface_thermal_radiation_downwards",
    "snow_cover",
    "snow_depth",
    "soil_temperature_level_1",
    "soil_temperature_level_2",
    "soil_temperature_level_3",
    "soil_temperature_level_4",
    "volumetric_soil_water_level_1",
    "volumetric_soil_water_level_2",
    "volumetric_soil_water_level_3",
    "volumetric_soil_water_level_4",
    "10m_u_component_of_wind",
    "10m_v_component_of_wind",
]

# ERA5-Land coverage.  A caller wanting year Y's preceding autumn needs Y-1, so the
# earliest usable flowering year is 1951.
LAND_MIN_YEAR = 1950

MAX_RETRIES = 4
RETRY_BASE_SLEEP = 20.0     # seconds; grows exponentially with jitter

log = logging.getLogger("era5")

_client_lock = threading.Lock()
_thread_local = threading.local()


# ---------------------------------------------------------------------------
# CLIENT
# ---------------------------------------------------------------------------
def _client():
    """One cdsapi client per thread -- the client is not documented as thread-safe."""
    c = getattr(_thread_local, "client", None)
    if c is None:
        import cdsapi
        with _client_lock:
            c = cdsapi.Client(quiet=True, progress=False)
        _thread_local.client = c
    return c


# ---------------------------------------------------------------------------
# ONE POINT
# ---------------------------------------------------------------------------
def _merge_zip_csvs(zip_path: Path) -> pd.DataFrame:
    """Merge the per-variable-family CSVs in a CDS response into one frame.

    Each member is `valid_time,<vars...>,latitude,longitude`; families carry the
    same latitude/longitude, so those are taken once and dropped from the rest.
    """
    frames, coords = [], None
    with zipfile.ZipFile(zip_path) as z:
        members = [n for n in z.namelist() if n.lower().endswith(".csv")]
        if not members:
            raise RuntimeError(f"no CSV members in {zip_path.name}")
        for name in sorted(members):
            with z.open(name) as fh:
                df = pd.read_csv(io.TextIOWrapper(fh, "utf-8"))
            if "valid_time" not in df.columns:
                raise RuntimeError(f"{name}: no valid_time column")
            if coords is None and {"latitude", "longitude"} <= set(df.columns):
                coords = (float(df["latitude"].iloc[0]), float(df["longitude"].iloc[0]))
            df = df.drop(columns=[c for c in ("latitude", "longitude") if c in df.columns])
            df["valid_time"] = pd.to_datetime(df["valid_time"])
            frames.append(df.set_index("valid_time"))

    out = pd.concat(frames, axis=1).sort_index()
    out = out.loc[:, ~out.columns.duplicated()]
    out = out.reset_index()
    if coords is not None:
        out["grid_lat"], out["grid_lon"] = coords
    return out


def _retrieve(point: dict, variables: list[str], dataset: str,
              tmp_dir: Path) -> pd.DataFrame:
    """One CDS request, with retries.  Returns the merged frame."""
    request = {
        "variable": list(variables),
        "location": {"longitude": float(point["lon"]), "latitude": float(point["lat"])},
        "date": [f"{int(point['start_year'])}-01-01/{int(point['end_year'])}-12-31"],
        "data_format": "csv",
    }

    last = None
    for attempt in range(1, MAX_RETRIES + 1):
        zp = tmp_dir / f"{point['id']}_{attempt}.zip"
        try:
            result = _client().retrieve(dataset, request)
            result.download(str(zp))
            df = _merge_zip_csvs(zp)
            if df.empty:
                raise RuntimeError("empty response")
            return df
        except Exception as exc:                      # noqa: BLE001 - retry anything
            last = exc
            if attempt < MAX_RETRIES:
                # Jitter so parallel workers do not retry in lockstep.
                sleep = RETRY_BASE_SLEEP * (2 ** (attempt - 1)) * (0.5 + random.random())
                log.warning("point %s attempt %d/%d failed (%s); retrying in %.0fs",
                            point["id"], attempt, MAX_RETRIES,
                            type(exc).__name__, sleep)
                time.sleep(sleep)
        finally:
            zp.unlink(missing_ok=True)

    raise RuntimeError(f"point {point['id']} failed after {MAX_RETRIES} attempts: {last}")


def fetch_one(point: dict, out_path: Path, variables: list[str],
              dataset: str, overwrite: bool) -> tuple[str, str]:
    """Fetch one point unless its output already exists.  Returns (id, status)."""
    if out_path.exists() and not overwrite:
        return point["id"], "skipped"

    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(tempfile.mkdtemp(prefix="era5_", dir=out_path.parent))
    try:
        df = _retrieve(point, variables, dataset, tmp_dir)
        # Write via a temp file and rename, so an interrupted run never leaves a
        # half-written parquet that the skip-if-exists check would then trust.
        tmp_out = tmp_dir / "out.parquet"
        df.to_parquet(tmp_out, index=False, compression="snappy")
        shutil.move(str(tmp_out), str(out_path))
        return point["id"], "written"
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# MANY POINTS
# ---------------------------------------------------------------------------
def fetch_points(points: list[dict], out_dir: Path,
                 variables: list[str] | None = None,
                 dataset: str = DATASET_LAND,
                 workers: int = 8,
                 overwrite: bool = False,
                 path_fn=None,
                 progress_every: int = 25) -> dict:
    """Fetch every point, skipping those already on disk.

    points   : dicts with id, lon, lat, start_year, end_year
    path_fn  : point -> Path.  Defaults to out_dir/<id>.parquet
    Returns a summary dict; failures are listed rather than raised, so one bad
    point cannot abort a multi-hour run.
    """
    variables = list(variables or ALL_VARIABLES)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path_fn = path_fn or (lambda p: out_dir / f"{p['id']}.parquet")

    todo = [p for p in points if overwrite or not path_fn(p).exists()]
    already = len(points) - len(todo)
    log.info("points: %d total, %d already on disk, %d to fetch (workers=%d)",
             len(points), already, len(todo), workers)
    if not todo:
        return {"total": len(points), "written": 0, "skipped": already, "failed": []}

    written, failed = 0, []
    started = time.time()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(fetch_one, p, path_fn(p), variables, dataset, overwrite): p
            for p in todo
        }
        for i, fut in enumerate(as_completed(futures), 1):
            p = futures[fut]
            try:
                _, status = fut.result()
                if status == "written":
                    written += 1
            except Exception as exc:                  # noqa: BLE001
                failed.append({"id": p["id"], "lon": p["lon"], "lat": p["lat"],
                               "error": f"{type(exc).__name__}: {exc}"})
                log.error("point %s FAILED: %s", p["id"], exc)

            if i % progress_every == 0 or i == len(todo):
                el = time.time() - started
                rate = i / el if el else 0
                eta = (len(todo) - i) / rate / 3600 if rate else 0.0
                log.info("  [%d/%d] written=%d failed=%d  %.1f pts/min  ETA %.1f h",
                         i, len(todo), written, len(failed), rate * 60, eta)

    return {"total": len(points), "written": written,
            "skipped": already, "failed": failed}


# ---------------------------------------------------------------------------
# SELF-TEST
# ---------------------------------------------------------------------------
def selftest() -> int:
    """One real request, checked for shape, units and the ssrd convention."""
    import numpy as np

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    tmp = Path(tempfile.mkdtemp(prefix="era5_selftest_"))
    try:
        pt = {"id": "test", "lon": 9.8275, "lat": 57.2004,
              "start_year": 2020, "end_year": 2020}
        t0 = time.time()
        res = fetch_points([pt], out_dir=tmp, workers=1)
        path = tmp / "test.parquet"
        assert res["written"] == 1, res
        df = pd.read_parquet(path)

        checks: list[tuple[str, bool, str]] = []
        exp_hours = 366 * 24        # 2020 is a leap year
        checks.append(("hours", len(df) == exp_hours, f"{len(df)} (expect {exp_hours})"))

        short = {"t2m", "d2m", "skt", "sp", "tp", "ssrd", "strd", "snowc", "sde",
                 "stl1", "stl2", "stl3", "stl4",
                 "swvl1", "swvl2", "swvl3", "swvl4", "u10", "v10"}
        missing = short - set(df.columns)
        checks.append(("all 19 vars", not missing, f"missing={sorted(missing)}"))

        checks.append(("grid coords recorded",
                       {"grid_lat", "grid_lon"} <= set(df.columns),
                       f"{df.get('grid_lat', pd.Series([None])).iloc[0]}, "
                       f"{df.get('grid_lon', pd.Series([None])).iloc[0]}"))

        t = df["t2m"] - 273.15
        checks.append(("t2m plausible (deg C)", -40 < t.min() and t.max() < 45,
                       f"{t.min():.1f}..{t.max():.1f}"))

        # ssrd must be deaccumulated hourly: night zero, midday peak, not monotonic.
        june = df[df.valid_time.dt.strftime("%Y-%m-%d") == "2020-06-15"]
        w = june["ssrd"] / 3600.0
        checks.append(("ssrd deaccumulated hourly",
                       w.max() < 1200 and june["ssrd"].iloc[0] == 0
                       and not june["ssrd"].is_monotonic_increasing,
                       f"peak {w.max():.0f} W/m2"))

        checks.append(("no all-null variable",
                       not any(df[c].isna().all() for c in short),
                       f"{[c for c in sorted(short) if df[c].isna().all()]}"))

        checks.append(("time strictly increasing",
                       df.valid_time.is_monotonic_increasing
                       and not df.valid_time.duplicated().any(), ""))

        print(f"\nselftest: {len(df)} rows, {len(df.columns)} cols, "
              f"{path.stat().st_size/1e6:.2f} MB, {time.time()-t0:.0f}s\n")
        ok = True
        for name, passed, detail in checks:
            print(f"  [{'PASS' if passed else 'FAIL'}] {name:<28} {detail}")
            ok &= passed

        # Idempotence: a second call must skip, not refetch.
        res2 = fetch_points([pt], out_dir=tmp, workers=1)
        skip_ok = res2["skipped"] == 1 and res2["written"] == 0
        print(f"  [{'PASS' if skip_ok else 'FAIL'}] skip-if-exists            {res2}")
        ok &= skip_ok

        print("\nSELFTEST", "PASSED" if ok else "FAILED")
        return 0 if ok else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    raise SystemExit(selftest() if args.selftest else 0)
