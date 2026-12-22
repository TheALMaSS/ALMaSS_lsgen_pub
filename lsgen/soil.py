"""Soil class per polygon from the USDA soil-texture raster, built into Part 3.

Rules:

1. Majority soil code of the polygon's 1 m pixels (soil raster cells mapped onto the map grid by index).
2. Land-soil fix: a polygon that is not water (almass_rules.WATER_SOIL_TYPES) and whose majority is not a
   land soil (1-14) gets the majority among its land-soil pixels; if it has none, the code of the nearest
   land-soil cell (searched in the map window buffered by 5 km, or 50 km when there is no land soil
   within 5 km), looked up at the polygon's mean row and column.
3. Polygons without any soil pixel keep NODATA_SOIL (-9999); water polygons keep their majority (0 = water).
"""
import numpy as np
import rasterio
from rasterio.windows import from_bounds as rio_from_bounds
from scipy import ndimage

from almass_rules import WATER_SOIL_TYPES

N_SOIL_CODES = 16      # ALMaSS TTypesOfSoils is 0..14
NODATA_SOIL = -9999
LAND_SOILS = (1, 14)    # tos_Sand .. tos_OrganicPeat
SEARCH_BUFFERS_M = (5000.0, 50000.0)


def majority_soil_per_polygon(lsb, soil):
    """(polygon x soil code) pixel histogram, soil cells mapped onto the map grid by index."""
    map_h, map_w = lsb.shape
    soil_h, soil_w = soil.shape
    row_to_soil = np.minimum((np.arange(map_h) * soil_h) // map_h, soil_h - 1)
    col_to_soil = np.minimum((np.arange(map_w) * soil_w) // map_w, soil_w - 1)
    n_poly = int(lsb.max()) + 1
    hist = np.zeros(n_poly * N_SOIL_CODES, dtype=np.int32)
    for r0 in range(0, map_h, 500):
        r1 = min(r0 + 500, map_h)
        poly_block = lsb[r0:r1]
        soil_block = soil[row_to_soil[r0:r1][:, None], col_to_soil[None, :]]
        valid = (soil_block >= 0) & (soil_block < N_SOIL_CODES) & (poly_block >= 0)
        if not valid.any():
            continue
        keys = (poly_block[valid].astype(np.int64) * N_SOIL_CODES + soil_block[valid].astype(np.int64))
        hist += np.bincount(keys, minlength=n_poly * N_SOIL_CODES).astype(np.int32)
    return hist.reshape(n_poly, N_SOIL_CODES)


def polygon_centroids(lsb):
    """Mean row and column (1 m map coordinates) of every polygon id."""
    n_poly = int(lsb.max()) + 1
    rs = np.zeros(n_poly); cs = np.zeros(n_poly); ns = np.zeros(n_poly)
    for r0 in range(0, lsb.shape[0], 500):
        block = lsb[r0:r0 + 500]
        ok = block >= 0
        ids = block[ok].astype(np.int64)
        rr, cc = np.nonzero(ok)
        ns += np.bincount(ids, minlength=n_poly)
        rs += np.bincount(ids, weights=rr + r0, minlength=n_poly)
        cs += np.bincount(ids, weights=cc, minlength=n_poly)
    with np.errstate(invalid='ignore', divide='ignore'):
        return rs / ns, cs / ns


def read_soil_windows(soil_path, bbox):
    """Soil raster for the map window and for a buffered search window.

    bbox = (xmin, xmax, ymin, ymax). Returns (soil, soil_buf, window, wbuf)."""
    xmin, xmax, ymin, ymax = bbox
    with rasterio.open(soil_path) as src:
        window = rio_from_bounds(xmin, ymin, xmax, ymax, src.transform)
        soil = src.read(1, window=window).astype(np.int16)
        for b in SEARCH_BUFFERS_M:   # widen the search for islands far from any mapped land soil
            wbuf = rio_from_bounds(xmin - b, ymin - b, xmax + b, ymax + b, src.transform)
            soil_buf = src.read(1, window=wbuf, boundless=True, fill_value=NODATA_SOIL).astype(np.int16)
            if ((soil_buf >= LAND_SOILS[0]) & (soil_buf <= LAND_SOILS[1])).any():
                break
    return soil, soil_buf, window, wbuf


def soil_for_ids(lsb, ids, polytypes, soil, soil_buf, window, wbuf, land_soil=True):
    """Soil code for the polygon ids `ids` (with polygon types `polytypes`). Returns (codes, stats)."""
    hist = majority_soil_per_polygon(lsb, soil)
    has_any = hist.sum(axis=1) > 0
    majority = np.where(has_any, hist.argmax(axis=1), NODATA_SOIL)
    lo, hi = LAND_SOILS
    land_hist = hist[:, lo:hi + 1]
    land_major = np.where(land_hist.sum(axis=1) > 0, land_hist.argmax(axis=1) + lo, NODATA_SOIL)

    land_mask = (soil_buf >= lo) & (soil_buf <= hi)
    if land_mask.any():
        _, (ir, ic) = ndimage.distance_transform_edt(~land_mask, return_indices=True)
        nearest_code = soil_buf[ir, ic]
    else:
        nearest_code = None
    cr, cc = polygon_centroids(lsb)
    map_h, map_w = lsb.shape
    soil_h, soil_w = soil.shape
    off_r = int(round(window.row_off - wbuf.row_off)); off_c = int(round(window.col_off - wbuf.col_off))

    ids = np.asarray(ids); polytypes = np.asarray(polytypes)
    new = np.array([majority[i] if 0 <= i < len(majority) else NODATA_SOIL for i in ids], dtype=int)
    stats = {'land_major': 0, 'nearest': 0}
    if land_soil:
        for k in range(len(ids)):
            if int(polytypes[k]) in WATER_SOIL_TYPES or lo <= new[k] <= hi:
                continue
            i = int(ids[k])
            if 0 <= i < len(land_major) and land_major[i] != NODATA_SOIL:
                new[k] = land_major[i]; stats['land_major'] += 1
            elif nearest_code is not None and 0 <= i < len(cr) and np.isfinite(cr[i]):
                sr = int(min(cr[i] * soil_h / map_h, soil_h - 1)) + off_r
                sc = int(min(cc[i] * soil_w / map_w, soil_w - 1)) + off_c
                new[k] = int(nearest_code[sr, sc]); stats['nearest'] += 1
    return new, stats


def assign_soil(lsb, ids, polytypes, soil_path, bbox, land_soil=True):
    """Convenience wrapper: read the soil raster for bbox = (xmin, xmax, ymin, ymax) and classify."""
    soil, soil_buf, window, wbuf = read_soil_windows(soil_path, bbox)
    return soil_for_ids(lsb, ids, polytypes, soil, soil_buf, window, wbuf, land_soil=land_soil)
