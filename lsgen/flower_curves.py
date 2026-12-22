"""Pollen/nectar (flower) curve per polygon, built into Part 3.

Three rules, in this order:

1. Lookup by polygon type (config/dk/pn_lookup.csv; rotational fields -3; non-habitat -1).
2. Forest 40, 50, 60, 510, 511: broadleaf share from Copernicus HRL Dominant Leaf Type 2018 (10 m;
   1 = broadleaf, 2 = coniferous) over the polygon's 1 m pixels, share = broadleaf / (broadleaf +
   coniferous): >= LEAF_HI -> curve 3 (deciduous), <= LEAF_LO -> 4 (coniferous), otherwise or no tree
   pixels -> 5 (mixed). Thresholds LEAF_HI = 0.70, LEAF_LO = 0.475.
3. Built-up with parkland 16: green share = 1 - mean HRL Imperviousness Density 2018 (%, values > 100 are
   no data) over all TOLE-16 pixels of the landscape; curve 84 + min(int(green * 10), 9).

The HRL rasters are read from <hrl_dir>/DLT/<ID>.tif and <hrl_dir>/IMD/<ID>.tif (downloaded once for the
landscape bounding boxes, 1000 x 1000 cells of 10 m, EPSG:25832).
"""
import os

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import from_bounds

from almass_rules import EMPTY_CURVES

FOREST_TYPES = (40, 50, 60, 510, 511)
LEAF_HI, LEAF_LO = 0.70, 0.475
CURVE_DECIDUOUS, CURVE_CONIFEROUS, CURVE_MIXED = 3, 4, 5
BUILTUP_TYPE = 16
GREEN_BASE = 84


def load_lookup(path):
    """TOLE -> curve dict from a pn lookup csv (columns 'TOLE', 'Pollen/nectar curve no')."""
    df = pd.read_csv(path)
    return dict(zip(df['TOLE'].astype(int), df['Pollen/nectar curve no'].astype(int)))


def _read_hrl_1m(path, bounds, shape):
    """Read an HRL 10 m raster for the landscape bounds and repeat it onto the 1 m map grid."""
    xmin, ymin, xmax, ymax = bounds
    h, w = shape
    with rasterio.open(path) as src:
        win = from_bounds(xmin, ymin, xmax, ymax, src.transform)
        a = src.read(1, window=win, out_shape=(h // 10, w // 10), boundless=True, fill_value=255)
    return np.repeat(np.repeat(a, 10, axis=0), 10, axis=1)


def assign_curves(lsb, polytype_by_id, lookup, hrl_dir, landscape, bounds):
    """Return (curve per polygon id, info dict).

    lsb: (h, w) polygon ids 0..n-1; polytype_by_id: numeric TOLE per id; lookup: TOLE -> curve;
    bounds: (xmin, ymin, xmax, ymax) of the map in EPSG:25832.
    """
    pt = np.asarray(polytype_by_id).astype(int)
    n = len(pt)
    missing = sorted(set(pt.tolist()) - set(lookup))
    if missing:
        raise ValueError(f'polygon types without a flower-curve entry in the lookup: {missing}')
    curve = np.array([lookup[t] for t in pt], dtype=np.int64)
    info = {}

    is_forest = np.isin(pt, FOREST_TYPES)
    if is_forest.any():
        dlt = _read_hrl_1m(os.path.join(hrl_dir, 'DLT', f'{landscape}.tif'), bounds, lsb.shape)
        flat = lsb.ravel()
        nb = np.bincount(flat, weights=(dlt.ravel() == 1), minlength=n)
        nc = np.bincount(flat, weights=(dlt.ravel() == 2), minlength=n)
        del dlt
        tot = nb + nc
        with np.errstate(invalid='ignore', divide='ignore'):
            share = np.where(tot > 0, nb / tot, np.nan)
        leaf = np.full(n, CURVE_MIXED)
        leaf[share >= LEAF_HI] = CURVE_DECIDUOUS
        leaf[share <= LEAF_LO] = CURVE_CONIFEROUS
        curve[is_forest] = leaf[is_forest]
        info['forest_polygons'] = int(is_forest.sum())

    is_built = pt == BUILTUP_TYPE
    if is_built.any():
        imd = _read_hrl_1m(os.path.join(hrl_dir, 'IMD', f'{landscape}.tif'), bounds, lsb.shape).astype(np.float32)
        imd[imd > 100] = np.nan
        sel = is_built[lsb]
        vals = imd[sel]
        del imd
        if np.isfinite(vals).any():
            green = 1.0 - float(np.nanmean(vals)) / 100.0
            gcurve = GREEN_BASE + min(int(green * 10), 9)
        else:
            raise ValueError(f'{landscape}: TOLE 16 present but no imperviousness data under it')
        curve[is_built] = gcurve
        info['green_share'] = round(green, 4)
        info['builtup_curve'] = gcurve

    bad = sorted(set(curve.tolist()) & set(EMPTY_CURVES))
    if bad:
        raise ValueError(f'empty flower curves assigned: {bad}')
    return curve, info
