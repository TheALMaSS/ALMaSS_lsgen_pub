"""Checks that a landscape meets what ALMaSS needs to read it without dumping or exiting.

Used by Part 3 just before writing (check_landscape raises LandscapeCheckError), and on finished folders:

    python lsgen/checks.py <part3_dir> [--pn-table flower_resource_dir_or_csv]

Rules (ALMaSS, github.com/TheALMaSS/ALMaSS_pub; Landscape::ReadPolys, ::Landscape, soil check, NewElement):
- PolyRefNum 0..N-1, unique, sorted; every map value in 0..N-1 (else dump + exit);
- Area = pixel count of the polygon on the map and > 0 (else dump + exit);
- centroid inside its own polygon (else dump + exit);
- soil 1-14 except water types 80/90/96/100 (else exit, year >= 2026);
- every polygon type known to ALMaSS, none of 30/218/2112, none of the types ALMaSS cannot manage in a
  Danish landscape (500, 501, 520-525, 528) (exit); field types have a farm, non-field types none (exit);
- FarmRef < number of farms; farm types 32-48;
- every polyref column an integer without missing values (a float or 'nan' corrupts ALMaSS's read);
- latitude and longitude in the header (0/0 means the world file was missing);
- flower curve: -3, -1, or > 0 and not an empty curve; optionally every curve > 0 is in the habitat table
  and carries flowers there;
- map width and height multiples of 10; .lse/.lss/.lsa present, finite, and map size / 10;
- polyref header starts with "DK Latitude".
"""
import argparse
import gzip
import os
import struct
import sys

import numpy as np
import pandas as pd

from almass_rules import (FIELD_TYPES, WATER_SOIL_TYPES, FORBIDDEN_TYPES, EMPTY_CURVES, VALID_TYPES,
                                 DK_EXIT_TYPES, FARM_TYPE_RANGE)


class LandscapeCheckError(Exception):
    pass


def check_landscape(lsb, df_polyref, n_farms, header_line=None, lse=None, lss=None, lsa=None,
                    table_curves=None, farm_types=None, max_examples=5):
    """Return nothing if all is well; raise LandscapeCheckError listing every failed rule."""
    errs = []

    def fail(rule, mask_or_list, col='PolyRefNum'):
        if isinstance(mask_or_list, (np.ndarray, pd.Series)) and mask_or_list.dtype == bool:
            n = int(np.asarray(mask_or_list).sum())
            if n:
                ex = df_polyref.loc[np.asarray(mask_or_list), col].head(max_examples).tolist()
                errs.append(f'{rule}: {n} (e.g. {ex})')
        elif mask_or_list:
            errs.append(f'{rule}: {mask_or_list}')

    h, w = lsb.shape
    if h % 10 or w % 10:
        errs.append(f'map size {w}x{h} is not a multiple of 10')
    ids = df_polyref['PolyRefNum'].to_numpy().astype(np.int64)
    n = len(ids)
    if not np.array_equal(ids, np.arange(n)):
        errs.append('PolyRefNum is not 0..N-1 in order')
    mmin, mmax = int(lsb.min()), int(lsb.max())
    if mmin < 0 or mmax >= n:
        errs.append(f'map values outside 0..{n-1} (min {mmin}, max {mmax})')
    else:
        counts = np.bincount(lsb.ravel(), minlength=n)
        area = df_polyref['Area'].to_numpy().astype(np.int64)
        fail('Area differs from pixel count', area != counts[ids])
        fail('Area 0', area <= 0)
        cx = df_polyref['CentroidX'].to_numpy().astype(np.int64)
        cy = df_polyref['CentroidY'].to_numpy().astype(np.int64)
        inside = (cx >= 0) & (cx < w) & (cy >= 0) & (cy < h)
        ok = np.zeros(n, bool)
        ok[inside] = lsb[cy[inside], cx[inside]] == ids[inside]
        fail('centroid not inside its polygon', ~ok)
    pt = df_polyref['PolyType'].to_numpy().astype(int)
    soil = df_polyref['SoilType'].to_numpy().astype(int)
    fail('soil not 1-14 on a land polygon', ~np.isin(pt, list(WATER_SOIL_TYPES)) & ((soil < 1) | (soil > 14)))
    fail('polygon type unknown to ALMaSS', ~np.isin(pt, list(VALID_TYPES)))
    fail('forbidden polygon type (30/218/2112)', np.isin(pt, list(FORBIDDEN_TYPES)))
    fail('polygon type ALMaSS cannot manage in DK', np.isin(pt, list(DK_EXIT_TYPES)))
    for col in df_polyref.columns:
        v = df_polyref[col]
        if v.isna().any() or not pd.api.types.is_integer_dtype(v):
            errs.append(f'polyref column {col} is not integer or has missing values')
    farm = df_polyref['FarmRef'].to_numpy().astype(int)
    is_field = np.isin(pt, list(FIELD_TYPES))
    fail('field type without a farm', is_field & (farm < 0))
    fail('farm on a non-field type', ~is_field & (farm >= 0))
    fail('FarmRef >= number of farms', farm >= n_farms)
    if farm_types is not None:
        ft = np.asarray(farm_types).astype(int)
        lo, hi = FARM_TYPE_RANGE
        if ((ft < lo) | (ft > hi)).any():
            errs.append(f'farm types outside {lo}-{hi}: {sorted(set(ft[(ft < lo) | (ft > hi)].tolist()))}')
    curve = df_polyref['PollenNectarCurve'].to_numpy().astype(int)
    fail('flower curve not -3, -1 or > 0', ~((curve == -3) | (curve == -1) | (curve > 0)))
    fail('empty flower curve', np.isin(curve, list(EMPTY_CURVES)))
    if table_curves is not None:
        fail('flower curve missing from the habitat table', (curve > 0) & ~np.isin(curve, list(table_curves)))
    if header_line is not None:
        hp = header_line.split()
        if len(hp) < 5 or hp[0] != 'DK' or hp[1] != 'Latitude' or hp[3] != 'Longitude':
            errs.append(f'polyref header is "{header_line.strip()}"')
        elif float(hp[2]) == 0.0 or float(hp[4]) == 0.0:
            errs.append('latitude/longitude 0 in the polyref header (world file missing?)')
    for name, g in (('lse', lse), ('lss', lss), ('lsa', lsa)):
        if g is None:
            errs.append(f'{name} missing')
        else:
            if g.shape != (h // 10, w // 10):
                errs.append(f'{name} size {g.shape[::-1]} is not map size / 10')
            if not np.isfinite(g).all():
                errs.append(f'{name} has non-finite values')
    if errs:
        raise LandscapeCheckError('; '.join(errs))


# ---------------------------------------------------------------- checking finished folders
def read_lsb(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rb') as f:
        f.read(12)
        w = struct.unpack('<i', f.read(4))[0]; hh = struct.unpack('<i', f.read(4))[0]
        return np.frombuffer(f.read(), dtype=np.int32)[:w * hh].reshape(hh, w)


def read_grid(path):
    with open(path, 'rb') as f:
        f.read(12)
        w = struct.unpack('<i', f.read(4))[0]; hh = struct.unpack('<i', f.read(4))[0]
        return np.frombuffer(f.read(), dtype=np.float32)[:w * hh].reshape(hh, w)


def check_folder(d, flower_dir=None, landscapes=None):
    names = sorted(f[:-len('_polyref.txt')] for f in os.listdir(d) if f.endswith('_polyref.txt'))
    if landscapes:
        names = [n for n in names if n in landscapes]
    bad = 0
    for ls in names:
        p = os.path.join(d, ls)
        try:
            with open(p + '_polyref.txt') as f:
                header = f.readline()
            df = pd.read_csv(p + '_polyref.txt', sep='\t', skiprows=2)
            with open(p + '_farmref.txt') as f:
                nf = int(f.readline())
                ft = [int(l.split('\t')[1]) for l in f if l.strip()]
            lsb = read_lsb(p + '.lsb.gz' if os.path.exists(p + '.lsb.gz') else p + '.lsb')
            grids = [read_grid(p + e) if os.path.exists(p + e) else None for e in ('.lse', '.lss', '.lsa')]
            tc = None
            if flower_dir:
                fp = os.path.join(flower_dir, f'flower_resource_{ls}.csv')
                if os.path.exists(fp):
                    t = pd.read_csv(fp, comment='#')
                    tot = t.groupby('curve')[['nectar_qty', 'pollen_qty']].sum().sum(axis=1)
                    tc = set(tot[tot > 0].index.tolist())      # curves that carry flowers
            check_landscape(lsb, df, nf, header, *grids, table_curves=tc, farm_types=ft)
            print(f'{ls} OK')
        except Exception as e:
            bad += 1
            print(f'{ls} FAIL {e}')
    print(f'{len(names) - bad} OK, {bad} failed')
    return bad


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Check finished ALMaSS landscape files')
    ap.add_argument('dir')
    ap.add_argument('--flower-dir', default=None, help='folder with flower_resource_<ID>.csv')
    ap.add_argument('--landscape', nargs='*', default=None)
    a = ap.parse_args()
    sys.exit(1 if check_folder(a.dir, a.flower_dir, a.landscape) else 0)
