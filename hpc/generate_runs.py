#!/usr/bin/env python3
"""
generate_runs.py
================
Reads the national 10x10 km grid GDB and writes the landscape list (config/dk/runs.csv).

Usage:
    python hpc/generate_runs.py --gdb <data>/inputs/DK_10km_grid.gdb [--output config/dk/runs.csv] [--ids 1,5,10]

The GDB layer DKKN_10km_etrs89_19a24_intersect_dkland_26d28 contains 653
cells covering all of Denmark. Each cell provides xmin/xmax/ymin/ymax in
UTM32N (EPSG:25832) and a unique name (KN10kmDK) and integer ID (UniqueID).

Output ls_name is formatted as DK_ID<UniqueID zero-padded to 3 digits>.
"""

import argparse
import sys
from pathlib import Path

import fiona
import pandas as pd

# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
BASE_DIR   = Path(__file__).resolve().parent.parent
CONFIG     = BASE_DIR / 'config' / 'dk'
GRID_LAYER = 'DKKN_10km_etrs89_19a24_intersect_dkland_26d28'

GDB_NAME      = 'GeoDanmark.gdb'             # path relative to <data>/inputs/
FIELDS_LAYER  = 'Marker_2024.gpkg'           # path relative to <data>/inputs/, contains geometry
FIELD_TABLE   = 'farm_classification/MarkerInputs_2024.csv'   # relative to <data>/outputs/; TOV/TOLE/FARM_ID, joined on Marknr+Journalnr

SRS_EPSG      = 25832

# Landscape config (constant across all cells)
LANDSCAPE_CONFIG = {
    'inland':            0,
    'field_id':          'FIELD_ID',
    'farm_id':           'FARM_ID',
    'crop_id':           'TOV',
    'farmtype_id':       'FarmType',
    'newpastures_codes': '',
    'newrotation_codes': '',
    'building_codes':    '250',
    'roadveg_codes':     '105;110',
    'pylon_codes':       '150',
    'trees_codes':       '640;641',
    'water_codes':       '380;440;435;436;437',
}


def load_grid(gdb_path: Path, layer: str, ids: list | None = None) -> list:
    rows = []
    with fiona.open(str(gdb_path), layer=layer) as src:
        for feat in src:
            props = feat['properties']
            uid   = int(props['UniqueID'])
            if ids and uid not in ids:
                continue
            rows.append({
                'UniqueID':   uid,
                'KN10kmDK':   props['KN10kmDK'],
                'xminUTM32N': int(props['xminUTM32N']),
                'xmaxUTM32N': int(props['xmaxUTM32N']),
                'yminUTM32N': int(props['yminUTM32N']),
                'ymaxUTM32N': int(props['ymaxUTM32N']),
            })
    rows.sort(key=lambda r: r['UniqueID'])
    return rows


def build_runs_df(rows: list) -> pd.DataFrame:
    records = []
    for r in rows:
        uid = r['UniqueID']
        records.append({
            'ls_name':      f'DK_ID{uid:03d}',
            'gdb':          GDB_NAME,
            'fields_layer': FIELDS_LAYER,
            'field_table':  FIELD_TABLE,
            'srs_epsg':     SRS_EPSG,
            'xmn':          r['xminUTM32N'],
            'xmx':          r['xmaxUTM32N'],
            'ymn':          r['yminUTM32N'],
            'ymx':          r['ymaxUTM32N'],
            **LANDSCAPE_CONFIG,
        })
    return pd.DataFrame(records)


def main():
    global FIELD_TABLE
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output', default=str(CONFIG / 'runs.csv'),
                        help='Output runs.csv path (default: config/dk/runs.csv)')
    parser.add_argument('--ids', default=None,
                        help='Comma-separated UniqueID values to include (default: all 653)')
    parser.add_argument('--gdb', required=True,
                        help='Path to the grid GDB (inputs/README.md)')
    parser.add_argument('--layer', default=GRID_LAYER,
                        help='Layer name inside the GDB')
    parser.add_argument('--field-table', default=FIELD_TABLE,
                        help=f'Farm-classification field table, relative to <data>/outputs/ (default: {FIELD_TABLE})')
    args = parser.parse_args()
    FIELD_TABLE = args.field_table

    ids = [int(x) for x in args.ids.split(',')] if args.ids else None

    gdb_path = Path(args.gdb)
    if not gdb_path.exists():
        print(f'ERROR: Grid GDB not found: {gdb_path}', file=sys.stderr)
        sys.exit(1)

    print(f'Reading grid from: {gdb_path}')
    print(f'Layer:             {args.layer}')
    rows = load_grid(gdb_path, args.layer, ids)
    print(f'Cells loaded:      {len(rows)}')

    df = build_runs_df(rows)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f'Written:           {out}  ({len(df)} rows)')
    print(f'\nFirst 5 rows:')
    print(df[['ls_name', 'xmn', 'xmx', 'ymn', 'ymx']].head().to_string(index=False))


if __name__ == '__main__':
    main()
