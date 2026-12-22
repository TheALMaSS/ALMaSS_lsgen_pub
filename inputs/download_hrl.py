#!/usr/bin/env python3
"""Download the Copernicus High Resolution Layers 2018 used by Stage 3, one 10 x 10 km tile per landscape.

  DLT/<ID>.tif  Dominant Leaf Type 2018 (0 = no trees, 1 = broadleaf, 2 = coniferous)
  IMD/<ID>.tif  Imperviousness Density 2018 (0-100 %, values > 100 are no data)

Each tile is 1000 x 1000 cells of 10 m in EPSG:25832, cut from the EEA image services with nearest-neighbour
resampling. The tiles used for the published landscapes are listed with their SHA-256 in hrl2018_sources.tsv;
each download is checked against that list (a mismatch is reported, not fatal: the service may have been
reprocessed since).

Usage:
    python inputs/download_hrl.py <data>/inputs/HRL2018 [--runs config/dk/runs.csv] [--ids DK_ID300,DK_ID116]
"""
import argparse
import csv
import hashlib
import os
import sys
import time
import urllib.request
from pathlib import Path

SERVICES = {
    'DLT': 'https://image.discomap.eea.europa.eu/arcgis/rest/services/GioLandPublic/HRL_DominantLeafType2018/ImageServer/exportImage',
    'IMD': 'https://image.discomap.eea.europa.eu/arcgis/rest/services/GioLandPublic/HRL_ImperviousnessDensity_2018/ImageServer/exportImage',
}
REPO = Path(__file__).resolve().parent.parent


def tile_url(service, xmn, xmx, ymn, ymx):
    nx, ny = (int(xmx) - int(xmn)) // 10, (int(ymx) - int(ymn)) // 10
    return (f'{SERVICES[service]}?bbox={xmn},{ymn},{xmx},{ymx}&bboxSR=25832&imageSR=25832&size={nx},{ny}'
            '&format=tiff&pixelType=U8&interpolation=RSP_NearestNeighbor&f=image')


def fetch(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                data = r.read()
            if data[:2] in (b'II', b'MM'):          # a TIFF, not an error page
                return data
            raise IOError(f'not a TIFF: {data[:200]!r}')
        except Exception as e:                      # network hiccup or service error: retry
            if i == tries - 1:
                raise
            print(f'  retry {i + 1}: {e}', file=sys.stderr)
            time.sleep(10 * (i + 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out_dir', help='target folder, e.g. <data>/inputs/HRL2018')
    ap.add_argument('--runs', default=str(REPO / 'config' / 'dk' / 'runs.csv'))
    ap.add_argument('--ids', default=None, help='comma-separated landscape names (default: all in --runs)')
    ap.add_argument('--overwrite', action='store_true')
    args = ap.parse_args()

    known = {}
    src = Path(__file__).resolve().parent / 'hrl2018_sources.tsv'
    if src.exists():
        with open(src, newline='') as f:
            known = {r['file']: r['sha256'] for r in csv.DictReader(f, delimiter='\t')}

    with open(args.runs, newline='', encoding='utf-8') as f:
        runs = list(csv.DictReader(f))
    if args.ids:
        want = set(args.ids.split(','))
        runs = [r for r in runs if r['ls_name'] in want]

    n_ok = n_diff = 0
    for r in runs:
        for service in SERVICES:
            rel = f'{service}/{r["ls_name"]}.tif'
            path = Path(args.out_dir) / rel
            if path.exists() and not args.overwrite:
                data = path.read_bytes()
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                data = fetch(tile_url(service, r['xmn'], r['xmx'], r['ymn'], r['ymx']))
                tmp = path.with_suffix('.tif.part')
                tmp.write_bytes(data)
                os.replace(tmp, path)
            sha = hashlib.sha256(data).hexdigest()
            if rel in known and known[rel] != sha:
                n_diff += 1
                print(f'{rel}: differs from the tile used for the published landscapes')
            else:
                n_ok += 1
    print(f'{n_ok + n_diff} tiles in {args.out_dir}; {n_diff} differ from hrl2018_sources.tsv')
    return 1 if n_diff else 0


if __name__ == '__main__':
    sys.exit(main())
