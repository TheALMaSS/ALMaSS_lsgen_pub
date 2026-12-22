"""
download_fvm_data.py

Downloads three datasets for a given year from the FVM GeoServer WFS:
  - Marker:Marker_{year}
  - Miljoe_og_oekologitilsagn:Oekologiske_arealer_{year}
  - Jordbrugsanalyser:CHR{yy}

Usage:
  python download_fvm_data.py <year> <output_dir>

Example:
  python farm_classification/download_fvm_data.py 2024 <data>/inputs

Output files (GeoPackage format):
  <output_dir>/Marker_{year}.gpkg
  <output_dir>/Oekologiske_arealer_{year}.gpkg
  <output_dir>/CHR{yy}.gpkg

Strategy for large layers (Marker):
  Denmark is split into a 4x4 geographic tile grid (EPSG:25832).
  Each tile is downloaded independently with N_WORKERS parallel threads,
  then all tiles are combined into a single output file.
  Small layers (Oekologiske, CHR) use simple pagination without tiling.
"""

import sys
import math
import time
from pathlib import Path

import geopandas as gpd
import pandas as pd

WFS_URL    = 'https://geodata.fvm.dk/geoserver/ows'
PAGE_SIZE  = 2000
MAX_RETRIES = 10
RETRY_WAIT = 30   # seconds between retries
N_WORKERS  = 2    # parallel threads per tile

# Denmark bounding box in EPSG:25832, split into 4x4 tiles
DK_XMIN, DK_XMAX = 440000, 900000
DK_YMIN, DK_YMAX = 6050000, 6420000
TILE_COLS, TILE_ROWS = 8, 8
TILE_CRS = 'EPSG:25832'

# Layers with more than this many features use bbox tiling
TILING_THRESHOLD = 100_000


def make_tiles():
    """Return list of (xmin, ymin, xmax, ymax) tiles covering Denmark."""
    dx = (DK_XMAX - DK_XMIN) / TILE_COLS
    dy = (DK_YMAX - DK_YMIN) / TILE_ROWS
    tiles = []
    for row in range(TILE_ROWS):
        for col in range(TILE_COLS):
            tiles.append((
                DK_XMIN + col * dx,
                DK_YMIN + row * dy,
                DK_XMIN + (col + 1) * dx,
                DK_YMIN + (row + 1) * dy,
            ))
    return tiles


def wfs_url(layer: str, start: int, count: int, bbox: tuple = None) -> str:
    url = (
        f'{WFS_URL}?service=WFS&version=2.0.0&request=GetFeature'
        f'&typeName={layer}&outputFormat=application/json'
        f'&startIndex={start}&count={count}'
    )
    if bbox:
        url += f'&bbox={bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]},{TILE_CRS}'
    return url


def get_count(layer: str, bbox: tuple = None) -> int:
    import urllib.request, re
    url = (f'{WFS_URL}?service=WFS&version=2.0.0&request=GetFeature'
           f'&typeName={layer}&resultType=hits')
    if bbox:
        url += f'&bbox={bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]},{TILE_CRS}'
    with urllib.request.urlopen(url, timeout=30) as r:
        content = r.read().decode()
    m = re.search(r'numberMatched="(\d+)"', content)
    if not m:
        raise RuntimeError(f'Could not get count for {layer}')
    return int(m.group(1))


def fetch_page(layer: str, start: int, bbox: tuple = None) -> gpd.GeoDataFrame:
    """Fetch one page, with retries."""
    import urllib.request, io
    url = wfs_url(layer, start, PAGE_SIZE, bbox=bbox)
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                raw = r.read()
            try:
                text = raw.decode('utf-8')
            except UnicodeDecodeError:
                text = raw.decode('iso-8859-1')
            return gpd.read_file(io.StringIO(text))
        except Exception as e:
            if attempt == MAX_RETRIES:
                raise RuntimeError(f'offset {start} failed after {MAX_RETRIES} attempts: {e}')
            time.sleep(RETRY_WAIT)


def download_tile(layer: str, bbox: tuple, tile_idx: int, n_tiles: int) -> gpd.GeoDataFrame:
    """Download all pages for one bbox tile, pages fetched sequentially."""
    total = get_count(layer, bbox=bbox)
    if total == 0:
        return None
    pages = math.ceil(total / PAGE_SIZE)
    gdfs = []
    for page in range(pages):
        t0 = time.time()
        print(f'    tile {tile_idx+1}/{n_tiles}: page {page+1}/{pages} ({total:,} features) ...', end='\r')
        gdf = fetch_page(layer, page * PAGE_SIZE, bbox=bbox)
        elapsed = time.time() - t0
        print(f'    tile {tile_idx+1}/{n_tiles}: page {page+1}/{pages} done in {elapsed:.1f}s        ', end='\r')
        gdfs.append(gdf)
    return pd.concat(gdfs, ignore_index=True)


def download_layer(layer: str, out_path: Path):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    total = get_count(layer)
    print(f'  {layer}: {total:,} features')

    if total > TILING_THRESHOLD:
        # Use bbox tiling + parallel workers
        tiles = make_tiles()
        print(f'  Using {len(tiles)} geographic tiles, {N_WORKERS} parallel workers')

        results = {}
        completed = 0

        with ThreadPoolExecutor(max_workers=N_WORKERS) as executor:
            futures = {
                executor.submit(download_tile, layer, tile, i, len(tiles)): i
                for i, tile in enumerate(tiles)
            }
            for future in as_completed(futures):
                i = futures[future]
                try:
                    results[i] = future.result()
                except Exception as e:
                    print(f'\n    tile {i+1} failed: {e} — retrying sequentially ...')
                    tile = tiles[i]
                    results[i] = download_tile(layer, tile, i, len(tiles))
                completed += 1
                print(f'    {completed}/{len(tiles)} tiles done ...', end='\r')

        print(f'    combining tiles ...              ')
        gdfs = [results[i] for i in range(len(tiles)) if results[i] is not None]

    else:
        # Simple pagination for small layers
        pages = math.ceil(total / PAGE_SIZE)
        print(f'  {pages} pages, sequential download')
        gdfs = []
        for page in range(pages):
            print(f'    page {page+1}/{pages} ...', end='\r')
            gdf = fetch_page(layer, page * PAGE_SIZE)
            gdfs.append(gdf)
        print()

    combined = pd.concat(gdfs, ignore_index=True)
    combined = gpd.GeoDataFrame(combined, crs=gdfs[0].crs)

    # Drop duplicates that may appear at tile boundaries
    if 'id' in combined.columns:
        before = len(combined)
        combined = combined.drop_duplicates(subset='id')
        dupes = before - len(combined)
        if dupes:
            print(f'    dropped {dupes:,} boundary duplicates')

    combined.to_file(out_path, driver='GPKG')
    print(f'  Written {len(combined):,} rows → {out_path}')


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)

    year    = int(sys.argv[1])
    out_dir = Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)

    yy = str(year)[2:]

    layers = [
        (f'Marker:Marker_{year}',                            out_dir / f'Marker_{year}.gpkg'),
        (f'Miljoe_og_oekologitilsagn:Oekologiske_arealer_{year}', out_dir / f'Oekologiske_arealer_{year}.gpkg'),
        (f'Jordbrugsanalyser:CHR{yy}',                       out_dir / f'CHR{yy}.gpkg'),
    ]

    for layer, out_path in layers:
        if out_path.exists():
            print(f'  {out_path.name} already exists — skipping')
            continue
        print(f'Downloading {layer} ...')
        try:
            download_layer(layer, out_path)
        except Exception as e:
            print(f'  ERROR: {e}')

    print('\nDone.')


if __name__ == '__main__':
    main()
