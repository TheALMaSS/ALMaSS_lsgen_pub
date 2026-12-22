#!/usr/bin/env python
# coding: utf-8

""" part3_reformat.py (Stage 3)
    Based on: lsgen_part3_24c26.py (ArcGIS implementation)

    Modified to:
    - Use configurable paths (cross-platform compatible)
    - Replace arcpy with open source alternatives:
      - rasterio for raster operations
      - geopandas/fiona for vector operations
      - pyproj for coordinate reference systems
      - shapely for geometry operations
    - Simplified output: only final files directly to output folder

    This script handles the last step of landscape processing: generation of the ALMaSS input files

    Inputs (from Part 2):
      - ATTR_<landscape>.csv   (polygon attributes with LINK/TOLE codes)
      - FIELDS_<landscape>.csv (field/farm data)
      - SOIL_<landscape>.csv   (soil types per polygon)
      - ASCII_<landscape>.txt  (ASCII grid of polygon IDs)

    Outputs (ready for ALMaSS; formats in docs/method.md, Section S1.8):
      - <landscape>.lsb(.gz)     (binary landscape map, 1m resolution, int32)
      - <landscape>.lse/.lss/.lsa (elevation, slope, aspect, 10m resolution, float32)
      - <landscape>_polyref.txt  (polygon table: type, area, farm, soil, openness, centroid, flower curve)
      - <landscape>_farmref.txt  (farm table: local farm number, farm type)
      - <landscape>_farm_ids.csv (local farm number -> national farm number and type)
"""

import pandas as pd
import numpy as np
import os
import os.path
import subprocess
import shutil
import random
import math
import argparse
import gc
import gzip
from pathlib import Path

# Open source GIS libraries (replacing arcpy)
try:
    import rasterio
    from rasterio.features import shapes, rasterize
    from rasterio.crs import CRS
    from rasterio.transform import from_bounds
    HAS_RASTERIO = True
except ImportError:
    HAS_RASTERIO = False
    print("Warning: rasterio not installed. Some GIS features will be disabled.")

try:
    import geopandas as gpd
    from shapely.geometry import shape
    HAS_GEOPANDAS = True
except ImportError:
    HAS_GEOPANDAS = False
    print("Warning: geopandas not installed. Some GIS features will be disabled.")

try:
    from pyproj import CRS as PyprojCRS
    HAS_PYPROJ = True
except ImportError:
    HAS_PYPROJ = False
    print("Warning: pyproj not installed. Some projection features will be disabled.")

# local modules load
from readcsv import readcsv
from gis2almass import make_farms_df
from gis2almass import make_polyref_df
from ascii2lsb import ascii2lsb
from utm2latlng import utmToLatLng
from landscape_manipulations import perform_full_manipulation
from almass_rules import FIELD_TYPES
from soil import assign_soil
from flower_curves import load_lookup, assign_curves
from openness import compute_openness
from checks import check_landscape, LandscapeCheckError


def Trace(function_name, *argv):
    function_name = function_name + '():\t'
    print("Create ALMaSS Files: ", function_name, *argv)


def compute_slope_aspect(elev, cellsize):
    """
    Compute slope (degrees) and aspect (degrees) from an elevation array by
    central differences (numpy.gradient), with ArcGIS Slope/Aspect conventions
    (not the Horn 1981 3x3 weighted method).

    Must be called on the BUFFERED elevation array (before clipping to the LSB
    extent) so that boundary pixels have valid neighbours; the buffer pixels are
    discarded by the subsequent clip.

    Aspect convention: degrees clockwise from north (0-360); flat cells = -1,
    matching the PolyRef 'Aspect' attribute definition.

    Args:
        elev: 2D float elevation array (north-up; row 0 is the northern edge).
        cellsize: pixel size in metres (10 m for the DHM grid).

    Returns:
        (slope_deg, aspect_deg) as float32 arrays, same shape as elev.
    """
    elev = elev.astype(np.float64, copy=False)
    # np.gradient returns (d/d(row), d/d(col)). dzdx is the west->east gradient.
    # dzdy_rows is the north->south gradient (row index increases southward).
    dzdy_rows, dzdx = np.gradient(elev, cellsize)

    # Slope magnitude is independent of the dz/dy sign convention.
    slope_deg = np.degrees(np.arctan(np.hypot(dzdx, dzdy_rows)))

    # Aspect: ESRI convention — direction the slope faces (downhill), measured
    # clockwise from north (0=N, 90=E, 180=S, 270=W); flat cells = -1. ESRI's
    # internal dz/dy is the raw north->south row gradient (dzdy_rows), NOT negated.
    # Verified against known cases: elevation high in the north -> aspect 180 (S),
    # high in the east -> aspect 270 (W).
    aspect = np.degrees(np.arctan2(dzdy_rows, -dzdx))
    aspect = np.where(aspect < 0.0, 90.0 - aspect,
             np.where(aspect > 90.0, 450.0 - aspect, 90.0 - aspect))
    # Flat cells (no gradient) -> -1
    flat = (dzdx == 0.0) & (dzdy_rows == 0.0)
    aspect = np.where(flat, -1.0, aspect)

    return slope_deg.astype(np.float32), aspect.astype(np.float32)


def clip_to_lsb(arr, row_offset, col_offset, lse_height, lse_width, fill=0.0):
    """
    Clip a buffered 10 m raster to the LSB extent using pixel offsets.

    Mirrors the elevation clip used for the LSE file so that elevation, slope,
    and aspect are clipped identically. Handles the case where the requested
    window extends beyond the available array (pads with ``fill``).
    """
    row_start = max(0, row_offset)
    row_end = row_start + lse_height
    col_start = max(0, col_offset)
    col_end = col_start + lse_width

    if (row_end <= arr.shape[0] and col_end <= arr.shape[1] and
            row_start >= 0 and col_start >= 0):
        return arr[row_start:row_end, col_start:col_end]

    out = np.full((lse_height, lse_width), fill, dtype=arr.dtype)
    src_row_start = max(0, -row_offset)
    src_col_start = max(0, -col_offset)
    dst_row_start = max(0, row_offset)
    dst_col_start = max(0, col_offset)
    copy_h = min(lse_height - dst_row_start, arr.shape[0] - src_row_start)
    copy_w = min(lse_width - dst_col_start, arr.shape[1] - src_col_start)
    if copy_h > 0 and copy_w > 0:
        out[dst_row_start:dst_row_start+copy_h, dst_col_start:dst_col_start+copy_w] = \
            arr[src_row_start:src_row_start+copy_h, src_col_start:src_col_start+copy_w]
    return out


def write_binary_grid(filename, magic, width, height, data_f32):
    """
    Write an ALMaSS binary grid file: 12-byte magic header, int32 width and
    height (little-endian), then float32 row-major body. Used for .lse/.lss/.lsa.
    """
    import struct
    with open(filename, 'wb') as file:
        file.write(magic)
        file.write(struct.pack('<i', width))
        file.write(struct.pack('<i', height))
        data_f32.astype(np.float32).tofile(file)


# ============================================================================
# OPEN SOURCE REPLACEMENTS FOR ARCPY FUNCTIONS
# ============================================================================

def get_spatial_reference(epsg_code):
    """Replace arcpy.SpatialReference() with pyproj CRS"""
    if HAS_PYPROJ:
        return PyprojCRS.from_epsg(epsg_code)
    elif HAS_RASTERIO:
        return CRS.from_epsg(epsg_code)
    else:
        return f"EPSG:{epsg_code}"


def path_exists(path):
    """Replace arcpy.Exists() with os.path.exists()"""
    return os.path.exists(path)


def create_geopackage(gpkg_path):
    """Replace arcpy.CreateFileGDB_management() with GeoPackage creation"""
    # GeoPackage is created automatically when writing first layer
    # Just ensure directory exists
    os.makedirs(os.path.dirname(gpkg_path), exist_ok=True)
    return gpkg_path


def ascii_to_raster(ascii_path, output_tif_path, data_type="int32", crs=None):
    """Replace arcpy.ASCIIToRaster_conversion() with rasterio"""
    if not HAS_RASTERIO:
        print(f"Skipping ASCII to raster conversion (rasterio not available): {ascii_path}")
        return None

    # Read ASCII header
    with open(ascii_path, 'r') as f:
        ncols = int(f.readline().split()[1])
        nrows = int(f.readline().split()[1])
        xllcorner = float(f.readline().split()[1])
        yllcorner = float(f.readline().split()[1])
        cellsize = float(f.readline().split()[1])
        nodata_value = int(f.readline().split()[1])

        # Read data - handle potentially ragged rows
        data = np.full((nrows, ncols), nodata_value, dtype=np.int32)
        for i, line in enumerate(f):
            if i >= nrows:
                break
            row = [int(x) for x in line.split()]
            row_len = min(len(row), ncols)
            data[i, :row_len] = row[:row_len]

    # Calculate transform
    transform = from_bounds(
        xllcorner,
        yllcorner,
        xllcorner + ncols * cellsize,
        yllcorner + nrows * cellsize,
        ncols,
        nrows
    )

    # Write raster
    with rasterio.open(
        output_tif_path,
        'w',
        driver='GTiff',
        height=nrows,
        width=ncols,
        count=1,
        dtype=data.dtype,
        crs=crs,
        transform=transform,
        nodata=nodata_value
    ) as dst:
        dst.write(data, 1)

    return output_tif_path


def raster_to_polygon(raster_path, output_path, simplify=False):
    """Replace arcpy.RasterToPolygon_conversion() with rasterio + geopandas"""
    if not HAS_RASTERIO or not HAS_GEOPANDAS:
        print(f"Skipping raster to polygon conversion (dependencies not available): {raster_path}")
        return None

    with rasterio.open(raster_path) as src:
        image = src.read(1)
        crs = src.crs
        transform = src.transform

        # Extract shapes
        results = (
            {'properties': {'gridcode': v}, 'geometry': s}
            for s, v in shapes(image, transform=transform)
            if v != src.nodata
        )

        # Create GeoDataFrame
        geoms = list(results)
        if not geoms:
            return None

        gdf = gpd.GeoDataFrame.from_features(geoms, crs=crs)

        if simplify:
            gdf['geometry'] = gdf['geometry'].simplify(tolerance=1)

        # Save
        if output_path.endswith('.shp'):
            gdf.to_file(output_path)
        else:
            gdf.to_file(output_path, driver='GPKG')

        return output_path


def add_geometry_area(gdf_or_path, area_unit="SQUARE_METERS"):
    """Replace arcpy.AddGeometryAttributes_management() with geopandas"""
    if not HAS_GEOPANDAS:
        print("Skipping add geometry area (geopandas not available)")
        return None

    if isinstance(gdf_or_path, str):
        gdf = gpd.read_file(gdf_or_path)
    else:
        gdf = gdf_or_path

    # Calculate area (assumes projected CRS)
    gdf['POLY_AREA'] = gdf.geometry.area

    if isinstance(gdf_or_path, str):
        gdf.to_file(gdf_or_path)

    return gdf


def copy_features(input_path, output_path):
    """Replace arcpy.CopyFeatures_management() with geopandas"""
    if not HAS_GEOPANDAS:
        print(f"Skipping copy features (geopandas not available): {input_path}")
        return None

    gdf = gpd.read_file(input_path)

    if output_path.endswith('.gpkg') or '.gpkg' in output_path:
        gdf.to_file(output_path, driver='GPKG')
    elif output_path.endswith('.shp'):
        gdf.to_file(output_path)
    else:
        gdf.to_file(output_path, driver='GPKG')

    return output_path


def join_tables(left_gdf_or_path, right_df_or_path, left_on, right_on, how='left'):
    """Replace arcpy join operations with geopandas/pandas merge"""
    if not HAS_GEOPANDAS:
        print("Skipping table join (geopandas not available)")
        return None

    if isinstance(left_gdf_or_path, str):
        left_gdf = gpd.read_file(left_gdf_or_path)
    else:
        left_gdf = left_gdf_or_path

    if isinstance(right_df_or_path, str):
        if right_df_or_path.endswith('.csv') or right_df_or_path.endswith('.txt'):
            right_df = pd.read_csv(right_df_or_path, sep=' ')
        else:
            right_df = gpd.read_file(right_df_or_path)
    else:
        right_df = right_df_or_path

    result = left_gdf.merge(right_df, left_on=left_on, right_on=right_on, how=how)

    return gpd.GeoDataFrame(result, geometry='geometry', crs=left_gdf.crs)


def feature_to_raster(gdf_or_path, value_field, output_path, cell_size=1, crs=None):
    """Replace arcpy.FeatureToRaster_conversion() with rasterio rasterize"""
    if not HAS_RASTERIO or not HAS_GEOPANDAS:
        print(f"Skipping feature to raster (dependencies not available): {output_path}")
        return None

    if isinstance(gdf_or_path, str):
        gdf = gpd.read_file(gdf_or_path)
    else:
        gdf = gdf_or_path

    # Get bounds
    minx, miny, maxx, maxy = gdf.total_bounds

    # Calculate dimensions
    width = int((maxx - minx) / cell_size)
    height = int((maxy - miny) / cell_size)

    # Create transform
    transform = from_bounds(minx, miny, maxx, maxy, width, height)

    # Create shapes for rasterization
    shapes_list = [(geom, value) for geom, value in zip(gdf.geometry, gdf[value_field])]

    # Rasterize
    raster = rasterize(
        shapes_list,
        out_shape=(height, width),
        transform=transform,
        fill=0,
        dtype=np.int32
    )

    # Write
    with rasterio.open(
        output_path,
        'w',
        driver='GTiff',
        height=height,
        width=width,
        count=1,
        dtype=np.int32,
        crs=crs or gdf.crs,
        transform=transform
    ) as dst:
        dst.write(raster, 1)

    return output_path


# ============================================================================
# CONFIGURATION
# ============================================================================

def get_default_config():
    """Return default configuration with cross-platform paths

    Simplified config - Part 3 now outputs only 3 files directly to output path:
    - <landscape>.lsb (binary landscape map)
    - <landscape>_polyref.txt (polygon reference table)
    - <landscape>_farmref.txt (farm reference table)
    """
    base_dir = Path(__file__).parent.parent

    return {
        # Processing options
        'withAttrib1': 0,  # Include extra attribute column in polyref

        # Paths
        'path': str(base_dir / "output"),  # Output path for final files
        'sourceRoot': str(base_dir / "source"),  # Input source
        #'sourceRoot': str(base_dir / "Part3InputFiles_for502LSs"),  # Input source

        # Spatial reference
        'epsg_code': 25832,  # ETRS_1989_UTM_Zone_32N

        # Manipulation options (performed before saving)
        'skip_manipulations': False,  # Set True to skip all manipulations
        'compress_lsb': False,        # gzip the .lsb output (~50x smaller)
        'consolidate_polys': False,   # Consolidate polygons with no behavior
        'remove_small_polys': False,  # Remove polygons below min_poly_area
        'min_poly_area': 100,         # Minimum polygon area in pixels

        # Pollen/nectar lookup table (TOLE -> curve); required
        'pn_lookup': None,  # Path to CSV file mapping TOLE -> PN curve number
        # Soil from the USDA soil-texture raster with the land-soil fix (soil.py), flower curves
        # with the leaf-type and green-share rules (flower_curves.py, needs the HRL 2018 rasters),
        # ALMaSS's own openness method (openness.py) and the ALMaSS input checks
        # (checks.py). Without 'soil' the Part 2 soil table is used; without 'hrl_dir' the
        # forest and built-up curves come from the lookup alone.
        'soil': None,      # USDA soil-texture raster (e.g. <data>/inputs/USDAsoiltype.gdb)
        'hrl_dir': None,   # folder with DLT/<ID>.tif and IMD/<ID>.tif

        # Landscapes to process
        'landscapes': [],  # Will be populated from input files
    }


def discover_landscapes(source_root, attr_dir="ATTR"):
    """Discover available landscapes from ATTR files"""
    landscapes = []
    attr_path = Path(source_root) / attr_dir

    if attr_path.exists():
        for f in attr_path.glob("ATTR_*.csv"):
            # Extract landscape name from ATTR_<name>.csv
            name = f.stem.replace("ATTR_", "")
            landscapes.append(name)

    return sorted(landscapes)


def find_dir_case_insensitive(parent_dir, dirname):
    """Find a directory with case-insensitive matching"""
    parent_path = Path(parent_dir)
    if not parent_path.exists():
        return None

    # Try exact match first
    exact_path = parent_path / dirname
    if exact_path.exists() and exact_path.is_dir():
        return str(exact_path)

    # Try case-insensitive match
    dirname_lower = dirname.lower()
    for d in parent_path.iterdir():
        if d.is_dir() and d.name.lower() == dirname_lower:
            return str(d)

    return None


def find_file_case_insensitive(directory, filename):
    """Find a file with case-insensitive matching"""
    dir_path = Path(directory)
    if not dir_path.exists():
        return None

    # Try exact match first
    exact_path = dir_path / filename
    if exact_path.exists():
        return str(exact_path)

    # Try case-insensitive match
    filename_lower = filename.lower()
    for f in dir_path.iterdir():
        if f.name.lower() == filename_lower:
            return str(f)

    return None


# ============================================================================
# MAIN PROCESSING FUNCTIONS
# ============================================================================

def _remove_outputs(*paths):
    """Remove files this run already wrote for a landscape that then failed its checks."""
    for p in paths:
        for q in (p, p + '.gz'):
            if q and os.path.exists(q):
                os.remove(q)


def process_landscape(landscape_name, config):
    """Process a single landscape - generates 3 final ALMaSS files:
    - <landscape>.lsb (binary landscape map)
    - <landscape>_polyref.txt (polygon reference table)
    - <landscape>_farmref.txt (farm reference table)
    """
    print(f"\n{'='*60}")
    print(f"Processing: {landscape_name}")
    print(f"{'='*60}")

    # Get configuration values
    output_path = config['path']
    sourceRoot = config['sourceRoot']
    withAttrib1 = config['withAttrib1']

    # Create single output directory
    os.makedirs(output_path, exist_ok=True)

    # Source Input Files - try multiple possible locations
    possible_source_paths = [
        os.path.join(sourceRoot, "ATTR", f"ATTR_{landscape_name}.csv"),
        os.path.join(sourceRoot, landscape_name, "outputs", "ALMaSS_files", f"ATTR_{landscape_name}.csv"),
    ]

    attr_filename = None
    for p in possible_source_paths:
        if os.path.exists(p):
            attr_filename = p
            break

    if attr_filename is None:
        print(f"ERROR: Could not find ATTR file for {landscape_name}")
        print(f"Searched in: {possible_source_paths}")
        return False

    # Derive other filenames from attr location
    source_dir = os.path.dirname(attr_filename)
    if "ATTR" in source_dir:
        # Files are split across directories
        base_source = os.path.dirname(source_dir)

        # Try to find directories with case-insensitive matching
        fields_dir = find_dir_case_insensitive(base_source, "FIELDS")
        soil_dir = find_dir_case_insensitive(base_source, "SOIL")

        # Try to find files with case-insensitive matching
        fields_filename = find_file_case_insensitive(
            fields_dir, f"FIELDS_{landscape_name}.csv") if fields_dir else None
        soil_filename = find_file_case_insensitive(
            soil_dir, f"SOIL_{landscape_name}.csv") if soil_dir else None

        # For ASCII files, try multiple naming conventions
        ascii_dir = os.path.join(base_source, "ascii")
        raster_ascii_filename = (
            find_file_case_insensitive(ascii_dir, f"ASCII_{landscape_name}.txt") or
            find_file_case_insensitive(ascii_dir, f"ascii_{landscape_name.lower()}.txt") or
            find_file_case_insensitive(ascii_dir, f"{landscape_name}.txt")
        )
        tfw_file = (
            find_file_case_insensitive(ascii_dir, f"{landscape_name}.tfw") or
            find_file_case_insensitive(ascii_dir, f"{landscape_name.lower()}.tfw")
        )
    else:
        base_source = source_dir
        fields_filename = os.path.join(source_dir, f"FIELDS_{landscape_name}.csv")
        soil_filename = os.path.join(source_dir, f"SOIL_{landscape_name}.csv")
        raster_ascii_filename = os.path.join(source_dir, f"ASCII_{landscape_name}.txt")
        tfw_file = os.path.join(source_dir, f"{landscape_name}.tfw")

    # Check if required files exist. FIELDS is deliberately NOT required: a
    # landscape can legitimately contain no agricultural fields (open sea, small
    # islands, purely urban cells), in which case Part 1/2 produce no FIELDS
    # file. Such a landscape is still valid — it just has no farms.
    required_files = {
        'ATTR': attr_filename,
        'SOIL': soil_filename,
        'ASCII': raster_ascii_filename
    }
    missing_files = [name for name, path in required_files.items() if path is None or not os.path.exists(path)]

    if missing_files:
        print(f"ERROR: Missing required files for {landscape_name}:")
        for name in missing_files:
            path = required_files.get(name)
            if path:
                print(f"  - {name}: {path}")
            else:
                print(f"  - {name}: not found")
        return False

    # Compress the .lsb map on write (ALMaSS detects gzip from file content)
    compress_lsb = config.get('compress_lsb', False)

    # Final output files (directly in output_path)
    lsb_filename = os.path.join(output_path, f"{landscape_name}.lsb")
    lse_filename = os.path.join(output_path, f"{landscape_name}.lse")
    lss_filename = os.path.join(output_path, f"{landscape_name}.lss")  # slope (degrees)
    lsa_filename = os.path.join(output_path, f"{landscape_name}.lsa")  # aspect (degrees, flat=-1)
    polyref_filename = os.path.join(output_path, f"{landscape_name}_polyref.txt")
    farmref_filename = os.path.join(output_path, f"{landscape_name}_farmref.txt")

    # Try to find elevation GeoTIFF from Part 1 output
    elevation_tif = None
    possible_elevation_paths = [
        # Standard location: sourceRoot/../part1/<landscape>/Elevation_<landscape>.tif
        os.path.join(sourceRoot, "..", "part1", landscape_name, f"Elevation_{landscape_name}.tif"),
        # Alternative: same directory structure
        os.path.join(base_source, "..", "part1", landscape_name, f"Elevation_{landscape_name}.tif"),
        # Direct in base_source
        os.path.join(base_source, f"Elevation_{landscape_name}.tif"),
        os.path.join(base_source, "Elevation", f"Elevation_{landscape_name}.tif"),
        # Legacy paths
        os.path.join(sourceRoot, "..", "outputs", "part1", landscape_name, f"Elevation_{landscape_name}.tif"),
        os.path.join(base_source, "..", "outputs", "part1", landscape_name, f"Elevation_{landscape_name}.tif"),
    ]
    for elev_path in possible_elevation_paths:
        if os.path.exists(elev_path):
            elevation_tif = elev_path
            print(f"  Found elevation file: {elevation_tif}")
            break

    # Extract latitude and longitude from world file (if exists)
    latitude = 0.0
    longitude = 0.0

    if tfw_file and os.path.exists(tfw_file):
        try:
            with open(tfw_file) as file:
                lines = file.readlines()
                if len(lines) >= 6:
                    easting = float(lines[4].strip())
                    northing = float(lines[5].strip())
                    latitude, longitude = utmToLatLng(32, easting, northing)
        except Exception as e:
            print(f"Warning: Could not read TFW file: {e}")
    else:
        print(f"Warning: TFW file not found")

    print("Running Part 3 processing...")
    import struct

    # Read ASCII file directly into memory (no intermediate file writes)
    print("  Reading ASCII raster into memory...")
    with open(raster_ascii_filename, 'r') as f:
        ncols = int(f.readline().split()[1])
        nrows = int(f.readline().split()[1])
        xllcorner = float(f.readline().split()[1])
        yllcorner = float(f.readline().split()[1])
        cellsize = float(f.readline().split()[1])
        nodata_line = f.readline()  # Skip nodata line

        # Read raster data into numpy array
        lsb_array = np.zeros((nrows, ncols), dtype=np.int32)
        for row_idx in range(nrows):
            line = f.readline().strip()
            if line:
                values = [int(x) for x in line.split()]
                lsb_array[row_idx, :len(values)] = values

    lsb_width = ncols
    lsb_height = nrows
    print(f"    Loaded map: {lsb_width}x{lsb_height}")

    # Read the ATTR, FIELDS and SOIL Files
    print("  Reading input CSV files...")
    # Include FARM_ID and TOV: make_polyref_df needs FARM_ID to populate FarmRef
    # (fields -> farm link) and TOV to set Attrib1 for orchard/bush-fruit polygons.
    # Omitting them left FarmRef = -1 for every polygon.
    _attr_wanted = ['OBJECTID', 'Value', 'Count', 'LINK', 'FARM_ID', 'TOV']
    _attr_have = pd.read_csv(attr_filename, nrows=0, encoding='latin-1').columns.tolist()
    _attr_usecols = [c for c in _attr_wanted if c in _attr_have]
    df_attr = readcsv(attr_filename, sep=',', header=0, encoding='latin-1',
                     usecols=_attr_usecols)

    # Read FIELDS file - handle both uppercase and mixed case column names.
    # A landscape with no farmland has no FIELDS file; carry on with an empty
    # table so the map, elevation and (empty) farm reference are still written.
    if fields_filename and os.path.exists(fields_filename):
        df_fields_raw = readcsv(fields_filename, sep=',', header=0, encoding='latin-1')
        # Normalize column names to uppercase for consistent processing
        df_fields_raw.columns = [c.upper() for c in df_fields_raw.columns]
    else:
        print("    No FIELDS file for this landscape - proceeding with no fields")
        df_fields_raw = pd.DataFrame(
            columns=['JOURNALNR', 'AFGKODE', 'ORGANIC', 'TOV', 'TOLE',
                     'FARM_ID', 'FARMTYPE', 'GRIDCODE', 'SHAPE_AREA'])

    # Required columns for Part 3 processing
    fields_cols = ['JOURNALNR', 'AFGKODE', 'ORGANIC', 'TOV', 'TOLE',
                   'FARM_ID', 'FARMTYPE', 'GRIDCODE', 'SHAPE_AREA']

    # Check which columns exist
    available_cols = [c for c in fields_cols if c in df_fields_raw.columns]
    missing_cols = [c for c in fields_cols if c not in df_fields_raw.columns]
    if missing_cols:
        print(f"    Warning: Missing FIELDS columns (will add defaults): {missing_cols}")

    # Start with available columns
    df_fields = df_fields_raw[available_cols].copy()

    # Add missing columns with sensible defaults
    if 'JOURNALNR' not in df_fields.columns:
        df_fields['JOURNALNR'] = ''
    if 'AFGKODE' not in df_fields.columns:
        df_fields['AFGKODE'] = 0
    if 'ORGANIC' not in df_fields.columns:
        df_fields['ORGANIC'] = 0
    if 'FARMTYPE' not in df_fields.columns:
        df_fields['FARMTYPE'] = 1  # Default farm type
    if 'SHAPE_AREA' not in df_fields.columns:
        df_fields['SHAPE_AREA'] = 1.0

    # Ensure integer types for join/comparison correctness
    df_fields['FARM_ID']  = pd.to_numeric(df_fields['FARM_ID'],  errors='coerce').fillna(-1).astype(int)
    df_fields['FARMTYPE'] = pd.to_numeric(df_fields['FARMTYPE'], errors='coerce').fillna(2).astype(int)
    df_fields['GRIDCODE'] = pd.to_numeric(df_fields['GRIDCODE'], errors='coerce').fillna(0).astype(int)

    df_soil = readcsv(soil_filename, sep=',', header=0, encoding='latin-1',
                     usecols=['OID', 'Value', 'COUNT', 'AREA', 'MAJORITY'])

    # Load pollen/nectar lookup table if provided
    pn_lookup = None
    pn_lookup_path = config.get('pn_lookup', None)
    if not pn_lookup_path or not os.path.exists(pn_lookup_path):
        raise LandscapeCheckError(f"flower-curve lookup missing: {pn_lookup_path}")
    if pn_lookup_path and os.path.exists(pn_lookup_path):
        print(f"  Loading pollen/nectar lookup from: {pn_lookup_path}")
        pn_lookup = pd.read_csv(pn_lookup_path)
        print(f"    Loaded {len(pn_lookup)} TOLE -> PN curve mappings")

    # Make Polyref File
    print("  Creating polyref dataframe...")
    df_polyref, polyref_columnorder = make_polyref_df(df_attr, df_fields, df_soil, withAttrib1, pn_lookup=pn_lookup)

    # Make FarmRefs File
    print("  Creating farmref dataframe...")
    df_new_farm_numbers, df_farmrefs = make_farms_df(df_polyref, df_fields)
    # national farm id of each local farm (written next to the farmref, so farm types can be
    # changed later without regenerating the landscape)
    global_of_local = dict(zip(df_new_farm_numbers['FARM_ID_LOCAL'].astype(int),
                               df_new_farm_numbers['Global_Farm_ID'].astype(int)))

    # Changing global farm ids to local farm ids in polyref file. Only field-type polygons may
    # belong to a farm (ALMaSS exits otherwise). Fields without a CVR (global id -1) go to the
    # nominal farm; every other polygon with global id -1 (roads, forest, water...) stays -1.
    farm_map = df_new_farm_numbers.set_index('Global_Farm_ID')['FARM_ID_LOCAL']
    glob_farm = pd.to_numeric(df_polyref['FarmRef_global'], errors='coerce').fillna(-1).astype(int)
    df_polyref['FarmRef'] = glob_farm.where(glob_farm >= 0).map(farm_map)
    if -1 in farm_map.index:
        is_field = df_polyref['PolyType'].astype(int).isin(FIELD_TYPES)
        df_polyref.loc[is_field & (glob_farm < 0), 'FarmRef'] = farm_map.loc[-1]
    df_polyref['FarmRef'] = df_polyref['FarmRef'].fillna(-1).astype(int)

    # Perform landscape manipulations (all in memory)
    # This replicates C++ Landscape constructor manipulations
    if not config.get('skip_manipulations', False):
        print("  Performing landscape manipulations...")

        # A failure here is fatal (it used to be caught, leaving centroids at -1 and the map and
        # polyref possibly out of step).
        lsb_array, df_polyref, manip_flags = perform_full_manipulation(
            lsb_array=lsb_array,
            polyref_df=df_polyref,
            landscape_width=lsb_width,
            landscape_height=lsb_height,
            do_renumber=True,  # Always renumber for consistency
            do_consolidate=config.get('consolidate_polys', False),
            do_remove_small=config.get('remove_small_polys', False),
            min_area=config.get('min_poly_area', 100),
            do_calc_centroids=True,  # Always calculate centroids
            do_calc_openness=False,
            skip_openness=True,      # ALMaSS method below, once the ids are final
            verbose=True
        )
        print("    Manipulations complete!")

    # Drop farms that have no field polygon in this cell's final map. After the
    # field-separation and never-remove-fields fixes, the only farms left without
    # a polygon are those whose field(s) fall entirely in the 200 m buffer halo
    # (outside the cell) and were correctly clipped out — they genuinely do not
    # belong to this landscape. A farmref entry with no polygon makes ALMaSS emit
    # "Farm with no fields (N)". Keep only farms still referenced by a polyref
    # FarmRef and renumber the survivors contiguously from 0, updating polyref in
    # lockstep.
    if ('df_farmrefs' in dir() and df_farmrefs is not None and len(df_farmrefs) > 0
            and 'df_polyref' in dir() and df_polyref is not None):
        used_farms = set(int(v) for v in df_polyref.loc[df_polyref['FarmRef'] >= 0, 'FarmRef'].tolist())
        n_before = len(df_farmrefs)
        df_farmrefs = df_farmrefs[df_farmrefs['FARM_ID_LOCAL'].astype(int).isin(used_farms)].copy()
        old_ids = sorted(int(v) for v in df_farmrefs['FARM_ID_LOCAL'].tolist())
        farm_old_to_new = {old: new for new, old in enumerate(old_ids)}
        df_farmrefs['FARM_ID_LOCAL'] = df_farmrefs['FARM_ID_LOCAL'].astype(int).map(farm_old_to_new)
        global_of_local = {farm_old_to_new[o]: global_of_local.get(o, -1) for o in old_ids}
        df_farmrefs = df_farmrefs.sort_values('FARM_ID_LOCAL').reset_index(drop=True)
        df_polyref['FarmRef'] = df_polyref['FarmRef'].astype(int).map(
            lambda v: farm_old_to_new.get(v, -1) if v >= 0 else -1)
        if len(df_farmrefs) != n_before:
            print(f"  Pruned {n_before - len(df_farmrefs)} farm(s) with no in-cell field polygon "
                  f"({n_before} -> {len(df_farmrefs)})")

    # Reconcile LSB polygon IDs and polyref to a contiguous 0-based index.
    # ALMaSS requires PolyRefNum in [0, n_polygons-1] and every LSB pixel value
    # to have a matching polyref row. Upstream renumbering could leave the map
    # 0-based while the polyref started at 1 (e.g. the background/sea polygon 0
    # present in the map but missing from the polyref), desyncing the two.
    if 'df_polyref' in dir() and df_polyref is not None and len(df_polyref) > 0:
        lsb_ids = np.unique(lsb_array)
        lsb_ids = lsb_ids[lsb_ids >= 0]  # ignore any nodata/negative sentinels

        # A polygon on the map without a polyref row would be a dangling reference in ALMaSS:
        # stop. A polyref row without pixels (area 0) makes ALMaSS dump: drop it.
        pr_ids = set(int(v) for v in df_polyref['PolyRefNum'].tolist())
        missing = [int(v) for v in lsb_ids if int(v) not in pr_ids]
        if missing:
            raise LandscapeCheckError(f"{len(missing)} polygon id(s) on the map have no polyref row "
                                      f"(e.g. {missing[:5]})")
        map_id_set = set(int(v) for v in lsb_ids)
        n_dropped = len(pr_ids - map_id_set)
        if n_dropped:
            print(f"  Dropping {n_dropped} polyref row(s) with no pixels on the map")
            df_polyref = df_polyref[df_polyref['PolyRefNum'].astype(int).isin(map_id_set)]

        # Contiguous 0-based mapping over the map ids, in sorted order.
        all_ids = sorted(map_id_set)
        old_to_new = {old: new for new, old in enumerate(all_ids)}

        # Remap the LSB array via a LUT.
        max_old = max(all_ids)
        lut = np.full(max_old + 1, -1, dtype=np.int32)
        for old, new in old_to_new.items():
            lut[old] = new
        valid = (lsb_array >= 0) & (lsb_array <= max_old)
        lsb_array[valid] = lut[lsb_array[valid]]

        # Remap polyref PolyRefNum and sort by it.
        df_polyref = df_polyref.copy()
        df_polyref['PolyRefNum'] = df_polyref['PolyRefNum'].astype(int).map(old_to_new)
        df_polyref = df_polyref.dropna(subset=['PolyRefNum'])
        df_polyref['PolyRefNum'] = df_polyref['PolyRefNum'].astype(int)
        df_polyref = df_polyref.sort_values('PolyRefNum').reset_index(drop=True)
        print(f"  Reindexed polygons to 0-based: PolyRefNum 0..{len(all_ids)-1} "
              f"({len(df_polyref)} polyref rows)")

    # ---- Soil, flower curves and openness on the final polygon ids ----
    ids_final = df_polyref['PolyRefNum'].to_numpy().astype(np.int64)
    ptype_final = df_polyref['PolyType'].to_numpy().astype(np.int64)
    map_bounds = (xllcorner, yllcorner, xllcorner + lsb_width * cellsize, yllcorner + lsb_height * cellsize)
    if config.get('soil'):
        print("  Soil from the USDA soil-texture raster (majority, land-soil fix)...")
        soil_codes, soil_stats = assign_soil(lsb_array, ids_final, ptype_final, config['soil'],
                                             (map_bounds[0], map_bounds[2], map_bounds[1], map_bounds[3]))
        df_polyref['SoilType'] = soil_codes
        print(f"    land polygons moved off water soil: {soil_stats['land_major']} by majority, "
              f"{soil_stats['nearest']} by nearest land soil")
    if pn_lookup_path:
        print("  Flower curves (lookup, leaf type, green share)...")
        curves, curve_info = assign_curves(lsb_array, ptype_final, load_lookup(pn_lookup_path),
                                           config.get('hrl_dir'), landscape_name, map_bounds) \
            if config.get('hrl_dir') else (np.array([load_lookup(pn_lookup_path)[int(t)] for t in ptype_final]), {})
        df_polyref['PollenNectarCurve'] = curves
        print(f"    {curve_info}")
    print("  Openness (ALMaSS method)...")
    df_polyref['Openness'] = compute_openness(lsb_array, ptype_final)

    # Save LSB file (binary landscape map). Optionally gzip it: the map is by
    # far the largest output (400MB for a 10x10 km landscape) and compresses
    # ~50x. ALMaSS detects gzip from the file content, so a .lsb.gz loads
    # without any config change. Only the .lsb is worth compressing — the
    # elevation/slope/aspect files are float data and barely shrink.
    if compress_lsb:
        lsb_filename = lsb_filename + '.gz'
    print(f"  Saving LSB to: {lsb_filename}")
    _lsb_open = (lambda p: gzip.open(p, 'wb', compresslevel=6)) if compress_lsb else \
                (lambda p: open(p, 'wb'))
    with _lsb_open(lsb_filename) as file:
        # Write 12-byte header "An LSB File\0"
        file.write(b"An LSB File\0")
        # Write width and height as 32-bit integers
        file.write(struct.pack('<i', lsb_width))
        file.write(struct.pack('<i', lsb_height))
        # Write raster data as 32-bit integers (row by row).
        # tofile() needs a real file handle, so go through tobytes() for gzip.
        if compress_lsb:
            file.write(lsb_array.astype(np.int32).tobytes())
        else:
            lsb_array.astype(np.int32).tofile(file)

    # Save LSE / LSS / LSA files (binary elevation, slope, aspect maps @ 10m)
    # LSE dimensions: LSB dimensions / 10 (1m -> 10m)
    lse_width = lsb_width // 10
    lse_height = lsb_height // 10
    lse_saved = False

    if elevation_tif and os.path.exists(elevation_tif):
        print(f"  Loading elevation from: {elevation_tif}")
        try:
            with rasterio.open(elevation_tif) as src:
                elevation_arr = src.read(1)
                elev_transform = src.transform

                # Get elevation TIF extent
                elev_xmin = elev_transform.c
                elev_ymax = elev_transform.f
                elev_cellsize = elev_transform.a  # 10m resolution
                elev_xmax = elev_xmin + elevation_arr.shape[1] * elev_cellsize
                elev_ymin = elev_ymax - elevation_arr.shape[0] * elev_cellsize

                # LSB extent (from ASCII header, at 1m resolution)
                # xllcorner, yllcorner are the lower-left corner
                lsb_xmin = xllcorner
                lsb_ymin = yllcorner
                lsb_xmax = xllcorner + lsb_width * cellsize
                lsb_ymax = yllcorner + lsb_height * cellsize

                print(f"    Elevation TIF extent: ({elev_xmin}, {elev_ymin}) to ({elev_xmax}, {elev_ymax})")
                print(f"    LSB extent: ({lsb_xmin}, {lsb_ymin}) to ({lsb_xmax}, {lsb_ymax})")

                # Compute slope and aspect on the BUFFERED elevation array first,
                # so that boundary pixels of the final (clipped) window have valid
                # neighbours. The buffer halo is then discarded by the clip below.
                slope_arr, aspect_arr = compute_slope_aspect(elevation_arr, elev_cellsize)

                # Pixel offsets from the elevation (buffered) origin to the LSB
                # origin, in 10 m pixels. The same offsets clip all three arrays.
                col_offset = int(round((lsb_xmin - elev_xmin) / elev_cellsize))
                row_offset = int(round((elev_ymax - lsb_ymax) / elev_cellsize))

                if elevation_arr.shape != (lse_height, lse_width):
                    print(f"    Buffered dims {elevation_arr.shape} -> clipping to ({lse_height}, {lse_width}) "
                          f"at row_offset={row_offset}, col_offset={col_offset}")
                    elevation_out = clip_to_lsb(elevation_arr, row_offset, col_offset,
                                                lse_height, lse_width, fill=0.0)
                    slope_out = clip_to_lsb(slope_arr, row_offset, col_offset,
                                            lse_height, lse_width, fill=0.0)
                    aspect_out = clip_to_lsb(aspect_arr, row_offset, col_offset,
                                             lse_height, lse_width, fill=-1.0)
                else:
                    # No buffer present; arrays are already at LSB extent.
                    elevation_out, slope_out, aspect_out = elevation_arr, slope_arr, aspect_arr

                if elevation_out.shape == (lse_height, lse_width):
                    print(f"  Saving LSE to: {lse_filename}")
                    write_binary_grid(lse_filename, b"An LSE File\0",
                                      lse_width, lse_height, elevation_out)
                    print(f"  Saving LSS (slope) to: {lss_filename}")
                    write_binary_grid(lss_filename, b"An LSS File\0",
                                      lse_width, lse_height, slope_out)
                    print(f"  Saving LSA (aspect) to: {lsa_filename}")
                    write_binary_grid(lsa_filename, b"An LSA File\0",
                                      lse_width, lse_height, aspect_out)
                    lse_saved = True
                    print(f"    Dimensions: {lse_width}x{lse_height} (10m resolution)")
                    print(f"    Elevation range: {np.nanmin(elevation_out):.1f} to {np.nanmax(elevation_out):.1f} m")
                    print(f"    Slope range: {np.nanmin(slope_out):.1f} to {np.nanmax(slope_out):.1f} deg")
                    valid_aspect = aspect_out[aspect_out >= 0]
                    if valid_aspect.size:
                        print(f"    Aspect range (non-flat): {valid_aspect.min():.1f} to {valid_aspect.max():.1f} deg")
                else:
                    print(f"  Error: Could not match elevation to LSB dimensions")

        except Exception as e:
            print(f"  Warning: Could not create LSE/LSS/LSA files: {e}")
            import traceback
            traceback.print_exc()

    if not lse_saved:
        _remove_outputs(lsb_filename, lse_filename, lss_filename, lsa_filename)
        raise LandscapeCheckError("no elevation: .lse/.lss/.lsa not created (ALMaSS needs them)")

    # ALMaSS input checks; on failure remove what was written for this landscape and stop.
    polyref_header = f'DK Latitude {latitude} Longitude {longitude}\n'
    try:
        check_landscape(lsb_array, df_polyref[polyref_columnorder], len(df_farmrefs), polyref_header,
                        elevation_out, slope_out, aspect_out,
                        farm_types=df_farmrefs['FarmType'] if len(df_farmrefs) else [])
    except LandscapeCheckError:
        _remove_outputs(lsb_filename, lse_filename, lss_filename, lsa_filename)
        raise
    print("  ALMaSS input checks passed")

    # Save Polyref file
    print(f"  Saving polyref to: {polyref_filename}")
    with open(polyref_filename, 'w') as file:
        file.write(polyref_header)
        file.write(f'{len(df_polyref)}\n')
        df_polyref[polyref_columnorder].to_csv(file, header=True, index=False, sep='\t', lineterminator='\n')

    # Save Farmref file
    print(f"  Saving farmref to: {farmref_filename}")
    with open(farmref_filename, 'w') as file:
        file.write(f'{len(df_farmrefs)}\n')
        df_farmrefs.to_csv(file, header=False, index=False, sep='\t', lineterminator='\n')
    farmids_filename = os.path.join(output_path, f"{landscape_name}_farm_ids.csv")
    pd.DataFrame({'farm_local': df_farmrefs['FARM_ID_LOCAL'].astype(int),
                  'farm_national': [global_of_local.get(int(v), -1) for v in df_farmrefs['FARM_ID_LOCAL']],
                  'farm_type': df_farmrefs['FarmType'].astype(int)}).to_csv(farmids_filename, index=False)

    print(f"\nOutput files:")
    print(f"  - {lsb_filename} ({os.path.getsize(lsb_filename) / (1024*1024):.1f} MB)")
    if lse_saved:
        print(f"  - {lse_filename} ({os.path.getsize(lse_filename) / (1024*1024):.1f} MB)")
        print(f"  - {lss_filename} ({os.path.getsize(lss_filename) / (1024*1024):.1f} MB)")
        print(f"  - {lsa_filename} ({os.path.getsize(lsa_filename) / (1024*1024):.1f} MB)")
    print(f"  - {polyref_filename}")
    print(f"  - {farmref_filename}")

    print(f"\n{landscape_name} ... completed")

    # Explicitly free large objects to prevent memory accumulation across landscapes
    del lsb_array
    del df_attr, df_fields, df_fields_raw, df_soil
    del df_polyref, df_farmrefs, df_new_farm_numbers
    if 'elevation_arr' in dir():
        del elevation_arr
    gc.collect()

    return True


def main():
    """Main entry point"""
    parser = argparse.ArgumentParser(
        description='Generate ALMaSS input files from landscape data',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Process a specific landscape
  python lsgen_part3_runnable.py --landscape DK_ID045

  # Process all discovered landscapes
  python lsgen_part3_runnable.py --all

  # List available landscapes
  python lsgen_part3_runnable.py --list

  # Use custom paths
  python lsgen_part3_runnable.py --landscape DK_ID045 --source /path/to/input --output /path/to/output
"""
    )

    parser.add_argument('--landscape', '-l', type=str, help='Landscape name to process')
    parser.add_argument('--all', '-a', action='store_true', help='Process all discovered landscapes')
    parser.add_argument('--list', action='store_true', help='List available landscapes')
    parser.add_argument('--source', '-s', type=str, help='Source root directory (with ATTR/, Fields/, Soil/, ascii/ subdirs)')
    parser.add_argument('--output', '-o', type=str, help='Output directory for final files')
    parser.add_argument('--no-manipulations', action='store_true', help='Skip landscape manipulations (centroids, openness, renumber)')
    parser.add_argument('--compress-lsb', action='store_true', help='Write the .lsb map gzip compressed as <landscape>.lsb.gz (~50x smaller; ALMaSS reads it directly)')
    parser.add_argument('--consolidate-polys', action='store_true', help='Consolidate polygons with no special behavior')
    parser.add_argument('--remove-small-polys', action='store_true', help='Remove small polygons below threshold')
    parser.add_argument('--min-poly-area', type=int, default=100, help='Minimum polygon area for removal (default: 100 pixels)')
    parser.add_argument('--pn-lookup', type=str, required=True, help='Path to pollen/nectar lookup CSV file (e.g., config/dk/pn_lookup.csv)')
    parser.add_argument('--soil', type=str, help='USDA soil-texture raster; soil per polygon with the land-soil fix')
    parser.add_argument('--hrl-dir', type=str, help='Folder with HRL 2018 DLT/<ID>.tif and IMD/<ID>.tif for the forest and built-up flower curves')

    args = parser.parse_args()

    # Get default config
    config = get_default_config()

    # Override with command line arguments
    if args.source:
        config['sourceRoot'] = args.source
    if args.output:
        config['path'] = args.output
    if args.no_manipulations:
        config['skip_manipulations'] = True
    if args.compress_lsb:
        config['compress_lsb'] = True
    if args.consolidate_polys:
        config['consolidate_polys'] = True
    if args.remove_small_polys:
        config['remove_small_polys'] = True
    if args.min_poly_area:
        config['min_poly_area'] = args.min_poly_area
    if args.pn_lookup:
        config['pn_lookup'] = args.pn_lookup
    if args.soil:
        config['soil'] = args.soil
    if args.hrl_dir:
        config['hrl_dir'] = args.hrl_dir

    # Discover available landscapes
    landscapes = discover_landscapes(config['sourceRoot'])

    if not landscapes:
        # Try alternative location
        alt_source = os.path.join(os.path.dirname(__file__), '..', 'Part3InputFiles_for502LSs')
        if os.path.exists(alt_source):
            config['sourceRoot'] = alt_source
            landscapes = discover_landscapes(config['sourceRoot'])

    if args.list:
        print(f"Source directory: {config['sourceRoot']}")
        print(f"\nAvailable landscapes ({len(landscapes)}):")
        for ls in landscapes:
            print(f"  - {ls}")
        return 0

    # Determine which landscapes to process
    if args.landscape:
        landscapes_to_process = [args.landscape]
    elif args.all:
        landscapes_to_process = landscapes
    else:
        # Default: show help
        parser.print_help()
        print(f"\n\nAvailable landscapes: {len(landscapes)}")
        if landscapes:
            print(f"First few: {landscapes[:5]}")
        return 0

    print(f"Source: {config['sourceRoot']}")
    print(f"Output: {config['path']}")
    print(f"Landscapes to process: {len(landscapes_to_process)}")
    print()

    # Check for GIS libraries
    print("GIS library status:")
    print(f"  rasterio: {'available' if HAS_RASTERIO else 'NOT AVAILABLE'}")
    print(f"  geopandas: {'available' if HAS_GEOPANDAS else 'NOT AVAILABLE'}")
    print(f"  pyproj: {'available' if HAS_PYPROJ else 'NOT AVAILABLE'}")
    print()

    # Process landscapes
    success_count = 0
    fail_count = 0

    for landscape in landscapes_to_process:
        try:
            if process_landscape(landscape, config):
                success_count += 1
            else:
                fail_count += 1
        except Exception as e:
            print(f"ERROR processing {landscape}: {e}")
            import traceback
            traceback.print_exc()
            fail_count += 1

    print(f"\n{'='*60}")
    print(f"Processing complete: {success_count} success, {fail_count} failed")
    print(f"{'='*60}")

    return 0 if fail_count == 0 else 1


if __name__ == "__main__":
    import sys
    sys.exit(main())
