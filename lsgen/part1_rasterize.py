#!/usr/bin/env python3
"""
part1_rasterize.py (Stage 1)
============================
Open-source version of rasterizeAndStack using rasterio instead of GDAL.

A script to generate a set of rasters from vector layers based on runs.csv
and queries.csv inputs. Rows of queries.csv define output rasters. These
layers are aggregated into "themes" and merged into a composite output
called "MapRaw".

Original Author: Jamie Alison
Converted to rasterio: 2025

Dependencies:
    - numpy
    - pandas
    - rasterio
    - fiona
    - geopandas
    - shapely
    - pyproj
"""

import time
import os
import shutil
import warnings
import sys
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

# Rasterio-based imports (replacing GDAL/OGR)
try:
    import rasterio
    from rasterio.features import rasterize, shapes
    from rasterio.transform import from_bounds
    from rasterio.crs import CRS
    HAS_RASTERIO = True
except ImportError:
    HAS_RASTERIO = False
    print("ERROR: rasterio is required. Install with: pip install rasterio")
    sys.exit(1)

try:
    import geopandas as gpd
    from shapely.geometry import box, shape, mapping, Polygon, MultiPolygon
    from shapely.ops import unary_union
    HAS_GEOPANDAS = True
except ImportError as e:
    HAS_GEOPANDAS = False
    print(f"ERROR: geopandas required. Install with: pip install geopandas shapely")
    print(f"Import error: {e}")
    sys.exit(1)

try:
    from pyproj import CRS as PyprojCRS
    HAS_PYPROJ = True
except ImportError:
    HAS_PYPROJ = False


# =============================================================================
# HELPER FUNCTIONS (replacing common/rasterArrayConversion.py)
# =============================================================================

def raster2array(rasterfn):
    """Read a raster file and return as numpy array."""
    with rasterio.open(rasterfn) as src:
        return src.read(1)


def array2raster(template_fn, output_fn, array, offset=0, dtype=np.uint16):
    """
    Write a numpy array to a raster file using a template for geotransform.

    Args:
        template_fn: Path to template raster for CRS and transform
        output_fn: Path for output raster
        array: numpy array to write
        offset: Optional offset for origin (default 0)
        dtype: numpy dtype for output (default uint16)
    """
    with rasterio.open(template_fn) as src:
        transform = src.transform
        crs = src.crs

        # Apply offset if specified
        if offset != 0:
            new_origin_x = transform.c + offset
            new_origin_y = transform.f - offset
            transform = rasterio.Affine(
                transform.a, transform.b, new_origin_x,
                transform.d, transform.e, new_origin_y
            )
            # Adjust array size
            array = array[offset:-offset, offset:-offset] if offset > 0 else array

    height, width = array.shape

    profile = {
        'driver': 'GTiff',
        'dtype': dtype,
        'width': width,
        'height': height,
        'count': 1,
        'crs': crs,
        'transform': transform,
    }

    with rasterio.open(output_fn, 'w', **profile) as dst:
        dst.write(array.astype(dtype), 1)


def create_mask_raster(output_fn, x_min, y_min, x_max, y_max, pixel_size, crs, fill_value=0):
    """
    Create a mask raster filled with a constant value.

    Args:
        output_fn: Output file path
        x_min, y_min, x_max, y_max: Bounding box coordinates
        pixel_size: Pixel size (resolution)
        crs: Coordinate reference system (EPSG code or CRS object)
        fill_value: Value to fill the raster with

    Returns:
        tuple: (width, height, transform, profile)
    """
    width = int((x_max - x_min) / pixel_size)
    height = int((y_max - y_min) / pixel_size)

    transform = from_bounds(x_min, y_min, x_max, y_max, width, height)

    if isinstance(crs, int):
        crs = CRS.from_epsg(crs)

    profile = {
        'driver': 'GTiff',
        'dtype': np.uint16,
        'width': width,
        'height': height,
        'count': 1,
        'crs': crs,
        'transform': transform,
    }

    data = np.full((height, width), fill_value, dtype=np.uint16)

    with rasterio.open(output_fn, 'w', **profile) as dst:
        dst.write(data, 1)

    return width, height, transform, profile


def read_vector_layer(gdb_path, layer_name, bbox=None, query=None, silent=False):
    """
    Read a vector layer from a geodatabase or file.

    Args:
        gdb_path: Path to geodatabase or vector file
        layer_name: Name of the layer to read
        bbox: Optional bounding box tuple (minx, miny, maxx, maxy)
        query: Optional attribute query string

    Returns:
        GeoDataFrame with the layer data
    """
    try:
        # Try reading with geopandas (supports GDB)
        gdf = gpd.read_file(gdb_path, layer=layer_name, bbox=bbox)

        # Apply attribute query if specified
        if query and query.lower() != "none":
            # Convert SQL-style query to pandas query if needed
            pandas_query = query
            # Only apply SQL-to-pandas conversions if query looks like SQL syntax
            if " = " in pandas_query and " == " not in pandas_query:
                pandas_query = pandas_query.replace(" = ", " == ")
            if " AND " in pandas_query:
                pandas_query = pandas_query.replace(" AND ", " and ")
            if " OR " in pandas_query:
                pandas_query = pandas_query.replace(" OR ", " or ")

            try:
                gdf = gdf.query(pandas_query)
            except Exception as e:
                print(f"  Warning: Could not apply query: {e}")

        return gdf

    except Exception as e:
        if not silent:
            print(f"Error reading layer {layer_name}: {e}")
        return None


def rasterize_vector(gdf, template_path, output_path, burn_value=1, attribute=None,
                     out_shape=None, transform=None, profile=None):
    """
    Rasterize vector features to a raster.

    Args:
        gdf: GeoDataFrame with geometries to rasterize
        template_path: Path to template raster for shape/transform (if out_shape/transform not provided)
        output_path: Output raster path (can be None for in-memory only)
        burn_value: Value to burn (if attribute is None)
        attribute: Optional attribute field to use for burn values
        out_shape: Optional pre-loaded output shape (avoids reading template)
        transform: Optional pre-loaded transform (avoids reading template)
        profile: Optional pre-loaded profile (avoids reading template)

    Returns:
        numpy array of rasterized values
    """
    if gdf is None or len(gdf) == 0:
        if out_shape:
            return np.zeros(out_shape, dtype=np.uint16)
        return None

    # Use provided shape/transform or read from template
    if out_shape is None or transform is None:
        with rasterio.open(template_path) as src:
            out_shape = src.shape
            transform = src.transform
            if profile is None:
                profile = src.profile.copy()

    # Create shapes for rasterization
    if attribute:
        # Use attribute values
        shapes_list = [(mapping(geom), value) for geom, value in
                       zip(gdf.geometry, gdf[attribute]) if geom is not None]
    else:
        # Use burn value for all features
        shapes_list = [(mapping(geom), burn_value) for geom in gdf.geometry
                       if geom is not None]

    if not shapes_list:
        return np.zeros(out_shape, dtype=np.uint16)

    # Rasterize
    out_arr = rasterize(
        shapes_list,
        out_shape=out_shape,
        transform=transform,
        fill=0,
        dtype=np.uint16
    )

    # Write output if path provided
    if output_path:
        if profile is None:
            profile = {
                'driver': 'GTiff',
                'dtype': np.uint16,
                'width': out_shape[1],
                'height': out_shape[0],
                'count': 1,
                'transform': transform,
            }
        profile.update(dtype=np.uint16)
        with rasterio.open(output_path, 'w', **profile) as dst:
            dst.write(out_arr, 1)

    return out_arr


def buffer_geometries(gdf, distance):
    """Buffer all geometries in a GeoDataFrame."""
    if distance <= 0:
        return gdf

    gdf = gdf.copy()
    gdf['geometry'] = gdf.geometry.buffer(distance)
    return gdf


def euclidean_distance_buffer(gdf, template_path, output_path, burn_value, buffer_dist,
                               out_shape=None, transform=None, profile=None):
    """
    Create a buffered raster using Euclidean distance calculation.

    This matches ArcGIS behavior by:
    1. Rasterizing the features without buffer
    2. Computing Euclidean distance from those pixels
    3. Applying threshold based on buffer distance

    Args:
        gdf: GeoDataFrame with geometries
        template_path: Path to template raster (can be None if out_shape/transform provided)
        output_path: Output raster path (can be None for in-memory)
        burn_value: Value to burn for buffered pixels
        buffer_dist: Buffer distance in map units
        out_shape: Optional output shape tuple
        transform: Optional affine transform
        profile: Optional raster profile

    Returns:
        numpy array with buffered raster values
    """
    from scipy import ndimage

    if gdf is None or len(gdf) == 0:
        if out_shape:
            return np.zeros(out_shape, dtype=np.uint16)
        return None

    # Use provided shape/transform or read from template
    if out_shape is None or transform is None:
        with rasterio.open(template_path) as src:
            out_shape = src.shape
            transform = src.transform
            if profile is None:
                profile = src.profile.copy()

    # First rasterize features without buffer (binary mask)
    shapes_list = [(mapping(geom), 1) for geom in gdf.geometry if geom is not None]

    if not shapes_list:
        return np.zeros(out_shape, dtype=np.uint16)

    feature_mask = rasterize(
        shapes_list,
        out_shape=out_shape,
        transform=transform,
        fill=0,
        dtype=np.uint8
    )

    # Compute Euclidean distance transform from feature pixels
    # distance_transform_edt gives distance FROM zero pixels TO nearest non-zero
    # We want distance FROM non-zero pixels, so invert the mask
    distance = ndimage.distance_transform_edt(feature_mask == 0)

    # Create output array: burn_value where distance < buffer_dist
    # Using strict < (not <=) to match ArcGIS behavior which excludes edge pixels
    # at exactly the buffer distance
    out_arr = np.zeros(out_shape, dtype=np.uint16)
    out_arr[distance < buffer_dist] = burn_value

    # Also include the original features
    out_arr[feature_mask > 0] = burn_value

    # Write output if path provided
    if output_path:
        if profile is None:
            profile = {
                'driver': 'GTiff',
                'dtype': np.uint16,
                'width': out_shape[1],
                'height': out_shape[0],
                'count': 1,
                'transform': transform,
            }
        profile.update(dtype=np.uint16)
        with rasterio.open(output_path, 'w', **profile) as dst:
            dst.write(out_arr, 1)

    return out_arr


# =============================================================================
# BATCH LOADING FUNCTIONS
# =============================================================================

def load_gdb_layers(gdb_path, layer_names):
    """
    Pre-load multiple GDB layers for batch processing.

    Call this ONCE at the start of batch processing to load layers
    that will be used across multiple landscapes.

    Args:
        gdb_path: Path to geodatabase
        layer_names: List of layer names to load

    Returns:
        dict mapping layer_name -> GeoDataFrame
    """
    print(f"Pre-loading {len(layer_names)} layers from: {gdb_path}")
    layers = {}

    for layer_name in layer_names:
        try:
            print(f"  Loading layer: {layer_name}...")
            gdf = gpd.read_file(gdb_path, layer=layer_name)
            layers[layer_name] = gdf
            print(f"    Loaded {len(gdf)} features")
        except Exception as e:
            print(f"    Warning: Could not load layer {layer_name}: {e}")
            layers[layer_name] = None

    return layers


def load_fields_layer(gdb_path, fields_layer_name):
    """
    Pre-load the fields layer for batch processing.

    This is the most expensive layer to load repeatedly, so pre-loading
    it once and clipping per landscape significantly improves performance.

    Args:
        gdb_path: Path to geodatabase
        fields_layer_name: Name of the fields layer

    Returns:
        GeoDataFrame with fields, or None if loading fails
    """
    print(f"Pre-loading fields layer: {fields_layer_name}")
    try:
        gdf = gpd.read_file(gdb_path, layer=fields_layer_name)
        print(f"  Loaded {len(gdf)} field features")
        # Build spatial index for fast bbox queries
        gdf.sindex  # This triggers building the spatial index
        return gdf
    except Exception as e:
        print(f"  Warning: Could not load fields layer: {e}")
        return None


def clip_gdf_to_bbox(gdf, bbox):
    """
    Clip a GeoDataFrame to a bounding box using spatial index.

    Args:
        gdf: GeoDataFrame to clip
        bbox: Tuple of (minx, miny, maxx, maxy)

    Returns:
        Clipped GeoDataFrame
    """
    if gdf is None or len(gdf) == 0:
        return gdf

    minx, miny, maxx, maxy = bbox
    bbox_geom = box(minx, miny, maxx, maxy)

    # Use spatial index for fast intersection
    possible_matches_idx = list(gdf.sindex.intersection(bbox))
    if not possible_matches_idx:
        return gdf.iloc[0:0]  # Return empty with same schema

    possible_matches = gdf.iloc[possible_matches_idx]
    # Further filter to those that actually intersect
    clipped = possible_matches[possible_matches.intersects(bbox_geom)]

    return clipped


# MapRaw gridcodes treated as open water for the purpose of elevation nodata
# filling: sea (0) plus open water bodies (protected lakes, lakes, streams).
# Stream/lake BUFFERS (420, 425-427) and bog (365) are riparian vegetation, not
# open water, so they are intentionally excluded.
ELEV_WATER_GRIDCODES = (0, 380, 435, 436, 437, 440)


def fill_elevation_nodata(elevation_arr, nodata_mask, map_raw, lse_height, lse_width):
    """
    Fill nodata pixels in the 10 m elevation array using the rule:
      - nodata over water -> 0.0 (sea / open water is ~sea level)
      - nodata over land  -> nearest-neighbour value from valid land pixels

    The water classification comes from the 1 m MapRaw array (``map_raw``),
    downsampled to the 10 m elevation grid by majority vote: a 10 m pixel is
    "water" if more than half of its underlying 1 m pixels are open water/sea.

    Args:
        elevation_arr: float32 elevation array (10 m), may contain nodata values
        nodata_mask:   bool array, True where elevation_arr is nodata/extreme
        map_raw:       1 m MapRaw gridcode array (10x the elevation resolution)
        lse_height, lse_width: target elevation dimensions (10 m pixels)

    Returns:
        float32 array, same shape as elevation_arr, with all nodata filled.
    """
    from scipy import ndimage

    out = elevation_arr.astype(np.float32, copy=True)

    if not nodata_mask.any():
        return out

    # --- Build 10 m majority-water mask from 1 m MapRaw -------------------
    water_10m = np.zeros((lse_height, lse_width), dtype=bool)
    if map_raw is not None:
        water_1m = np.isin(map_raw, ELEV_WATER_GRIDCODES)
        # Crop the 1 m mask to an exact 10x multiple so it reshapes into
        # (lse_height, 10, lse_width, 10) blocks for a per-block mean.
        h1, w1 = lse_height * 10, lse_width * 10
        if water_1m.shape[0] >= h1 and water_1m.shape[1] >= w1:
            blocks = water_1m[:h1, :w1].reshape(lse_height, 10, lse_width, 10)
            water_frac = blocks.mean(axis=(1, 3))
            water_10m = water_frac > 0.5

    water_nodata = nodata_mask & water_10m
    land_nodata = nodata_mask & ~water_10m

    # --- Water nodata -> 0.0 ---------------------------------------------
    out[water_nodata] = 0.0

    # --- Land nodata -> nearest-neighbour from valid land ----------------
    if land_nodata.any():
        # Valid donor pixels = everything not (land hole). Water pixels just
        # set to 0 are acceptable donors only if no land is nearby; to keep
        # land holes filled from land, exclude water-nodata pixels from donors
        # where possible by treating remaining nodata as the "to fill" set.
        fill_targets = land_nodata
        donor_valid = ~nodata_mask  # original valid elevation pixels only
        if donor_valid.any():
            # distance_transform_edt with return_indices gives, for every pixel,
            # the index of the nearest donor (zero-distance) pixel.
            _, (nn_rows, nn_cols) = ndimage.distance_transform_edt(
                ~donor_valid, return_indices=True
            )
            out[fill_targets] = out[nn_rows[fill_targets], nn_cols[fill_targets]]
        else:
            # No valid land at all in this window -> fall back to 0.
            out[fill_targets] = 0.0

    print(f"    Elevation nodata fill: {int(water_nodata.sum())} water->0, "
          f"{int(land_nodata.sum())} land->nearest-neighbour")
    return out


# =============================================================================
# MAIN PROCESSING
# =============================================================================

def process_landscape(run_config, queries_df, drive, ordered_themes, buf=200,
                      preloaded_fields=None, output_dir=None):
    """
    Process a single landscape through rasterization and stacking.

    Args:
        run_config: Series with run configuration (from runs.csv row)
        queries_df: DataFrame with query definitions
        drive: Base directory path
        ordered_themes: List of themes in stacking order
        buf: Buffer distance for landscape extent
        preloaded_fields: Pre-loaded fields GeoDataFrame from load_fields_layer() for batch mode

    Returns:
        bool: True if successful
    """
    lsname = run_config['ls_name']
    print(f"\n{'='*60}")
    print(f"Processing landscape: {lsname}")
    print(f"{'='*60}")

    # Get configuration
    srs_epsg = int(run_config['srs_epsg'])
    inland = bool(int(run_config['inland']))
    gdbname = run_config['gdb']
    fields_layer = run_config['fields_layer']
    field_table = str(run_config.get('field_table', '')).strip()
    farmID_field = run_config['farm_id']
    parcID_field = run_config['field_id']

    # fields_layer may be a path to a gpkg (relative to drive/inputs/) rather than a GDB layer name
    fields_is_gpkg = fields_layer.endswith('.gpkg')

    # Set extent with buffer
    x_min = int(run_config['xmn']) - buf
    x_max = int(run_config['xmx']) + buf
    y_min = int(run_config['ymn']) - buf
    y_max = int(run_config['ymx']) + buf
    print(f"Extent: {x_min}, {y_min} to {x_max}, {y_max}")

    # Setup directories
    _part1_base = output_dir if output_dir else os.path.join(drive, "outputs", "part1")
    workDIR = os.path.join(_part1_base, lsname)
    if os.path.exists(workDIR):
        shutil.rmtree(workDIR)
        print("Output directory already exists and was deleted.")
    os.makedirs(workDIR)

    nationalDB = os.path.join(drive, "inputs", gdbname)
    if not os.path.exists(nationalDB):
        print(f"ERROR: Could not find geodatabase: {nationalDB}")
        return False

    # Create bounding box for spatial filtering (with buffer)
    bbox = (x_min, y_min, x_max, y_max)
    bbox_geom = box(x_min, y_min, x_max, y_max)

    # Create unbuffered bounding box for fields (to match ArcGIS behavior)
    # ArcGIS uses the unbuffered extent for field spatial queries
    x_min_unbuf = int(run_config['xmn'])
    x_max_unbuf = int(run_config['xmx'])
    y_min_unbuf = int(run_config['ymn'])
    y_max_unbuf = int(run_config['ymx'])
    bbox_fields = (x_min_unbuf, y_min_unbuf, x_max_unbuf, y_max_unbuf)

    # Create mask rasters and keep arrays in memory
    pixel_size = 1
    print("Creating mask template (in-memory)...")

    # Calculate dimensions
    width = int((x_max - x_min) / pixel_size)
    height = int((y_max - y_min) / pixel_size)
    transform = from_bounds(x_min, y_min, x_max, y_max, width, height)

    if isinstance(srs_epsg, int):
        crs = CRS.from_epsg(srs_epsg)
    else:
        crs = srs_epsg

    profile = {
        'driver': 'GTiff',
        'dtype': np.uint16,
        'width': width,
        'height': height,
        'count': 1,
        'crs': crs,
        'transform': transform,
    }

    out_shape = (height, width)

    # Create base arrays in memory (no file I/O yet)
    mask_zero = np.zeros(out_shape, dtype=np.uint16)  # For reference
    mask_one = np.ones(out_shape, dtype=np.uint16)    # For stacking base

    # Initialize theme dictionaries with zeros (in-memory)
    themes = set(queries_df['theme'])
    missing_themes = [x for x in ordered_themes if x not in themes]
    if missing_themes:
        print(f"Note: Missing themes in queries: {missing_themes}")

    d = {}
    for theme in ordered_themes:
        d[theme] = np.zeros(out_shape, dtype=np.uint16)

    # Process each query row
    for i, row in queries_df.iterrows():
        runmode = int(row['runmode'])
        code = row['code']

        if runmode == 0:
            print(f"{code} had runmode of 0, skipping...")
            continue

        print(f"\nProcessing: {code}")
        theme = row['theme']
        layers_raw = row['layer_names']
        no_val = int(row['no_val'])
        yes_val = int(row['yes_val'])

        # Special handling for fields
        if code == "fields1000":
            print("  Processing fields layer...")

            # Use UNBUFFERED bbox for fields to match ArcGIS behavior
            if preloaded_fields is not None:
                print("    Using pre-loaded fields layer (batch mode)")
                gdf = clip_gdf_to_bbox(preloaded_fields, bbox_fields)
            elif fields_is_gpkg:
                gpkg_path = os.path.join(drive, "inputs", fields_layer)
                gpkg_layer = os.path.splitext(os.path.basename(fields_layer))[0]  # e.g. Marker_2024
                print(f"    Reading fields from gpkg: {gpkg_path} layer={gpkg_layer}")
                gdf = read_vector_layer(gpkg_path, gpkg_layer, bbox=bbox_fields)
                # Join enriched attributes from field_table CSV (TOV, TOLE, FARM_ID, FarmType).
                # Marknr+Journalnr is a unique field-level key in both files (verified: 0 duplicates
                # across 617,963 rows). Journalnr alone is farm-level and would fan out incorrectly.
                if gdf is not None and len(gdf) > 0 and field_table:
                    csv_path = os.path.join(drive, "outputs", field_table)
                    if os.path.exists(csv_path):
                        marker_df = pd.read_csv(csv_path, dtype=str)
                        join_keys = ['Marknr', 'Journalnr']
                        enrich_cols = join_keys + [c for c in ['FIELD_ID', 'TOV', 'TOLE', 'FARM_ID', 'FarmType', 'organic']
                                                   if c in marker_df.columns]
                        if all(k in gdf.columns for k in join_keys) and all(k in marker_df.columns for k in join_keys):
                            gdf = gdf.merge(marker_df[enrich_cols], on=join_keys, how='left')
                            print(f"    Joined {csv_path} on Marknr+Journalnr: {len(gdf)} features")
                        else:
                            print(f"    Warning: join keys {join_keys} not found in both files, skipping CSV join")
                    else:
                        print(f"    Warning: field_table not found: {csv_path}")
            else:
                gdf = read_vector_layer(nationalDB, fields_layer, bbox=bbox_fields)

            if gdf is None or len(gdf) == 0:
                print(f"  Warning: No features found in {fields_layer}")
                continue

            print(f"  After spatial query: {len(gdf)} features")

            # Assign unique gridcodes starting from 1000
            gdf = gdf.copy()
            gdf['gridcode'] = range(1000, 1000 + len(gdf))

            # Create fields lookup table
            parcIDs = gdf[parcID_field].tolist() if parcID_field in gdf.columns else list(range(len(gdf)))
            farmIDs = gdf[farmID_field].tolist() if farmID_field in gdf.columns else [-1] * len(gdf)

            # Check for unique parcel IDs
            if len(parcIDs) != len(set(parcIDs)):
                print(f"  Warning: Parcel IDs in {parcID_field} are not all unique")

            unique_farms = len(set(farmIDs))
            print(f"  Number of unique farms found: {unique_farms}")

            # Save fields lookup with all required columns for Part 3
            fields_dict = {
                'gridcode': gdf['gridcode'].tolist(),
                parcID_field: parcIDs,
                farmID_field: farmIDs
            }

            # Add TOV and TOLE columns if available (required by Part 3)
            if 'TOV' in gdf.columns:
                fields_dict['TOV'] = gdf['TOV'].tolist()
            if 'TOLE' in gdf.columns:
                fields_dict['TOLE'] = gdf['TOLE'].tolist()

            # Add other useful columns if available
            for col in ['Afgkode', 'organic', 'FarmType', 'Shape_Area']:
                if col in gdf.columns:
                    fields_dict[col] = gdf[col].tolist()

            fields_df = pd.DataFrame(fields_dict)
            fields_df.to_csv(os.path.join(workDIR, f'fieldsLookup_{lsname}.csv'), index=False)

            # Rasterize fields with gridcode values (in-memory, no template file needed)
            layer_arr = rasterize_vector(gdf, None, None,
                                        attribute='gridcode',
                                        out_shape=out_shape,
                                        transform=transform,
                                        profile=profile)

            # Fill background with no_val
            if layer_arr is not None:
                layer_arr = np.where(layer_arr == 0, no_val, layer_arr)

        else:
            # Standard processing for non-fields layers
            queries_raw = row['queries']
            buffers_raw = row['buffers']

            # Validate inputs
            if not isinstance(layers_raw, str):
                print(f"  Warning: Layer name(s) for {code} not a string, skipping")
                continue
            if not isinstance(buffers_raw, str):
                print(f"  Warning: Buffer name(s) for {code} not a string, skipping")
                continue
            if not isinstance(queries_raw, str):
                print(f"  Warning: Query(s) for {code} not a string, skipping")
                continue

            # Parse lists
            layers = layers_raw.split(",")
            queries = queries_raw.split("@@@")
            buffers = [float(b) for b in buffers_raw.split(",")]

            if len(set([len(layers), len(queries), len(buffers)])) != 1:
                print(f"  Error: Mismatched layer/query/buffer counts for {code}")
                continue

            # Process each layer/query combination (in-memory)
            combined_arr = None

            # gdb_file may name one source for the whole row, or one per layer
            # (comma-separated) when layers come from different databases.
            gdb_file_raw = str(row.get('gdb_file', '')).strip() if 'gdb_file' in row.index else ''
            gdb_files = [g.strip() for g in gdb_file_raw.split(",")] if gdb_file_raw else ['']
            if len(gdb_files) == 1:
                gdb_files = gdb_files * len(layers)
            elif len(gdb_files) != len(layers):
                print(f"  Error: Mismatched layer/gdb_file counts for {code}")
                continue

            source_dbs = [
                os.path.join(drive, "inputs", g)
                if g and g.lower() not in ('', 'nan', 'none') else nationalDB
                for g in gdb_files
            ]
            print(f"  Source(s): {', '.join(os.path.basename(s) for s in source_dbs)}")

            for layername, query, buffer_dist, source_db in zip(layers, queries, buffers, source_dbs):
                print(f"  Layer: {layername}, Query: {query[:50]}..., Buffer: {buffer_dist}")

                # Read layer with spatial filter (silent=True for raster-type rows to avoid noisy errors)
                is_raster_row = str(row.get('special', 'none')).lower() == 'raster'
                gdf = read_vector_layer(source_db, layername.strip(), bbox=bbox, silent=is_raster_row)
                if gdf is None or len(gdf) == 0:
                    if not is_raster_row:
                        print(f"    No features found")
                    continue

                print(f"    After spatial query: {len(gdf)} features")

                # Apply attribute filter
                if query and query.lower() != "none":
                    try:
                        # Convert SQL-like query to pandas if needed
                        pandas_query = query
                        if " = " in pandas_query and " == " not in pandas_query:
                            pandas_query = pandas_query.replace(" = ", " == ")
                        if " AND " in pandas_query:
                            pandas_query = pandas_query.replace(" AND ", " and ")
                        if " OR " in pandas_query:
                            pandas_query = pandas_query.replace(" OR ", " or ")
                        gdf = gdf.query(pandas_query)
                        print(f"    After attribute query: {len(gdf)} features")
                    except Exception as e:
                        print(f"    Warning: Could not apply query: {e}")

                if len(gdf) == 0:
                    print(f"    No features match query, skipping")
                    continue

                # Rasterize with buffer using Euclidean distance method (matches ArcGIS)
                if buffer_dist > 0:
                    # Use Euclidean distance-based buffering for accurate results
                    arr = euclidean_distance_buffer(gdf, None, None,
                                                    burn_value=yes_val,
                                                    buffer_dist=buffer_dist,
                                                    out_shape=out_shape,
                                                    transform=transform,
                                                    profile=profile)
                else:
                    # No buffer needed, just rasterize
                    arr = rasterize_vector(gdf, None, None,
                                          burn_value=yes_val,
                                          out_shape=out_shape,
                                          transform=transform,
                                          profile=profile)

                if arr is not None:
                    if combined_arr is None:
                        combined_arr = arr
                    else:
                        combined_arr = np.maximum(combined_arr, arr)

            # Fill background with no_val if we got results
            if combined_arr is not None:
                layer_arr = np.where(combined_arr == 0, no_val, combined_arr)
            else:
                layer_arr = None

        # Add to theme dictionary (in-memory merge)
        if theme in ordered_themes and layer_arr is not None:
            d[theme] = np.maximum(d[theme], layer_arr)

    # Process raster layers (elevation, etc.) - separate from vector themes
    elevation_arr = None
    elevation_nodata_mask = None
    for i, row in queries_df.iterrows():
        runmode = int(row['runmode'])
        special = str(row.get('special', 'none')).lower()

        if runmode == 0 or special != 'raster':
            continue

        code = row['code']
        theme = row['theme']
        layer_name = row['layer_names']

        print(f"\nProcessing raster layer: {code}")

        if theme == 'elevation':
            # Load DHM elevation raster from GDB
            # DHM is 10m resolution, landscape is 1m, so LSE will be 1/10 the size
            try:
                # Try to find the DHM GDB - check multiple locations
                dhm_gdb_paths = [
                    os.path.join(drive, "inputs", "DHM_2015.gdb"),
                ]

                dhm_gdb = None
                for dhm_path in dhm_gdb_paths:
                    if os.path.exists(dhm_path):
                        dhm_gdb = dhm_path
                        break

                if dhm_gdb is None:
                    print(f"  Warning: DHM_2015.gdb not found, skipping elevation")
                    continue

                # Open raster from FileGDB using subdataset syntax
                subdataset = f"OpenFileGDB:{dhm_gdb}:{layer_name}"
                print(f"  Opening: {subdataset}")

                with rasterio.open(subdataset) as dhm_src:
                    dhm_transform = dhm_src.transform
                    dhm_crs = dhm_src.crs
                    dhm_cellsize = abs(dhm_transform.a)  # Should be 10m

                    print(f"  DHM resolution: {dhm_cellsize}m, CRS: {dhm_crs}")

                    # Calculate window to read for landscape bbox
                    # DHM coords -> pixel coords
                    col_off = int((x_min - dhm_transform.c) / dhm_cellsize)
                    row_off = int((dhm_transform.f - y_max) / dhm_cellsize)

                    # Calculate size at 10m resolution
                    lse_width = int((x_max - x_min) / dhm_cellsize)
                    lse_height = int((y_max - y_min) / dhm_cellsize)

                    print(f"  LSE dimensions: {lse_width}x{lse_height} (10m pixels)")

                    # Read the window
                    window = rasterio.windows.Window(col_off, row_off, lse_width, lse_height)
                    elevation_arr = dhm_src.read(1, window=window)

                    # Handle potential size mismatch due to rounding
                    if elevation_arr.shape != (lse_height, lse_width):
                        print(f"  Adjusting array shape from {elevation_arr.shape} to ({lse_height}, {lse_width})")
                        new_arr = np.full((lse_height, lse_width), np.nan, dtype=np.float32)
                        h = min(elevation_arr.shape[0], lse_height)
                        w = min(elevation_arr.shape[1], lse_width)
                        new_arr[:h, :w] = elevation_arr[:h, :w]
                        elevation_arr = new_arr

                    # Detect nodata / extreme values (Denmark range: -10m to ~175m).
                    # Do NOT fill them here: the fill rule (water -> 0, land hole ->
                    # nearest-neighbour from valid land) depends on the water mask
                    # derived from MapRaw, which is only built after theme stacking.
                    # Keep the raw array + nodata mask and fill just before writing
                    # the elevation TIF (see "Fill elevation nodata" below).
                    elevation_arr = elevation_arr.copy()
                    elevation_nodata_mask = (
                        (elevation_arr > 1000) | (elevation_arr < -100) | np.isnan(elevation_arr)
                    )
                    if elevation_nodata_mask.any():
                        print(f"  Detected {elevation_nodata_mask.sum()} nodata/extreme elevation pixels "
                              f"(filled after water mask is available)")

                    print(f"  Elevation range: {elevation_arr.min():.1f} to {elevation_arr.max():.1f} m")

            except Exception as e:
                print(f"  Error loading elevation: {e}")
                import traceback
                traceback.print_exc()
                elevation_arr = None

    # Stack themes into MapRaw (optimized in-memory processing)
    print("\nStacking themes into MapRaw...")
    bottom = mask_one.copy()  # Start with all 1s (in-memory)

    # Track water theme pixels for special handling
    water_pixels = None

    for theme in ordered_themes:
        print(f"  Adding theme: {theme}")
        top = d[theme]

        if theme == "sea" and not inland:
            # Sea is special - value 0 means sea
            sea_mask = (top == 0)
            bottom[sea_mask] = 0
        elif theme == "water":
            # Water theme - apply normally and remember where water pixels are
            override_mask = (top > 1)
            bottom[override_mask] = top[override_mask]
            # Store where water theme has actual values (not background)
            water_pixels = (top > 1).copy()
            print(f"    Tracked {np.sum(water_pixels):,} water pixels for protection")
        elif theme == "wetnature" and water_pixels is not None:
            # Wetnature theme - do NOT override water pixels
            # This matches ArcGIS behavior where water theme values are preserved
            # even when wetnature has values at the same locations
            override_mask = (top > 1) & ~water_pixels
            bottom[override_mask] = top[override_mask]
            print(f"    Protected {np.sum(water_pixels & (top > 1)):,} pixels from being overridden")
        else:
            # Other themes - higher values override
            override_mask = (top > 1)
            bottom[override_mask] = top[override_mask]

    # Now write final outputs to disk
    print("\nWriting output files...")

    # Write final MapRaw
    with rasterio.open(os.path.join(workDIR, "MapRaw.tif"), 'w', **profile) as dst:
        dst.write(bottom, 1)

    # Write elevation raster if available (10m resolution GeoTIFF for Part 3)
    if elevation_arr is not None:
        lse_width = elevation_arr.shape[1]
        lse_height = elevation_arr.shape[0]
        lse_transform = from_bounds(x_min, y_min, x_max, y_max, lse_width, lse_height)

        lse_profile = {
            'driver': 'GTiff',
            'dtype': np.float32,
            'width': lse_width,
            'height': lse_height,
            'count': 1,
            'crs': crs,
            'transform': lse_transform,
            'nodata': -9999.0
        }

        # Fill elevation nodata before writing, so slope/aspect (computed from this
        # TIF in Part 3) are correct at the window boundary and along coastlines:
        #   - nodata over WATER (sea + open water bodies) -> 0.0 (genuinely ~sea level)
        #   - nodata over LAND (DHM coverage holes)       -> nearest-neighbour from
        #     valid land pixels, so the gradient stays continuous instead of forming
        #     an artificial cliff against a zero-filled hole.
        # The water mask is derived from MapRaw (`bottom`, 1 m) downsampled to the
        # 10 m elevation grid by majority vote per 10x10 block.
        if elevation_nodata_mask is None:
            elevation_nodata_mask = np.zeros(elevation_arr.shape, dtype=bool)

        elev_out = fill_elevation_nodata(
            elevation_arr, elevation_nodata_mask, bottom, lse_height, lse_width
        )

        elevation_path = os.path.join(workDIR, f"Elevation_{lsname}.tif")
        with rasterio.open(elevation_path, 'w', **lse_profile) as dst:
            dst.write(elev_out.astype(np.float32), 1)
        print(f"  Wrote elevation: {elevation_path} ({lse_width}x{lse_height} @ 10m)")

    # Optionally write theme rasters for debugging
    # (disabled by default to save I/O time - uncomment if needed)
    # for theme in ordered_themes:
    #     with rasterio.open(os.path.join(workDIR, f"theme_{theme}.tif"), 'w', **profile) as dst:
    #         dst.write(d[theme], 1)

    print(f"\nLandscape {lsname} completed successfully!")
    print(f"Output: {workDIR}/MapRaw.tif")
    if elevation_arr is not None:
        print(f"        {workDIR}/Elevation_{lsname}.tif")

    return True


def main():
    parser = argparse.ArgumentParser(
        description="Rasterize and stack vector layers into landscape map (Open Source)"
    )
    parser.add_argument(
        '--drive', '-d',
        required=True,
        help='Base directory containing inputs/, outputs/, runs.csv, queries.csv'
    )
    parser.add_argument(
        '--runs', '-r',
        type=str,
        default=None,
        help='Comma-separated list of run indices (0-based). Default: all runs'
    )
    parser.add_argument(
        '--runs-csv',
        type=str,
        default=None,
        help='Path to the runs CSV. Default: runs.csv in --drive'
    )
    parser.add_argument(
        '--buffer', '-b',
        type=int,
        default=200,
        help='Buffer distance for landscape extent (default: 200)'
    )
    parser.add_argument(
        '--themes', '-t',
        type=str,
        default="builtup,nature,cultivable,fields,cultural,water,wetnature,road,buildings,sea",
        help='Comma-separated list of themes in stacking order (later themes override earlier)'
    )
    parser.add_argument(
        '--queries', '-q',
        type=str,
        default=None,
        help='Path to queries CSV file. Default: queries.csv in --drive directory'
    )
    parser.add_argument(
        '--output', '-o',
        type=str,
        default=None,
        help='Output directory for part1 results. Default: <drive>/outputs/part1'
    )
    args = parser.parse_args()

    drive = args.drive
    buf = args.buffer
    ordered_themes = args.themes.split(",")

    # Read runs configuration
    runs_path = args.runs_csv if args.runs_csv else os.path.join(drive, 'runs.csv')
    if not os.path.exists(runs_path):
        print(f"ERROR: runs CSV not found at {runs_path}")
        sys.exit(1)

    runs = pd.read_csv(runs_path, sep=',', header=0, encoding='utf-8', dtype="str")
    print("Runs configuration:")
    print(runs)

    # Determine which runs to process
    if args.runs:
        run_inds = [int(x) for x in args.runs.split(",")]
    else:
        run_inds = list(range(len(runs)))

    # Read queries configuration
    queries_path = args.queries if args.queries else os.path.join(drive, 'queries.csv')
    if not os.path.exists(queries_path):
        print(f"ERROR: queries file not found at {queries_path}")
        sys.exit(1)

    queries_df = pd.read_csv(queries_path, sep=',', header=0, encoding='utf-8', dtype="str")
    print("\nQueries configuration:")
    print(queries_df)

    # Record start time
    nowTime = time.strftime('%X %x')
    start = time.process_time()
    print(f"\nRasterize and stack process started: {nowTime}")

    # Pre-load fields layer if processing multiple landscapes (batch mode optimization)
    # Only pre-load for GDB-based fields; gpkg fields are read per-landscape (fast enough)
    preloaded_fields = None
    if len(run_inds) > 1:
        first_run = runs.iloc[run_inds[0]]
        fl = first_run['fields_layer']
        if not str(fl).endswith('.gpkg'):
            fields_db_path = os.path.join(drive, "inputs", first_run['gdb'])
            if os.path.exists(fields_db_path):
                print(f"\nBatch mode: Pre-loading fields layer from: {fields_db_path}")
                preloaded_fields = load_fields_layer(fields_db_path, fl)

    # Process each run
    success_count = 0
    fail_count = 0

    with warnings.catch_warnings(record=True) as w:
        for run_ind in run_inds:
            if run_ind >= len(runs):
                print(f"Warning: Run index {run_ind} out of range, skipping")
                continue

            try:
                run_config = runs.iloc[run_ind]
                if process_landscape(run_config, queries_df, drive, ordered_themes, buf,
                                   preloaded_fields=preloaded_fields,
                                   output_dir=args.output):
                    success_count += 1
                else:
                    fail_count += 1
            except Exception as e:
                print(f"ERROR processing run {run_ind}: {e}")
                import traceback
                traceback.print_exc()
                fail_count += 1

    # Print summary
    elapsed = time.process_time() - start
    print(f"\n{'='*60}")
    print(f"Processing complete: {success_count} success, {fail_count} failed")
    print(f"Time elapsed: {elapsed:.2f} seconds")
    print(f"{'='*60}")

    # Print warnings
    if w:
        print("\nWarnings generated:")
        for warning in w:
            print(f"  {warning.message}")


if __name__ == "__main__":
    main()
