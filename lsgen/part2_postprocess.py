#!/usr/bin/env python3
"""
LSMgen Part 2 - Open Source Version
====================================
Converts ArcGIS-based landscape map post-processing to open-source libraries.

This script takes the 'raw' landscape map from Part 1 and:
1. Removes sliver polygons and elongated background features
2. Handles multi-divided fields
3. Fills remaining gaps using neighbor analysis
4. Cleans up field boundaries
5. Reclassifies gridcodes to TOLE values
6. Creates regionalized map with unique polygon IDs
7. Exports ASCII, GeoTIFF, attribute tables for ALMaSS

Based on: lsgenDK_pt2AB, pt2C, pt2D, pt2E scripts by Elzbieta Ziolkowska & Geoff Groom

Dependencies:
    - numpy
    - pandas
    - rasterio
    - shapely
    - fiona
    - scipy (for morphological operations and region labeling)
    - geopandas

Author: Converted to open-source 2025
"""

import os
import sys
import time
import csv
import traceback
import gc
from pathlib import Path
import argparse

import numpy as np
import pandas as pd

# Optional imports with fallbacks
try:
    import rasterio
    from rasterio.features import shapes, rasterize
    from rasterio.transform import from_bounds
    HAS_RASTERIO = True
except ImportError:
    HAS_RASTERIO = False
    print("Warning: rasterio not available. Some functions will be limited.")

try:
    import geopandas as gpd
    from shapely.geometry import shape, mapping, Polygon, MultiPolygon
    from shapely.ops import unary_union
    import fiona
    HAS_GEOPANDAS = True
except ImportError:
    HAS_GEOPANDAS = False
    print("Warning: geopandas not available. Vector operations will be limited.")

try:
    from scipy import ndimage
    from scipy.ndimage import label, binary_dilation, binary_erosion
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False
    print("Warning: scipy not available. Morphological operations will be limited.")


gc.enable()
nowTime = time.strftime('%X %x')
print(f"LSMgen Part 2 (Open Source) started: {nowTime}")


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def normalize_reclass_table(df):
    """
    Normalize reclass table to FROM_, TO, OUT format.

    Accepts two formats:
    1. GRIDCODE, LINK format (simple point mapping):
       - GRIDCODE becomes FROM_ and TO (same value)
       - LINK becomes OUT
    2. FROM_, TO, OUT format (already normalized, passed through)

    Args:
        df: pandas DataFrame with reclass data

    Returns:
        DataFrame with FROM_, TO, OUT columns
    """
    columns = [c.upper() for c in df.columns]

    # Check if already in FROM_, TO, OUT format
    if 'FROM_' in columns and 'TO' in columns and 'OUT' in columns:
        # Normalize column names to expected case
        df.columns = [c.upper() if c.upper() in ['FROM_', 'TO', 'OUT'] else c for c in df.columns]
        return df

    # Check for GRIDCODE, LINK format
    if 'GRIDCODE' in columns and 'LINK' in columns:
        print("  Converting reclass table from GRIDCODE,LINK to FROM_,TO,OUT format")
        new_df = pd.DataFrame({
            'FROM_': df['GRIDCODE'] if 'GRIDCODE' in df.columns else df['gridcode'],
            'TO': df['GRIDCODE'] if 'GRIDCODE' in df.columns else df['gridcode'],
            'OUT': df['LINK'] if 'LINK' in df.columns else df['link']
        })
        return new_df

    # Check for lowercase variants
    if 'gridcode' in [c.lower() for c in df.columns] and 'link' in [c.lower() for c in df.columns]:
        print("  Converting reclass table from gridcode,link to FROM_,TO,OUT format")
        # Find actual column names (case-insensitive)
        gridcode_col = [c for c in df.columns if c.lower() == 'gridcode'][0]
        link_col = [c for c in df.columns if c.lower() == 'link'][0]
        new_df = pd.DataFrame({
            'FROM_': df[gridcode_col],
            'TO': df[gridcode_col],
            'OUT': df[link_col]
        })
        return new_df

    raise ValueError(f"Unrecognized reclass table format. Expected columns: "
                     f"(FROM_, TO, OUT) or (GRIDCODE, LINK). Got: {list(df.columns)}")


def read_raster(raster_path):
    """Read a raster file and return data, transform, and metadata."""
    with rasterio.open(raster_path) as src:
        data = src.read(1)
        transform = src.transform
        crs = src.crs
        profile = src.profile.copy()
        nodata = src.nodata
    return data, transform, crs, profile, nodata


def load_soil_raster(soil_raster_path):
    """
    Load soil raster data for batch processing.

    Call this ONCE at the start of batch processing, then pass the result
    to process_landscape_batch() for each landscape.

    Args:
        soil_raster_path: Path to soil type raster (e.g., USDAsoiltype.gdb)

    Returns:
        dict with 'data', 'transform', 'profile' keys, or None if loading fails
    """
    if not soil_raster_path or not os.path.exists(soil_raster_path):
        return None

    print(f"Loading soil raster from: {soil_raster_path}")
    data, transform, crs, profile, nodata = read_raster(soil_raster_path)
    print(f"  Soil raster shape: {data.shape}, CRS: {crs}")

    return {
        'data': data,
        'transform': transform,
        'profile': profile,
        'nodata': nodata
    }


def write_raster(data, output_path, profile, nodata=None):
    """Write a numpy array to a raster file."""
    profile = profile.copy()
    profile.update(dtype=data.dtype, count=1)
    if nodata is not None:
        profile['nodata'] = nodata
    with rasterio.open(output_path, 'w', **profile) as dst:
        dst.write(data, 1)


def raster_to_vector(raster_path, output_path=None, field_name='gridcode', include_zero=False):
    """
    Convert raster to vector polygons.
    Replaces arcpy.RasterToPolygon_conversion()

    Args:
        raster_path: Path to input raster
        output_path: Optional output path for vector file
        field_name: Name of attribute field for raster values
        include_zero: If True, include value 0 (e.g., for saltwater GRIDCODE 0)
    """
    if not HAS_GEOPANDAS:
        print("geopandas required for raster_to_vector")
        return None

    with rasterio.open(raster_path) as src:
        data = src.read(1)
        transform = src.transform
        crs = src.crs

        # Get shapes from raster
        results = []
        for geom, value in shapes(data.astype(np.int32), transform=transform):
            # Skip nodata; skip 0 unless include_zero=True (for saltwater)
            if value == src.nodata:
                continue
            if value == 0 and not include_zero:
                continue
            results.append({
                'geometry': shape(geom),
                field_name: int(value)
            })

        if not results:
            return None

        gdf = gpd.GeoDataFrame(results, crs=crs)

        if output_path:
            # Determine format from extension
            ext = os.path.splitext(output_path)[1].lower()
            if ext == '.shp':
                gdf.to_file(output_path, driver='ESRI Shapefile')
            elif ext == '.gpkg':
                gdf.to_file(output_path, driver='GPKG')
            else:
                gdf.to_file(output_path)

        return gdf


def vector_to_raster(gdf, template_raster_path, output_path, field_name='gridcode', nodata=-9999):
    """
    Convert vector polygons to raster.
    Replaces arcpy.PolygonToRaster_conversion()
    """
    with rasterio.open(template_raster_path) as src:
        out_shape = src.shape
        transform = src.transform
        profile = src.profile.copy()

    # Create list of (geometry, value) tuples
    shapes_list = [(mapping(geom), value) for geom, value in
                   zip(gdf.geometry, gdf[field_name])]

    # Rasterize
    out_arr = rasterize(
        shapes_list,
        out_shape=out_shape,
        transform=transform,
        fill=nodata,
        dtype=np.int32
    )

    profile.update(dtype=np.int32, nodata=nodata)
    with rasterio.open(output_path, 'w', **profile) as dst:
        dst.write(out_arr, 1)

    return out_arr


def nibble(input_raster, mask_raster, data_only=True):
    """
    Replace NoData or masked cells with the value of the nearest neighbor.
    Replaces arcpy Nibble()

    For sparse masks, processes each connected component of to-fill pixels
    independently using local EDT on a small bounding-box patch, avoiding
    a full-array EDT.

    Args:
        input_raster: numpy array - the raster to nibble
        mask_raster: numpy array - cells with NoData in mask will be replaced
        data_only: if True, only replace cells that have data in input

    Returns:
        numpy array with nibbled values
    """
    if not HAS_SCIPY:
        print("scipy required for nibble operation")
        return input_raster

    result = input_raster.copy()

    # Identify cells to replace (where mask is NoData or 0)
    if mask_raster.dtype == bool:
        to_replace = ~mask_raster
    else:
        to_replace = (mask_raster == 0) | np.isnan(mask_raster.astype(float))

    if data_only:
        # Only replace where input has valid data
        to_replace = to_replace & (input_raster != 0) & ~np.isnan(input_raster.astype(float))

    n_to_replace = np.sum(to_replace)
    if n_to_replace == 0:
        return result

    # Get valid data cells
    valid = ~to_replace & (input_raster != 0)

    if not np.any(valid):
        return result

    fill_fraction = n_to_replace / to_replace.size
    print(f"    nibble: {n_to_replace} pixels to fill ({fill_fraction*100:.2f}%)")

    from scipy.ndimage import distance_transform_edt

    # Choose strategy based on fill fraction:
    # - Very sparse (<0.5%): global EDT is faster than thousands of local loops
    # - Sparse (0.5%-5%): local per-component EDT avoids large memory allocation
    # - Dense (>5%): global EDT directly
    if fill_fraction > 0.005:
        # Label connected components of pixels to fill
        comp_labels, n_comps = label(to_replace, structure=np.ones((3,3), dtype=int))
        print(f"    nibble: {n_comps} connected components to fill locally")

        # Get bounding box for each component using find_objects
        slices = ndimage.find_objects(comp_labels)

        pad = 10  # padding around each component to capture valid neighbors
        H, W = result.shape

        for comp_idx, sl in enumerate(slices):
            if sl is None:
                continue

            # Expand bounding box with padding
            r_start = max(0, sl[0].start - pad)
            r_stop = min(H, sl[0].stop + pad)
            c_start = max(0, sl[1].start - pad)
            c_stop = min(W, sl[1].stop + pad)

            # Extract local patches
            local_result = result[r_start:r_stop, c_start:c_stop]
            local_to_replace = to_replace[r_start:r_stop, c_start:c_stop]
            # Only process this component within the patch
            local_comp = comp_labels[r_start:r_stop, c_start:c_stop] == (comp_idx + 1)
            local_valid = (~local_to_replace) & (local_result != 0)

            if not np.any(local_valid):
                continue

            # Local EDT
            _, local_indices = distance_transform_edt(~local_valid, return_indices=True)

            # Fill only this component's pixels
            result[r_start:r_stop, c_start:c_stop][local_comp] = \
                local_result[local_indices[0][local_comp], local_indices[1][local_comp]]
    else:
        # Very sparse or dense mask — use a single global EDT (faster than many local loops)
        _, indices = distance_transform_edt(~valid, return_indices=True)
        result[to_replace] = input_raster[indices[0][to_replace], indices[1][to_replace]]

    return result


def region_group(data, connectivity=8, add_link=True):
    """
    Assign unique IDs to contiguous regions.
    Replaces arcpy RegionGroup()

    Uses skimage.measure.label for single-pass labeling when available
    (labels connected components of same-value pixels in one call),
    falling back to per-class scipy.ndimage.label loops.

    Args:
        data: numpy array with class values
        connectivity: 4 or 8 for neighbor connectivity
        add_link: if True, return both region IDs and original class values

    Returns:
        labeled: numpy array with unique region IDs
        link_values: dict mapping region ID to original class value (if add_link)
        counts: dict mapping region ID to pixel count
    """
    try:
        from skimage.measure import label as sk_label
        return _region_group_skimage(data, connectivity, add_link, sk_label)
    except ImportError:
        return _region_group_scipy(data, connectivity, add_link)


def _region_group_skimage(data, connectivity, add_link, sk_label):
    """
    Single-pass region grouping using skimage.measure.label.

    skimage.measure.label connects only same-value adjacent pixels,
    so different class values automatically get separate labels.
    This replaces ~35 per-class scipy.ndimage.label calls with one call.
    """
    # skimage connectivity: 1 = 4-connected, 2 = 8-connected
    sk_connectivity = 2 if connectivity == 8 else 1

    # Prepare data: set negative values to 0 (background for skimage)
    # At this stage, data should be TOLE values (all positive), any negatives are errors
    work = data.copy()
    work[work < 0] = 0

    # Single-pass label: same-value connected components
    labeled, num_features = sk_label(work, connectivity=sk_connectivity,
                                     background=0, return_num=True)
    labeled = labeled.astype(np.int32)

    print(f"    skimage labeled {num_features} regions in single pass")

    if not add_link:
        # Just compute counts
        region_counts = np.bincount(labeled.ravel(), minlength=num_features + 1)
        counts = {i: int(region_counts[i]) for i in range(1, num_features + 1)}
        return labeled, {}, counts

    # Build link_values and counts using vectorized operations
    # For each label, find the original class value (all pixels in a region share the same value)
    # Use a LUT: for each label, sample one pixel's data value
    region_counts = np.bincount(labeled.ravel(), minlength=num_features + 1)

    # Build link LUT: for each label, what is the original class value?
    # Use bincount with weights to find the sum of data values per label,
    # then divide by count to get the class value (all same, so sum/count = value)
    flat_labeled = labeled.ravel()
    flat_data = work.ravel()

    # For integer class values, we can use: sum of values / count = class value
    # since all pixels in a region have the same value
    value_sums = np.bincount(flat_labeled, weights=flat_data, minlength=num_features + 1)

    # Vectorized build of link_values and counts — avoids Python loop over all regions
    valid_ids = np.where(region_counts[1:] > 0)[0] + 1  # 1-based region IDs with count > 0
    valid_counts = region_counts[valid_ids]
    valid_class_values = np.round(value_sums[valid_ids] / valid_counts).astype(int)

    link_values = dict(zip(valid_ids.tolist(), valid_class_values.tolist()))
    counts = dict(zip(valid_ids.tolist(), valid_counts.astype(int).tolist()))

    return labeled, link_values, counts


def _region_group_scipy(data, connectivity, add_link):
    """Per-class region grouping using scipy.ndimage.label (fallback)."""
    if not HAS_SCIPY:
        print("scipy required for region_group")
        return data, {}, {}

    # Define structure for connectivity
    if connectivity == 8:
        structure = np.ones((3, 3), dtype=int)
    else:  # 4-connectivity
        structure = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=int)

    # Get unique values (excluding 0 and negative values like water markers)
    unique_vals = np.unique(data)
    unique_vals = unique_vals[(unique_vals > 0)]  # Only positive values

    # Label each class separately then combine
    labeled = np.zeros_like(data, dtype=np.int32)
    current_label = 0
    link_values = {}
    counts = {}

    for val in unique_vals:
        mask = (data == val)
        labels, num_features = label(mask, structure=structure)

        if num_features == 0:
            continue

        # Vectorized: offset all labels at once and compute counts via bincount
        offset_labels = np.where(labels > 0, labels + current_label, 0)
        labeled[labels > 0] = offset_labels[labels > 0]

        # Use bincount for fast per-region pixel counts
        region_counts = np.bincount(labels.ravel(), minlength=num_features + 1)

        for i in range(1, num_features + 1):
            new_id = i + current_label
            if add_link:
                link_values[new_id] = int(val)
            counts[new_id] = int(region_counts[i])

        current_label += num_features

    return labeled, link_values, counts


def con(condition, true_value, false_value):
    """
    Conditional operation on rasters.
    Replaces arcpy Con()

    Args:
        condition: boolean array or condition expression
        true_value: value/array to use where condition is True
        false_value: value/array to use where condition is False

    Returns:
        numpy array with conditional values
    """
    # Handle scalar values
    if np.isscalar(true_value):
        true_arr = np.full_like(condition, true_value, dtype=np.int32)
    else:
        true_arr = true_value.astype(np.int32)

    if np.isscalar(false_value):
        false_arr = np.full_like(condition, false_value, dtype=np.int32)
    else:
        false_arr = false_value.astype(np.int32)

    return np.where(condition, true_arr, false_arr)


def minimum_bounding_circle(gdf):
    """
    Calculate minimum bounding circle for each polygon.
    Replaces arcpy.MinimumBoundingGeometry_management(..., "CIRCLE")

    Returns GeoDataFrame with added MBG_Width field (diameter)
    """
    if not HAS_GEOPANDAS:
        return gdf

    gdf = gdf.copy()

    # Calculate minimum bounding circle diameter
    mbg_widths = []
    for geom in gdf.geometry:
        # Use minimum_rotated_rectangle as approximation
        if geom.is_empty:
            mbg_widths.append(0)
        else:
            mrr = geom.minimum_rotated_rectangle
            coords = list(mrr.exterior.coords)
            # Get the two edge lengths
            edge1 = np.sqrt((coords[1][0] - coords[0][0])**2 + (coords[1][1] - coords[0][1])**2)
            edge2 = np.sqrt((coords[2][0] - coords[1][0])**2 + (coords[2][1] - coords[1][1])**2)
            # Diameter of minimum enclosing circle approximated by diagonal
            mbg_widths.append(np.sqrt(edge1**2 + edge2**2))

    gdf['MBG_Width'] = mbg_widths
    gdf['Shape_Area_MBG'] = [np.pi * (w/2)**2 for w in mbg_widths]

    return gdf


def polygon_neighbors(gdf, id_field='OBJECTID', src_mask=None):
    """
    Find neighboring polygons and shared boundary lengths.
    Replaces arcpy.PolygonNeighbors_analysis()

    Args:
        gdf: GeoDataFrame with polygon geometries
        id_field: column name for polygon IDs
        src_mask: boolean array/Series — if provided, only find neighbors
                  for rows where src_mask is True (much faster when only
                  a subset of polygons need neighbor analysis)

    Returns DataFrame with src_ID, nbr_ID, LENGTH columns
    """
    if not HAS_GEOPANDAS:
        return pd.DataFrame()

    # Pre-extract geometries and boundaries as lists for fast positional access
    geoms = list(gdf.geometry)
    boundaries = [g.boundary for g in geoms]
    obj_ids = list(gdf[id_field])

    # Build spatial index on all polygons (neighbours can be any polygon)
    sindex = gdf.sindex

    # Determine which rows to use as sources
    if src_mask is not None:
        src_indices = list(gdf[src_mask].index)
    else:
        src_indices = list(gdf.index)

    # Map DataFrame index → positional index for fast iloc-free access
    idx_to_pos = {df_idx: pos for pos, df_idx in enumerate(gdf.index)}

    neighbors_list = []

    for df_idx in src_indices:
        pos = idx_to_pos[df_idx]
        geom = geoms[pos]
        boundary = boundaries[pos]
        src_id = obj_ids[pos]

        # Spatial index candidates
        possible_pos = list(sindex.intersection(geom.bounds))

        for match_pos in possible_pos:
            if match_pos == pos:
                continue

            # Shared boundary length — single geometry op, no redundant touches/intersects
            try:
                shared = boundary.intersection(boundaries[match_pos])
                length = shared.length if hasattr(shared, 'length') else 0
            except Exception:
                length = 0

            if length > 0:
                neighbors_list.append({
                    'src_' + id_field: src_id,
                    'nbr_' + id_field: obj_ids[match_pos],
                    'LENGTH': length
                })

    return pd.DataFrame(neighbors_list)


def reclassify(data, reclass_table, nodata=-9999):
    """
    Reclassify raster values based on lookup table.
    Replaces arcpy ReclassByTable()

    Uses a numpy lookup table (LUT) for O(1) per-pixel mapping when possible,
    falling back to range-based reclassification when FROM_ != TO.

    Args:
        data: numpy array
        reclass_table: dict mapping old values to new values, or DataFrame with FROM_, TO, OUT columns

    Returns:
        reclassified numpy array
    """
    if isinstance(reclass_table, dict):
        # Build LUT for dict-based reclass
        if not reclass_table:
            return data.copy()
        max_val = max(max(reclass_table.keys()), data.max())
        if max_val < 100000:  # Reasonable LUT size
            lut = np.arange(max_val + 1, dtype=np.int32)
            for old_val, new_val in reclass_table.items():
                if 0 <= old_val <= max_val:
                    lut[old_val] = new_val
            # Clip data to valid range and apply LUT
            clipped = np.clip(data, 0, max_val).astype(np.int32)
            result = lut[clipped]
            # Preserve values outside LUT range
            out_of_range = (data < 0) | (data > max_val)
            result[out_of_range] = data[out_of_range]
            return result
        else:
            result = data.copy()
            for old_val, new_val in reclass_table.items():
                result[data == old_val] = new_val
            return result

    elif isinstance(reclass_table, pd.DataFrame):
        # Check if all rows are point mappings (FROM_ == TO)
        all_point = (reclass_table['FROM_'] == reclass_table['TO']).all()

        if all_point:
            # Build LUT for point-based reclass
            max_from = int(reclass_table['FROM_'].max())
            max_data = int(data.max())
            max_val = max(max_from, max_data)

            if max_val < 100000:  # Reasonable LUT size
                lut = np.arange(max_val + 1, dtype=np.int32)
                for _, row in reclass_table.iterrows():
                    from_val = int(row['FROM_'])
                    if 0 <= from_val <= max_val:
                        lut[from_val] = int(row['OUT'])
                clipped = np.clip(data, 0, max_val).astype(np.int32)
                result = lut[clipped]
                out_of_range = (data < 0) | (data > max_val)
                result[out_of_range] = data[out_of_range]
                return result

        # Fallback: range-based or mixed reclass
        result = data.copy()
        for _, row in reclass_table.iterrows():
            from_val = row['FROM_']
            to_val = row['TO']
            out_val = row['OUT']
            if from_val == to_val:
                result[data == from_val] = out_val
            else:
                result[(data >= from_val) & (data <= to_val)] = out_val
        return result

    return data.copy()


def export_ascii(data, output_path, xllcorner, yllcorner, cellsize, nodata=-9999):
    """Export raster to ASCII format for ALMaSS."""
    nrows, ncols = data.shape

    # Write header values as integers when they are whole numbers,
    # matching the format expected by ascii2lsb and other downstream tools.
    def fmt(v):
        return int(v) if isinstance(v, float) and v == int(v) else v

    with open(output_path, 'w') as f:
        f.write(f"ncols         {ncols}\n")
        f.write(f"nrows         {nrows}\n")
        f.write(f"xllcorner     {fmt(xllcorner)}\n")
        f.write(f"yllcorner     {fmt(yllcorner)}\n")
        f.write(f"cellsize      {fmt(cellsize)}\n")
        f.write(f"NODATA_value  {fmt(nodata)}\n")

    # Append data using np.savetxt (much faster than Python loop for 100M pixels)
    with open(output_path, 'ab') as f:
        np.savetxt(f, data, fmt='%d', delimiter=' ')


# =============================================================================
# MAIN PROCESSING STEPS
# =============================================================================

def step0_remove_water(map_raw, water_codes=None):
    """
    Step 0: Mark water parts in MapRaw to create map0_NW (No Water processing).

    Water codes are marked with negative values (-9997 + code) so they can be
    identified later and restored in step4. This approach:
    - Preserves the original water code information
    - Uses int32 to allow negative values
    - Keeps data distinguishable from regular gridcodes and nodata (-9999)

    Marking scheme: -9997 + original_code
    - GRIDCODE 0 (sea) -> -9997
    - GRIDCODE 380 -> -9617
    - GRIDCODE 440 -> -9557
    - etc.

    Args:
        map_raw: numpy array of raw landscape map
        water_codes: list of gridcodes representing water
                     (default: 0, 380, 440, 435, 436, 437 - matching ArcGIS)

    Returns:
        map0_NW: map with water cells marked as negative values
    """
    if water_codes is None:
        # Match ArcGIS: VALUE IN (0, 380, 440, 435, 436, 437)
        water_codes = [0, 380, 440, 435, 436, 437]

    map0_NW = map_raw.copy().astype(np.int32)
    for code in water_codes:
        map0_NW[map_raw == code] = -9997+code #Mark water with negative values to distinguish from nodata and make it easy to identify later

    return map0_NW


def step1_handle_big_background(map0_NW, profile=None, scratch_dir=None):
    """
    Step 1: Handle big background polygons.
    Replaces arcpy operations in pt2AB step 1.

    Args:
        map0_NW: numpy array with water removed
        profile: raster profile for writing intermediates
        scratch_dir: directory for scratch files

    Returns:
        map1_NW_raster: processed raster
        map0_NW_vector: GeoDataFrame of vectorized result
    """
    print(f"Step 1: Handling big background polygons... {time.strftime('%X %x')}")

    # Convert to vector
    if scratch_dir and profile:
        temp_raster = os.path.join(scratch_dir, "map0_NW_temp.tif")
        write_raster(map0_NW, temp_raster, profile)
        map0_NW_vector = raster_to_vector(temp_raster, field_name='gridcode')
    else:
        map0_NW_vector = None

    map1_NW_raster = map0_NW.copy()

    print(f"Step 1 finished... {time.strftime('%X %x')}")
    return map1_NW_raster, map0_NW_vector


def step2_remove_elongated_background(map1_NW_vector, map1_NW_raster, profile, scratch_dir):
    """
    Step 2: Remove elongated background polygons.

    Criteria from ArcGIS script:
    - gridcode = 1 (background)
    - Shape_Area/Shape_Area_MBG < 0.05 (low circularity)
    - Shape_Area/Shape_Length < 4 (elongated)
    - Shape_Area < 1500 (small)

    Returns:
        map2_NW: raster with elongated background nibbled
        map2_NW_vector: updated vector
    """
    print(f"Step 2: Removing elongated background polygons... {time.strftime('%X %x')}")

    if map1_NW_vector is None:
        print("  No vector data available, skipping step 2")
        return map1_NW_raster, None

    # Select background polygons
    bg_mask = map1_NW_vector['gridcode'] == 1
    bg_polys = map1_NW_vector[bg_mask].copy()

    if len(bg_polys) == 0:
        print("  No background polygons found")
        return map1_NW_raster, map1_NW_vector

    # Calculate shape metrics
    bg_polys['Shape_Area'] = bg_polys.geometry.area
    bg_polys['Shape_Length'] = bg_polys.geometry.length
    bg_polys = minimum_bounding_circle(bg_polys)

    # Find elongated polygons to remove
    elongated_mask = (
        (bg_polys['Shape_Area'] / bg_polys['Shape_Area_MBG'] < 0.05) &
        (bg_polys['Shape_Area'] / bg_polys['Shape_Length'] < 4) &
        (bg_polys['Shape_Area'] < 1500)
    )

    elongated_polys = bg_polys[elongated_mask]
    print(f"  Found {len(elongated_polys)} elongated background polygons to remove")

    if len(elongated_polys) == 0:
        return map1_NW_raster, map1_NW_vector

    # Create mask of elongated polygons
    temp_raster = os.path.join(scratch_dir, "elongated_mask.tif")
    write_raster(map1_NW_raster, temp_raster, profile)

    # Rasterize elongated polygons
    elongated_raster = vector_to_raster(
        elongated_polys, temp_raster,
        os.path.join(scratch_dir, "elongated_raster.tif"),
        field_name='gridcode'
    )

    # Create nibble mask (2 where not elongated, 1 where elongated -> SetNull)
    reclass2 = con(elongated_raster == -9999, 2, 1)
    to_nibble2 = np.where(reclass2 == 1, 0, 2)  # SetNull equivalent

    # Nibble
    map2_NW = nibble(map1_NW_raster, to_nibble2)

    # Convert back to vector
    write_raster(map2_NW, os.path.join(scratch_dir, "map2_NW.tif"), profile)
    map2_NW_vector = raster_to_vector(
        os.path.join(scratch_dir, "map2_NW.tif"),
        field_name='gridcode'
    )

    print(f"Step 2 finished... {time.strftime('%X %x')}")
    return map2_NW, map2_NW_vector


def step3_remove_multidivided_fields(map2_NW, map2_NW_vector, profile, scratch_dir):
    """
    Step 3: Remove small parts of multi-divided fields.

    Fields (gridcode >= 1000) that appear multiple times as separate polygons
    have their small fragments removed.
    """
    print(f"Step 3: Checking for small parts of multi-divided fields... {time.strftime('%X %x')}")

    if map2_NW_vector is None:
        return map2_NW, None

    # Find field gridcodes
    field_codes = map2_NW_vector[map2_NW_vector['gridcode'] >= 1000]['gridcode'].tolist()

    # Find duplicates
    seen = set()
    duplicates = set()
    for code in field_codes:
        if code in seen:
            duplicates.add(code)
        seen.add(code)

    if len(duplicates) > 0:
        print(f"  Found {len(duplicates)} multi-divided fields")

        # Create mask for duplicate field codes
        dup_mask = np.isin(map2_NW, list(duplicates))

        # Region group to separate individual polygons
        labeled, link_values, counts = region_group(
            np.where(dup_mask, map2_NW, 0),
            connectivity=4
        )

        # Create nibble mask for small regions (< 1000 pixels) — vectorized via LUT
        small_ids = np.array([rid for rid, cnt in counts.items() if cnt < 1000],
                             dtype=labeled.dtype)
        if len(small_ids) > 0:
            max_label = int(labeled.max())
            lut = np.ones(max_label + 1, dtype=np.int32)
            lut[small_ids[small_ids <= max_label]] = 0
            to_nibble3 = lut[np.clip(labeled, 0, max_label)]
        else:
            to_nibble3 = np.ones_like(map2_NW)

        # Nibble small fragments
        map3_NW = nibble(map2_NW, to_nibble3)

        write_raster(map3_NW, os.path.join(scratch_dir, "map3_NW.tif"), profile)
        map3_NW_vector = raster_to_vector(
            os.path.join(scratch_dir, "map3_NW.tif"),
            field_name='gridcode'
        )
        print("  Small multi-divided fields removed")
    else:
        print("  No multi-divided fields found")
        map3_NW = map2_NW.copy()
        map3_NW_vector = map2_NW_vector

    print(f"Step 3 finished... {time.strftime('%X %x')}")
    return map3_NW, map3_NW_vector


def step4_add_water_back(map3_NW, map_raw, map0_NW, profile, scratch_dir):
    """
    Step 4: Add water and wet parts back to the map.
    Fill remaining NoData gaps with riverside plants (520).

    This matches the original ArcGIS Part 2 behavior:
    map4 = Con(IsNull(map0_NW), MapRaw, map3_NW)  # Note: uses map0_NW for NULL check!
    map4_fill = Con(IsNull(map4), 520, map4)

    IMPORTANT: ArcGIS checks IsNull(map0_NW), NOT IsNull(map3_NW).
    This means water is restored everywhere that was originally water in step 0,
    even if those cells were filled by nibble operations in steps 2-3.

    Water codes are marked in step0 as negative values: -9997 + original_code
    So GRIDCODE 0 (sea) -> -9997, GRIDCODE 380 -> -9617, etc.

    Args:
        map3_NW: Map after step 3 (processed, some cells may have been nibbled)
        map_raw: Original MapRaw with all features
        map0_NW: Original map from step 0 with water marked as negative values
        profile: Raster profile
        scratch_dir: Directory for scratch files
    """
    print(f"Step 4: Adding water back... {time.strftime('%X %x')}")

    # Water was marked in step0 as negative values (-9997 + code)
    # Water markers are in range [-9997, -9557], while -9999 is true nodata
    # Detect water locations: negative but NOT <= -9998 (which is missing data)
    water_mask = (map0_NW < 0) & (map0_NW > -9998)

    # Restore original water codes from map_raw where water was marked
    # For non-water cells, use the processed map3_NW
    map4 = np.where(water_mask, map_raw, map3_NW)

    # Fill remaining gaps (cells that are -9999 or -9998 nodata) with 520
    # Use < -9997 to catch only true nodata, not water markers [-9997, -9557]
    print("  Filling remaining gaps with riverside plants (520)")
    map4_fill = np.where(map4 < -9997, 520, map4)
    # Also handle any NaN values
    map4_fill = np.where(np.isnan(map4_fill.astype(float)), 520, map4_fill)

    write_raster(map4_fill, os.path.join(scratch_dir, "map4_fill.tif"), profile)
    map4_vector = raster_to_vector(
        os.path.join(scratch_dir, "map4_fill.tif"),
        field_name='gridcode',
        include_zero=True  # Include saltwater (GRIDCODE 0)
    )

    print(f"Step 4 finished... {time.strftime('%X %x')}")
    return map4_fill, map4_vector


def step5_fill_background_gaps(map4_vector, map4_fill, profile, scratch_dir):
    """
    Step 5: Fill remaining background gaps using neighbor analysis.

    Analyzes relative border lengths to neighboring feature types:
    - RBff: relative border to farm fields (gridcode >= 1000)
    - RBroads: relative border to roads (115-199)
    - RBbu: relative border to built-up (210-299, 650)
    - RBskov: relative border to forest (310-315)

    Then assigns appropriate gridcodes based on these relationships.
    """
    print(f"Step 5: Filling remaining gaps... {time.strftime('%X %x')}")

    if map4_vector is None:
        print("  No vector data, skipping step 5")
        return map4_fill, None

    # Check if there are background pixels (gridcode = 1)
    if 1 not in map4_vector['gridcode'].values:
        print("  No background pixels found")
        return map4_fill, map4_vector

    print("  Background pixels found, analyzing neighbors...")

    # Add area/perimeter metrics
    map4_vector['Shape_Area'] = map4_vector.geometry.area
    map4_vector['Shape_Length'] = map4_vector.geometry.length
    map4_vector['AreaPerim'] = map4_vector['Shape_Length'] / map4_vector['Shape_Area']
    map4_vector['OBJECTID'] = range(len(map4_vector))

    # Get background polygons
    bg_mask = map4_vector['gridcode'] == 1
    bg_polys = map4_vector[bg_mask].copy()

    # Initialize relative border fields
    map4_vector['RBff'] = 0.0
    map4_vector['RBroads'] = 0.0
    map4_vector['RBbu'] = 0.0
    map4_vector['RBskov'] = 0.0

    # Calculate neighbor relationships for each category
    neighbor_categories = {
        'RBff': map4_vector['gridcode'] >= 1000,  # Farm fields
        'RBroads': (map4_vector['gridcode'] >= 115) & (map4_vector['gridcode'] <= 199),  # Roads
        'RBbu': ((map4_vector['gridcode'] >= 210) & (map4_vector['gridcode'] <= 299)) |
                (map4_vector['gridcode'] == 650),  # Built-up
        'RBskov': (map4_vector['gridcode'] >= 310) & (map4_vector['gridcode'] <= 315),  # Forest
    }

    # Compute neighbors only for background polygons (src_mask), using all polygons as candidates
    bg_mask_series = map4_vector['gridcode'] == 1
    all_neighbors = polygon_neighbors(map4_vector, id_field='OBJECTID', src_mask=bg_mask_series)

    if len(all_neighbors) == 0:
        print("  Could not compute neighbors")
        return map4_fill, map4_vector

    # Pre-group neighbors by source ID once
    neighbors_by_src = {k: v for k, v in all_neighbors.groupby('src_OBJECTID')}

    # Build perimeter lookup once
    perimeter_lookup = map4_vector.set_index('OBJECTID')['Shape_Length'].to_dict()

    for rb_name, category_mask in neighbor_categories.items():
        print(f"    Computing {rb_name}...")

        category_ids = set(map4_vector[category_mask]['OBJECTID'].values)

        rb_values = {}
        for bg_idx in bg_polys['OBJECTID'].values:
            bg_nbrs = neighbors_by_src.get(bg_idx)
            if bg_nbrs is None:
                continue
            category_neighbors = bg_nbrs[bg_nbrs['nbr_OBJECTID'].isin(category_ids)]
            if len(category_neighbors) > 0:
                total_border = category_neighbors['LENGTH'].sum()
                bg_perimeter = perimeter_lookup.get(bg_idx, 0)
                rb_values[bg_idx] = total_border / bg_perimeter if bg_perimeter > 0 else 0

        if rb_values:
            mask = map4_vector['OBJECTID'].isin(rb_values)
            map4_vector.loc[mask, rb_name] = map4_vector.loc[mask, 'OBJECTID'].map(rb_values)

    # Step 5.2: Vectorized reclassification of background polygons
    print("  Reclassifying background polygons based on neighbors...")

    bg_df = map4_vector[map4_vector['gridcode'] == 1].copy()
    area      = bg_df['Shape_Area'].values
    area_perim = bg_df['AreaPerim'].values
    rbff      = bg_df['RBff'].values
    rbroads   = bg_df['RBroads'].values
    rbbu      = bg_df['RBbu'].values
    rbskov    = bg_df['RBskov'].values

    # Apply rules in order using numpy select (equivalent to chained elif)
    conditions = [
        (rbff >= 0.55) & (area < 2000) & (area_perim > 0.5),   # 1. FieldBoundary
        (rbff >= 0.10) & (area < 25),                            # 2. FieldBoundary
        (rbff >= 0.55) & (area >= 2000) & (area_perim < 0.5),   # 3. UnknownGrass
        (rbbu > 0.25)  & (rbff < 0.25),                         # 4. Wasteland
        (rbroads >= 0.9) & (area < 50),                          # 5. SmallRoad
        (rbroads >= 0.5) & (area < 1000),                        # 6. RoadsideVerge
        (rbskov >= 0.25) & (area < 1000) & (area_perim > 0.22), # 7. WoodlandMargin
        (rbbu >= 0.1)  & (area >= 500),                          # 8. UrbanVeg
        (area >= 500),                                            # 9. UnknownGrass
        (rbroads >= 0.25) & (area < 1000),                       # 10. RoadsideVerge
        (rbff >= 0.1),                                            # 11. FieldBoundary
    ]
    choices = [160, 160, 211, 290, 122, 110, 217, 200, 211, 110, 160]
    new_gridcodes = np.select(conditions, choices, default=211)  # 12. UnknownGrass

    map4_vector.loc[bg_df.index, 'gridcode'] = new_gridcodes

    # Convert back to raster
    temp_raster = os.path.join(scratch_dir, "map4_fill.tif")
    map5 = vector_to_raster(
        map4_vector, temp_raster,
        os.path.join(scratch_dir, "map5.tif"),
        field_name='gridcode'
    )

    print(f"Step 5 finished... {time.strftime('%X %x')}")
    return map5, map4_vector


def step6_clean_sliver_fields(map5, map4_vector, fields_data, profile, scratch_dir):
    """
    Step 6: Clean elongated sliver field polygons.

    Removes thin strips of fields that are likely artifacts
    (e.g., between hedgerows and roads).

    Criteria:
    - gridcode >= 1000 (fields)
    - Shape_Area/Shape_Area_MBG < 0.1 (low circularity)
    - Shape_Area/Shape_Length < 4 (elongated)
    - Not a tree-covered field (TOV not like '%tov%')
    """
    print(f"Step 6: Cleaning elongated sliver field polygons... {time.strftime('%X %x')}")

    if map4_vector is None:
        print("  No vector data, skipping step 6")
        return map5, None

    # Select field polygons
    field_mask = map4_vector['gridcode'] >= 1000
    field_polys = map4_vector[field_mask].copy()

    if len(field_polys) == 0:
        print("  No field polygons found")
        return map5, map4_vector

    # Calculate shape metrics
    field_polys['Shape_Area'] = field_polys.geometry.area
    field_polys['Shape_Length'] = field_polys.geometry.length
    field_polys = minimum_bounding_circle(field_polys)

    # Join with fields data to check TOV (tree coverage)
    if fields_data is not None and 'TOV' in fields_data.columns:
        field_polys = field_polys.merge(
            fields_data[['gridcode', 'TOV']],
            on='gridcode',
            how='left'
        )
        field_polys['TOV'] = field_polys['TOV'].fillna('')

        # Find sliver polygons (excluding tree-covered fields)
        sliver_mask = (
            (field_polys['Shape_Area'] / field_polys['Shape_Area_MBG'] < 0.1) &
            (field_polys['Shape_Area'] / field_polys['Shape_Length'] < 4) &
            (~field_polys['TOV'].str.contains('tov', case=False, na=False))
        )
    else:
        # Without TOV data, just use shape criteria
        sliver_mask = (
            (field_polys['Shape_Area'] / field_polys['Shape_Area_MBG'] < 0.1) &
            (field_polys['Shape_Area'] / field_polys['Shape_Length'] < 4)
        )

    sliver_polys = field_polys[sliver_mask]
    print(f"  Found {len(sliver_polys)} sliver field polygons to remove")

    if len(sliver_polys) == 0:
        map6 = map5.copy()
        map6_vector = map4_vector
    else:
        # Rasterize sliver polygons
        temp_raster = os.path.join(scratch_dir, "map5.tif")
        if not os.path.exists(temp_raster):
            write_raster(map5, temp_raster, profile)

        sliver_raster = vector_to_raster(
            sliver_polys, temp_raster,
            os.path.join(scratch_dir, "sliver_raster.tif"),
            field_name='gridcode'
        )

        # Create nibble mask
        reclass6 = con(sliver_raster == -9999, 2, 1)
        to_nibble6 = np.where(reclass6 == 1, 0, 2)

        # Nibble
        map6 = nibble(map5, to_nibble6)

        write_raster(map6, os.path.join(scratch_dir, "map6.tif"), profile)
        map6_vector = raster_to_vector(
            os.path.join(scratch_dir, "map6.tif"),
            field_name='gridcode'
        )

    # Check for remaining duplicates
    if map6_vector is not None:
        field_codes = map6_vector[map6_vector['gridcode'] >= 1000]['gridcode'].tolist()
        seen = set()
        duplicates_left = [x for x in field_codes if x in seen or seen.add(x)]
        if duplicates_left:
            print(f"  Warning: {len(set(duplicates_left))} duplicate field codes remain")

    print(f"Step 6 finished... {time.strftime('%X %x')}")
    return map6, map6_vector


def step7_dissolve_and_update(map6_vector, profile, scratch_dir):
    """
    Step 7: Dissolve polygons by gridcode and update geometry.
    """
    print(f"Step 7: Dissolve and Update... {time.strftime('%X %x')}")

    if map6_vector is None:
        return None

    # Dissolve by gridcode
    dissolved = map6_vector.dissolve(by='gridcode', as_index=False)

    # Explode multipolygons to singleparts
    exploded = dissolved.explode(index_parts=False).reset_index(drop=True)

    # Update with original (keeps original where they overlap)
    # In geopandas, this is effectively an overlay operation
    map_final_vector = exploded.copy()

    # Set any remaining gridcode=1 to wasteland (290)
    map_final_vector.loc[map_final_vector['gridcode'] == 1, 'gridcode'] = 290

    print(f"Step 7 finished... {time.strftime('%X %x')}")
    return map_final_vector


def clip_raster_to_bbox(data, profile, bbox):
    """
    Clip a raster array and its profile to a target bounding box.

    Args:
        data: numpy array (2D)
        profile: rasterio profile dict
        bbox: tuple of (xmin, xmax, ymin, ymax)

    Returns:
        clipped_data, clipped_profile
    """
    xmin, xmax, ymin, ymax = bbox
    transform = profile['transform']
    cellsize = abs(transform.a)

    # Compute pixel offsets for the bbox within the raster
    col_off = int(round((xmin - transform.c) / cellsize))
    row_off = int(round((transform.f - ymax) / cellsize))
    ncols = int(round((xmax - xmin) / cellsize))
    nrows = int(round((ymax - ymin) / cellsize))

    # Clamp to valid range
    col_off = max(0, col_off)
    row_off = max(0, row_off)
    ncols = min(ncols, data.shape[1] - col_off)
    nrows = min(nrows, data.shape[0] - row_off)

    clipped = data[row_off:row_off + nrows, col_off:col_off + ncols]

    from rasterio.transform import from_origin
    new_transform = from_origin(xmin, ymax, cellsize, cellsize)
    clipped_profile = profile.copy()
    clipped_profile.update(
        height=nrows,
        width=ncols,
        transform=new_transform
    )

    print(f"  Clipped raster from {data.shape[1]}x{data.shape[0]} to {ncols}x{nrows}")
    print(f"  New extent: xmin={xmin}, xmax={xmax}, ymin={ymin}, ymax={ymax}")

    return clipped, clipped_profile


# ---------------------------------------------------------------------------
# City polygon merge
# ---------------------------------------------------------------------------

# Natural habitat TOLE codes that are never merged into a city polygon.
# Water, forest, scrub, wetland and semi-natural grassland keep their identity
# inside city zones; everything else built (buildings, gardens, roads, verges,
# street trees, car parks) is dissolved into one polygon per contiguous city.
CITY_PRESERVE_TOLES = {
    40,   # DeciduousForest
    50,   # ConiferousForest
    55,   # YoungForest
    60,   # MixedForest
    41,   # Copse
    70,   # Scrub
    90,   # Freshwater
    96,   # River
    207,  # Stream
    219,  # Pond
    221,  # RiverBed
    80,   # Saltwater
    206,  # Saltmarsh
    100,  # Coast
    95,   # Marsh
    94,   # Heath
    98,   # RiversidePlants
    97,   # RiversideTrees
    110,  # NaturalGrassDry
    205,  # NaturalGrassWet
    400,  # SwampForest
}

# Merged city polygons are written as BuiltUpWithParkland — built-up land
# intermixed with green space, which is what a merged residential block is.
# It is an existing ALMaSS element (LandscapeFarmingEnums.h), so no C++ change
# is needed. Note it is in ALMaSS's ConsolidatePolys() list, so all city
# polygons in a landscape collapse to a single element when the model loads.
CITY_MERGED_TOLE = 16


def merge_city_polygons(region_alm, link_values, counts, region_farm, profile, bbox,
                        gdb_path, gdb_layers=('lavbebyggelse', 'hoejbebyggelse', 'erhverv', 'bykerne'),
                        buffer_m=50, preserve_toles=None, merged_tole=CITY_MERGED_TOLE):
    """
    Dissolve built-up polygons inside GIS-defined city zones into one polygon
    per contiguous city, to curb polygon explosion in urban landscapes.

    City zones come from GeoDanmark settlement polygons (residential
    lavbebyggelse + hoejbebyggelse, commercial/industrial erhverv, and city
    core bykerne), dissolved and buffered. Residential layers alone miss
    harbour, industrial and commercial districts, which then stay fragmented. Inside a zone every polygon is
    merged EXCEPT natural habitat (preserve_toles) and registered field
    polygons (FARM_ID >= 0) — removing a field polygon would orphan its farm.

    Args:
        region_alm: 2D int array of polygon IDs (modified in place is avoided; a copy is returned)
        link_values: dict region_id -> TOLE code
        counts: dict region_id -> pixel count
        region_farm: dict region_id -> FARM_ID (>= 0 means a registered field)
        profile: raster profile (for shape)
        bbox: (xmin, xmax, ymin, ymax) in the raster CRS
        gdb_path: path to the GeoDanmark GDB holding the built-up layers
        gdb_layers: layer names to union as the city zone
        buffer_m: metres to buffer the dissolved city polygons
        preserve_toles: TOLE codes never merged (default CITY_PRESERVE_TOLES)
        merged_tole: TOLE assigned to merged city polygons

    Returns:
        (region_alm, link_values, counts, region_farm, n_merged, n_cities)
    """
    import geopandas as gpd
    from shapely.geometry import box as shapely_box
    from shapely.ops import unary_union
    from rasterio.transform import from_bounds
    from rasterio.features import rasterize as rio_rasterize

    if preserve_toles is None:
        preserve_toles = CITY_PRESERVE_TOLES

    xmin, xmax, ymin, ymax = bbox
    shape = region_alm.shape

    # --- build the city zone mask from GIS built-up polygons ---
    print(f"    Reading city layers from {os.path.basename(gdb_path)}...")
    geoms = []
    for layer in gdb_layers:
        try:
            gdf = gpd.read_file(gdb_path, layer=layer, bbox=(xmin, ymin, xmax, ymax))
            if len(gdf):
                geoms.append(gdf[['geometry']])
                print(f"      {layer}: {len(gdf):,} features")
        except Exception as e:
            print(f"      {layer}: could not read ({e}) — skipping")

    if not geoms:
        print("    No city features in bbox — skipping city merge")
        return region_alm, link_values, counts, region_farm, 0, 0

    dissolved = unary_union(pd.concat(geoms, ignore_index=True).geometry.values)
    if buffer_m > 0:
        dissolved = dissolved.buffer(buffer_m)
    dissolved = dissolved.intersection(shapely_box(xmin, ymin, xmax, ymax))
    if dissolved.is_empty:
        print("    City zone empty after clipping — skipping city merge")
        return region_alm, link_values, counts, region_farm, 0, 0

    transform = from_bounds(xmin, ymin, xmax, ymax, shape[1], shape[0])
    parts = list(dissolved.geoms) if dissolved.geom_type == 'MultiPolygon' else [dissolved]
    city_zone = rio_rasterize([(g, 1) for g in parts], out_shape=shape,
                              transform=transform, fill=0, dtype=np.uint8).astype(bool)
    print(f"    City zone covers {100.0 * city_zone.mean():.1f}% of landscape")

    # --- decide which pixels may merge ---
    max_id = int(region_alm.max()) + 1
    tole_lut = np.zeros(max_id, dtype=np.int32)
    preserve_lut = np.zeros(max_id, dtype=bool)
    for rid, tole in link_values.items():
        if 0 <= rid < max_id:
            tole_lut[rid] = tole
            if tole in preserve_toles:
                preserve_lut[rid] = True
    # Registered field polygons are never merged — losing one orphans its farm.
    for rid, farm in (region_farm or {}).items():
        if 0 <= rid < max_id and farm is not None and farm >= 0:
            preserve_lut[rid] = True

    safe_ids = np.clip(region_alm, 0, max_id - 1)
    merge_mask = city_zone & ~preserve_lut[safe_ids] & (region_alm > 0)
    if not merge_mask.any():
        print("    Nothing to merge inside city zones")
        return region_alm, link_values, counts, region_farm, 0, 0

    # --- one new polygon per contiguous city zone ---
    zone_labels, n_zones = ndimage.label(city_zone, structure=np.ones((3, 3), dtype=int))
    merged_ids = set(int(v) for v in np.unique(region_alm[merge_mask]) if v > 0)

    next_id = max(link_values.keys()) + 1 if link_values else 1
    city_ids = np.unique(zone_labels[merge_mask])
    city_ids = city_ids[city_ids > 0]
    zone_to_new = {int(c): next_id + i for i, c in enumerate(city_ids)}

    new_region = region_alm.copy()
    lut = np.zeros(int(zone_labels.max()) + 1, dtype=np.int32)
    for zid, nid in zone_to_new.items():
        lut[zid] = nid
    new_region[merge_mask] = lut[zone_labels[merge_mask]]

    # --- rebuild region bookkeeping ---
    # Keep every polygon here and drop below only those with no pixel left. A polygon straddling the zone
    # edge keeps its outside part under its own id; dropping all of merged_ids up front left those outside
    # parts in the map with no attribute row, which ALMaSS rejects at load.
    new_links = dict(link_values)
    new_counts = dict(counts)
    new_farm = dict(region_farm or {})

    # Recount survivors; polygons fully merged into a city have no pixel left.
    survivors, surv_counts = np.unique(new_region[new_region > 0], return_counts=True)
    surv_count_map = dict(zip(survivors.tolist(), surv_counts.tolist()))
    for rid in list(new_counts.keys()):
        if rid in surv_count_map:
            new_counts[rid] = surv_count_map[rid]
        else:
            new_links.pop(rid, None)
            new_counts.pop(rid, None)
            new_farm.pop(rid, None)

    for nid in zone_to_new.values():
        if nid in surv_count_map:
            new_links[nid] = merged_tole
            new_counts[nid] = surv_count_map[nid]

    n_new = sum(1 for nid in zone_to_new.values() if nid in surv_count_map)
    print(f"    Merged {len(merged_ids):,} polygons into {n_new:,} city polygons "
          f"(TOLE {merged_tole})")
    return new_region, new_links, new_counts, new_farm, len(merged_ids), n_new


def final_steps(map_final_vector, profile, reclass_table, output_dir, landscape_name,
                soil_raster_path=None, scratch_dir=None, bbox=None, fields_csv_path=None,
                preloaded_soil=None, fields_tole=None, fields_farm=None, fields_tov=None,
                merge_city=False, merge_city_threshold=50000, merge_city_gdb=None,
                merge_city_layers=('lavbebyggelse', 'hoejbebyggelse', 'erhverv', 'bykerne'),
                merge_city_buffer=50.0):
    """
    Final processing steps:
    - Reclassify gridcode to TOLE values
    - Clip to target bounding box (if provided)
    - Create regionalized map with unique polygon IDs
    - Remove tiny parcels
    - Export ASCII, GeoTIFF, attribute tables
    - Generate FIELDS and SOIL CSVs for Part 3

    Args:
        map_final_vector: GeoDataFrame with final map polygons
        profile: Raster profile dict
        reclass_table: Reclass table (DataFrame or dict)
        output_dir: Output directory path
        landscape_name: Name of landscape (e.g., "DK_ID100")
        soil_raster_path: Path to soil raster (used if preloaded_soil is None)
        scratch_dir: Directory for temporary files
        bbox: Bounding box tuple (xmin, xmax, ymin, ymax)
        fields_csv_path: Path to fields CSV
        preloaded_soil: Pre-loaded soil data dict from load_soil_raster() for batch mode
        fields_farm: Dict mapping field gridcode (int) -> FARM_ID (int); used to set FarmRef in ATTR
        fields_tov: Dict mapping field gridcode (int) -> TOV string; used to set TOV in ATTR for Attrib1
    """
    print(f"Starting final steps... {time.strftime('%X %x')}")

    if map_final_vector is None:
        print("  No vector data available")
        return

    os.makedirs(output_dir, exist_ok=True)

    # Convert to raster
    temp_raster = os.path.join(scratch_dir, "map_final.tif")
    write_raster(np.zeros((profile['height'], profile['width']), dtype=np.int32),
                 temp_raster, profile)

    map_final_raster = vector_to_raster(
        map_final_vector, temp_raster,
        os.path.join(scratch_dir, "map_final_raster.tif"),
        field_name='gridcode'
    )

    # Clip to target bounding box before reclassification
    if bbox is not None:
        print(f"  Clipping to target bbox: {bbox}")
        map_final_raster, profile = clip_raster_to_bbox(map_final_raster, profile, bbox)

    # GRIDCODE 0 (saltwater) should already be preserved from step4
    # The reclass table's 0 -> 80 mapping will convert it to TOLE 80 (Saltwater)
    # Any remaining nodata (-9999/-9998, i.e. < -9997) would be errors, convert to 0 as fallback
    map_for_reclass = np.where(map_final_raster < -9997, 0, map_final_raster)

    # Reclassify to TOLE values using reclass.csv for non-field gridcodes
    print(f"  Reclassifying... {time.strftime('%X %x')}")
    reclass_land = reclassify(map_for_reclass, reclass_table)

    # Override field pixels (gridcode >= 1000) with per-field TOLE from fieldsLookup
    if fields_tole:
        field_mask = map_for_reclass >= 1000
        if field_mask.any():
            # Build a LUT covering the full gridcode range present in the raster
            max_gc = int(map_for_reclass[field_mask].max())
            lut = np.full(max_gc + 1, 20, dtype=np.int32)  # default TOLE 20
            for gc, tole in fields_tole.items():
                if gc <= max_gc:
                    lut[gc] = tole
            field_gc = np.clip(map_for_reclass, 0, max_gc).astype(np.int32)
            reclass_land = np.where(field_mask, lut[field_gc], reclass_land)
            print(f"  Applied per-field TOLE for {field_mask.sum()} field pixels")

    # Region group.
    # Field pixels (gridcode >= 1000) are regionalised by their UNIQUE gridcode,
    # not by TOLE, so that adjacent fields of the same TOLE — including fields of
    # different farms — stay as SEPARATE polygons (matching ArcGIS behaviour and
    # the register identity of each field). Non-field pixels are regionalised by
    # their TOLE value as before. region_group labels connected components of
    # equal value, so distinct gridcodes yield distinct regions.
    print(f"  Creating regions... {time.strftime('%X %x')}")
    field_mask_rg = map_for_reclass >= 1000
    if field_mask_rg.any():
        # Field gridcodes and TOLE values must not collide in the region-input
        # array. Gridcodes start at 1000; TOLE codes are < 1000, so they are
        # already disjoint — use gridcode directly for field pixels.
        region_input = np.where(field_mask_rg, map_for_reclass, reclass_land).astype(np.int32)
    else:
        region_input = reclass_land
    region_alm_1, link_values_1, counts_1 = region_group(region_input, connectivity=8, add_link=True)

    # region_group set link_values to the INPUT value per region; for field
    # regions that is the gridcode. Translate those back to the TOLE so all
    # downstream consumers (preserve check, LINK export) see TOLE values.
    if field_mask_rg.any():
        for _rid, _val in list(link_values_1.items()):
            if _val >= 1000:
                link_values_1[_rid] = fields_tole.get(int(_val), 20) if fields_tole else 20

    # NOTE: the region -> FARM_ID / TOV mapping is built AFTER nibbling and the
    # final region renumbering (see "Build region -> FARM_ID" below), using the
    # final region_alm. Building it here against region_alm_1 was a bug: nibbling
    # re-labels the affected TOLE classes (fields are almost always affected), so
    # the pre-nibble region IDs no longer correspond to the exported regions and
    # the FARM_ID links were lost or misattributed to non-field polygons.

    # Remove tiny parcels (<=5 cells, except for certain TOLE types)
    # TOLE types to preserve even if small: 5, 13, 211, 212, 213, 219
    # Also preserve TOLE 130 (Hedges) — linear features that are routinely thin.
    preserve_toles = {5, 13, 130, 211, 212, 213, 219}

    # Build set of region IDs that originated from agricultural field gridcodes (>= 1000).
    # These are registered fields and must never be nibbled away regardless of pixel count.
    flat_region_for_nibble = region_alm_1.ravel()
    flat_gc_for_nibble = map_for_reclass.ravel()
    field_origin_mask = flat_gc_for_nibble >= 1000
    field_region_ids = set(flat_region_for_nibble[field_origin_mask].tolist())

    print(f"  Removing tiny parcels... {time.strftime('%X %x')}")

    # Build set of region IDs to nibble (vectorized mask construction)
    remove_ids = []
    for region_id, count in counts_1.items():
        tole = link_values_1.get(region_id, 0)
        if region_id in field_region_ids:
            continue  # never nibble agricultural fields
        if count <= 1 or (count <= 5 and tole not in preserve_toles):
            remove_ids.append(region_id)

    if remove_ids:
        # Vectorized: build nibble mask using np.isin instead of per-region loops
        remove_set = np.array(remove_ids, dtype=region_alm_1.dtype)
        nibble_mask = ~np.isin(region_alm_1, remove_set)
        nibble_mask = nibble_mask.astype(np.int32)  # 1=keep, 0=fill
    else:
        nibble_mask = np.ones_like(reclass_land)

    # Nibble on the gridcode-separated representation (region_input), not on the
    # TOLE array, so that fields keep their per-gridcode identity through the
    # re-labelling below (otherwise adjacent same-TOLE fields would re-merge).
    nibbled = nibble(region_input, nibble_mask)

    # Incremental region update: only re-label classes that were affected by nibble
    print(f"  Updating regions after nibble... {time.strftime('%X %x')}")
    changed_mask = (nibbled != region_input)
    n_changed = np.sum(changed_mask)

    if n_changed == 0:
        # Nothing changed, reuse first region group results
        region_alm = region_alm_1
        link_values = link_values_1
        counts = counts_1
    else:
        # Affected "classes" are values in the separated representation: TOLE codes
        # (< 1000) for non-field pixels and gridcodes (>= 1000) for field pixels.
        affected_classes = set(np.unique(nibbled[changed_mask]))
        affected_classes.update(set(np.unique(region_input[changed_mask])))
        affected_classes.discard(0)
        affected_classes = {c for c in affected_classes if c > 0}

        print(f"    {n_changed} pixels changed across {len(affected_classes)} classes, re-labeling those")

        # Start from the first region group result
        region_alm = region_alm_1.copy()
        link_values = dict(link_values_1)
        counts = dict(counts_1)

        # link_values_1 holds TOLE values (field regions were translated from
        # gridcode -> TOLE). To find which regions belong to an affected class we
        # need each region's ORIGINAL separated value; recover it from region_input
        # by sampling one pixel per region.
        flat_reg1 = region_alm_1.ravel()
        flat_in = region_input.ravel()
        pos = flat_reg1 > 0
        rid_val = pd.DataFrame({'rid': flat_reg1[pos], 'val': flat_in[pos]}) \
            .groupby('rid', sort=False)['val'].first()
        affected_region_ids = [int(r) for r, v in rid_val.items() if int(v) in affected_classes]

        for rid in affected_region_ids:
            link_values.pop(rid, None)
            counts.pop(rid, None)
        # Clear those regions in the labeled array — use LUT instead of np.isin
        if affected_region_ids:
            max_rid = int(region_alm.max())
            clear_lut = np.arange(max_rid + 1, dtype=region_alm.dtype)
            for rid in affected_region_ids:
                if rid <= max_rid:
                    clear_lut[rid] = 0
            region_alm = clear_lut[np.clip(region_alm, 0, max_rid)]

        # Re-label only the affected classes using skimage single-pass, on the
        # separated representation so fields stay distinct.
        affected_data = np.where(
            np.isin(nibbled, list(affected_classes)),
            nibbled, 0
        ).astype(np.int32)

        affected_labeled, affected_link, affected_counts = region_group(
            affected_data, connectivity=8, add_link=True
        )

        # Offset labels to avoid collision with existing labels; translate any
        # field-gridcode region values back to TOLE for link_values.
        current_label = max(link_values.keys()) if link_values else 0
        for rid in sorted(affected_link.keys()):
            new_id = rid + current_label
            _v = affected_link[rid]
            if _v >= 1000:
                _v = fields_tole.get(int(_v), 20) if fields_tole else 20
            link_values[new_id] = _v
            counts[new_id] = affected_counts[rid]

        # Merge into main labeled array
        offset_mask = affected_labeled > 0
        region_alm[offset_mask] = affected_labeled[offset_mask] + current_label

    # Renumber region IDs sequentially from 1 (matching ArcGIS output format)
    print(f"  Renumbering regions sequentially from 1... {time.strftime('%X %x')}")
    old_to_new = {}
    new_link_values = {}
    new_counts = {}

    # Sort old IDs and assign sequential new IDs — fully vectorized
    old_ids_sorted = np.array(sorted(link_values.keys()), dtype=np.int32)
    new_ids = np.arange(1, len(old_ids_sorted) + 1, dtype=np.int32)

    new_link_values = dict(zip(new_ids.tolist(), [link_values[i] for i in old_ids_sorted.tolist()]))
    new_counts      = dict(zip(new_ids.tolist(), [counts[i]      for i in old_ids_sorted.tolist()]))

    # Apply remapping to the region array using a LUT
    max_old_id = int(old_ids_sorted[-1])
    remap_lut = np.zeros(max_old_id + 1, dtype=np.int32)
    remap_lut[old_ids_sorted] = new_ids

    # Remap region IDs (handling values outside LUT range)
    region_alm_remapped = np.zeros_like(region_alm)
    valid_mask = (region_alm > 0) & (region_alm <= max_old_id)
    region_alm_remapped[valid_mask] = remap_lut[region_alm[valid_mask]]

    region_alm = region_alm_remapped
    link_values = new_link_values
    counts = new_counts

    # Safety fill: a handful of pixels can survive nibbling/re-labeling still
    # unlabeled (region_alm == 0) — e.g. leftover background gaps with no valid
    # neighbour reachable during the local nibble. These would be written to the
    # ASCII/LSB as polygon 0 with NO ATTR/polyref row, desyncing the map from the
    # polyref (map has 0, polyref does not) and breaking the 0-based PolyRefNum.
    # Assign each such pixel the nearest labeled region so every pixel maps to a
    # real polygon.
    unlabeled = (region_alm == 0)
    n_unlabeled = int(unlabeled.sum())
    if n_unlabeled > 0 and (~unlabeled).any():
        from scipy.ndimage import distance_transform_edt
        print(f"  Filling {n_unlabeled} unlabeled (region 0) pixels from nearest labeled region...")
        # For every pixel, index of the nearest labeled (region>0) pixel.
        _, (nn_r, nn_c) = distance_transform_edt(unlabeled, return_indices=True)
        region_alm[unlabeled] = region_alm[nn_r[unlabeled], nn_c[unlabeled]]
        # Update counts for regions that grew (link_values unchanged — TOLE is the same).
        grown_ids, grown_cnts = np.unique(region_alm[unlabeled], return_counts=True)
        for rid, cnt in zip(grown_ids.tolist(), grown_cnts.tolist()):
            counts[rid] = counts.get(rid, 0) + int(cnt)

    # Build region -> FARM_ID and region -> TOV mappings for field polygons, now
    # that region_alm holds the FINAL (post-nibble, renumbered) region IDs. For
    # each final region that still contains field pixels (original gridcode >= 1000),
    # pick a representative gridcode and look up its FARM_ID / TOV. Building this
    # from the final labels (not region_alm_1) is what keeps field polygons linked
    # to their farms after nibbling re-labels the field TOLE classes.
    region_farm = {}
    region_tov  = {}
    if fields_farm or fields_tov:
        flat_region = region_alm.ravel()
        flat_gc = map_for_reclass.ravel()
        field_pixel_mask = (flat_gc >= 1000) & (flat_region > 0)
        if field_pixel_mask.any():
            df_tmp = pd.DataFrame({
                'region': flat_region[field_pixel_mask],
                'gc': flat_gc[field_pixel_mask],
            })
            # One representative gridcode per final region (first occurrence).
            df_first = df_tmp.groupby('region', sort=False)['gc'].first()
            for reg, gc in df_first.items():
                igc = int(gc)
                region_farm[int(reg)] = fields_farm.get(igc, -1) if fields_farm else -1
                region_tov[int(reg)]  = fields_tov.get(igc, '')  if fields_tov  else ''

    print(f"    Renumbered {len(link_values)} regions (1 to {max(link_values.keys())})")

    # Merge built-up polygons inside city zones, but only for landscapes whose
    # polygon count is high enough to warrant it — rural landscapes are left
    # untouched. Runs here so Part 3 consolidation works on the reduced map.
    if merge_city and bbox is not None:
        n_polys = len(link_values)
        if n_polys > merge_city_threshold:
            print(f"  Merging city polygons ({n_polys:,} > {merge_city_threshold:,} "
                  f"threshold)... {time.strftime('%X %x')}")
            if not merge_city_gdb or not os.path.exists(merge_city_gdb):
                print(f"    City GDB not found ({merge_city_gdb}) — skipping city merge")
            else:
                region_alm, link_values, counts, region_farm, n_merged, n_cities = \
                    merge_city_polygons(
                        region_alm, link_values, counts, region_farm, profile, bbox,
                        gdb_path=merge_city_gdb,
                        gdb_layers=merge_city_layers,
                        buffer_m=merge_city_buffer,
                    )
                if n_merged:
                    print(f"    Polygons after city merge: {len(link_values):,}")
        else:
            print(f"  City merge skipped: {n_polys:,} polygons "
                  f"<= {merge_city_threshold:,} threshold")

    # Create Part 3 compatible directory structure
    attr_dir = os.path.join(output_dir, "ATTR")
    ascii_dir = os.path.join(output_dir, "ascii")
    tif_dir = os.path.join(output_dir, "tif")  # Optional: for GeoTIFF outputs
    os.makedirs(attr_dir, exist_ok=True)
    os.makedirs(ascii_dir, exist_ok=True)
    os.makedirs(tif_dir, exist_ok=True)

    # Export attribute table to ATTR/
    print(f"  Exporting attribute table... {time.strftime('%X %x')}")
    attr_data = []
    for idx, region_id in enumerate(sorted(link_values.keys()), start=1):
        attr_data.append({
            'OBJECTID': idx,
            'Value': region_id,
            'Count': counts.get(region_id, 0),
            'LINK': link_values.get(region_id, 0),
            'FARM_ID': region_farm.get(region_id, -1),
            'TOV': region_tov.get(region_id, '')
        })
    attr_df = pd.DataFrame(attr_data)
    attr_path = os.path.join(attr_dir, f"ATTR_{landscape_name}.csv")
    attr_df.to_csv(attr_path, index=False)
    if region_farm:
        print(f"    Added FARM_ID for {sum(1 for v in region_farm.values() if v >= 0)} field polygons")

    # Export ASCII to ascii/
    print(f"  Exporting ASCII... {time.strftime('%X %x')}")
    xllcorner = profile['transform'].c
    yllcorner = profile['transform'].f - profile['height'] * abs(profile['transform'].e)
    xulcorner = profile['transform'].c  # Upper-left X for TFW
    yulcorner = profile['transform'].f  # Upper-left Y for TFW
    cellsize = abs(profile['transform'].a)

    ascii_path = os.path.join(ascii_dir, f"ASCII_{landscape_name}.txt")
    export_ascii(region_alm, ascii_path, xllcorner, yllcorner, cellsize)

    # Export TFW file (world file for georeferencing) to ascii/
    tfw_path = os.path.join(ascii_dir, f"{landscape_name}.tfw")
    with open(tfw_path, 'w') as f:
        f.write(f"{cellsize}\n")      # Pixel width
        f.write("0.0\n")               # Rotation (row)
        f.write("0.0\n")               # Rotation (column)
        f.write(f"-{cellsize}\n")     # Pixel height (negative)
        f.write(f"{xulcorner}\n")     # X coordinate of upper-left pixel center
        f.write(f"{yulcorner}\n")     # Y coordinate of upper-left pixel center
    print(f"  Created TFW file: {tfw_path}")

    # Export GeoTIFF (region IDs) to tif/
    print(f"  Exporting GeoTIFF... {time.strftime('%X %x')}")
    tif_path = os.path.join(tif_dir, f"{landscape_name}.tif")
    write_raster(region_alm, tif_path, profile)

    # Export GeoTIFF (LINK/TOLE values) - vectorized via LUT
    max_region_id = region_alm.max()
    link_lut = np.zeros(max_region_id + 1, dtype=np.int32)
    for region_id, tole in link_values.items():
        if region_id <= max_region_id:
            link_lut[region_id] = tole
    link_raster = link_lut[region_alm]

    link_tif_path = os.path.join(tif_dir, f"{landscape_name}_LINK.tif")
    write_raster(link_raster, link_tif_path, profile)

    # Soil types (if soil raster provided or pre-loaded) - output to Soil/
    has_soil = preloaded_soil is not None or (soil_raster_path and os.path.exists(soil_raster_path))
    if has_soil:
        print(f"  Computing soil types... {time.strftime('%X %x')}")
        soil_dir = os.path.join(output_dir, "Soil")
        os.makedirs(soil_dir, exist_ok=True)

        # Use pre-loaded soil data if available (batch mode), otherwise load from file.
        # Reading the whole national soil raster costs ~10 minutes; when a bbox is
        # given, read only the window covering this landscape instead.
        soil_window_read = False
        if preloaded_soil is not None:
            print("    Using pre-loaded soil raster (batch mode)")
            soil_full_data = preloaded_soil['data']
            soil_transform = preloaded_soil['transform']
        elif bbox is not None:
            from rasterio.windows import from_bounds as _rio_from_bounds
            xmin_w, xmax_w, ymin_w, ymax_w = bbox
            with rasterio.open(soil_raster_path) as _soil_src:
                _win = _rio_from_bounds(xmin_w, ymin_w, xmax_w, ymax_w, _soil_src.transform)
                soil_full_data = _soil_src.read(1, window=_win)
                soil_transform = _soil_src.window_transform(_win)
            soil_window_read = True
            print(f"    Read soil window {soil_full_data.shape[1]}x{soil_full_data.shape[0]} for landscape bbox")
        else:
            soil_full_data, soil_transform, _, soil_profile, _ = read_raster(soil_raster_path)

        # Make a copy for clipping (don't modify the original in batch mode)
        soil_data = soil_full_data

        # Clip soil raster to match the landscape bbox if bbox was provided.
        # A windowed read is already clipped, so skip clipping it a second time.
        if bbox is not None and not soil_window_read:
            xmin, xmax, ymin, ymax = bbox
            soil_cellsize = abs(soil_transform.a)

            # Compute pixel offsets for the bbox within the soil raster
            soil_col_off = int(round((xmin - soil_transform.c) / soil_cellsize))
            soil_row_off = int(round((soil_transform.f - ymax) / soil_cellsize))
            soil_ncols = int(round((xmax - xmin) / soil_cellsize))
            soil_nrows = int(round((ymax - ymin) / soil_cellsize))

            # Clamp to valid range
            soil_col_off = max(0, soil_col_off)
            soil_row_off = max(0, soil_row_off)
            soil_ncols = min(soil_ncols, soil_data.shape[1] - soil_col_off)
            soil_nrows = min(soil_nrows, soil_data.shape[0] - soil_row_off)

            soil_data = soil_data[soil_row_off:soil_row_off + soil_nrows,
                                  soil_col_off:soil_col_off + soil_ncols]
            print(f"    Clipped soil raster to {soil_ncols}x{soil_nrows} (landscape bbox)")

        # Majority soil per polygon, sampled on the 1 m polygon grid.
        #
        # The soil raster is ~30 m, the polygon map 1 m. Downsampling the polygon
        # map to soil resolution (the previous approach) drops every polygon
        # smaller than one soil cell (~924 m2) — it simply falls between sample
        # points — so ~76% of polygons ended up with no soil at all. Instead map
        # each 1 m row/column onto its soil cell with index arrays: no large
        # upsampled raster is materialised, and every polygon gets the true
        # majority soil over its own footprint.
        soil_h, soil_w = soil_data.shape
        map_h, map_w = region_alm.shape
        row_to_soil = np.minimum((np.arange(map_h) * soil_h) // map_h, soil_h - 1)
        col_to_soil = np.minimum((np.arange(map_w) * soil_w) // map_w, soil_w - 1)

        # Accumulate a (region x soil code) histogram in row blocks to bound peak
        # memory; argmax over it is the majority soil for each region.
        n_soil_codes = 16          # ALMaSS TTypesOfSoils is 0..14
        n_regions = int(region_alm.max()) + 1
        soil_hist = np.zeros(n_regions * n_soil_codes, dtype=np.int32)
        for r0 in range(0, map_h, 500):
            r1 = min(r0 + 500, map_h)
            region_block = region_alm[r0:r1]
            soil_block = soil_data[row_to_soil[r0:r1][:, None], col_to_soil[None, :]]
            valid = (soil_block >= 0) & (soil_block < n_soil_codes) & (region_block > 0)
            if not valid.any():
                continue
            keys = (region_block[valid].astype(np.int64) * n_soil_codes
                    + soil_block[valid].astype(np.int64))
            soil_hist += np.bincount(keys, minlength=n_regions * n_soil_codes).astype(np.int32)

        soil_hist = soil_hist.reshape(n_regions, n_soil_codes)
        soil_totals = soil_hist.sum(axis=1)
        soil_majority = soil_hist.argmax(axis=1)

        # Count pixels at full 1m resolution for area
        flat_regions = region_alm.ravel()
        all_counts = np.bincount(flat_regions, minlength=int(flat_regions.max()) + 1)

        soil_results = []
        for oid, region_id in enumerate(sorted(link_values.keys())):
            pixel_count = int(all_counts[region_id]) if region_id < len(all_counts) else 0
            # -9999 only if the polygon genuinely has no soil pixel under it
            if region_id < n_regions and soil_totals[region_id] > 0:
                majority_soil = int(soil_majority[region_id])
            else:
                majority_soil = -9999
            # Match original format: OID, Value, COUNT, AREA, MAJORITY
            soil_results.append({
                'OID': oid,
                'Value': region_id,
                'COUNT': pixel_count,
                'AREA': float(pixel_count),  # At 1m resolution, COUNT == AREA in m²
                'MAJORITY': majority_soil
            })

        soil_df = pd.DataFrame(soil_results)
        soil_path = os.path.join(soil_dir, f"SOIL_{landscape_name}.csv")
        soil_df.to_csv(soil_path, index=False)
        print(f"    Created SOIL file with {len(soil_df)} polygons")

    # Generate FIELDS CSV (if fields data provided)
    if fields_csv_path and os.path.exists(fields_csv_path):
        print(f"  Generating FIELDS CSV... {time.strftime('%X %x')}")
        fields_dir = os.path.join(output_dir, "Fields")
        os.makedirs(fields_dir, exist_ok=True)

        # Read the fields data (should already have gridcode, FIELD_ID, and Marker data merged)
        fields_df = pd.read_csv(fields_csv_path)
        print(f"    Read {len(fields_df)} fields from {fields_csv_path}")

        # Rename gridcode to GRIDCODE to match expected format
        if 'gridcode' in fields_df.columns:
            fields_df = fields_df.rename(columns={'gridcode': 'GRIDCODE'})

        # Clean up duplicate columns from merge (e.g., FARM_ID_x, FARM_ID_y)
        # Keep the version from fieldsLookup (_x) or Marker data (_y)
        cols_to_drop = []
        for col in fields_df.columns:
            if col.endswith('_x'):
                base_col = col[:-2]
                if base_col + '_y' in fields_df.columns:
                    # Keep _y (from Marker), drop _x (from fieldsLookup)
                    cols_to_drop.append(col)
                    fields_df = fields_df.rename(columns={base_col + '_y': base_col})
            elif col.endswith('_y') and col[:-2] + '_x' not in fields_df.columns:
                # Rename orphan _y columns
                fields_df = fields_df.rename(columns={col: col[:-2]})

        if cols_to_drop:
            fields_df = fields_df.drop(columns=cols_to_drop)

        fields_path = os.path.join(fields_dir, f"FIELDS_{landscape_name}.csv")
        fields_df.to_csv(fields_path, index=False)
        print(f"    Created FIELDS file with {len(fields_df)} fields")

    print(f"Final steps completed... {time.strftime('%X %x')}")
    print(f"  Output structure (Part 3 compatible):")
    print(f"    {output_dir}/")
    print(f"    ├── ATTR/ATTR_{landscape_name}.csv")
    print(f"    ├── ascii/ASCII_{landscape_name}.txt")
    print(f"    ├── ascii/{landscape_name}.tfw")
    if fields_csv_path:
        print(f"    ├── Fields/FIELDS_{landscape_name}.csv")
    if has_soil:
        print(f"    ├── Soil/SOIL_{landscape_name}.csv")
    print(f"    └── tif/{landscape_name}.tif, {landscape_name}_LINK.tif")


# =============================================================================
# MAIN PROCESSING FUNCTION
# =============================================================================

def process_landscape(landscape_name, input_dir, output_dir,
                      reclass_table=None, soil_raster_path=None,
                      fields_csv_path=None,
                      bbox=None, preloaded_soil=None,
                      merge_city=False, merge_city_threshold=50000, merge_city_gdb=None,
                      merge_city_layers=('lavbebyggelse', 'hoejbebyggelse', 'erhverv', 'bykerne'),
                      merge_city_buffer=50.0):
    """
    Main function to process a single landscape through Part 2.

    Args:
        landscape_name: Name of the landscape (e.g., "DK_ID005")
        input_dir: Directory containing Part 1 outputs (MapRaw.tif, etc.)
        output_dir: Directory for Part 2 outputs
        reclass_table: Path to reclass table CSV or dict
        soil_raster_path: Path to soil type raster (used if preloaded_soil is None)
        fields_csv_path: Path to fieldsLookup CSV with gridcode/TOLE columns
        bbox: Bounding box tuple (xmin, xmax, ymin, ymax) for clipping
        preloaded_soil: Pre-loaded soil data dict from load_soil_raster() for batch mode
    """
    print(f"\n{'='*60}")
    print(f"Processing landscape: {landscape_name}")
    print(f"{'='*60}")

    # Setup paths
    map_raw_path = os.path.join(input_dir, f"MapRaw_{landscape_name}.tif")
    if not os.path.exists(map_raw_path):
        map_raw_path = os.path.join(input_dir, "MapRaw.tif")

    if not os.path.exists(map_raw_path):
        print(f"Error: MapRaw not found at {map_raw_path}")
        return False

    # Create landscape-specific scratch directory to avoid collisions in parallel jobs
    scratch_dir = os.path.join(output_dir, "scratch", landscape_name)
    os.makedirs(scratch_dir, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)

    # Read MapRaw
    print(f"Reading MapRaw from {map_raw_path}")
    map_raw, transform, crs, profile, nodata = read_raster(map_raw_path)

    # Read fields data if provided
    fields_data = None
    if fields_csv_path and os.path.exists(fields_csv_path):
        fields_data = pd.read_csv(fields_csv_path)

    # Load or create reclass table
    if reclass_table is None:
        # Default reclass: gridcode -> TOLE mapping
        # This should be loaded from a file in production
        reclass_table = {}  # Would need actual mapping
        print("Warning: No reclass table provided, using identity mapping")
    elif isinstance(reclass_table, str) and os.path.exists(reclass_table):
        print(f"Loading reclass table from: {reclass_table}")
        reclass_table = pd.read_csv(reclass_table)
        # Normalize to FROM_, TO, OUT format (accepts GRIDCODE,LINK or FROM_,TO,OUT)
        reclass_table = normalize_reclass_table(reclass_table)

    # Build per-field gridcode -> TOLE, FARM_ID, and TOV dicts from fieldsLookup
    fields_tole = {}
    fields_farm = {}
    fields_tov  = {}
    if fields_data is not None and 'gridcode' in fields_data.columns and 'TOLE' in fields_data.columns:
        cols = ['gridcode', 'TOLE']
        if 'FARM_ID' in fields_data.columns:
            cols.append('FARM_ID')
        if 'TOV' in fields_data.columns:
            cols.append('TOV')
        tmp = (fields_data[cols]
               .dropna(subset=['gridcode', 'TOLE'])
               .drop_duplicates('gridcode'))
        fields_tole = dict(zip(tmp['gridcode'].astype(int), tmp['TOLE'].astype(int)))
        if 'FARM_ID' in tmp.columns:
            fields_farm = dict(zip(tmp['gridcode'].astype(int), tmp['FARM_ID'].astype(int)))
        if 'TOV' in tmp.columns:
            fields_tov = dict(zip(tmp['gridcode'].astype(int), tmp['TOV'].astype(str)))
        print(f"  Loaded {len(fields_tole)} per-field gridcode->TOLE entries from fieldsLookup")
    else:
        print(f"  No fieldsLookup data — field gridcodes will map to TOLE 20")

    try:
        # Step 0: Remove water
        map0_NW = step0_remove_water(map_raw)

        # Step 1: Handle big background
        map1_NW, map0_NW_vector = step1_handle_big_background(
            map0_NW, profile, scratch_dir
        )

        # Step 2: Remove elongated background polygons
        map2_NW, map2_NW_vector = step2_remove_elongated_background(
            map0_NW_vector, map1_NW, profile, scratch_dir
        )

        # Step 3: Remove small multi-divided fields
        map3_NW, map3_NW_vector = step3_remove_multidivided_fields(
            map2_NW, map2_NW_vector, profile, scratch_dir
        )

        # Step 4: Add water back (use map0_NW for water mask, matching ArcGIS)
        map4_fill, map4_vector = step4_add_water_back(
            map3_NW, map_raw, map0_NW, profile, scratch_dir
        )

        # Step 5: Fill background gaps with neighbor analysis
        map5, map5_vector = step5_fill_background_gaps(
            map4_vector, map4_fill, profile, scratch_dir
        )

        # Step 6: Clean sliver field polygons
        map6, map6_vector = step6_clean_sliver_fields(
            map5, map5_vector, fields_data, profile, scratch_dir
        )

        # Step 7: Dissolve and update
        map_final_vector = step7_dissolve_and_update(
            map6_vector, profile, scratch_dir
        )

        # Final steps: Reclass, region group, export
        # Output directly to output_dir with Part 3 compatible structure (ATTR/, ascii/, etc.)
        final_steps(
            map_final_vector, profile, reclass_table, output_dir,
            landscape_name, soil_raster_path, scratch_dir, bbox, fields_csv_path,
            preloaded_soil=preloaded_soil, fields_tole=fields_tole,
            fields_farm=fields_farm, fields_tov=fields_tov,
            merge_city=merge_city, merge_city_threshold=merge_city_threshold,
            merge_city_gdb=merge_city_gdb, merge_city_layers=merge_city_layers,
            merge_city_buffer=merge_city_buffer
        )

        print(f"\nLandscape {landscape_name} processed successfully!")
        return True

    except Exception as e:
        print(f"\nError processing landscape {landscape_name}:")
        traceback.print_exc()
        return False


# =============================================================================
# COMMAND LINE INTERFACE
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="LSMgen Part 2 - Open Source Landscape Post-Processing"
    )
    parser.add_argument(
        '--landscape', '-l',
        required=True,
        help='Landscape name (e.g., DK_ID005)'
    )
    parser.add_argument(
        '--input', '-i',
        required=True,
        help='Input directory containing Part 1 outputs'
    )
    parser.add_argument(
        '--output', '-o',
        required=True,
        help='Output directory for Part 2 results'
    )
    parser.add_argument(
        '--reclass', '-r',
        help='Path to reclass table CSV. Accepts two formats: (1) GRIDCODE,LINK or (2) FROM_,TO,OUT'
    )
    parser.add_argument(
        '--soil', '-s',
        help='Path to soil type raster'
    )
    parser.add_argument(
        '--fields', '-f',
        help='Path to FIELDS CSV with TOV column'
    )
    parser.add_argument(
        '--bbox',
        nargs=4, type=float, metavar=('XMIN', 'XMAX', 'YMIN', 'YMAX'),
        help='Target bounding box to clip output (xmin xmax ymin ymax). '
             'Removes the processing buffer so output matches the exact landscape extent.'
    )

    parser.add_argument(
        '--merge-city',
        action='store_true',
        help='Merge built-up polygons inside city zones into one polygon per city '
             '(TOLE 16 BuiltUpWithParkland). Natural habitat and registered field '
             'polygons are preserved. Only applied above --merge-city-threshold.'
    )
    parser.add_argument(
        '--merge-city-threshold',
        type=int, default=50000,
        help='Only merge city polygons when the landscape has more than this many '
             'polygons (default: 50000)'
    )
    parser.add_argument(
        '--merge-city-gdb',
        help='GDB holding the built-up layers that define city zones '
             '(required with --merge-city)'
    )
    parser.add_argument(
        '--merge-city-layers',
        default='lavbebyggelse,hoejbebyggelse,erhverv,bykerne',
        help='Comma-separated settlement layer names defining city zones '
             '(default: lavbebyggelse,hoejbebyggelse,erhverv,bykerne)'
    )
    parser.add_argument(
        '--merge-city-buffer',
        type=float, default=50.0,
        help='Buffer in metres around dissolved city polygons (default: 50)'
    )

    args = parser.parse_args()

    bbox = tuple(args.bbox) if args.bbox else None

    success = process_landscape(
        landscape_name=args.landscape,
        input_dir=args.input,
        output_dir=args.output,
        reclass_table=args.reclass,
        soil_raster_path=args.soil,
        fields_csv_path=args.fields,
        bbox=bbox,
        merge_city=args.merge_city,
        merge_city_threshold=args.merge_city_threshold,
        merge_city_gdb=args.merge_city_gdb,
        merge_city_layers=tuple(x.strip() for x in args.merge_city_layers.split(',')),
        merge_city_buffer=args.merge_city_buffer
    )

    sys.exit(0 if success else 1)


if __name__ == "__main__":
    main()
