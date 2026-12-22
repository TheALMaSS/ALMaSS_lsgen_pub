#!/usr/bin/env python3
"""
landscape_manipulations.py

Python implementation of ALMaSS C++ Landscape manipulation functions.
These functions replicate the C++ Landscape constructor manipulations that
trigger dumps.

Based on analysis of Landscape.cpp (lines 1680-2120).
"""

import numpy as np
import pandas as pd
from scipy import ndimage
from collections import defaultdict


class LandscapeManipulator:
    """
    Implements C++ Landscape manipulation functions for Python.

    Manipulations that trigger dumps:
    - CalculateCentroids() - Find center point within each polygon
    - CalculateOpenness() - Calculate openness scores for fields
    - PolysRenumber() - Renumber polygons sequentially
    - ConsolidatePolys() - Consolidate polygons with no behavior
    - RemoveSmallPolygons() - Remove polygons below threshold
    - RemoveMissingValues() - Nibble away missing polygon values
    - CountMapSquares() - Recount polygon areas
    - ForceArea() - Force area consistency
    """

    def __init__(self, lsb_array, polyref_df, landscape_width, landscape_height):
        """
        Initialize the manipulator.

        Args:
            lsb_array: 2D numpy array of the landscape map (polygon IDs)
            polyref_df: DataFrame with polygon reference data
            landscape_width: Map width in pixels
            landscape_height: Map height in pixels
        """
        self.map = lsb_array
        self.polyref = polyref_df.copy()
        self.width = landscape_width
        self.height = landscape_height
        self.max_extent = max(landscape_width, landscape_height)
        self.min_max_extent = min(landscape_width, landscape_height)

        # Build polygon mapping (polyref index by PolyRefNum)
        self.poly_mapping = {}
        for idx, row in self.polyref.iterrows():
            poly_num = int(row['PolyRefNum'])
            self.poly_mapping[poly_num] = idx

    def calculate_centroids(self, verbose=True):
        """
        Calculate centroids for all polygons.
        Replicates C++ Landscape::CalculateCentroids() (line 5105).

        Returns:
            DataFrame: Updated polyref with CentroidX and CentroidY
        """
        if verbose:
            print("Calculating polygon centroids...")

        for idx, row in self.polyref.iterrows():
            poly_num = int(row['PolyRefNum'])

            # Get bounding box from polyref
            min_x = int(row.get('MinX', 0))
            min_y = int(row.get('MinY', 0))
            max_x = int(row.get('MaxX', self.width - 1))
            max_y = int(row.get('MaxY', self.height - 1))

            # Calculate initial midpoint
            mid_x = (min_x + max_x) // 2
            mid_y = (min_y + max_y) // 2

            # Spiral search to find valid point inside polygon
            centroid_x, centroid_y = self._centroid_spiral_out(poly_num, mid_x, mid_y)

            # Find longest axis to center better
            centroid_x, centroid_y = self._find_longest_axis(poly_num, centroid_x, centroid_y)

            # Update polyref
            self.polyref.at[idx, 'CentroidX'] = centroid_x
            self.polyref.at[idx, 'CentroidY'] = centroid_y

        if verbose:
            print(f"  Calculated centroids for {len(self.polyref)} polygons")

        return self.polyref

    def _centroid_spiral_out(self, poly_num, start_x, start_y):
        """
        Spiral search to find a valid point inside polygon.
        Replicates C++ Landscape::CentroidSpiralOut() (line 5137).
        """
        # Check if starting point is valid
        if self._get_poly_at(start_x, start_y) == poly_num:
            return start_x, start_y

        # Spiral outward
        loop = 1
        while loop < self.min_max_extent:
            # Top row
            y = start_y - loop
            for i in range(-loop, loop + 1):
                x = start_x + i
                if self._get_poly_at(x, y) == poly_num:
                    return x, y

            # Bottom row
            y = start_y + loop
            for i in range(-loop, loop + 1):
                x = start_x + i
                if self._get_poly_at(x, y) == poly_num:
                    return x, y

            # Right column (excluding corners)
            x = start_x + loop
            for j in range(-(loop - 1), loop):
                y = start_y + j
                if self._get_poly_at(x, y) == poly_num:
                    return x, y

            # Left column (excluding corners)
            x = start_x - loop
            for j in range(-(loop - 1), loop):
                y = start_y + j
                if self._get_poly_at(x, y) == poly_num:
                    return x, y

            loop += 1

        # Fallback to min corner if not found
        return start_x, start_y

    def _find_longest_axis(self, poly_num, cx, cy):
        """
        Find center of longest axis from current centroid.
        Helps center the point better in complex polygons.
        """
        # Test 8 directions
        directions = [
            (1, 0), (1, 1), (0, 1), (-1, 1),
            (-1, 0), (-1, -1), (0, -1), (1, -1)
        ]

        best_distance = 0
        best_x, best_y = cx, cy

        for dx, dy in directions:
            # Go in positive direction
            dist_pos = 0
            x, y = cx, cy
            while self._get_poly_at(x + dx, y + dy) == poly_num:
                x += dx
                y += dy
                dist_pos += 1
                if dist_pos > self.max_extent:
                    break

            # Go in negative direction
            dist_neg = 0
            x, y = cx, cy
            while self._get_poly_at(x - dx, y - dy) == poly_num:
                x -= dx
                y -= dy
                dist_neg += 1
                if dist_neg > self.max_extent:
                    break

            # Total distance in this axis
            total_dist = dist_pos + dist_neg
            if total_dist > best_distance:
                best_distance = total_dist
                # Move to midpoint of this axis
                best_x = cx + (dist_pos - dist_neg) // 2 * dx
                best_y = cy + (dist_pos - dist_neg) // 2 * dy

        return best_x, best_y

    def _get_poly_at(self, x, y):
        """Get polygon number at map coordinates, with bounds checking."""
        if 0 <= x < self.width and 0 <= y < self.height:
            return self.map[y, x]
        return -1

    def calculate_openness(self, tole_types_to_calc=None, verbose=True):
        """
        Calculate openness scores for specified polygon types.
        Replicates C++ Landscape::CalculateOpenness() (line 432).

        Openness is the minimum distance to high features (trees, buildings, hedges)
        measured by ray-casting in 180 degrees from centroid.

        Args:
            tole_types_to_calc: List of TOLE integer codes to calculate openness for
                               (default: Field, Marsh, Pasture types)
            verbose: Print progress messages

        Returns:
            DataFrame: Updated polyref with Openness scores
        """
        if verbose:
            print("Calculating polygon openness...")

        # Default TOLE types that need openness (integer codes)
        # Field=20, Marsh=95, Scrub=70, PermPastureLowYield=26, PermPastureTussocky=27,
        # PermanentSetaside=33, PermPasture=35, NaturalGrassDry=110, NaturalGrassWet=205
        # Also include organic variants: 514, 515, 512, 513
        if tole_types_to_calc is None:
            tole_types_to_calc = [
                20,   # Field
                95,   # Marsh
                70,   # Scrub
                26,   # PermPastureLowYield
                27,   # PermPastureTussocky
                33,   # PermanentSetaside
                35,   # PermPasture
                110,  # NaturalGrassDry
                205,  # NaturalGrassWet
                514,  # OPermPasture
                515,  # OPermPastureLowYield
                512,  # PermPasturePigs
                513,  # OPermPasturePigs
            ]

        # High features that block openness (integer TOLE codes)
        # YoungForest=55, DeciduousForest=40, ConiferousForest=50, MixedForest=60,
        # Building=5, BuiltUpWithParkland=16, Hedges=130, HedgeBank=140,
        # Orchard=56, OrchardBorder=57, WoodyEnergyCrop=216, Copse=41
        high_feature_types = [
            55,   # YoungForest
            40,   # DeciduousForest
            50,   # ConiferousForest
            60,   # MixedForest
            5,    # Building
            16,   # BuiltUpWithParkland
            130,  # Hedges
            140,  # HedgeBank
            56,   # Orchard
            57,   # OrchardBorder
            216,  # WoodyEnergyCrop
            41,   # Copse
            503,  # OOrchard
            510,  # FarmForest
            511,  # OFarmForest
            516,  # FarmYoungForest
            517,  # OFarmYoungForest
        ]

        # Create mask of high features
        high_mask = np.zeros_like(self.map, dtype=bool)
        for poly_idx, row in self.polyref.iterrows():
            poly_type = row.get('PolyType', -1)
            if poly_type in high_feature_types:
                poly_num = int(row['PolyRefNum'])
                high_mask[self.map == poly_num] = True

        calculated_count = 0
        for idx, row in self.polyref.iterrows():
            poly_type = row.get('PolyType', -1)

            if poly_type in tole_types_to_calc:
                # Get centroid
                cx = int(row.get('CentroidX', -1))
                cy = int(row.get('CentroidY', -1))

                if cx == -1 or cy == -1:
                    self.polyref.at[idx, 'Openness'] = 0
                    continue

                # Calculate openness from centroid
                openness = self._calculate_field_openness_centroid(cx, cy, high_mask)
                self.polyref.at[idx, 'Openness'] = openness
                calculated_count += 1
            else:
                # Other types get 0 openness
                self.polyref.at[idx, 'Openness'] = 0

        if verbose:
            print(f"  Calculated openness for {calculated_count} polygons")

        return self.polyref

    def _calculate_field_openness_centroid(self, cx, cy, high_mask):
        """
        Calculate openness from centroid by ray-casting in 180 degrees.
        Replicates C++ Landscape::CalculateFieldOpennessCentroid() (line 469).

        Returns:
            int: Minimum distance to high feature
        """
        min_distance = self.max_extent

        # Test 90 rays (180 degrees, every 2 degrees)
        # C++ uses 90 iterations from NW to SE
        for deg in range(90):
            # Calculate direction vector
            angle = -90 + deg * 2  # -90 to +90 degrees
            rad = np.deg2rad(angle)
            dx = np.cos(rad)
            dy = np.sin(rad)

            # Cast ray in positive direction
            dist1 = self._line_high_test(cx, cy, dx, dy, high_mask)

            # Cast ray in opposite direction
            dist2 = self._line_high_test(cx, cy, -dx, -dy, high_mask)

            # Use minimum of the two
            dist = min(dist1, dist2)
            if dist < min_distance:
                min_distance = dist

        return min_distance

    def _line_high_test(self, cx, cy, dx, dy, high_mask, max_dist=2000):
        """
        Cast a ray and return distance to first high feature.
        """
        x, y = float(cx), float(cy)
        distance = 0

        while distance < max_dist:
            x += dx
            y += dy
            ix, iy = int(round(x)), int(round(y))

            # Check bounds
            if ix < 0 or ix >= self.width or iy < 0 or iy >= self.height:
                return distance

            # Check if hit high feature
            if high_mask[iy, ix]:
                return distance

            distance += 1

        return max_dist

    def polys_renumber(self, verbose=True):
        """
        Renumber polygons sequentially.
        Replicates C++ Landscape::PolysRenumber() (line 3988).

        Removes unused polygon numbers and renumbers sequentially.
        Updates both the map array and polyref DataFrame.

        Returns:
            tuple: (updated map array, updated polyref DataFrame)
        """
        if verbose:
            print("Renumbering polygons sequentially...")

        # Get unique polygon IDs from map
        unique_polys = np.unique(self.map)
        unique_polys = unique_polys[unique_polys >= 0]  # Exclude negative values

        # Create old -> new mapping
        old_to_new = {}
        for new_num, old_num in enumerate(sorted(unique_polys)):
            old_to_new[old_num] = new_num

        # Update map using a lookup table (single vectorized pass, no extra full copy)
        max_old = int(unique_polys.max()) + 1
        lut = np.arange(max_old, dtype=np.int32)
        for old_num, new_num in old_to_new.items():
            lut[old_num] = new_num
        valid = (self.map >= 0) & (self.map < max_old)
        self.map[valid] = lut[self.map[valid]]

        # Update polyref
        new_polyref_rows = []
        for old_num in sorted(unique_polys):
            if old_num in self.poly_mapping:
                idx = self.poly_mapping[old_num]
                row = self.polyref.iloc[idx].copy()
                row['PolyRefNum'] = old_to_new[old_num]
                new_polyref_rows.append(row)

        self.polyref = pd.DataFrame(new_polyref_rows).reset_index(drop=True)

        # Rebuild poly mapping
        self.poly_mapping = {}
        for idx, row in self.polyref.iterrows():
            poly_num = int(row['PolyRefNum'])
            self.poly_mapping[poly_num] = idx

        if verbose:
            print(f"  Renumbered {len(unique_polys)} polygons (was max {max(unique_polys)})")

        return self.map, self.polyref

    def consolidate_polys(self, tole_types_to_consolidate=None, verbose=True):
        """
        Consolidate polygons with no special behavior.
        Replicates C++ Landscape::ConsolidatePolys() (line 2536).

        Replaces all instances of specified TOLE types with the first
        encountered instance, reducing polygon count.

        Args:
            tole_types_to_consolidate: List of TOLE integer codes to consolidate
                                      (default: 16 types from C++ line 2544)

        Returns:
            tuple: (updated map array, updated polyref DataFrame)
        """
        if verbose:
            print("Consolidating polygons with no special behavior...")

        # Default list from C++ (line 2544-2560) - using TOLE integer codes
        # River=96, RiversidePlants=98, RiversideTrees=97, StoneWall=15,
        # BareRock=69, BuiltUpWithParkland=16, Carpark=203, Churchyard=204,
        # Coast=100, Garden=11, HeritageSite=208, IndividualTree=213,
        # PlantNursery=214, Saltwater=80, SandDune=101, UrbanNoVeg=8
        if tole_types_to_consolidate is None:
            tole_types_to_consolidate = [
                96,   # River
                98,   # RiversidePlants
                97,   # RiversideTrees
                15,   # StoneWall
                69,   # BareRock
                16,   # BuiltUpWithParkland
                203,  # Carpark
                204,  # Churchyard
                100,  # Coast
                11,   # Garden
                208,  # HeritageSite
                213,  # IndividualTree
                214,  # PlantNursery
                80,   # Saltwater
                101,  # SandDune
                8,    # UrbanNoVeg
            ]

        tole_types_set = set(tole_types_to_consolidate)

        # Build poly_num -> poly_type lookup array for fast access
        max_poly_id = int(self.map.max()) + 1
        poly_to_type = np.full(max_poly_id, -1, dtype=np.int32)

        for poly_num, idx in self.poly_mapping.items():
            if 0 <= poly_num < max_poly_id:
                poly_type = self.polyref.iloc[idx].get('PolyType', -1)
                poly_to_type[poly_num] = int(poly_type)

        # Find first instance of each type (scan unique polygon IDs in order)
        first_instance = {}  # poly_type -> first poly_num
        for poly_num in sorted(np.unique(self.map)):
            if poly_num < 0 or poly_num >= max_poly_id:
                continue
            poly_type = poly_to_type[poly_num]
            if poly_type in tole_types_set and poly_type not in first_instance:
                first_instance[poly_type] = poly_num

        if not first_instance:
            if verbose:
                print("  No polygons to consolidate")
            return self.map, self.polyref

        # Build replacement LUT: poly_num -> replacement poly_num
        # Default: keep same value
        replacement_lut = np.arange(max_poly_id, dtype=np.int32)

        for poly_num in range(max_poly_id):
            poly_type = poly_to_type[poly_num]
            if poly_type in first_instance:
                replacement_lut[poly_num] = first_instance[poly_type]

        # Apply replacement using vectorized indexing (single pass, no Python loop)
        # Handle negative values separately
        valid_mask = (self.map >= 0) & (self.map < max_poly_id)
        old_map = self.map.copy()

        self.map[valid_mask] = replacement_lut[old_map[valid_mask]]

        # Count consolidated pixels
        consolidated_count = np.sum(self.map != old_map)

        if verbose:
            print(f"  Consolidated {consolidated_count} pixels")
            print(f"  Reduced to {len(first_instance)} unique polygons for {len(first_instance)} types")

        return self.map, self.polyref

    def remove_small_polygons(self, min_area=100, verbose=True):
        """
        Remove polygons below area threshold.
        Replicates C++ Landscape::RemoveSmallPolygons().

        Small polygons are nibbled away and merged into adjacent polygons.

        Args:
            min_area: Minimum area in pixels (default 100)

        Returns:
            tuple: (updated map array, updated polyref DataFrame, number removed)
        """
        if verbose:
            print(f"Removing polygons smaller than {min_area} pixels...")

        # Count areas
        unique, counts = np.unique(self.map[self.map >= 0], return_counts=True)
        area_dict = dict(zip(unique, counts))

        # Field polygons (FarmRef >= 0) are registered agricultural parcels and
        # must never be removed regardless of size — dropping one orphans its farm
        # ("Farm with no fields" in ALMaSS). Mirrors the Stage 2 rule that never
        # nibbles field regions. Build the set of field polygon IDs from polyref.
        field_poly_ids = set()
        if 'FarmRef' in self.polyref.columns and 'PolyRefNum' in self.polyref.columns:
            fp = self.polyref[self.polyref['FarmRef'].astype(int) >= 0]
            field_poly_ids = set(int(v) for v in fp['PolyRefNum'].tolist())

        # Find small polygons (excluding field polygons)
        small_polys_list = [poly for poly, area in area_dict.items()
                            if area < min_area and int(poly) not in field_poly_ids]

        if not small_polys_list:
            if verbose:
                print("  No small polygons found")
            return self.map, self.polyref, 0

        if verbose:
            print(f"  Found {len(small_polys_list)} small polygons to remove")

        # Create mask of all small polygon pixels
        small_mask = np.isin(self.map, small_polys_list)
        pixels_to_fill = np.sum(small_mask)

        if pixels_to_fill == 0:
            return self.map, self.polyref, 0

        if verbose:
            print(f"  Nibbling {pixels_to_fill} pixels...")

        # Use iterative morphological dilation - expand valid polygons into small areas
        # Much faster than per-pixel operations
        max_iterations = 50
        filled_total = 0

        # Create a "small poly marker" value that we'll use temporarily
        MARKER = -9998

        # Mark all small polygon pixels with the marker
        work_map = self.map.copy()
        work_map[small_mask] = MARKER

        for iteration in range(max_iterations):
            # Find pixels that still need filling
            to_fill_mask = (work_map == MARKER)
            remaining = np.sum(to_fill_mask)

            if remaining == 0:
                break

            # Dilate valid values into the marker areas
            # Use scipy.ndimage.grey_dilation with a 3x3 footprint
            # But we need to only dilate valid (non-marker, non-negative) values

            # Create a version where marker pixels are set to minimum
            dilate_source = np.where(work_map == MARKER, -9999, work_map)

            # Use maximum filter (grey dilation) - this expands larger values
            # We want to expand any valid polygon, so we use the original values
            dilated = ndimage.maximum_filter(dilate_source, size=3, mode='constant', cval=-9999)

            # Only update pixels that:
            # 1. Currently have the marker
            # 2. Have a valid neighbor (dilated value >= 0)
            update_mask = to_fill_mask & (dilated >= 0)
            filled_this_iter = np.sum(update_mask)

            if filled_this_iter == 0:
                # Try minimum filter as fallback (in case all neighbors are larger polygon IDs)
                dilated_min = ndimage.minimum_filter(
                    np.where(work_map == MARKER, 999999999, work_map),
                    size=3, mode='constant', cval=999999999
                )
                update_mask_min = to_fill_mask & (dilated_min >= 0) & (dilated_min < 999999999)
                if np.sum(update_mask_min) > 0:
                    work_map[update_mask_min] = dilated_min[update_mask_min]
                    filled_this_iter = np.sum(update_mask_min)
                else:
                    break

            if filled_this_iter > 0 and np.sum(update_mask) > 0:
                work_map[update_mask] = dilated[update_mask]

            filled_total += filled_this_iter

        # Copy result back
        self.map = work_map

        # Fill any pixels the dilation could not reach with the nearest valid polygon. This must run
        # whether or not we are verbose: left-over MARKER pixels would be polygons with no polyref row.
        remaining = np.sum(self.map == MARKER)
        if verbose:
            print(f"  Filled {filled_total} pixels in {iteration + 1} iterations")
        if remaining > 0:
            if verbose:
                print(f"  Filling {remaining} remaining pixels with nearest neighbor...")
            valid_mask = (self.map >= 0) & (self.map != MARKER)
            if valid_mask.any():
                from scipy.ndimage import distance_transform_edt
                dist, indices = distance_transform_edt(~valid_mask, return_indices=True)
                marker_pixels = (self.map == MARKER)
                self.map[marker_pixels] = self.map[indices[0][marker_pixels], indices[1][marker_pixels]]
                if verbose:
                    print(f"  Done")

        return self.map, self.polyref, len(small_polys_list)

    def remove_missing_values(self, missing_value=-1, verbose=True):
        """
        Nibble away missing polygon values.
        Replicates C++ Landscape::RemoveMissingValues() (line 1820).

        Missing values are replaced by expanding adjacent valid polygons.

        Args:
            missing_value: Value representing missing data (default -1)

        Returns:
            tuple: (updated map array, updated polyref DataFrame)
        """
        if verbose:
            print("Removing missing polygon values...")

        missing_count = np.sum(self.map == missing_value)
        if missing_count == 0:
            if verbose:
                print("  No missing values found")
            return self.map, self.polyref

        # Iteratively dilate valid polygons into missing areas
        max_iterations = 100
        for iteration in range(max_iterations):
            mask = (self.map == missing_value)
            if not mask.any():
                break

            # For each missing pixel, find nearest valid neighbor
            kernel = np.array([[1, 1, 1], [1, 0, 1], [1, 1, 1]])

            # Get neighboring values
            for y in range(self.height):
                for x in range(self.width):
                    if self.map[y, x] == missing_value:
                        # Check 8 neighbors
                        neighbors = []
                        for dy in [-1, 0, 1]:
                            for dx in [-1, 0, 1]:
                                if dy == 0 and dx == 0:
                                    continue
                                ny, nx = y + dy, x + dx
                                if 0 <= ny < self.height and 0 <= nx < self.width:
                                    val = self.map[ny, nx]
                                    if val != missing_value and val >= 0:
                                        neighbors.append(val)

                        # Replace with most common neighbor
                        if neighbors:
                            unique, counts = np.unique(neighbors, return_counts=True)
                            most_common = unique[np.argmax(counts)]
                            self.map[y, x] = most_common

        final_missing = np.sum(self.map == missing_value)
        if verbose:
            print(f"  Removed {missing_count - final_missing} missing values")
            if final_missing > 0:
                print(f"  Warning: {final_missing} missing values remain")

        return self.map, self.polyref

    def count_map_squares(self, verbose=True):
        """
        Count actual squares each polygon occupies.
        Replicates C++ Landscape::CountMapSquares() (line 1882).

        Updates the Area column in polyref based on actual map coverage.

        Returns:
            DataFrame: Updated polyref with corrected Area
        """
        if verbose:
            print("Counting map squares for each polygon...")

        # Count pixels for each polygon (single numpy call)
        unique, counts = np.unique(self.map[self.map >= 0], return_counts=True)
        area_dict = dict(zip(unique, counts))

        # Vectorized update: create area array and map polygon numbers to areas
        poly_nums = self.polyref['PolyRefNum'].values.astype(int)
        new_areas = np.array([area_dict.get(pn, 0) for pn in poly_nums])

        # Count updates
        old_areas = self.polyref['Area'].values
        updated_count = np.sum(old_areas != new_areas)

        # Update in place
        self.polyref['Area'] = new_areas

        if verbose:
            print(f"  Updated area for {updated_count} polygons")

        return self.polyref

    def update_bounding_boxes(self, verbose=True):
        """
        Update Min/Max X/Y bounding boxes for all polygons.
        Required after any map manipulation.

        Optimized: Single pass through map instead of per-polygon masks.

        Returns:
            DataFrame: Updated polyref with MinX, MinY, MaxX, MaxY
        """
        if verbose:
            print("Updating polygon bounding boxes...")

        # Initialize bounding box arrays with extreme values
        max_poly_id = int(self.map.max()) + 1
        min_x = np.full(max_poly_id, self.width, dtype=np.int32)
        max_x = np.full(max_poly_id, -1, dtype=np.int32)
        min_y = np.full(max_poly_id, self.height, dtype=np.int32)
        max_y = np.full(max_poly_id, -1, dtype=np.int32)

        # Single pass: for each pixel, update the bounding box of its polygon
        # Use numpy operations for speed
        valid_mask = self.map >= 0
        valid_map = self.map[valid_mask]
        y_coords, x_coords = np.where(valid_mask)

        # Use np.minimum.at and np.maximum.at for efficient scatter updates
        np.minimum.at(min_x, valid_map, x_coords)
        np.maximum.at(max_x, valid_map, x_coords)
        np.minimum.at(min_y, valid_map, y_coords)
        np.maximum.at(max_y, valid_map, y_coords)

        # Update polyref
        updated_count = 0
        for idx, row in self.polyref.iterrows():
            poly_num = int(row['PolyRefNum'])
            if 0 <= poly_num < max_poly_id and max_x[poly_num] >= 0:
                self.polyref.at[idx, 'MinX'] = int(min_x[poly_num])
                self.polyref.at[idx, 'MinY'] = int(min_y[poly_num])
                self.polyref.at[idx, 'MaxX'] = int(max_x[poly_num])
                self.polyref.at[idx, 'MaxY'] = int(max_y[poly_num])
                updated_count += 1

        if verbose:
            print(f"  Updated bounding boxes for {updated_count} polygons")

        return self.polyref


def perform_full_manipulation(lsb_array, polyref_df, landscape_width, landscape_height,
                               do_renumber=False, do_consolidate=False,
                               do_remove_small=False, min_area=100,
                               do_calc_centroids=True, do_calc_openness=True,
                               verbose=True, skip_openness=False):
    """
    Perform full manipulation sequence matching C++ Landscape constructor.

    This replicates the manipulation flow from C++ Landscape::Landscape() (lines 1855-2098).

    Correct order of operations:
    1. Remove small polygons (modifies map, removes polygon IDs)
    2. Consolidate polygons (modifies map, merges polygon IDs)
    3. Renumber polygons (after all map modifications, ensures sequential IDs)
    4. Update bounding boxes (needs correct polygon IDs)
    5. Calculate centroids (needs bounding boxes)
    6. Calculate openness (needs centroids)
    7. Count map squares / force area (final consistency)

    Args:
        lsb_array: 2D numpy array of landscape map
        polyref_df: DataFrame with polygon reference data
        landscape_width: Map width
        landscape_height: Map height
        do_renumber: Renumber polygons if needed
        do_consolidate: Consolidate polygons with no behavior
        do_remove_small: Remove small polygons
        min_area: Minimum area for small polygon removal
        do_calc_centroids: Calculate centroids (auto if missing or after manipulations)
        do_calc_openness: Calculate openness (auto if missing or after manipulations)
        verbose: Print progress

    Returns:
        tuple: (manipulated map array, manipulated polyref DataFrame, manipulation flags dict)
    """
    manipulator = LandscapeManipulator(lsb_array, polyref_df, landscape_width, landscape_height)

    # Track what was done (for dump decision)
    flags = {
        'did_renumber': False,
        'did_calc_centroids': False,
        'did_consolidate': False,
        'did_calc_openness': False,
        'did_calc_other': False,
        'need_centroid_calculation': False,
        'need_openness_calculation': False,
    }

    # Check if centroids/openness are missing
    if 'CentroidX' in polyref_df.columns:
        if (polyref_df['CentroidX'] == -1).any():
            flags['need_centroid_calculation'] = True
    else:
        flags['need_centroid_calculation'] = True

    if 'Openness' in polyref_df.columns:
        if (polyref_df['Openness'] == -1).any() or (polyref_df['Openness'] == 0).all():
            flags['need_openness_calculation'] = True
    else:
        flags['need_openness_calculation'] = True

    # ===== Phase 1: Map modifications (before renumbering) =====
    # These operations modify the map and may remove/merge polygon IDs

    if do_remove_small:
        manipulator.remove_small_polygons(min_area=min_area, verbose=verbose)
        flags['did_calc_other'] = True

    if do_consolidate:
        manipulator.consolidate_polys(verbose=verbose)
        flags['did_consolidate'] = True

    # ===== Phase 2: Renumber (after all map modifications) =====
    # This ensures polygon IDs are sequential after removals/merges

    if do_renumber or flags['did_calc_other'] or flags['did_consolidate']:
        manipulator.polys_renumber(verbose=verbose)
        flags['did_renumber'] = True

    # ===== Phase 3: Calculate derived values (after renumbering) =====
    # These need the final polygon IDs to be correct

    # Update bounding boxes (needed for centroid calculation)
    if flags['did_consolidate'] or flags['did_calc_other'] or flags['need_centroid_calculation'] or do_calc_centroids:
        manipulator.update_bounding_boxes(verbose=verbose)
        manipulator.calculate_centroids(verbose=verbose)
        flags['did_calc_centroids'] = True

    # Calculate openness (needs centroids)
    # skip_openness: the caller computes openness itself (Part 3 uses the ALMaSS method,
    # openness.py), so the generator's own estimate is not needed.
    if not skip_openness and (flags['did_consolidate'] or flags['did_calc_other'] or
        flags['need_centroid_calculation'] or flags['did_calc_centroids'] or do_calc_openness):
        manipulator.calculate_openness(verbose=verbose)
        flags['did_calc_openness'] = True

    # ===== Phase 4: Final consistency =====
    # Count actual areas from the map
    manipulator.count_map_squares(verbose=verbose)

    return manipulator.map, manipulator.polyref, flags
