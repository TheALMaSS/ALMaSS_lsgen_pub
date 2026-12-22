"""Audit static shade variation and candidate boundary splits in DK_ID300.

The shade formula and 1 m source geometry match VegetationModifiers.cpp. Diagnostic
shade bands are not vegetation classes. A candidate split is counted only where
one parent has at least two connected same-band components above the requested
minimum area; no raster or polygon is altered.

Usage: python boundary_shade_split_audit.py DATA_DIR OUTPUT_JSON
"""

import argparse
import csv
import hashlib
import json
import math
import struct
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


REACH_BY_GIS_CODE = {
    130: 6.0, 70: 5.0, 55: 10.0, 516: 10.0, 517: 10.0,
    97: 24.0, 213: 24.0, 40: 30.0, 50: 30.0, 60: 30.0,
    41: 30.0, 510: 30.0, 511: 30.0,
}
MIN_AREAS_M2 = (25, 50, 100, 200, 500)
DIAGNOSTIC_BANDS = {
    "2_band": (0.10,),
    "3_band": (0.05, 0.20),
    "4_band": (0.025, 0.10, 0.25),
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def polygon_table(path):
    codes, areas, soil = {}, {}, {}
    with path.open(encoding="latin1") as stream:
        for line in stream:
            parts = line.split()
            if len(parts) < 6:
                continue
            try:
                code, poly, area, _, _, soil_type = map(int, parts[:6])
            except ValueError:
                continue
            codes[poly] = code
            if code == 160:
                areas[poly] = area
                soil[poly] = soil_type
    return codes, areas, soil


def shade_at_boundaries(raster, boundary_lut, reach_lut):
    height, width = raster.shape
    all_poly, all_x, all_y, all_sigma = [], [], [], []
    active_tiles = 0
    for ty in range(0, height, 100):
        for tx in range(0, width, 100):
            central = raster[ty:min(ty + 100, height), tx:min(tx + 100, width)]
            by, bx = np.nonzero(boundary_lut[central])
            if not len(bx):
                continue
            active_tiles += 1
            x0, y0 = max(tx - 30, 0), max(ty - 30, 0)
            x1, y1 = min(tx + 130, width), min(ty + 130, height)
            nearby = raster[y0:y1, x0:x1]
            nearby_reaches = reach_lut[nearby]
            receptor_x, receptor_y = bx + tx, by + ty
            sigma = np.zeros(len(bx), dtype=np.float32)
            for reach in (5.0, 6.0, 10.0, 24.0, 30.0):
                sy, sx = np.nonzero(nearby_reaches == reach)
                if not len(sx):
                    continue
                sx, sy = sx + x0, sy + y0
                # Bound temporary arrays while retaining exact Euclidean nearest-pixel distance.
                for start in range(0, len(bx), 32):
                    stop = min(start + 32, len(bx))
                    dx = receptor_x[start:stop, None] - sx[None, :]
                    dy = receptor_y[start:stop, None] - sy[None, :]
                    nearest = np.sqrt((dx * dx + dy * dy).min(axis=1))
                    contribution = 0.5 * np.maximum(0.0, 1.0 - nearest / reach)
                    sigma[start:stop] = np.maximum(sigma[start:stop], contribution)
            all_poly.append(np.asarray(central[by, bx], dtype=np.int32))
            all_x.append(receptor_x.astype(np.int16))
            all_y.append(receptor_y.astype(np.int16))
            all_sigma.append(sigma)
    return (np.concatenate(all_poly), np.concatenate(all_x),
            np.concatenate(all_y), np.concatenate(all_sigma), active_tiles)


def components(poly, x, y, band, width):
    """Eight-connected components within each original polygon and diagnostic band."""
    n = len(poly)
    parent = np.arange(n, dtype=np.int32)
    rank = np.zeros(n, dtype=np.uint8)
    key_to_index = {int(y[i]) * width + int(x[i]): i for i in range(n)}

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = int(parent[i])
        return i

    def join(a, b):
        a, b = root(a), root(b)
        if a == b:
            return
        if rank[a] < rank[b]:
            a, b = b, a
        parent[b] = a
        if rank[a] == rank[b]:
            rank[a] += 1

    # Each edge is visited once; all cells are 1 m². Diagonals count as connected.
    for i in range(n):
        xx, yy = int(x[i]), int(y[i])
        for dx, dy in ((1, 0), (0, 1), (1, 1), (-1, 1)):
            if xx + dx < 0 or xx + dx >= width:
                continue
            j = key_to_index.get((yy + dy) * width + xx + dx)
            if j is not None and poly[i] == poly[j] and band[i] == band[j]:
                join(i, j)
    groups = Counter(root(i) for i in range(n))
    sizes = defaultdict(list)
    for r, count in groups.items():
        sizes[int(poly[r])].append(count)
    return sizes


def audit(data_dir):
    raster_path = data_dir / "DK_ID300.lsb"
    table_path = data_dir / "DK_ID300_polyref.txt"
    codes, areas, soil = polygon_table(table_path)
    with raster_path.open("rb") as stream:
        _, width, height = struct.unpack("<12sii", stream.read(20))
    raster = np.memmap(raster_path, dtype="<i4", mode="r", offset=20,
                       shape=(height, width))
    size = max(codes) + 1
    boundary_lut = np.zeros(size, dtype=bool)
    reach_lut = np.zeros(size, dtype=np.float32)
    for p, code in codes.items():
        boundary_lut[p] = code == 160
        reach_lut[p] = REACH_BY_GIS_CODE.get(code, 0)
    poly, x, y, sigma, active_tiles = shade_at_boundaries(
        raster, boundary_lut, reach_lut)
    pixel_counts = Counter(map(int, poly))
    if len(pixel_counts) != len(areas) or any(pixel_counts[p] != a for p, a in areas.items()):
        raise ValueError("boundary areas do not match the polygon table")

    # Recheck the independently verified hedge-adjacent field pixels using the
    # same local source-distance evaluation before reporting landscape figures.
    reference_path = Path(__file__).resolve().parents[2] / "docs/supplementary_shade/landscape_reference.csv"
    reference_checks = 0
    reference_max_error = 0.0
    with reference_path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["setting"] != "default":
                continue
            rx, ry = int(row["global_x_m"]), int(row["global_y_m"])
            x0, y0 = max(rx - 30, 0), max(ry - 30, 0)
            nearby = raster[y0:min(ry + 31, height), x0:min(rx + 31, width)]
            reaches = reach_lut[nearby]
            local_sigma = 0.0
            for reach in (5.0, 6.0, 10.0, 24.0, 30.0):
                sy, sx = np.nonzero(reaches == reach)
                if len(sx):
                    distance = np.sqrt(((sx + x0 - rx) ** 2 + (sy + y0 - ry) ** 2).min())
                    local_sigma = max(local_sigma, 0.5 * max(0.0, 1.0 - distance / reach))
            error = abs(local_sigma - float(row["shade_proxy_sigma"]))
            reference_max_error = max(reference_max_error, error)
            reference_checks += 1
    if reference_checks != 12 or reference_max_error > 1e-9:
        raise ValueError(f"shade reference check failed: {reference_checks} points, error {reference_max_error}")

    area_only = {}
    for threshold in MIN_AREAS_M2:
        # The first is a hypothetical maximum piece area, independent of climate.
        # The second is the maximum number of pieces with every piece >= threshold.
        area_only[str(threshold)] = {
            "extra_if_area_capped_at_m2": sum(math.ceil(a / threshold) - 1 for a in areas.values()),
            "extra_upper_bound_if_every_piece_at_least_m2": sum(
                max(0, a // threshold - 1) for a in areas.values()),
            "parents_large_enough_for_two_minimum_pieces": sum(
                a >= 2 * threshold for a in areas.values()),
        }

    band_results = {}
    for name, cuts in DIAGNOSTIC_BANDS.items():
        band = np.searchsorted(cuts, sigma, side="right").astype(np.uint8)
        component_sizes = components(poly, x, y, band, width)
        mixed = defaultdict(set)
        for p, b in zip(poly, band):
            mixed[int(p)].add(int(b))
        split_results = {}
        for minimum in MIN_AREAS_M2:
            count_by_parent = {
                p: sum(n >= minimum for n in sizes)
                for p, sizes in component_sizes.items()
            }
            candidate = [p for p, count in count_by_parent.items() if count >= 2]
            split_results[str(minimum)] = {
                "candidate_parents": len(candidate),
                "extra_polygons_if_each_qualifying_reach_becomes_a_child": sum(
                    count_by_parent[p] - 1 for p in candidate),
                "candidate_parent_area_m2": sum(areas[p] for p in candidate),
            }
        band_results[name] = {
            "sigma_cuts": list(cuts),
            "boundary_area_by_band_m2": np.bincount(band, minlength=len(cuts) + 1).tolist(),
            "parents_with_more_than_one_band": sum(len(v) > 1 for v in mixed.values()),
            "minimum_connected_piece_area_scenarios": split_results,
        }
    return {
        "landscape": "DK_ID300",
        "raster_sha256": sha256(raster_path),
        "polygon_table_sha256": sha256(table_path),
        "boundary_count": len(areas),
        "boundary_area_m2": len(poly),
        "active_100m_tiles": active_tiles,
        "independent_reference_point_checks": reference_checks,
        "maximum_reference_shade_error": reference_max_error,
        "shade_formula": "max over woody source pixels of 0.5 * max(0, 1 - Euclidean_distance/reach)",
        "source_reach_m_by_gis_code": REACH_BY_GIS_CODE,
        "shade_sigma_quantiles_25_50_75_90_99": [round(float(np.quantile(sigma, q)), 4)
                                               for q in (.25, .5, .75, .9, .99)],
        "soil_type_area_m2": dict(sorted(Counter({str(st): sum(areas[p] for p, t in soil.items()
                                                             if t == st) for st in set(soil.values())}).items())),
        "area_only_reference": area_only,
        "diagnostic_band_scenarios": band_results,
        "caveat": "Bands are arbitrary shade diagnostics, not vegetation subtypes. Counts are candidate topology changes, not implemented splits. Small components require an explicit merge rule.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("output_json", type=Path)
    args = parser.parse_args()
    result = audit(args.data_dir)
    args.output_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
