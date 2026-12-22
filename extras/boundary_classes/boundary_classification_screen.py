"""Reproducible four-form screen for field boundaries, generalised to any landscape.

Copied from VegGrowth/tests/boundary_classification_screen.py (DK_ID300 trial,
Sep 2026) for the regenerative-farming Paper 1 work (plan section 3.7). The
numbers (shade cuts 0.15/0.35, upper-decile wet cut, sensitivity settings) are
unchanged. What changed:
  * the landscape id and every input path are arguments (no DK_ID300 names);
  * the raster may be a plain .lsb or a gzip .lsb.gz;
  * the visible-year map is optional (only the hidden year chooses classes;
    without a visible map the persistence diagnostics and the two visible
    columns are left out);
  * CSV rows end in LF, as in the archived trial files (csv default was CRLF);
  * per-polygon rows are built from one stable sort instead of a mask per
    polygon (same pixels in the same order, so identical numbers, faster).

Usage:
  python boundary_classification_screen.py --landscape DK_ID300 \
      --lsb DK_ID300.lsb.gz --polyref DK_ID300_polyref.txt \
      --hidden hidden_mean_theta.f32 [--visible mean_surface_theta.f32] \
      [--zero-route zero_route_mean.f32] --out OUTPUT_DIR

Writes OUTPUT_DIR/boundary_classification_candidates_<LS>.csv and
OUTPUT_DIR/boundary_screen_summary_<LS>.json.
"""

import argparse
import csv
import gzip
import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

import numpy as np

from boundary_shade_split_audit import (REACH_BY_GIS_CODE, components,
                                        polygon_table, sha256,
                                        shade_at_boundaries)


CLASS_NAMES = ("open_short", "sheltered_tall_herb",
               "woodland_edge_shade_herb", "persistent_wet_candidate")
SHADE_MODERATE = 0.15
SHADE_DEEP = 0.35
WET_QUANTILE = 0.90


def read_mean(path, cells):
    values = np.fromfile(path, dtype="<f4")
    if len(values) != cells or not np.all(np.isfinite(values)):
        raise ValueError(f"Bad 10 m surface-water map: {path}")
    return values


def read_raster(path):
    """Return (width, height, int32 raster, sha256 of the uncompressed .lsb or None)."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as stream:
            data = stream.read()
        digest = hashlib.sha256(data).hexdigest()
        _, width, height = struct.unpack("<12sii", data[:20])
        raster = np.frombuffer(data, dtype="<i4", offset=20,
                               count=width * height).reshape(height, width)
    else:
        with path.open("rb") as stream:
            _, width, height = struct.unpack("<12sii", stream.read(20))
        raster = np.memmap(path, dtype="<i4", mode="r", offset=20,
                           shape=(height, width))
        digest = None
    return width, height, raster, digest


def screen(landscape, lsb_path, polyref_path, hidden_path, output_dir,
           visible_path=None, zero_route_path=None):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    codes, areas, soil = polygon_table(Path(polyref_path))
    width, height, raster, raster_digest = read_raster(lsb_path)
    size = max(max(codes) + 1, int(raster.max()) + 1)
    boundary_lut = np.zeros(size, dtype=bool)
    reach_lut = np.zeros(size, dtype=np.float32)
    for p, code in codes.items():
        boundary_lut[p] = code == 160
        reach_lut[p] = REACH_BY_GIS_CODE.get(code, 0)
    poly, x, y, shade, active_tiles = shade_at_boundaries(
        raster, boundary_lut, reach_lut)
    if len(poly) != sum(areas.values()):
        raise ValueError("Boundary pixel count differs from polyref areas")
    counts = np.bincount(poly, minlength=size)
    if any(counts[p] != area for p, area in areas.items()):
        raise ValueError("Boundary pixel areas differ from polyref")
    cell_width = width // 10
    cells = (width // 10) * (height // 10)
    cell = (y.astype(np.int32) // 10) * cell_width + x.astype(np.int32) // 10
    hidden = read_mean(hidden_path, cells)[cell]
    visible = read_mean(visible_path, cells)[cell] if visible_path else None
    zero_route = read_mean(zero_route_path, cells)[cell] if zero_route_path else None
    wet_cut = float(np.quantile(hidden, WET_QUANTILE))
    hidden_wet = hidden >= wet_cut
    if visible is not None:
        visible_cut = float(np.quantile(visible, WET_QUANTILE))
        visible_wet = visible >= visible_cut

    # The shaded-wet overlap remains a shaded form with a recorded wetness flag.
    label = np.zeros(len(poly), dtype=np.uint8)
    label[shade >= SHADE_MODERATE] = 1
    label[shade >= SHADE_DEEP] = 2
    label[hidden_wet & (shade < SHADE_DEEP)] = 3
    if int(np.bincount(label, minlength=4).sum()) != len(poly):
        raise AssertionError("Class allocation did not conserve boundary area")

    # Stable sort keeps each polygon's pixels in their original order.
    order = np.argsort(poly, kind="stable")
    sorted_poly = poly[order]
    starts = np.searchsorted(sorted_poly, np.arange(size), side="left")
    stops = np.searchsorted(sorted_poly, np.arange(size), side="right")
    rows = []
    for p in sorted(areas):
        idx = order[starts[p]:stops[p]]
        n = len(idx)
        class_area = np.bincount(label[idx], minlength=4)
        winning = int(np.argmax(class_area))
        row = {
            "polygon_id": p, "area_m2": n, "soil_code": soil[p],
            "dominant_candidate_class": CLASS_NAMES[winning],
            "dominant_class_fraction": round(float(class_area[winning] / n), 6),
            "open_m2": int(class_area[0]), "sheltered_m2": int(class_area[1]),
            "shade_m2": int(class_area[2]), "wet_candidate_m2": int(class_area[3]),
            "hidden_mean_theta": round(float(hidden[idx].mean()), 6),
        }
        if visible is not None:
            row["visible_mean_theta"] = round(float(visible[idx].mean()), 6)
        row["hidden_upper_decile_fraction"] = round(float(hidden_wet[idx].mean()), 6)
        if visible is not None:
            row["visible_upper_decile_fraction"] = round(float(visible_wet[idx].mean()), 6)
        row["mean_shade_proxy"] = round(float(shade[idx].mean()), 6)
        rows.append(row)
    candidates = output_dir / f"boundary_classification_candidates_{landscape}.csv"
    with candidates.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    split_sensitivity = {}
    sizes = components(poly, x, y, label, width)
    for minimum in (50, 100, 200):
        qualifying = [sum(area >= minimum for area in pieces)
                      for pieces in sizes.values()]
        split_sensitivity[str(minimum)] = {
            "candidate_parent_polygons": sum(n >= 2 for n in qualifying),
            "additional_polygons_if_qualifying_pieces_split": sum(
                n - 1 for n in qualifying if n >= 2),
        }
    class_counts = np.bincount(label, minlength=4)
    wet_sensitivity = {}
    for quantile in (0.80, 0.90, 0.95):
        selected = hidden >= np.quantile(hidden, quantile)
        entry = {
            "candidate_area_m2": int(selected.sum()),
            "open_or_moderate_shade_area_m2": int((selected & (shade < SHADE_DEEP)).sum()),
        }
        if visible is not None:
            following = visible >= np.quantile(visible, quantile)
            entry["following_year_same_rank_fraction"] = float(np.mean(following[selected]))
        wet_sensitivity[str(quantile)] = entry
    input_sha = {
        "polygon_raster_file": sha256(Path(lsb_path)),
        "polygon_table": sha256(Path(polyref_path)),
        "hidden_mean_map": sha256(Path(hidden_path)),
    }
    if raster_digest is not None:
        input_sha["polygon_raster_decompressed"] = raster_digest
    if visible_path:
        input_sha["visible_mean_map"] = sha256(Path(visible_path))
    summary = {
        "landscape": landscape,
        "status": "diagnostic candidate screen (pixel labels and majority class)",
        "boundary_polygons": len(areas), "boundary_area_m2": len(poly),
        "active_100m_tiles": active_tiles,
        "raster_width_m": width, "raster_height_m": height,
        "polygon_raster": str(lsb_path), "polygon_table": str(polyref_path),
        "hidden_mean_f32": str(hidden_path),
        "visible_mean_f32": str(visible_path) if visible_path else None,
        "input_sha256": input_sha,
        "shade_proxy": "max over woody source pixels of 0.5 * max(0, 1 - Euclidean_distance/reach), "
                       "1 m ALMaSS polygon raster + polyref element codes (VegetationModifiers.cpp formula)",
        "source_reach_m_by_gis_code": REACH_BY_GIS_CODE,
        "wet_quantile": WET_QUANTILE,
        "hidden_upper_decile_cut_theta": wet_cut,
        "shade_cuts": [SHADE_MODERATE, SHADE_DEEP],
        "class_area_m2": dict(zip(CLASS_NAMES, map(int, class_counts))),
        "class_polygon_dominance": dict(Counter(r["dominant_candidate_class"] for r in rows)),
        "wet_upper_decile_area_m2": int(hidden_wet.sum()),
        "shaded_wet_upper_decile_area_m2": int((hidden_wet & (shade >= SHADE_DEEP)).sum()),
        "wet_rank_sensitivity": wet_sensitivity,
        "split_sensitivity": split_sensitivity,
        "caveat": "Upper-decile water and shade cuts are uncalibrated; a wet rank is not proof of waterlogging or wet-adapted vegetation.",
    }
    if visible is not None:
        summary["visible_upper_decile_cut_theta"] = visible_cut
        summary["hidden_visible_cell_theta_correlation"] = float(np.corrcoef(hidden, visible)[0, 1])
        summary["wet_upper_decile_overlap_fraction"] = float(np.mean(visible_wet[hidden_wet]))
    if zero_route is not None and visible is not None:
        gain = visible - zero_route
        summary["routing_gain_visible_year"] = {
            "zero_route_map_sha256": sha256(Path(zero_route_path)),
            "boundary_mean_theta_gain": float(gain.mean()),
            "hidden_wet_decile_mean_theta_gain": float(gain[hidden_wet].mean()),
            "other_boundary_mean_theta_gain": float(gain[~hidden_wet].mean()),
            "hidden_wet_decile_fraction_gain_above_0_005": float(
                np.mean(gain[hidden_wet] > 0.005)),
        }
    (output_dir / f"boundary_screen_summary_{landscape}.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return candidates, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--landscape", required=True)
    parser.add_argument("--lsb", required=True)
    parser.add_argument("--polyref", required=True)
    parser.add_argument("--hidden", required=True)
    parser.add_argument("--visible")
    parser.add_argument("--zero-route")
    parser.add_argument("--out", required=True)
    a = parser.parse_args()
    _, summary = screen(a.landscape, a.lsb, a.polyref, a.hidden, a.out,
                        a.visible, a.zero_route)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
