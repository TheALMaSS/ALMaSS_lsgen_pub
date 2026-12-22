"""Four-type boundary class file for one landscape.

Runs the screen (boundary_classification_screen.py), the whole-polygon class
map (boundary_initial_class_map.py, trial rule: wet if >= 30 % wet candidate
and < 50 % shaded), then validates the class file against the polyref the way
the ALMaSS loader (Landscape.cpp, BOUNDARY_VEGETATION_CLASS_FILE) will read it.

Usage:
  python run_boundary_classes.py --landscape ID --lsb ID.lsb.gz \
      --polyref ID_polyref.txt --hidden hidden_mean_theta.f32 --out DIR \
      [--visible F32] [--zero-route F32]

Outputs in DIR:
  boundary_initial_classes_<ID>.csv            the class file for ALMaSS
  boundary_initial_classes_<ID>_summary.json   counts, areas, thresholds, hashes, validation
  boundary_classification_candidates_<ID>.csv  pixel-label table (intermediate)
  boundary_screen_summary_<ID>.json, class_map_summary_<ID>.json (intermediate)
"""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from boundary_classification_screen import (CLASS_NAMES, SHADE_DEEP,
                                            SHADE_MODERATE, WET_QUANTILE,
                                            screen)
from boundary_initial_class_map import (MAX_SHADE_FRACTION_FOR_WET,
                                        WET_FRACTION_CUT, make_map)


def polyref_boundaries(path):
    """Independent read of type-160 polygons: {PolyRefNum: Area} from the header-named columns."""
    out = {}
    with Path(path).open(encoding="latin1") as stream:
        lines = [line.rstrip("\r\n") for line in stream]
    head = next(i for i, line in enumerate(lines) if line.split()[:3] == ["PolyType", "PolyRefNum", "Area"])
    expected = int(lines[head - 1].split()[0])
    rows = [line.split() for line in lines[head + 1:] if line.strip()]
    if len(rows) != expected:
        raise ValueError(f"polyref declares {expected} polygons, has {len(rows)}")
    for parts in rows:
        if int(parts[0]) == 160:
            pid = int(parts[1])
            if pid in out:
                raise ValueError(f"duplicate polyref id {pid}")
            out[pid] = int(parts[2])
    return out


def validate(class_csv, polyref_path):
    boundaries = polyref_boundaries(polyref_path)
    text = Path(class_csv).read_text(encoding="utf-8")
    lines = text.split("\n")
    header = lines[0].rstrip("\r").split(",")
    for col in ("polygon_id", "area_m2", "dominant_candidate_class"):
        if col not in header:
            raise ValueError(f"missing column {col}")
    seen = {}
    for line in lines[1:]:
        if not line:
            continue
        fields = line.rstrip("\r").split(",")
        # The loader splits with getline(',') which drops a trailing empty field.
        if len(fields) != len(header) or any(f == "" for f in fields):
            raise ValueError(f"malformed row: {line}")
        pid = int(fields[header.index("polygon_id")])
        area = int(fields[header.index("area_m2")])
        cls = fields[header.index("dominant_candidate_class")]
        if cls not in CLASS_NAMES:
            raise ValueError(f"unknown class {cls}")
        if pid in seen:
            raise ValueError(f"duplicate polygon {pid}")
        if pid not in boundaries:
            raise ValueError(f"polygon {pid} is not a type-160 polygon")
        if boundaries[pid] != area:
            raise ValueError(f"polygon {pid} area {area} != polyref {boundaries[pid]}")
        seen[pid] = cls
    missing = set(boundaries) - set(seen)
    if missing:
        raise ValueError(f"{len(missing)} type-160 polygons missing, e.g. {sorted(missing)[:5]}")
    return {
        "type160_polygons_in_polyref": len(boundaries),
        "rows_in_class_file": len(seen),
        "every_type160_listed_once": True,
        "area_equals_polyref": True,
        "polygons_by_class": {c: sum(v == c for v in seen.values()) for c in CLASS_NAMES},
        "area_m2_by_class": {c: sum(boundaries[p] for p, v in seen.items() if v == c) for c in CLASS_NAMES},
    }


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
    out = Path(a.out)
    candidates, screen_summary = screen(a.landscape, a.lsb, a.polyref, a.hidden,
                                        out, a.visible, a.zero_route)
    class_csv = out / f"boundary_initial_classes_{a.landscape}.csv"
    map_summary = make_map(candidates, class_csv, out / f"class_map_summary_{a.landscape}.json")
    check = validate(class_csv, a.polyref)
    if check["polygons_by_class"] != {c: map_summary["polygons_by_class"].get(c, 0) for c in CLASS_NAMES}:
        raise AssertionError("validation counts differ from class-map counts")
    summary = {
        "landscape": a.landscape,
        "class_file": str(class_csv),
        "class_file_sha256": hashlib.sha256(class_csv.read_bytes()).hexdigest(),
        "rules": {
            "shade_cuts_sigma": {"open_below": SHADE_MODERATE, "shade_at_or_above": SHADE_DEEP},
            "wet_pixel": f"hidden-year theta >= quantile {WET_QUANTILE} of boundary pixels and sigma < {SHADE_DEEP}",
            "polygon_class": "majority pixel label; wet if wet_candidate >= "
                             f"{WET_FRACTION_CUT} of area and shade < {MAX_SHADE_FRACTION_FOR_WET} of area",
        },
        "hidden_upper_decile_cut_theta": screen_summary["hidden_upper_decile_cut_theta"],
        "shade_proxy": screen_summary["shade_proxy"],
        "source_reach_m_by_gis_code": screen_summary["source_reach_m_by_gis_code"],
        "input_sha256": screen_summary["input_sha256"],
        "inputs": {"polygon_raster": str(a.lsb), "polygon_table": str(a.polyref),
                   "hidden_mean_map": str(a.hidden)},
        "boundary_polygons": screen_summary["boundary_polygons"],
        "boundary_area_m2": screen_summary["boundary_area_m2"],
        "polygons_by_class": check["polygons_by_class"],
        "area_m2_by_class": check["area_m2_by_class"],
        "majority_only_polygons_by_class": {c: screen_summary["class_polygon_dominance"].get(c, 0)
                                            for c in CLASS_NAMES},
        "pixel_area_m2_by_label": screen_summary["class_area_m2"],
        "wet_candidate_recall": map_summary["wet_candidate_recall"],
        "wet_polygon_purity": map_summary["wet_polygon_purity"],
        "all_form_pixel_agreement": map_summary["all_form_pixel_agreement"],
        "validation": check,
        "caveat": screen_summary["caveat"],
    }
    path = out / f"boundary_initial_classes_{a.landscape}_summary.json"
    path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
