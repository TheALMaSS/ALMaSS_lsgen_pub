"""Make the opt-in whole-polygon four-form map from the spatial diagnostic.

Usage: python boundary_initial_class_map.py CANDIDATES_CSV OUTPUT_CSV SUMMARY_JSON

Copied unchanged in its rules from VegGrowth/tests/boundary_initial_class_map.py
(DK_ID300 trial) for Paper 1; the changes are LF line endings (as in the
archived trial file) and that recall/purity are None
instead of a ZeroDivisionError when a landscape has no wet pixels or polygons.
It was already path-general; run_boundary_classes.py calls it per landscape.
"""

import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

WET_FRACTION_CUT = 0.30
MAX_SHADE_FRACTION_FOR_WET = 0.50
WET_NAME = "persistent_wet_candidate"
AREA_COLUMNS = {
    "open_short": "open_m2",
    "sheltered_tall_herb": "sheltered_m2",
    "woodland_edge_shade_herb": "shade_m2",
    WET_NAME: "wet_candidate_m2",
}


def make_map(source, destination, summary_path):
    source_sha256 = hashlib.sha256(Path(source).read_bytes()).hexdigest()
    with Path(source).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        original_fields = reader.fieldnames
    if not rows or not original_fields or any(col not in original_fields for col in
                                              (*AREA_COLUMNS.values(), "area_m2", "polygon_id",
                                               "dominant_candidate_class")):
        raise ValueError("Missing boundary candidate columns")
    summary = {"source_candidate_csv_sha256": source_sha256,
               "wet_fraction_cut": WET_FRACTION_CUT,
               "maximum_shade_fraction_for_wet": MAX_SHADE_FRACTION_FOR_WET,
               "candidate_polygon_count": len(rows)}
    total_area = wet_pixel_area = retained_wet_area = matched_area = 0
    class_counts, class_areas = Counter(), Counter()
    for row in rows:
        area = int(row["area_m2"])
        wet = int(row["wet_candidate_m2"])
        shade = int(row["shade_m2"])
        if area <= 0 or sum(int(row[col]) for col in AREA_COLUMNS.values()) != area:
            raise ValueError("Candidate pixel area does not match polygon area")
        original = row["dominant_candidate_class"]
        if original not in AREA_COLUMNS:
            raise ValueError("Unknown diagnostic class")
        selected = original
        if wet / area >= WET_FRACTION_CUT and shade / area < MAX_SHADE_FRACTION_FOR_WET:
            selected = WET_NAME
        row["original_dominant_candidate_class"] = original
        row["dominant_candidate_class"] = selected
        class_counts[selected] += 1
        class_areas[selected] += area
        total_area += area
        wet_pixel_area += wet
        matched_area += int(row[AREA_COLUMNS[selected]])
        if selected == WET_NAME:
            retained_wet_area += wet
    if len({row["polygon_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate boundary polygon ID")
    fields = list(original_fields) + ["original_dominant_candidate_class"]
    with Path(destination).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary["output_class_csv_sha256"] = hashlib.sha256(Path(destination).read_bytes()).hexdigest()
    summary.update({"boundary_area_m2": total_area,
                    "wet_candidate_pixel_area_m2": wet_pixel_area,
                    "wet_candidate_area_retained_in_wet_polygons_m2": retained_wet_area,
                    "wet_candidate_recall": (retained_wet_area / wet_pixel_area
                                             if wet_pixel_area else None),
                    "wet_polygon_purity": (retained_wet_area / class_areas[WET_NAME]
                                           if class_areas[WET_NAME] else None),
                    "all_form_pixel_agreement": matched_area / total_area,
                    "polygons_by_class": dict(class_counts),
                    "area_m2_by_class": dict(class_areas)})
    Path(summary_path).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    print(json.dumps(make_map(*sys.argv[1:]), indent=2))
