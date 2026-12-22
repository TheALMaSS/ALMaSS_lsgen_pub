"""Collect per-landscape class counts from boundary_initial_classes_<ID>_summary.json.

Usage: python collect_boundary_table.py IDS_TXT OUT_DIR  (prints a TSV)
"""

import json
import sys
from pathlib import Path

CLASSES = ("open_short", "sheltered_tall_herb", "woodland_edge_shade_herb",
           "persistent_wet_candidate")

ids = [line.strip() for line in open(sys.argv[1]) if line.strip()]
out = Path(sys.argv[2])
print("\t".join(["landscape", "polygons", "area_m2"]
                + [f"n_{c}" for c in CLASSES] + [f"m2_{c}" for c in CLASSES]
                + ["wet_cut_theta", "validated", "class_file_sha256"]))
for ls in ids:
    path = out / ls / f"boundary_initial_classes_{ls}_summary.json"
    if not path.exists():
        print(f"{ls}\tFAILED")
        continue
    s = json.loads(path.read_text())
    v = s["validation"]
    ok = (v["every_type160_listed_once"] and v["area_equals_polyref"]
          and v["rows_in_class_file"] == v["type160_polygons_in_polyref"] == s["boundary_polygons"])
    print("\t".join(map(str, [ls, s["boundary_polygons"], s["boundary_area_m2"]]
                        + [s["polygons_by_class"][c] for c in CLASSES]
                        + [s["area_m2_by_class"][c] for c in CLASSES]
                        + [round(s["hidden_upper_decile_cut_theta"], 5), ok,
                           s["class_file_sha256"]])))
