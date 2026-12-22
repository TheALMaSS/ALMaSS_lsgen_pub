"""Field margins (TOLE 160) and road verges (TOLE 13) against the ArcGIS-based landscape models, split by the
simplified representation of urban areas (paper Section 4.2). Uses the matched study areas of arcgis_compare.py whose
land area agrees within 5 %. A study area counts as simplified when built-up with parkland (16) makes up more than half
of its urban area in the Stage-2 table (as in urban_simplification.py).

Reads VALIDATION_DIR/arcgis_vs_open_by_landscape.csv, VALIDATION_DIR/arcgis/{ATTR_store,Fields}, LSGEN_DATA/outputs/part2/ATTR
"""
import collections
import csv

import numpy as np

from paths import PART2_ATTR, W

URBAN = {5, 8, 9, 11, 12, 14, 16, 17, 203, 204}
pairs = sorted({(r["arcgis_id"], r["open_id"]) for r in csv.DictReader(open(W / "arcgis_vs_open_by_landscape.csv"))})
rec = []
for aid, oid in pairs:
    fld = {}
    for r in csv.DictReader(open(W / "arcgis" / "Fields" / f"FIELDS_{aid}.csv", encoding="utf-8-sig", errors="replace")):
        try:
            fld[int(float(r["GRIDCODE"]))] = int(float(r["TOLE"]))
        except (ValueError, TypeError):
            pass
    a = collections.Counter()
    for r in csv.DictReader(open(W / "arcgis" / "ATTR_store" / f"ATTR_{aid}.csv", encoding="utf-8-sig")):
        L = int(float(r["LINK"])); L = fld.get(L, 20) if L >= 1000 else L; a[L] += float(r["Count"])
    b = collections.Counter()
    for r in csv.DictReader(open(PART2_ATTR / f"ATTR_{oid}.csv")):
        b[int(r["LINK"])] += float(r["Count"])
    la = sum(v for k, v in a.items() if k != 80); lb = sum(v for k, v in b.items() if k != 80)
    if abs(la - lb) / la >= 0.05:
        continue
    ub = sum(b[t] for t in URBAN)
    rec.append(dict(open_id=oid, simplified=ub > 0 and b[16] / ub > 0.5,
                    verge_a=a[13] / la, verge_b=b[13] / lb, mv_a=(a[13] + a[160]) / la, mv_b=(b[13] + b[160]) / lb,
                    va=a[13], vb=b[13], la=la, lb=lb))
print("matched study areas with land area within 5 %:", len(rec))
for label, sel in (("all", rec), ("simplified urban areas", [r for r in rec if r["simplified"]]),
                   ("other", [r for r in rec if not r["simplified"]])):
    va = sum(r["va"] for r in sel) / sum(r["la"] for r in sel); vb = sum(r["vb"] for r in sel) / sum(r["lb"] for r in sel)
    rm = np.corrcoef([r["mv_a"] for r in sel], [r["mv_b"] for r in sel])[0, 1]
    print(f"{label:24s} n={len(sel):3d}  road verges, share of land: ArcGIS {100 * va:.2f}% open {100 * vb:.2f}%  "
          f"r(margins + verges) = {rm:.2f}")
