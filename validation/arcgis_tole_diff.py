"""Element-type area and polygon totals over the matched ArcGIS / open landscape pairs (run after arcgis_compare.py).

Writes VALIDATION_DIR/arcgis_vs_open_by_tole.csv
"""
import collections
import csv

from paths import PART2_ATTR, W, tole_names

names = tole_names()
pairs = {(r["arcgis_id"], r["open_id"]) for r in csv.DictReader(open(f"{W}/arcgis_vs_open_by_landscape.csv"))}
A = collections.Counter(); B = collections.Counter(); nA = collections.Counter(); nB = collections.Counter()
for aid, oid in pairs:
    fld = {}
    for r in csv.DictReader(open(f"{W}/arcgis/Fields/FIELDS_{aid}.csv", encoding="utf-8-sig", errors="replace")):
        try: fld[int(float(r["GRIDCODE"]))] = int(float(r["TOLE"]))
        except (ValueError, TypeError): pass
    for r in csv.DictReader(open(f"{W}/arcgis/ATTR_store/ATTR_{aid}.csv", encoding="utf-8-sig")):
        L = int(float(r["LINK"])); L = fld[L] if L >= 1000 else L
        A[L] += float(r["Count"]); nA[L] += 1
    for r in csv.DictReader(open(f"{PART2_ATTR}/ATTR_{oid}.csv")):
        L = int(r["LINK"]); B[L] += float(r["Count"]); nB[L] += 1
with open(f"{W}/arcgis_vs_open_by_tole.csv", "w", newline="") as fo:
    w = csv.writer(fo); w.writerow(["tole", "name", "arcgis_km2", "open_km2", "arcgis_polygons", "open_polygons"])
    for t in sorted(set(A) | set(B), key=lambda t: (-abs(B[t] - A[t]), t)):
        w.writerow([t, names.get(t, "?"), round(A[t] / 1e6, 2), round(B[t] / 1e6, 2), nA[t], nB[t]])
