"""Compare the ArcGIS-built Stage-2 landscapes (2021 registers) with the Stage-2 output of this pipeline.

Landscapes are matched by their extent (TFW origin), because the two sets number the 10 x 10 km squares
differently. Both sides are compared before Stage 3, i.e. on the raster attribute tables (one row per
polygon, cell count = area in m2, LINK = element type or, for ArcGIS fields, a field grid code).

Reads  VALIDATION_DIR/arcgis/{ATTR_store,Fields,TFW}, LSGEN_DATA/outputs/part2/ATTR
Writes VALIDATION_DIR/arcgis_vs_open_by_landscape.csv, arcgis_vs_open_skipped.csv
"""
import collections
import csv
import glob
import os

from groups import NAMES, SEA, group
from paths import PART2_ATTR, W, extents

NG = len(NAMES)
ours_ext = {(x0, y1): ls for ls, (x0, x1, y0, y1) in extents().items()}


def summarise(rows):
    area = [0.0] * NG; npoly = [0] * NG; sea = 0.0; total = 0.0
    for tole, cnt in rows:
        total += cnt
        if tole == SEA:
            sea += cnt; continue
        g = group(tole); area[g] += cnt; npoly[g] += 1
    return area, npoly, sea, total


out = []; skipped = []
for f in sorted(glob.glob(f"{W}/arcgis/ATTR_store/ATTR_DK_ID*.csv")):
    aid = os.path.basename(f)[5:-4]
    v = [float(x) for x in open(f"{W}/arcgis/TFW/{aid}.tfw").read().split()]
    key = (int(round(v[4] - 0.5)), int(round(v[5] + 0.5)))
    oid = ours_ext.get(key)
    if oid is None:
        skipped.append((aid, "no matching square")); continue
    # ArcGIS fields: grid code -> TOLE
    fld = {}
    ff = f"{W}/arcgis/Fields/FIELDS_{aid}.csv"
    if os.path.exists(ff):
        for r in csv.DictReader(open(ff, encoding="utf-8-sig", errors="replace")):
            try: fld[int(float(r["GRIDCODE"]))] = int(float(r["TOLE"]))
            except (ValueError, TypeError): pass
    rows = []; bad = False
    for r in csv.DictReader(open(f, encoding="utf-8-sig")):
        if r["LINK"] is None or r["Count"] is None: bad = True; break
        L = int(float(r["LINK"]))
        if L >= 1000:
            if L not in fld: bad = True; break
            L = fld[L]
        rows.append((L, float(r["Count"])))
    if bad:
        skipped.append((aid, "truncated table or unknown field code")); continue
    a = summarise(rows)
    if abs(a[3] - 1e8) > 1:
        skipped.append((aid, f"cells {a[3]:.0f} != 1e8")); continue
    b = summarise((int(r["LINK"]), float(r["Count"])) for r in csv.DictReader(open(f"{PART2_ATTR}/ATTR_{oid}.csv")))
    out.append((aid, oid, a, b))

with open(f"{W}/arcgis_vs_open_by_landscape.csv", "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["arcgis_id", "open_id", "side", "land_m2", "polygons_land"] + [f"area_{n}" for n in NAMES] + [f"n_{n}" for n in NAMES])
    for aid, oid, a, b in out:
        for side, s in (("arcgis_2021", a), ("open_2026", b)):
            w.writerow([aid, oid, side, s[3] - s[2], sum(s[1])] + [round(x) for x in s[0]] + s[1])
with open(f"{W}/arcgis_vs_open_skipped.csv", "w", newline="") as fo:
    csv.writer(fo).writerows([("arcgis_id", "reason")] + skipped)
print("matched", len(out), "skipped", len(skipped), collections.Counter(r for _, r in skipped).most_common())
