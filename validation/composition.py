"""National composition of the landscapes from their polyref and farmref files (paper Sections 3.1-3.2, Table 2).

Reads  LSGEN_DATA/outputs/part3/<ID>_polyref.txt, <ID>_farmref.txt
Writes VALIDATION_DIR/composition_by_tole.csv, per_landscape_stats.csv, table2.csv
"""
import collections
import os

from paths import PART3, W, extents, read_polyref, tole_names

names = tole_names()
area = collections.Counter(); npoly = collections.Counter(); per = []
nosoil = fieldarea = fieldpolys = tot = 0
for ls in extents():
    fa = sea = 0
    rows = read_polyref(ls)
    for r in rows:
        t = r["PolyType"]; a = r["Area"]; area[t] += a; npoly[t] += 1; tot += a
        if r["FarmRef"] >= 0:
            fa += a; fieldpolys += 1
        if r["SoilType"] < 0 and t not in (80, 90):
            nosoil += 1
        if t == 80:
            sea += a
    fieldarea += fa
    nfarm = int(open(PART3 / f"{ls}_farmref.txt").readline().split()[0])
    per.append((ls, len(rows), nfarm, round(fa / 1e4, 1), round((1e8 - sea) / 1e4, 1)))
land = tot - area[80]
print("landscapes", len(per), "polygons", sum(p[1] for p in per), "farm entries", sum(p[2] for p in per))
print("total km2 %.0f, land km2 %.0f" % (tot / 1e6, land / 1e6))
print("field polygons", fieldpolys, "field ha %.0f" % (fieldarea / 1e4))
print("non-water polygons without soil:", nosoil)
for t, a in area.most_common(32):
    if t != 80:
        print(f"  {t:>4} {names.get(t, '?'):28s} {a / 1e6:9.1f} km2 {100 * a / land:6.2f}%  polys {npoly[t]}")
for t in [130, 140, 160, 13, 201, 41, 97, 98]:
    print(f"  linear {t} {names.get(t, '?')}: {npoly[t]} polys, {area[t] / 1e6:.1f} km2, mean {area[t] / max(npoly[t], 1):.0f} m2")
os.makedirs(W, exist_ok=True)
with open(W / "composition_by_tole.csv", "w") as o:
    o.write("tole,name,area_m2,polygons\n")
    for t in sorted(area, key=lambda k: (-area[k], k)):
        o.write(f"{t},{names.get(t, '')},{area[t]},{npoly[t]}\n")
# Table 2: the main element types, the remainder as one row, and the land total
TABLE2 = [20, 60, 16, 11, 35, 210, 95, 90, 94, 5, 130, 13, 41, 160]
land_polys = sum(n for t, n in npoly.items() if t != 80)
other_a = land - sum(area[t] for t in TABLE2); other_n = land_polys - sum(npoly[t] for t in TABLE2)
with open(W / "table2.csv", "w") as o:
    o.write("tole,name,area_km2,share_of_land_pct,polygons\n")
    for t in TABLE2:
        o.write(f"{t},{names.get(t, '')},{area[t] / 1e6:.0f},{100 * area[t] / land:.1f},{npoly[t]}\n")
    o.write(f",Other element types,{other_a / 1e6:.0f},{100 * other_a / land:.1f},{other_n}\n")
    o.write(f",All landscapes land,{land / 1e6:.0f},100,{land_polys}\n")
print("Table 2: other element types %.0f km2 (%.1f%%), %d polygons; land polygons %d" % (other_a / 1e6, 100 * other_a / land, other_n, land_polys))
with open(W / "per_landscape_stats.csv", "w") as o:
    o.write("landscape,polygons,farms,field_ha,land_ha\n")
    for p in per:
        o.write(",".join(map(str, p)) + "\n")
