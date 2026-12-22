"""Effect of the simplified representation of urban areas (paper Sections 2.6 and 4.2).

A study area counts as simplified when built-up with parkland (TOLE 16) makes up more than half of its urban area
(in the published set: at least 82 % in the 90 simplified study areas, at most 4 % in the others). Urban area =
TOLEs 5, 8, 9, 11, 12, 14, 16, 17, 203, 204.

Reads  LSGEN_DATA/outputs/part3/<ID>_polyref.txt
Writes VALIDATION_DIR/urban_simplification_by_landscape.csv
"""
import csv
import statistics as st

from paths import W, extents, read_polyref

URBAN = {5, 8, 9, 11, 12, 14, 16, 17, 203, 204}
ext = extents(); rows = {}
for ls, (x0, x1, y0, y1) in ext.items():
    land = 0; urb = {t: 0 for t in URBAN}; n = 0
    for r in read_polyref(ls):
        n += 1
        if r["PolyType"] != 80:
            land += r["Area"]
        if r["PolyType"] in URBAN:
            urb[r["PolyType"]] += r["Area"]
    u = sum(urb.values())
    rows[ls] = dict(landscape=ls, xmin=x0, ymin=y0, polygons=n, land_km2=land / 1e6, urban_km2=u / 1e6,
                    bwp_share_of_urban=urb[16] / u if u else 0, garden_share_of_urban=urb[11] / u if u else 0,
                    building_share_of_urban=urb[5] / u if u else 0)
for r in rows.values():
    r["simplified"] = r["bwp_share_of_urban"] > 0.5
# polygon count relative to the median of the (up to 8) neighbouring study areas with more than 20 km2 of land
pos = {(r["xmin"], r["ymin"]): r for r in rows.values()}
for r in rows.values():
    nb = [pos[(r["xmin"] + dx, r["ymin"] + dy)]["polygons"] for dx in (-10000, 0, 10000) for dy in (-10000, 0, 10000)
          if (dx or dy) and (r["xmin"] + dx, r["ymin"] + dy) in pos and pos[(r["xmin"] + dx, r["ymin"] + dy)]["land_km2"] > 20]
    r["polygons_vs_neighbours"] = r["polygons"] / st.median(nb) if len(nb) >= 3 and r["land_km2"] > 20 else ""
with open(W / "urban_simplification_by_landscape.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(next(iter(rows.values())))); wr.writeheader(); wr.writerows(rows.values())
s = [r for r in rows.values() if r["simplified"]]; o = [r for r in rows.values() if not r["simplified"]]
med = lambda xs, k: st.median(x[k] for x in xs if x[k] != "")
print("simplified study areas:", len(s), "others:", len(o))
print("built-up with parkland, share of urban area: simplified median %.1f%%, others %.1f%%"
      % (100 * med(s, "bwp_share_of_urban"), 100 * med(o, "bwp_share_of_urban")))
print("others: gardens %.1f%%, buildings %.1f%% of urban area (medians)" % (100 * med(o, "garden_share_of_urban"), 100 * med(o, "building_share_of_urban")))
print("polygons relative to neighbours (median): simplified %.2f, others %.2f" % (med(s, "polygons_vs_neighbours"), med(o, "polygons_vs_neighbours")))
