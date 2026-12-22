"""Declared field area inside and outside the national land outline (paper Section 3.1).

Reads LSGEN_DATA/inputs/GeoDanmark.gdb (layer dkland_26c05_kommuneDissolve), LSGEN_DATA/inputs/Marker_2024.gpkg.
Needs about 32 GB of memory.
"""
import numpy as np
import pyogrio
import shapely
from shapely import STRtree

from paths import INPUTS

land = pyogrio.read_dataframe(INPUTS / "GeoDanmark.gdb", layer="dkland_26c05_kommuneDissolve")
print("land layers crs", land.crs, "parts", len(land), "land km2 %.0f" % (land.geometry.area.sum() / 1e6))
parts = shapely.get_parts(np.array(land.geometry.values))
parts = shapely.make_valid(parts)
tree = STRtree(parts)
f = pyogrio.read_dataframe(INPUTS / "Marker_2024.gpkg")
print("fields", len(f), "crs", f.crs)
g = shapely.make_valid(np.array(f.geometry.values))
area = shapely.area(g)
shapely.prepare(parts)
inside = np.zeros(len(g))
w = tree.query(g, predicate="within")                    # fields wholly inside one land part
full = np.zeros(len(g), bool); full[np.unique(w[0])] = True
inside[full] = area[full]
rest = np.where(~full)[0]
print("fields wholly inside:", int(full.sum()), "edge or outside:", len(rest), flush=True)
pairs = tree.query(g[rest], predicate="intersects")
for gi, pi in zip(rest[pairs[0]], pairs[1]):
    clip = shapely.clip_by_rect(parts[pi], *shapely.bounds(g[gi]))
    inside[gi] += shapely.area(shapely.intersection(g[gi], clip))
inside = np.minimum(inside, area)
if "IMK_areal" in f.columns:
    print("declared area (IMK_areal) ha %.0f" % f["IMK_areal"].sum())
print("geometry area ha %.0f" % (area.sum() / 1e4))
print("inside land outline ha %.0f" % (inside.sum() / 1e4))
print("outside land outline ha %.0f" % ((area - inside).sum() / 1e4))
print("fields entirely outside: %d" % int((inside <= 0).sum()))
