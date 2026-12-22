"""Compare the landscapes of this pipeline (1 m) with Basemap04 (2021, 10 m; Levin 2022).

Both maps are reduced to five comparable classes. Each Basemap 10 m cell covers exactly 10 x 10 cells of
an ALMaSS landscape (both grids have edges on multiples of 10 m in ETRS89 / UTM 32N), so the ALMaSS class
fractions are summed per 10 m cell and the majority class is compared with the Basemap class.
Usage: basemap_compare.py <first> <last>   (row range of config/dk/runs.csv, for parallel chunks)

Reads  LSGEN_DATA/outputs/part3, VALIDATION_DIR/basemap04/lu_agg_2021.tif
Writes VALIDATION_DIR/basemap_parts/part_<first>.csv
"""
import csv, os, sys, numpy as np, rasterio
from rasterio.windows import from_bounds
from paths import W, extents, read_lsb, read_polyref
CL = ["Agriculture", "Forest and trees", "Open nature", "Built-up and roads", "Freshwater",
      "Linear features", "Sea", "Excluded"]
AGRI, FOREST, NATURE, BUILT, WATER, LINEAR, SEA, EXCL = range(8)
ALM = {}
for t in [20, 26, 27, 33, 35, 512, 513, 514, 515, 521, 56, 503, 504, 505, 506, 507, 508, 509, 214, 31, 58, 520]: ALM[t] = AGRI
for t in [40, 41, 50, 55, 57, 60, 97, 213, 217, 400, 510, 511, 516, 517]: ALM[t] = FOREST
for t in [94, 95, 110, 205, 206, 208, 209, 210, 218, 98, 70, 100, 101, 69]: ALM[t] = NATURE
for t in [5, 8, 9, 11, 12, 13, 14, 15, 16, 17, 115, 118, 121, 122, 123, 201, 202, 203, 204, 211, 212, 224, 300, 301, 304, 75]: ALM[t] = BUILT
for t in [90, 96, 207, 219, 220, 221, 222, 223]: ALM[t] = WATER
for t in [130, 140, 141, 160]: ALM[t] = LINEAR
ALM[80] = SEA
BM = {}
for c in [110, 121, 122, 123, 124, 125, 126, 130, 141, 142, 150, 160]: BM[c] = BUILT
for c in [211, 212, 220, 230]: BM[c] = AGRI
for c in [311, 312]: BM[c] = FOREST
for c in [321, 322]: BM[c] = NATURE
for c in [411, 412]: BM[c] = WATER
BM[420] = SEA
bm_lut = np.full(1000, EXCL, np.int8)
for c, k in BM.items(): bm_lut[c] = k

def read_ls(ls):
    poly = {r["PolyRefNum"]: r["PolyType"] for r in read_polyref(ls)}
    a = read_lsb(ls)
    lut = np.full(max(poly) + 1, EXCL, np.int8)
    for pid, t in poly.items(): lut[pid] = ALM.get(t, EXCL)
    return lut[a]

idx = list(extents().items())
lo, hi = int(sys.argv[1]), int(sys.argv[2])
src = rasterio.open(f"{W}/basemap04/lu_agg_2021.tif")
os.makedirs(f"{W}/basemap_parts", exist_ok=True)
out = open(f"{W}/basemap_parts/part_{lo:03d}.csv", "w", newline=""); wr = csv.writer(out)
for ls, (x0, x1, y0, y1) in idx[lo:hi]:
    c = read_ls(ls)
    ny, nx = c.shape[0] // 10, c.shape[1] // 10
    frac = np.stack([(c[:ny * 10, :nx * 10] == k).reshape(ny, 10, nx, 10).sum((1, 3), dtype=np.int16) for k in range(8)])
    del c
    win = from_bounds(x0, y1 - ny * 10, x0 + nx * 10, y1, src.transform)
    b = src.read(1, window=win, boundless=True, fill_value=0)
    bc = np.where((b >= 100000) & (b < 1000000), b // 1000, 0)
    bk = bm_lut[np.clip(bc, 0, 999)]
    maj = frac.argmax(0)
    # composition: ALMaSS areas (m2) per class, Basemap areas per class, on cells mapped in Basemap
    valid = bk != EXCL
    a_area = [int(frac[k][valid].sum()) for k in range(8)]
    b_area = [int((bk == k).sum()) * 100 for k in range(8)]
    # confusion of ALMaSS majority class vs Basemap class (counts of 10 m cells)
    conf = np.bincount((maj[valid] * 8 + bk[valid]).ravel(), minlength=64)
    wr.writerow([ls] + a_area + b_area + conf.tolist()); out.flush()
    print(ls, flush=True)
