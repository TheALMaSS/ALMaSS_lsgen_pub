"""Numbers of the paper's Sections 3.1-3.3 and Table 3 (farm types), run after composition.py.

Reads  VALIDATION_DIR/per_landscape_stats.csv, LSGEN_DATA/inputs/GeoDanmark.gdb (land outline),
       LSGEN_DATA/outputs/farm_classification/MarkerInputs_2024.csv
"""
import pandas as pd
import pyogrio

from paths import FARM_CLASSIFICATION, INPUTS, W

p = pd.read_csv(W / "per_landscape_stats.csv")
q = p.polygons.quantile([.25, .5, .75]).tolist()
print("polygons per landscape: median %d IQR %d-%d min %d max %d (%s)" % (q[1], q[0], q[2], p.polygons.min(), p.polygons.max(), p.loc[p.polygons.idxmax(), "landscape"]))
print("farms per landscape: median %d max %d" % (p.farms.median(), p.farms.max()))
land = pyogrio.read_dataframe(INPUTS / "GeoDanmark.gdb", layer="dkland_26c05_kommuneDissolve")
print("land outline area km2 %.0f (crs %s)" % (land.geometry.area.sum() / 1e6, land.crs))
m = pd.read_csv(FARM_CLASSIFICATION / "MarkerInputs_2024.csv", low_memory=False, usecols=["FARM_ID", "FarmType", "IMK_areal", "CVR", "organic"])
print("declared field area ha %.0f, fields %d" % (m.IMK_areal.sum(), len(m)))
f = m.groupby("FARM_ID").agg(t=("FarmType", "first"), ha=("IMK_areal", "sum"), cvr=("CVR", "first"), org=("organic", "max"))
names = {0: "Pig", 1: "Cattle", 2: "Arable", 3: "Hobby", 4: "MixedStock", 5: "Potato", 6: "Beet", 7: "Veg"}
f["kind"] = f.t.map(lambda t: "Other" if t == 16 else names[t % 8]); f["sys"] = f.t.map(lambda t: "organic" if 8 <= t <= 15 else ("conventional" if t < 8 else "-"))
g = f.groupby(["kind"]).agg(farms=("ha", "size"), ha=("ha", "sum"))
g["farm_share"] = 100 * g.farms / g.farms.sum(); g["area_share"] = 100 * g.ha / g.ha.sum()
print(g.round(1).sort_values("ha", ascending=False).to_string())
o = f[f.sys == "organic"]; print("organic farms %d, area share %.1f%%" % (len(o), 100 * o.ha.sum() / f.ha.sum()))
# fictive farms: parcels without a CVR number get 9,000,000,000 + hash of the journal number (farm_classification.py)
fict = pd.to_numeric(f.cvr, errors="coerce") >= 9e9
print("fictive farms (parcels without a CVR number): %d farms, %d parcels, %.0f ha = %.1f%% of the managed area"
      % (fict.sum(), m[m.FARM_ID.isin(f.index[fict])].shape[0], f.ha[fict].sum(), 100 * f.ha[fict].sum() / f.ha.sum()))
print("mean ha per farm: hobby %.1f, all other types %.1f" % (f.ha[f.kind == "Hobby"].mean(), f.ha[f.kind != "Hobby"].mean()))
