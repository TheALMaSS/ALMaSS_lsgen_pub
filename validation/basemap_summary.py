"""Summarise basemap_parts/*.csv: national composition, cell agreement, per-landscape agreement and share correlations.

Writes VALIDATION_DIR/basemap_confusion.npy, basemap_vs_open_by_landscape.csv
"""
import csv, glob, numpy as np
from paths import W
CL = ["Agriculture", "Forest and trees", "Open nature", "Built-up and roads", "Freshwater", "Linear features", "Sea", "Excluded"]
rows = [r for f in sorted(glob.glob(f"{W}/basemap_parts/part_*.csv")) for r in csv.reader(open(f))]
ids = [r[0] for r in rows]; v = np.array([r[1:] for r in rows], float)
A, B, C = v[:, :8], v[:, 8:16], v[:, 16:].reshape(-1, 8, 8)
print("landscapes", len(ids))
la = A[:, :6].sum(1); lb = B[:, :5].sum(1)
print("land km2 on Basemap-mapped cells: ALMaSS %.0f (excluded ALMaSS types %.1f km2), Basemap %.0f" % (la.sum() / 1e6, A[:, 7].sum() / 1e6, lb.sum() / 1e6))
print(f"{'class':22s} {'ALMaSS %':>9s} {'Basemap %':>9s} {'r(LS)':>6s} {'MAD pp':>7s}")
out = []
for k in range(6):
    sa = A[:, k] / la * 100; sb = B[:, k] / lb * 100 if k < 5 else np.zeros(len(ids))
    r = np.corrcoef(sa, sb)[0, 1] if k < 5 else float("nan")
    print(f"{CL[k]:22s} {A[:, k].sum() / la.sum() * 100:9.2f} {B[:, k].sum() / lb.sum() * 100 if k < 5 else 0:9.2f} {r:6.2f} {np.median(abs(sa - sb)):7.2f}")
    out.append((CL[k], A[:, k].sum() / la.sum() * 100, B[:, k].sum() / lb.sum() * 100 if k < 5 else 0, r))
N = C.sum(0)                       # rows: ALMaSS majority class, cols: Basemap class
cmp_ = N[:5, :5]
print("overall agreement on comparable cells %.3f (n %.0f cells = %.0f km2)" % (np.trace(cmp_) / cmp_.sum(), cmp_.sum(), cmp_.sum() / 1e4))
for k in range(5):
    print("  %-20s ALMaSS-side agreement %.3f  Basemap-side agreement %.3f" % (CL[k], cmp_[k, k] / cmp_[k].sum(), cmp_[k, k] / cmp_[:, k].sum()))
print("  where the ALMaSS majority class is linear features, Basemap says:", {CL[j]: round(N[5, j] / N[5, :5].sum(), 3) for j in range(5)})
per = np.array([np.trace(c[:5, :5]) / c[:5, :5].sum() if c[:5, :5].sum() > 1e4 else np.nan for c in C])
ok = ~np.isnan(per)
print("per-landscape agreement (LS with > 1 km2 comparable): n %d median %.3f IQR %.3f-%.3f p5 %.3f min %.3f (%s)" % (ok.sum(), np.nanmedian(per), *np.nanpercentile(per, [25, 75, 5]), np.nanmin(per), ids[int(np.nanargmin(per))]))
np.save(f"{W}/basemap_confusion.npy", N)
with open(f"{W}/basemap_vs_open_by_landscape.csv", "w", newline="") as fo:
    w = csv.writer(fo); w.writerow(["landscape"] + [f"open_m2_{c}" for c in CL] + [f"basemap_m2_{c}" for c in CL] + ["cell_agreement"])
    for i, l in enumerate(ids): w.writerow([l] + A[i].astype(int).tolist() + B[i].astype(int).tolist() + [round(per[i], 4) if ok[i] else ""])
