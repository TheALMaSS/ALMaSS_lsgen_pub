#!/usr/bin/env python3
"""Figs 1-5 of the paper, as published (printed width 190 mm; text kept as text in the PDFs).

Reads  LSGEN_DATA/outputs/part3            DK_ID300.lsb.gz and DK_ID300_polyref.txt (Fig. 2)
       VALIDATION_DIR/per_landscape_stats.csv (composition.py), runtime_national_run.csv (runtime.py)   Figs 1, 3
       VALIDATION_DIR/arcgis_vs_open_by_landscape.csv (arcgis_compare.py),
       basemap_vs_open_by_landscape.csv and basemap_confusion.npy (basemap_summary.py)                 Fig. 4
       OSMIA_RESULTS/ecags_final_by_landscape.csv and landscape_drivers/landscape_table.csv            Fig. 5, optional:
              results of the ALMaSS Osmia bicornis runs (baseline and with pesticides), not made by this repository
Writes VALIDATION_DIR/fig1 ... fig5 (.pdf and .png at 600 dpi)

Usage: python paper_figures.py [1,2,3,4,5]
The figures use Nimbus Sans (a Helvetica clone, in most Linux TeX/ghostscript installations) and fall back to
DejaVu Sans if it is missing.
"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import PatchCollection
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle

from groups import G
from paths import PART3, W, extents, read_lsb, read_polyref

OUT = str(W); os.makedirs(OUT, exist_ok=True)
WANT = {int(k) for k in sys.argv[1].split(",")} if len(sys.argv) > 1 else {1, 2, 3, 4, 5}
OSM = os.environ.get("OSMIA_RESULTS")
FONT = "Nimbus Sans" if any(f.name == "Nimbus Sans" for f in font_manager.fontManager.ttflist) else "DejaVu Sans"

WIDTH = 7.48                       # 190 mm, full page width
plt.rcParams.update({
    "font.family": FONT, "font.size": 8, "axes.titlesize": 8.5, "axes.titlelocation": "left",
    "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "legend.frameon": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "mathtext.fontset": "custom", "mathtext.it": FONT + ":italic", "mathtext.rm": FONT,
    "savefig.dpi": 600, "figure.dpi": 100})
GREY, LINE = "#6b6b68", "#c9c8c4"

# --- element groups of Figs 2 and 4 (groups.py) and their colours
COLOURS = {"Arable field": "#d9b83a", "Permanent grass": "#9cc65a", "Woodland and trees": "#2f6b2f", "Hedges and banks": "#0f3812",
           "Semi-natural": "#8c6bb1", "Field boundary and verge": "#d98c3f", "Built-up and roads": "#6b6b6b", "Freshwater": "#3c7fc0"}
GROUPS = [(n, COLOURS[n], ts) for n, ts in G]
GCOL = {n: c for n, c, _ in GROUPS}
LUT_GROUP = {t: i for i, (_, _, ts) in enumerate(GROUPS) for t in ts}
OTHER = "#ffffff"
BROAD = [("Agriculture", GCOL["Arable field"]), ("Forest and trees", GCOL["Woodland and trees"]),
         ("Open nature", GCOL["Semi-natural"]), ("Built-up and roads", GCOL["Built-up and roads"]),
         ("Freshwater", GCOL["Freshwater"])]


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf"); fig.savefig(f"{OUT}/{name}.png", dpi=600); plt.close(fig)
    print("written", name)


def scalebar(ax, x0, y0, length, label, color="k", size=7):
    ax.plot([x0, x0 + length], [y0, y0], color=color, lw=1.2, solid_capstyle="butt")
    ax.text(x0 + length / 2, y0, label, ha="center", va="bottom", fontsize=size, color=color)


# --- national map of the 10 x 10 km study areas (Figs 3 and 5): Bornholm in an inset, scale bar, no axes
IDX = {ls: (e[0], e[2]) for ls, e in extents().items()}


def xy(ls):
    x, y = IDX[ls]
    if x > 800000: x, y = x - 180000, y + 235000          # Bornholm moved into the inset (north-east corner)
    return x / 1000, y / 1000


def dk_map(ax, values, cmap, norm, cbar_label, grey=(), hatched=(), fig=None, cax=None):
    pats, cols = [], []
    for ls in IDX:
        if ls in values: x, y = xy(ls); pats.append(Rectangle((x, y), 10, 10)); cols.append(values[ls])
    pc = PatchCollection(pats, cmap=cmap, norm=norm, edgecolor="white", linewidth=0.2); pc.set_array(np.array(cols)); ax.add_collection(pc)
    for ls in grey:
        x, y = xy(ls); ax.add_patch(Rectangle((x, y), 10, 10, fc="#b9b8b3", ec="white", lw=0.2))
    for ls in hatched:
        x, y = xy(ls); ax.add_patch(Rectangle((x, y), 10, 10, fc="white", ec=GREY, lw=0.2, hatch="/////"))
    ax.add_patch(Rectangle((676, 6341), 48, 48, fill=False, ec=GREY, lw=0.5))
    ax.text(678, 6392, "Bornholm", fontsize=7, color=GREY)
    scalebar(ax, 450, 6058, 50, "50 km")
    ax.set_xlim(435, 752); ax.set_ylim(6045, 6410); ax.set_aspect("equal"); ax.axis("off")
    cb = fig.colorbar(pc, cax=cax) if cax is not None else fig.colorbar(pc, ax=ax, shrink=0.62, pad=0.01, aspect=22)
    cb.set_label(cbar_label); cb.outline.set_linewidth(0.5); cb.ax.tick_params(width=0.5, labelsize=7.5)
    return cb


# ============================ Fig. 1: workflow
rt = [float(r["elapsed_s"]) / 60 for r in csv.DictReader(open(f"{W}/runtime_national_run.csv"))]
med = float(np.median(rt))
fig, ax = plt.subplots(figsize=(WIDTH, 4.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")
fig.subplots_adjust(0.005, 0.005, 0.995, 0.995)


def box(x, y, w, h, title, body, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec="#444", lw=0.7))
    ax.text(x + w / 2, y + h - 1.9, title, ha="center", va="top", fontsize=9, weight="bold")
    ax.text(x + w / 2, y + h - 5.4, body, ha="center", va="top", fontsize=8, linespacing=1.3)


def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color="#444", lw=0.9))


inp, st, out = "#f3efe0", "#dde8f3", "#e3f0dc"
box(1, 44, 30, 16, "Agricultural registers", "fields + crops + farm (2024)\norganic areas\nlivestock register (CHR)\nscrub, monuments on farmland", inp)
box(35, 44, 30, 16, "Map and terrain data", "GeoDanmark (2026)\nprotected nature types (§ 3)\nelevation model DHM, 10 m\nsoil map (USDA classes)\nCopernicus leaf type, imperviousness", inp)
box(69, 44, 30, 16, "Settings", "layer queries and buffers\ncode → element type (53 rules)\ncrop code → ALMaSS crop\n653 study areas (10 × 10 km)", inp)
box(1, 21, 30, 15, "Stage 0 (study region, once)", "farm types (17)\nfictive farms for fields\nwithout a farm number\ncrop shares per farm type", st)
box(35, 21, 30, 15, "Stages 1–3 (per study area)", "1 rasterise and stack, 1 m\n2 clean, element types,\npolygons, soil\n3 ALMaSS files, flower curves,\nopenness, checks", st)
box(69, 21, 30, 15, "Slurm array, 653 tasks", f"4 cores, 48 GB each\nmedian {med:.0f} min per study area", st)
box(6, 3, 88, 10, "Output per study area (landscape model)", ".lsb.gz map (1 m) · PolyRef · FarmRef · farm ids · .lse elevation · .lss slope · .lsa aspect (10 m)", out)
arrow(16, 44, 16, 36.8); arrow(50, 44, 50, 36.8); arrow(84, 44, 84, 36.8); arrow(31.8, 28.5, 34.2, 28.5); arrow(68.2, 28.5, 65.8, 28.5); arrow(50, 21, 50, 13.8)
if 1 in WANT: save(fig, "fig1")
else: plt.close(fig)

# ============================ Fig. 2: example landscape model DK_ID300 and a 1 x 1 km detail
def fig2():
    ptype = {r["PolyRefNum"]: r["PolyType"] for r in read_polyref("DK_ID300", PART3)}
    A = read_lsb("DK_ID300", PART3)
    lut = np.full(A.max() + 1, len(GROUPS), np.int16)
    for pid, t in ptype.items():
        if pid <= A.max(): lut[pid] = LUT_GROUP.get(t, len(GROUPS))
    RGB = np.array([matplotlib.colors.to_rgb(c) for _, c, _ in GROUPS] + [matplotlib.colors.to_rgb(OTHER)])
    full = RGB[lut[A[::4, ::4]]]                                            # 4 m cells for the 10 x 10 km view
    x0, y0 = 5000, 5000
    sub = A[y0:y0 + 1000, x0:x0 + 1000]
    det = RGB[lut[sub]]
    edges = (np.diff(sub, axis=0, prepend=sub[:1]) != 0) | (np.diff(sub, axis=1, prepend=sub[:, :1]) != 0)
    det[edges] = det[edges] * 0.4                                           # polygon edges, as in the original (black at 60%)
    fig, ax = plt.subplots(1, 2, figsize=(WIDTH, 4.25))
    fig.subplots_adjust(0.01, 0.17, 0.99, 0.93, wspace=0.06)
    ax[0].imshow(full, interpolation="none", extent=(0, 10000, 10000, 0))
    ax[0].add_patch(Rectangle((x0, y0), 1000, 1000, fill=False, ec="red", lw=1))
    ax[0].set_title("(a) DK_ID300, 10 × 10 km")
    ax[1].imshow(det, interpolation="none", extent=(0, 1000, 1000, 0))
    ax[1].set_title("(b) 1 × 1 km detail, 1 m cells, polygon edges")
    for a_, (bx, by, ln, lab) in zip(ax, [(7600, 9550, 2000, "2 km"), (760, 955, 200, "200 m")]):
        a_.set_xticks([]); a_.set_yticks([])
        for s in a_.spines.values(): s.set_visible(True); s.set_linewidth(0.6)
        a_.add_patch(Rectangle((bx - 0.06 * ln, by - 0.33 * ln), 1.12 * ln, 0.42 * ln, fc="white", ec="none", alpha=0.85))
        scalebar(a_, bx, by, ln, lab)
    fig.legend(handles=[Patch(fc=c, ec="none", label=nm) for nm, c, _ in GROUPS] + [Patch(fc=OTHER, ec="#999", lw=0.5, label="Other")],
               loc="lower center", ncol=5, fontsize=7.5, handlelength=1.2, columnspacing=1.2, bbox_to_anchor=(0.5, 0.005))
    save(fig, "fig2")


if 2 in WANT: fig2()

# ============================ Fig. 3: polygons per landscape model, run time per landscape model
per = {r["landscape"]: int(r["polygons"]) for r in csv.DictReader(open(f"{W}/per_landscape_stats.csv"))}
fig = plt.figure(figsize=(WIDTH, 3.3))
a1 = fig.add_axes([0.01, 0.03, 0.36, 0.87]); a1.set_anchor("W"); c1 = fig.add_axes([0.375, 0.2, 0.012, 0.55]); a2 = fig.add_axes([0.6, 0.16, 0.38, 0.74])
dk_map(a1, {k: per[k] for k in IDX}, "viridis", matplotlib.colors.Normalize(0, max(per.values())), "Polygons", fig=fig, cax=c1)
a1.set_title("(a) Polygons per landscape model (10 × 10 km)")
a2.hist(rt, bins=30, color="#5b7fa6")
a2.set_xlabel("Minutes per landscape model (4 cores)"); a2.set_ylabel("Landscape models")
a2.set_title("(b) Run time of Stages 1–3")
if 3 in WANT: save(fig, "fig3")
else: plt.close(fig)

# ============================ Fig. 4: comparison with the ArcGIS-based landscape models and with Basemap04
fig, ax = plt.subplots(2, 2, figsize=(WIDTH, 7.0))
rows = list(csv.DictReader(open(f"{W}/arcgis_vs_open_by_landscape.csv")))
a = {r["open_id"]: r for r in rows if r["side"] == "arcgis_2021"}; b = {r["open_id"]: r for r in rows if r["side"] == "open_2026"}
names = [k[5:] for k in rows[0] if k.startswith("area_")][:8]
assert names == [g for g, _, _ in GROUPS], names
for nm in names:
    x = [float(a[l]["area_" + nm]) / float(a[l]["land_m2"]) * 100 for l in a]
    y = [float(b[l]["area_" + nm]) / float(b[l]["land_m2"]) * 100 for l in a]
    ax[0, 0].scatter(x, y, s=3, color=GCOL[nm], lw=0, label=nm, alpha=0.85)
ax[0, 0].plot([0, 100], [0, 100], color="k", lw=0.5); ax[0, 0].set_xlim(0, 100); ax[0, 0].set_ylim(0, 100)
ax[0, 0].set_xlabel("ArcGIS-based (2021 data), % of land"); ax[0, 0].set_ylabel("Open pipeline (2026.00), % of land")
ax[0, 0].set_title(f"(a) Element groups, {len(a)} matched study areas")
ax[0, 0].legend(markerscale=2.5, loc="upper left", handletextpad=0.2, borderaxespad=0.2, labelspacing=0.3)
x = np.array([int(a[l]["polygons_land"]) for l in a]) / 1000; y = np.array([int(b[l]["polygons_land"]) for l in a]) / 1000
ax[0, 1].scatter(x, y, s=4, color="#1f4f96", lw=0); m = max(x.max(), y.max()) * 1.05
ax[0, 1].plot([0, m], [0, m], color="k", lw=0.5); ax[0, 1].set_xlim(0, m); ax[0, 1].set_ylim(0, m)
ax[0, 1].set_xlabel("ArcGIS-based, thousand polygons"); ax[0, 1].set_ylabel("Open pipeline, thousand polygons")
ax[0, 1].set_title("(b) Land polygons per landscape model")
CL = [c for c, _ in BROAD]
rows = list(csv.DictReader(open(f"{W}/basemap_vs_open_by_landscape.csv")))
for nm, col in BROAD:
    la = np.array([sum(float(r[f"open_m2_{q}"]) for q in CL + ["Linear features"]) for r in rows])
    lb = np.array([sum(float(r[f"basemap_m2_{q}"]) for q in CL) for r in rows])
    keep = (la > 1e6) & (lb > 1e6)
    xa = np.array([float(r[f"basemap_m2_{nm}"]) for r in rows])[keep] / lb[keep] * 100
    ya = np.array([float(r[f"open_m2_{nm}"]) for r in rows])[keep] / la[keep] * 100
    ax[1, 0].scatter(xa, ya, s=3, color=col, lw=0, label=nm, alpha=0.85)
ax[1, 0].plot([0, 100], [0, 100], color="k", lw=0.5); ax[1, 0].set_xlim(0, 100); ax[1, 0].set_ylim(0, 100)
ax[1, 0].set_xlabel("Basemap04 (2021), % of land"); ax[1, 0].set_ylabel("Open pipeline (2026.00), % of land")
ax[1, 0].set_title("(c) Broad classes, all study areas")
ax[1, 0].legend(markerscale=2.5, loc="upper left", handletextpad=0.2, borderaxespad=0.2, labelspacing=0.3)
N = np.load(f"{W}/basemap_confusion.npy")[:6, :5]
Pm = N / N.sum(1, keepdims=True)
ax[1, 1].pcolormesh(np.arange(6) - 0.5, np.arange(7) - 0.5, Pm, cmap="Greys", vmin=0, vmax=1, edgecolors="white", linewidth=0.5)
for i in range(6):
    for j in range(5):
        ax[1, 1].text(j, i, f"{Pm[i, j] * 100:.0f}", ha="center", va="center", fontsize=7.5, color="white" if Pm[i, j] > 0.5 else "black")
ax[1, 1].set_xlim(-0.5, 4.5); ax[1, 1].set_ylim(5.5, -0.5)
ax[1, 1].set_xticks(range(5)); ax[1, 1].set_xticklabels(["Agri-\nculture", "Forest\nand trees", "Open\nnature", "Built-up\nand roads", "Fresh-\nwater"])
ax[1, 1].set_yticks(range(6)); ax[1, 1].set_yticklabels(CL + ["Linear features"])
ax[1, 1].tick_params(length=0); [s.set_visible(False) for s in ax[1, 1].spines.values()]
ax[1, 1].set_xlabel("Basemap04 class of the 10 m cell"); ax[1, 1].set_title("(d) 10 m cells, % of row")
fig.tight_layout(h_pad=1.2, w_pad=1.5)
if 4 in WANT: save(fig, "fig4")
else: plt.close(fig)

# ============================ Fig. 5: Osmia bicornis on the Danish study areas
if 5 in WANT and not OSM:
    print("Fig. 5 skipped: set OSMIA_RESULTS to the folder of the Osmia results"); sys.exit(0)
if 5 not in WANT: sys.exit(0)
fin = {r["landscape"]: r for r in csv.DictReader(open(f"{OSM}/ecags_final_by_landscape.csv"))}
tab = {r["landscape"]: r for r in csv.DictReader(open(f"{OSM}/landscape_drivers/landscape_table.csv"))}
excluded = [l for l in IDX if l not in fin]
ok = {ls: r for ls, r in fin.items() if float(r["baseline_females"]) >= 1000}
hatched = [l for l in fin if l not in ok]
dens = {ls: float(tab[ls]["baseline_density"]) for ls in ok if ls in tab}
chg = {ls: float(r["change_pct"]) for ls, r in ok.items()}
fig = plt.figure(figsize=(WIDTH, 6.6))
m1 = fig.add_axes([0.0, 0.53, 0.47, 0.43]); m2 = fig.add_axes([0.5, 0.53, 0.47, 0.43])
dk_map(m1, dens, "YlGn", matplotlib.colors.Normalize(0, np.percentile(list(dens.values()), 98)), "Adult females per km² of land",
       grey=excluded, hatched=[l for l in fin if l not in dens], fig=fig)
dk_map(m2, chg, "RdBu", matplotlib.colors.TwoSlopeNorm(0, -6, 2), "Change, % of baseline", grey=excluded, hatched=[l for l in fin if l not in chg], fig=fig)
m1.set_title("(a) Baseline density"); m2.set_title("(b) Change with pesticide use")
ls = [l for l in chg if l in tab]
spr = np.array([float(tab[l]["sprayed_season_ha_per_km2_yr"]) for l in ls]); c = np.array([chg[l] for l in ls])
beet = np.array([float(tab[l]["ft_conv_beet"]) for l in ls]) * 100
a3 = fig.add_axes([0.075, 0.08, 0.33, 0.37]); c3 = fig.add_axes([0.415, 0.08, 0.012, 0.37]); a4 = fig.add_axes([0.635, 0.08, 0.33, 0.37])
sc = a3.scatter(spr, c, c=beet, s=6, cmap="viridis", vmin=0, vmax=30, lw=0)
a3.axhline(0, color=LINE, lw=0.6)
a3.set_xlabel("Field area sprayed 15 Apr – 24 Jun\n(ha per km² of land per year)"); a3.set_ylabel("Change, % of baseline")
a3.set_title("(c) Effect vs spraying in the flight season")
cb = fig.colorbar(sc, cax=c3); cb.set_label("Field area of conventional\nbeet farms, %")
cb.outline.set_linewidth(0.5); cb.ax.tick_params(width=0.5, labelsize=7.5)
d = np.array([dens[l] for l in ls])
a4.scatter(d, c, s=6, color="#1f4f96", lw=0); a4.axhline(0, color=LINE, lw=0.6)
a4.set_xscale("log"); a4.set_xlabel("Baseline adult females per km² of land"); a4.set_ylabel("Change, % of baseline")
a4.set_title("(d) Effect vs baseline density")
a4.set_ylim(a3.get_ylim())
save(fig, "fig5")
print(len(ok), "study areas with >= 1000 females;", len(excluded), "left out;", len(hatched), "hatched")
