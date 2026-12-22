"""Run time and memory of the national run (paper Section 3.4) from Slurm accounting.

Usage: sacct -n -P -j <array job id> --format=JobID,ElapsedRaw,TotalCPU,MaxRSS,State,AllocCPUS | python validation/runtime.py
Writes VALIDATION_DIR/runtime_national_run.csv (one row per array task). The wall-clock time of the whole run is
the span between the first start and the last end: sacct -n -X -j <id> --format=Start,End.
"""
import os
import statistics as s
import sys

from paths import W


def secs(t):
    d = 0
    if "-" in t:
        d, t = t.split("-"); d = int(d)
    p = [float(x) for x in t.split(":")]
    while len(p) < 3:
        p.insert(0, 0)
    return d * 86400 + p[0] * 3600 + p[1] * 60 + p[2]


def gb(m):
    if not m:
        return 0.0
    u = m[-1]; v = float(m[:-1]) if u in "KMG" else float(m)
    return v / 1048576 if u == "K" else v / 1024 if u == "M" else v if u == "G" else v / 1073741824


rows = {}
for line in sys.stdin:
    parts = line.strip().split("|")
    j, el, cpu, rss, st = parts[:5]
    ncpu = int(parts[5]) if len(parts) > 5 and parts[5].isdigit() else 0
    base = j.split(".")[0]
    if "_" not in base:
        continue
    idx = int(base.split("_")[1])
    r = rows.setdefault(idx, {"el": 0, "cpu": 0.0, "rss": 0.0, "st": "", "ncpu": 0})
    if "." not in j:
        r["el"] = int(el); r["st"] = st; r["cpu"] = secs(cpu); r["ncpu"] = ncpu
    else:
        r["rss"] = max(r["rss"], gb(rss))
os.makedirs(W, exist_ok=True)
with open(W / "runtime_national_run.csv", "w") as o:
    o.write("idx,elapsed_s,cpu_s,maxrss_gb,state\n")
    for i in sorted(rows):
        r = rows[i]; o.write("%d,%d,%.0f,%.2f,%s\n" % (i, r["el"], r["cpu"], r["rss"], r["st"]))
el = sorted(r["el"] / 60 for r in rows.values()); rs = sorted(r["rss"] for r in rows.values())
q = lambda v, p: v[int(p * (len(v) - 1))]
print("tasks", len(rows), "states", {x: sum(1 for r in rows.values() if r["st"] == x) for x in set(r["st"] for r in rows.values())})
print("elapsed min: median %.1f IQR %.1f-%.1f max %.1f" % (s.median(el), q(el, .25), q(el, .75), max(el)))
print("maxrss GB: median %.1f max %.1f" % (s.median(rs), max(rs)))
print("CPU hours total %.0f" % (sum(r["cpu"] for r in rows.values()) / 3600))
if all(r["ncpu"] for r in rows.values()):
    print("allocated core-hours %.0f (elapsed time x allocated cores)" % (sum(r["el"] * r["ncpu"] for r in rows.values()) / 3600))
