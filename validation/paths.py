"""Paths and readers shared by the validation scripts.

Environment:
  LSGEN_DATA      data folder of the pipeline (inputs/, outputs/part2/ATTR, outputs/part3; inputs/README.md)
  VALIDATION_DIR  folder with the reference data (arcgis/, basemap04/) and for the results
"""
import csv
import gzip
import os
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("LSGEN_DATA", "data"))
INPUTS = DATA / "inputs"
FARM_CLASSIFICATION = DATA / "outputs" / "farm_classification"
PART2_ATTR = DATA / "outputs" / "part2" / "ATTR"
PART3 = DATA / "outputs" / "part3"
W = Path(os.environ.get("VALIDATION_DIR", "validation_out"))
RUNS = REPO / "config" / "dk" / "runs.csv"


def extents():
    """Landscape name -> (xmin, xmax, ymin, ymax) from config/dk/runs.csv, in file order."""
    with open(RUNS, newline="", encoding="utf-8") as f:
        return {r["ls_name"]: tuple(int(r[k]) for k in ("xmn", "xmx", "ymn", "ymx")) for r in csv.DictReader(f)}


def tole_names():
    """Element type number -> short name (config/dk/TOLE_list.csv without the 'tole_' prefix)."""
    with open(REPO / "config" / "dk" / "TOLE_list.csv", newline="", encoding="utf-8-sig") as f:
        return {int(r["TOLE_NO"]): r["TOLE_NAME"].removeprefix("tole_") for r in csv.DictReader(f, delimiter=";")}


def read_polyref(ls, folder=None):
    """Rows of <ID>_polyref.txt as dicts of int (header line 3)."""
    L = open(Path(folder or PART3) / f"{ls}_polyref.txt").read().split("\n")
    n = int(L[1].split()[0]); h = L[2].split()
    return [dict(zip(h, map(int, r.split()))) for r in L[3:3 + n] if len(r.split()) >= len(h)]


def read_lsb(ls, folder=None):
    """The polygon map of <ID>.lsb.gz as a (rows, cols) int32 array."""
    with gzip.open(Path(folder or PART3) / f"{ls}.lsb.gz", "rb") as f:
        f.read(12); w, h = np.frombuffer(f.read(8), "<i4")
        return np.frombuffer(f.read(), "<i4").reshape(h, w)
