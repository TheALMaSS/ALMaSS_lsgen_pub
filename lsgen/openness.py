"""Field openness computed exactly as ALMaSS does it.

Re-implements Landscape::CalculateOpenness, Landscape::CalculateFieldOpennessAllCells and
Landscape::LineHighTest (github.com/TheALMaSS/ALMaSS_pub, Landscape/Landscape.cpp), so the
Openness column of the polyref equals what ALMaSS would compute itself with MAP_CALC_OPENNESS = true.

For every polygon of a scored type (almass_rules.OPENNESS_TYPES; all others get 0):
- sample cells (ax, ay) every 10 m over the polygon's bounding box, ax = minX, minX+10, ... <= maxX
  (likewise ay), keeping those whose map value is the polygon;
- from each sample cell cast 90 directions with offset (x from -1 to +1 in steps of 1/45, y = -1) and
  90 with (x = +1, y from +1 down in steps of 1/45), each both ways; d = min(the two ways); the cell's
  value is the minimum over directions; the polygon's openness is the maximum over its sample cells;
  a polygon that no sample cell hits gets 0;
- along a ray, step counter = 1, 2, ...; position = (int)(c + offset * counter) (C truncation);
  stop and return counter at the map border (x < 1, x >= width-2, y < 1, y >= height-2) or on a road or
  hedge bank cell; if the cell is tall, remember counter and, if the next cell along the ray is tall too,
  return the remembered counter.
The offsets are accumulated in double precision in the same order as the C++ code.
"""
import numpy as np
from numba import njit, prange

from almass_rules import OPENNESS_TYPES, TALL_TYPES, RAY_STOP_TYPES

CLASS_OPEN, CLASS_TALL, CLASS_STOP = 0, 1, 2


@njit(cache=True)
def _line_high_test(cls, width, height, cx, cy, offx, offy):
    d1 = -1
    counter = 1
    while True:
        x = int(cx + offx * counter)
        y = int(cy + offy * counter)
        if x < 1 or x >= width - 2 or y < 1 or y >= height - 2:
            return counter
        c = cls[y, x]
        if c == CLASS_STOP:
            return counter
        if c == CLASS_TALL:
            x2 = int(cx + offx * (counter + 1))
            y2 = int(cy + offy * (counter + 1))
            d1 = counter
            if cls[y2, x2] == CLASS_TALL:
                return d1
        counter += 1


@njit(cache=True)
def _point_openness(cls, width, height, cx, cy, maxextent):
    dline = maxextent
    offx = -1.0
    offy = -1.0
    dx = 1.0 / 45.0
    dy = 0.0
    for _ in range(90):
        d1 = _line_high_test(cls, width, height, cx, cy, offx, offy)
        d2 = _line_high_test(cls, width, height, cx, cy, 0.0 - offx, 0.0 - offy)
        d = d1
        if d1 > d2:
            d = d2
        if dline > d:
            dline = d
        offx = offx + dx
        offy = offy + dy
    offx = 1.0
    offy = 1.0
    dy = 0.0 - dx
    dx = 0.0
    for _ in range(90):
        d1 = _line_high_test(cls, width, height, cx, cy, offx, offy)
        d2 = _line_high_test(cls, width, height, cx, cy, 0.0 - offx, 0.0 - offy)
        d = d1
        if d1 > d2:
            d = d2
        if dline > d:
            dline = d
        offx = offx + dx
        offy = offy + dy
    return dline


@njit(parallel=True, cache=True)
def _all_points(cls, width, height, px, py, maxextent):
    out = np.empty(px.shape[0], dtype=np.int64)
    for i in prange(px.shape[0]):
        out[i] = _point_openness(cls, width, height, px[i], py[i], maxextent)
    return out


def bounding_boxes(lsb, n_poly):
    """Min/max column (x) and row (y) of every polygon id, from the map itself."""
    minx = np.full(n_poly, np.iinfo(np.int64).max, np.int64); maxx = np.full(n_poly, -1, np.int64)
    miny = np.full(n_poly, np.iinfo(np.int64).max, np.int64); maxy = np.full(n_poly, -1, np.int64)
    h, w = lsb.shape
    cols = np.arange(w, dtype=np.int64)
    for r in range(h):
        row = lsb[r]
        # first and last column of each id in this row
        order = np.argsort(row, kind='stable')
        ids = row[order]
        starts = np.r_[0, np.flatnonzero(np.diff(ids)) + 1]
        ends = np.r_[starts[1:] - 1, len(ids) - 1]
        u = ids[starts]
        np.minimum.at(minx, u, cols[order[starts]])
        np.maximum.at(maxx, u, cols[order[ends]])
        np.minimum.at(miny, u, r)
        np.maximum.at(maxy, u, r)
    return minx, maxx, miny, maxy


def compute_openness(lsb, polytype_by_id, maxextent=None):
    """Openness per polygon id (int array of length n_poly), ALMaSS method.

    lsb: (height, width) int array of polygon ids 0..n_poly-1.
    polytype_by_id: int array, numeric TOLE of each polygon id.
    maxextent: initial line length; ALMaSS uses the landscape's larger dimension (m_maxextent).
    """
    h, w = lsb.shape
    n_poly = len(polytype_by_id)
    if maxextent is None:
        maxextent = max(w, h)
    pt = np.asarray(polytype_by_id)
    cls_of_id = np.zeros(n_poly, np.uint8)
    cls_of_id[np.isin(pt, list(TALL_TYPES))] = CLASS_TALL
    cls_of_id[np.isin(pt, list(RAY_STOP_TYPES))] = CLASS_STOP
    cls = cls_of_id[lsb]
    scored = np.isin(pt, list(OPENNESS_TYPES))
    openness = np.zeros(n_poly, np.int64)
    if not scored.any():
        return openness
    minx, maxx, miny, maxy = bounding_boxes(lsb, n_poly)
    pts_x, pts_y, pts_id = [], [], []
    for pid in np.flatnonzero(scored):
        if maxx[pid] < 0:
            continue
        xs = np.arange(minx[pid], maxx[pid] + 1, 10)
        ys = np.arange(miny[pid], maxy[pid] + 1, 10)
        sub = lsb[np.ix_(ys, xs)] == pid
        yy, xx = np.nonzero(sub)
        if len(yy):
            pts_x.append(xs[xx]); pts_y.append(ys[yy]); pts_id.append(np.full(len(yy), pid))
    if not pts_x:
        return openness
    px = np.concatenate(pts_x).astype(np.int64)
    py = np.concatenate(pts_y).astype(np.int64)
    pid = np.concatenate(pts_id).astype(np.int64)
    d = _all_points(cls, w, h, px, py, int(maxextent))
    np.maximum.at(openness, pid, d)
    return openness
