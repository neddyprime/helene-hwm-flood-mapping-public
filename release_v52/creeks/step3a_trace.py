# Usage: step3a_trace.py <basin>. Run after step3_network.py and before step3b.
# Replaces each creek line from step 3 with one continuous path along the lowest ground in the 3 ft lidar, within 150 ft of the
# step 3 line. Larger creeks are traced first, and a tributary is joined to the traced line of the creek it enters.
# Changes only ..\work\<basin>\NonFIS_inputs.gpkg and network.json (lengths); writes trace_check.csv.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); from basins import cfg; C = cfg(sys.argv[1])
import csv, json, os
import numpy as np
from osgeo import gdal, ogr
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
import shapely.geometry as sg
gdal.UseExceptions(); ogr.UseExceptions(); W = C["W"]; CORR, KER, TOL, JOIN = 150.0, 9, 1.5, 30.0
dem = gdal.Open(os.path.join(W, "terrain_nonfis.vrt")); g = dem.GetGeoTransform(); c = g[1]
src = ogr.Open(os.path.join(W, "NonFIS_inputs.gpkg"), 1); lay = src.GetLayerByName("nonfis_streams")
L = {f.GetField("SEGNAME"): (np.array(f.GetGeometryRef().GetPoints())[:, :2], f.GetField("da_sqmi")) for f in lay}
def length(P): return float(np.hypot(*np.diff(P, axis=0).T).sum())
def dens(P, d):
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; t = np.append(np.arange(0, s[-1], d), s[-1]); return np.c_[np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])]
def smooth(Q, k):
    if len(Q) < k: return Q
    h = k // 2; S = np.c_[[np.convolve(np.pad(Q[:, t], h, mode="edge"), np.ones(k) / k, "valid") for t in (0, 1)]].T; S[0], S[-1] = Q[0], Q[-1]; return S
def trace(P, start):
    D = dens(P, 10.0); lo_, hi_ = np.minimum(D.min(0), start) - CORR - 10, np.maximum(D.max(0), start) + CORR + 10
    c0, r0 = max(int((lo_[0] - g[0]) / c), 0), max(int((g[3] - hi_[1]) / c), 0); c1, r1 = min(int((hi_[0] - g[0]) / c) + 1, dem.RasterXSize), min(int((g[3] - lo_[1]) / c) + 1, dem.RasterYSize)
    a = dem.ReadAsArray(c0, r0, c1 - c0, r1 - r0).astype(np.float32); a[(a < 100) | (a > 9000)] = np.nan; R, K = a.shape
    q = np.ones((R, K), bool); q[np.clip(((g[3] - D[:, 1]) / c - r0).astype(int), 0, R - 1), np.clip(((D[:, 0] - g[0]) / c - c0).astype(int), 0, K - 1)] = False
    rr, cc = np.nonzero((distance_transform_edt(q) * c <= CORR) & np.isfinite(a)); z = a[rr, cc]; XY = np.c_[g[0] + (c0 + cc + .5) * c, g[3] - (r0 + rr + .5) * c]; _, st = cKDTree(D).query(XY)
    lo = np.full(len(D), np.inf); np.minimum.at(lo, st, z); lo[~np.isfinite(lo)] = np.nan; i = np.arange(len(lo)); lo = np.interp(i, i[np.isfinite(lo)], lo[np.isfinite(lo)])
    lo = np.array([np.median(lo[max(j - 5, 0):j + 6]) for j in i]); lo = np.minimum.accumulate(lo[::-1])[::-1]       # reference bed: never lower going upstream
    cost = .05 + np.clip(z - lo[st], 0, 30) ** 2; idx = -np.ones((R, K), np.int64); idx[rr, cc] = np.arange(len(rr)); I, J, V = [], [], []
    for dr, dc, d in ((0, 1, 1), (1, 0, 1), (1, 1, 1.4142), (1, -1, 1.4142)):
        r2, c2 = rr + dr, cc + dc; u = np.nonzero((r2 < R) & (c2 >= 0) & (c2 < K))[0]; w = idx[r2[u], c2[u]]; u, w = u[w >= 0], w[w >= 0]; I.append(u); J.append(w); V.append(d * (cost[u] + cost[w]) / 2)
    G = coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(len(rr),) * 2).tocsr()
    s0 = int(np.argmin(np.hypot(*(XY - start).T))); e = np.nonzero(np.hypot(*(XY - P[-1]).T) <= 75)[0]; s1 = int(e[np.argmin(z[e])]) if len(e) else int(np.argmin(np.hypot(*(XY - P[-1]).T)))
    _, pre = dijkstra(G, directed=False, indices=s0, return_predecessors=True); p, j = [s1], s1
    while pre[j] >= 0: j = pre[j]; p.append(j)
    return XY[p[::-1]] if p[-1] == s0 else None
new, rows, raw = {}, [], {5: 0, 9: 0, 15: 0, 25: 0}
for name, (P, da) in sorted(L.items(), key=lambda t: -t[1][1]):
    par = min(((sg.LineString(L[k][0]).distance(sg.Point(P[0])), k) for k in new), default=(1e9, None)); start = P[0]; join = par[0] <= JOIN
    if join: pl = sg.LineString(new[par[1]]); start = np.array(pl.interpolate(pl.project(sg.Point(P[0]))).coords[0])
    Q = trace(P, start)
    if Q is None: print("  no continuous terrain, line kept:", name); new[name] = P; continue
    if join:                                                              # leave the larger creek where the two channels separate
        n = [i for i, q in enumerate(Q) if pl.distance(sg.Point(q)) <= 6.0]
        if n and n[-1] < len(Q) - 10: Q = Q[n[-1]:]; q = pl.interpolate(pl.project(sg.Point(Q[0]))).coords[0]; Q = np.vstack([q, Q])
    else: Q = np.vstack([P[0], Q])
    for k in raw: raw[k] += length(smooth(Q, k))
    S = np.array(sg.LineString(smooth(Q, KER)).simplify(TOL).coords); new[name] = S
    d = cKDTree(dens(S, 5.0)).query(dens(P, 25.0))[0]; w = int(np.argmax(d)); X = dens(P, 25.0)[w]
    rows.append(dict(stream=name, da_sqmi=round(da, 2), old_ft=round(length(P)), new_ft=round(length(S)), shift_median_ft=round(float(np.median(d))), shift_p90_ft=round(float(np.percentile(d, 90))), shift_max_ft=round(float(d.max())), max_x=round(X[0]), max_y=round(X[1]), joins=par[1] if join else ""))
for ln in ("streams", "nonfis_streams"):
    l = src.GetLayerByName(ln); l.ResetReading(); todo = [f for f in l if f.GetField("source") == "DEM"]
    for f in todo:
        h = ogr.Geometry(ogr.wkbLineString); [h.AddPoint_2D(float(x), float(y)) for x, y in new[f.GetField("SEGNAME")]]; f.SetGeometry(h); l.SetFeature(f)
src = None; p = os.path.join(W, "network.json"); N = json.load(open(p)); [r.update(length=round(length(new[r["name"]]))) for r in N]; json.dump(N, open(p, "w"), indent=1)
with open(os.path.join(W, "trace_check.csv"), "w", newline="") as fh: w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
print(C["key"], "traced", len(rows), "of", len(L), "| miles", round(sum(length(v[0]) for v in L.values()) / 5280, 1), "->", round(sum(length(v) for v in new.values()) / 5280, 1), "| miles by smoothing window (cells)", {k: round(v / 5280, 1) for k, v in raw.items()})
for r in sorted(rows, key=lambda r: -r["shift_max_ft"])[:6]: print("  ", r)
sys.stdout.flush(); os._exit(0)
