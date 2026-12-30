# Quality checks approved by the author, on the v5.2 profiles (t5). Nothing here changes a map.
#  1 flood-study input: 1% level rising downstream     2 steep streams: marks where 100 ft of station is worth over 1 ft of 1% level (flag only)
#  4 whole reaches held out: every mark within D ft along the stream is left out too     5 stated uncertainty by basin, slope, stream size, quality and SD
#  6 mapped water surface: rises downstream, and jumps away from a structure.     Writes ..\..\Quality_Checks\*.csv
import release_config as C51
import csv, json, math, os, sys
import numpy as np
from osgeo import ogr
ogr.UseExceptions(); W = C51.W; B = os.path.dirname(W); O = B + r"\Quality_Checks"; os.makedirs(O, exist_ok=True); FT = .3048006
sys.path.insert(0, C51.REPO); import Helene_WSE_Kriging_v5 as K
NAME = {"FrenchBroad": "French Broad", "Nolichucky": "Nolichucky", "Pigeon": "Pigeon", "TuckasegeeOconaluftee": "Tuckasegee", "WataugaElk": "Watauga/Elk", "LittleTennessee": "Little Tennessee"}
def save(n, h, r):
    with open(rf"{O}\{n}.csv", "w", newline="", encoding="utf-8-sig") as fh: w = csv.writer(fh); w.writerow(h); w.writerows(r)
fl = lambda v: float(v) if v not in ("", "nan", None) else np.nan
M, C1, C2, C6, held = [], [], [], [], {}; DS = (0, 500, 1000, 2500, 5000)
for b, nm in NAME.items():
    run = rf"{W}\runs\{b}_t5_profiles"; P = {}
    for r in csv.DictReader(open(run + r"\Profiles.csv")): P.setdefault(r["path"], []).append([fl(r[k]) for k in ("station", "fis_wse", "residual", "sd", "wse")] + [r["mapped"] == "True", int(float(r["domain"]))])
    P = {k: np.array(v, float) for k, v in P.items()}; T = {r["path"]: r for r in csv.DictReader(open(run + r"\Path_Summary.csv"))}; S = {}
    for r in csv.DictReader(open(run + r"\Structures.csv")): S.setdefault(r["path"], []).append((fl(r["s_dn"]), fl(r["s_up"])))
    j = json.load(open(run + r"\Variogram_Model.json")); vg = K.PowerVariogram(j["c0"], j["b"], j["a"], j["mean_err_var"]); lat = j.get("lateral_c") or 0
    for k, a in P.items():           # 1 and 6: stations grow upstream, so a level should not fall with station
        if T[k]["trend"] != "FIS": continue
        for col, L, tol in ((1, C1, .1), (4, C6, .5)):
            m = np.isfinite(a[:, col]) & ((a[:, 5] > 0) | (col == 1)); q = a[m]
            if len(q) < 2: continue
            top = np.maximum.accumulate(q[:, col]); d = top - q[:, col]; bad = np.flatnonzero(d > tol)
            for g in np.split(bad, np.flatnonzero(np.diff(bad) > 1) + 1):
                if len(g): i = g[d[g].argmax()]; L.append([nm, T[k]["stream_name"], k, round(q[g[0], 0]), round(q[g[-1], 0]), round(d[i] * FT, 2), round(d[i], 2), "rise in the downstream direction"])
        q = a[(a[:, 5] > 0) & np.isfinite(a[:, 2])]
        if len(q) > 1:               # jump of the residual within 25 ft, over 1 ft, more than 300 ft from any structure
            d = np.diff(q[:, 2]); s = q[1:, 0]
            for i in np.flatnonzero((abs(d) > 1) & (np.diff(q[:, 0]) <= 30)):
                if not any(x - 300 <= s[i] <= y + 300 for x, y in S.get(k, [])): C6.append([nm, T[k]["stream_name"], k, round(q[i, 0]), round(s[i]), round(d[i] * FT, 2), round(d[i], 2), "jump away from a structure"])
    D = ogr.Open(run + r"\HWM_Residuals.gpkg"); G = {}
    for f in D.GetLayer(0):
        r = f.items()
        if r["used"] and r["residual"] is not None and r["path"] in P: G.setdefault(r["path"], []).append(r)
    for k, q in G.items():
        a = P[k]; st = np.array([r["station"] for r in q]); re = np.array([r["residual"] for r in q]); er = np.array([r["sigma"] ** 2 + lat * (r["dist_cl"] or 0) for r in q])
        ix = np.abs(a[None, :, 0] - st[:, None]).argmin(1); dom = a[ix, 6]; ok = np.isfinite(a[:, 1])
        for i, r in enumerate(q):
            z = np.interp([st[i] - 500, st[i] + 500], a[ok, 0], a[ok, 1]) if ok.sum() > 1 else [np.nan, np.nan]; slope = (z[1] - z[0]) / 1000
            if r["loo_z"] is None: continue
            M.append(dict(b=nm, q=r["quality"], e=r["loo_err"], z=r["loo_z"], sd=r["loo_sd"], slope=slope * 5280, id=r["hwm_id"], path=k, st=st[i], n=len(q)))
            if slope * 100 > 1: C2.append([nm, r["hwm_id"], T[k]["stream_name"], round(st[i]), round(slope * 1000, 1), round(slope * 100, 2), round(r["loo_err"] * FT, 2), round(r["loo_z"], 2)])
            for d_ in DS:
                m = (np.abs(st - st[i]) > d_) & (dom == dom[i]); m[i] = False
                if not m.any(): continue
                p, v = K.krige_local(st[m], re[m], er[m], np.array([st[i]]), vg, 15); side = (st[m] < st[i]).any() and (st[m] > st[i]).any()
                held.setdefault(d_, {})[b, r["hwm_id"]] = (re[i] - p[0], math.sqrt(v[0] + er[i]), r["loo_err"], side, math.sqrt(v[0]))
save("1_Flood_study_input", ["Basin", "Stream", "Path", "From station, ft", "To station, ft", "Largest step, m", "Largest step, ft", "Type"], C1); save("2_Steep_streams_marks", ["Basin", "Mark", "Stream", "Station, ft", "Slope of 1% level, m per km", "Change per 100 ft of station, ft", "Error, m", "Error in SD"], C2); save("6_Mapped_surface", ["Basin", "Stream", "Path", "From station, ft", "To station, ft", "Largest step, m", "Largest step, ft", "Type"], C6)
# 4
e0 = held[0]; x = np.array([(v[0], v[2]) for v in e0.values()]); print("test of the hold-out code against the mapping code: correlation %.4f, median difference %.3f ft, 95th percentile %.3f ft, RMSE %.3f and %.3f" % (np.corrcoef(x.T)[0, 1], np.median(abs(x[:, 0] - x[:, 1])), np.percentile(abs(x[:, 0] - x[:, 1]), 95), *np.sqrt((x ** 2).mean(0))))
common = set.intersection(*(({i for i, v in held[d].items() if v[3]}) for d in DS)); R4 = []
for d in DS:
    for lab, F in (("all predicted marks, marks on both sides", lambda i, v: i in common), ("where the map would still be standard (SD at most 0.6 m)", lambda i, v: i in common and v[4] <= 2)):
        v = np.array([v[:2] for i, v in held[d].items() if F(i, v)])
        if len(v): R4.append([round(d * FT), d, lab, len(v), round(float(np.sqrt((v[:, 0] ** 2).mean())) * FT, 2), round(float(np.median(abs(v[:, 0]))) * FT, 2), round(float((abs(v[:, 0]) <= 1.96 * v[:, 1]).mean()), 3), round(float(np.median(v[:, 1])) * FT, 2)])
save("4_Reaches_held_out", ["Marks left out on each side, m", "ft", "Marks counted", "Marks", "RMSE, m", "Median error, m", "Inside 95% range", "Median predicted SD, m"], R4)
# 5
def rng(k, c, n): return [(f"{n} {'under' if i == 0 else 'from'} {c[i] if i == 0 else c[i - 1]}" + (f" to {c[i]}" if 0 < i < len(c) else ""), (lambda r, lo=(-1e9 if i == 0 else c[i - 1]), hi=(1e9 if i == len(c) else c[i]): lo <= r[k] < hi)) for i in range(len(c) + 1)]
GR = [("All", lambda r: True)] + [(n, lambda r, n=n: r["b"] == n) for n in NAME.values()] + [(q, lambda r, q=q: (r["q"] or "").lower() == q.lower()) for q in ("Excellent", "Good", "Fair", "Poor", "Very Poor")] + rng("slope", (10, 25, 50, 100), "Slope, ft per mile:") + rng("sd", (1, 1.5, 2, 2.5), "Predicted SD, ft:"); R5 = []
for n, f in GR:
    q = [r for r in M if f(r)]
    if q: e, z = np.array([r["e"] for r in q]), np.array([r["z"] for r in q]); R5.append([n, len(q), round(float((abs(z) <= 1.96).mean()), 3), round(float((abs(z) <= 1).mean()), 3), round(float(np.sqrt((e ** 2).mean())) * FT, 2), round(float(np.median(abs(e))) * FT, 2), round(float(e.mean()) * FT, 2)])
save("5_Stated_uncertainty", ["Group", "Marks", "Inside 95% range", "Inside 1 SD", "RMSE, m", "Median error, m", "Mean error, m"], R5)
from collections import Counter
print("1 input rises:", len(C1), Counter(r[0] for r in C1), "largest", sorted(C1, key=lambda r: -r[6])[:6]); print("2 steep marks:", len(C2), "of", len(M)); print("6 surface:", Counter((r[0], r[7]) for r in C6)); print("  largest", sorted(C6, key=lambda r: -abs(r[6]))[:12])
for r in R4 + R5: print(" | ".join(map(str, r)))
sys.stdout.flush(); os._exit(0)
