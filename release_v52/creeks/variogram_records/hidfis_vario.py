"""Test only. Variogram fitted to marks on creeks with no flood study, all basins together, with the v5 fitting functions.
Writes own_vario.json in the scratch folder. Reads the current profile runs only."""
import ast, csv, json, math, os, sys
import numpy as np
from osgeo import ogr
_KEEP = []
def LY(p):
    d = ogr.Open(p); _KEEP.append(d); return d.GetLayer(0)
S = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 2)); import release_config as C51; K = C51.RESULTS + r"\_Development\NonFIS_Creeks_Traced_20261228"
src = open(K + r"\code\Helene_WSE_Kriging_v5_nonfis.py", encoding="utf-8").read(); ns = {"np": np, "math": math}; want = {"PowerVariogram", "fit_power_variogram", "krige", "loo", "loo_scores", "select_nugget"}
for n in ast.parse(src).body:
    if (isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name in want) or (isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "NUGGET_CANDIDATES" for t in n.targets)): exec(compile(ast.Module([n], []), "v5", "exec"), ns)
J = json.load(open(K + r"\work\FB\runs\prof\run_signature.json"))["params"]; k, zx, ml = int(float(J["krige_k"])), float(J["z_exclude"]), float(J["max_lag"]); print("k", k, "z_exclude", zx, "max lag", ml, "nugget candidates", ns["NUGGET_CANDIDATES"])
G = {}
for b in ("NOL", "PIG", "FB", "WAT"):
    M = {r["hwm_id"]: r for r in csv.DictReader(open(K + rf"\outputs\{b}\Marks.csv", encoding="utf-8-sig"))}; d = ogr.Open(K + rf"\work\{b}\runs\prof\HWM_Residuals.gpkg"); Q = {}
    for f in d.GetLayer(0):
        r = f.items(); i = str(r["hwm_id"])
        if i in M and r["path"] == M[i]["mapped_as"] and r["residual"] is not None and M[i]["quality"] != "ALTH": Q.setdefault(r["path"], []).append((r["station"], r["residual"], r["sigma"] ** 2))
    G[b] = [tuple(np.array(sorted(v)).T) for v in Q.values()]
def pairs(gs):
    h, d = [], []
    for s, r, e in gs:
        for i in range(len(s)): h += list(np.abs(s[i + 1:] - s[i])); d += list(r[i + 1:] - r[i])
    return np.array(h), np.array(d)
def fit(gs, show=False):
    h, d = pairs(gs); f, bins = ns["fit_power_variogram"](h, d, ml)
    if f is None: return None, bins, 0
    me = float(np.mean(np.concatenate([g[2] for g in gs]))); v, rows, n = ns["select_nugget"](gs, ns["PowerVariogram"](*f, me), me, k, zx); return v, bins, n
def score(gs, v):
    e, z = ns["loo_scores"](gs, v, k); return f"n {len(z)} RMSE {np.sqrt((e**2).mean()):.2f} within {100*(abs(z)<=1.96).mean():.0f}% rms z {np.sqrt((z**2).mean()):.2f}"
A = [x for g in G.values() for x in g]; h, d = pairs(A); v, bins, n = fit(A); me = v.c0 - v.c_micro
class Exp:                                             # bounded: gamma = c_micro + p (1 - exp(-3 h / rng)); sill = nugget + p
    def __init__(s, cm, p, r): s.c_micro, s.p, s.r = cm, p, r
    def gy(s, h): h = np.asarray(h, float); return np.where(h > 0, s.c_micro + s.p * (1 - np.exp(-3 * h / s.r)), 0.0)
def scr(gs, vg):                                       # same screening as v5: |z| > 4 under the pooled power model
    o = []
    for s, r, e in gs:
        if len(s) < 2: continue
        p, q = ns["loo"](s, r, e, v, k); m = np.abs((r - p) / np.sqrt(q)) <= zx; o.append((s[m], r[m], e[m]))
    return o
def nl(gs, vg):
    E, Q = [], []
    for s, r, e in gs:
        if len(s) < 2: continue
        p, q = ns["loo"](s, r, e, vg, k); E += list(r - p); Q += list(q)
    E, Q = np.array(E), np.array(Q); return float(np.mean(.5 * np.log(2 * np.pi * Q) + .5 * E ** 2 / Q)), E, Q
def fitexp(gs):
    h, d = pairs(gs); _, bn = ns["fit_power_variogram"](h, d, ml); H, g, c = map(np.array, zip(*bn)); w = c / np.maximum(g, 1e-6) ** 2; best = None
    for r in (100, 200, 300, 500, 800, 1200, 2000, 3000, 5000):
        X = np.c_[np.ones_like(H), 1 - np.exp(-3 * H / r)]; co = np.linalg.lstsq(X * np.sqrt(w)[:, None], g * np.sqrt(w), rcond=None)[0]; c0, p = max(co[0], me), co[1]
        if co[0] < me: p = float((w * X[:, 1] * (g - me)).sum() / (w * X[:, 1] ** 2).sum())
        if p <= 0: continue
        er = float((w * (g - c0 - p * X[:, 1]) ** 2).sum())
        if best is None or er < best[0]: best = (er, p, r, c0)
    _, p, r, c0 = best; q = scr(gs, v); cm = min(ns["NUGGET_CANDIDATES"], key=lambda c: nl(q, Exp(c, p, r))[0]); return Exp(cm, p, r), best
def rep(gs, vg): s_, E, Q = nl(gs, vg); z = E / np.sqrt(Q); return f"n {len(E)} within {100*(abs(z)<=1.96).mean():.0f}% median|z| {np.median(abs(z)):.2f} | screened log score {nl(scr(gs, vg), vg)[0]:.3f}"
DA = {(r["hwm_id"]): float(r["da_sqmi"]) for r in csv.DictReader(open(C51.RESULTS + r"\_v5_runs\NoFIS_Prototype\Stage_Calibration.csv", encoding="utf-8-sig")) if r["da_sqmi"]}
U = set()
for b in ("NOL","PIG","FB","WAT","TUC"): U |= {r["hwm_id"] for r in csv.DictReader(open(K + rf"\outputs\{b}\Marks.csv", encoding="utf-8-sig"))}
HG = {}; nn = 0
for b in ("NOL","PIG","FB","WAT"):
    Q = {}
    for f in LY(S + rf"\hid_{b}\HWM_Residuals.gpkg"):
        r = f.items(); i = str(r["hwm_id"])
        if i in U or r["residual"] is None or str(r["quality"]).startswith(("ALTH", "At")): continue
        if DA.get(i, 999) < 22: Q.setdefault(r["path"], []).append((r["station"], r["residual"], r["sigma"] ** 2)); nn += 1
    HG[b] = [tuple(np.array(sorted(x)).T) for x in Q.values()]
B = [x for g in HG.values() for x in g]
def binr(gs): h, d = pairs(gs); return [(round(a), round(g, 2), c) for a, g, c in ns["fit_power_variogram"](h, d, ml)[1]]
def desc(x, best): return f"nugget {x.c_micro+me:.2f} sill {x.c_micro+me+x.p:.2f} range {x.r}"
print("studied small-stream marks with FIS hidden", nn, "streams", len(B), "pairs", int((pairs(B)[0] <= ml).sum()), {b: sum(len(x[0]) for x in g) for b, g in HG.items()})
print("bins unstudied", binr(A)); print("bins studied, FIS hidden", binr(B)); print("bins together", binr(A + B)); R = {}
for lab, gs in (("unstudied only", A), ("studied hidden only", B), ("together", A + B)):
    x, best = fitexp(gs); R[lab] = x; pw, _, _ = fit(gs); print(lab, "| EXP", desc(x, best), "| tested on unstudied marks:", rep(A, x), "| FB", rep(G["FB"], x), "|| POWER", pw.describe(), rep(A, pw))
rng = np.random.default_rng(2)
for lab, base, add in (("unstudied only", A, None), ("together", A, B)):
    o = []
    for _ in range(25):
        gs = [base[i] for i in rng.integers(0, len(base), len(base))] + ([add[i] for i in rng.integers(0, len(add), len(add))] if add else [])
        try: x, _ = fitexp(gs); o.append((x.c_micro + me, x.c_micro + me + x.p, x.r))
        except Exception: pass
    o = np.array(o); print("resampling streams,", lab, "10-50-90%: nugget", np.percentile(o[:, 0], [10, 50, 90]).round(2), "sill", np.percentile(o[:, 1], [10, 50, 90]).round(2), "range", np.percentile(o[:, 2], [10, 50, 90]).round(0), len(o))
o = []
for _ in range(15):
    half = [B[i] for i in rng.permutation(len(B))[:len(B) // 2]]; x, _ = fitexp(A + half); o.append((x.c_micro + me, x.c_micro + me + x.p, x.r))
print("random half of the studied streams added: nugget, sill, range min-max", np.min(o, 0).round(2), np.max(o, 0).round(2)); sys.stdout.flush(); os._exit(0)