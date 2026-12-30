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
SD = {r["hwm_id"]: float(r["da_sqmi"]) for r in csv.DictReader(open(C51.RESULTS + r"\_v5_runs\NoFIS_Prototype\Stage_Calibration.csv", encoding="utf-8-sig")) if r["da_sqmi"]}
U, UA, RA = set(), {}, {}
for b in ("NOL","PIG","FB","WAT","TUC"):                # watershed area at each unstudied-creek mark: from the typical height used there (trend minus bare channel)
    M = {r["hwm_id"]: r for r in csv.DictReader(open(K + rf"\outputs\{b}\Marks.csv", encoding="utf-8-sig"))}; U |= set(M)
    T = {str(f.GetField("hwm_id")): f.GetField("fis_wse") for f in LY(K + rf"\work\{b}\runs\thalweg\HWM_Residuals.gpkg")}
    import re; nm = lambda a: re.sub(r"creek|branch|river|fork|[^a-z0-9]", "", str(a).lower().split("#")[0]); n = {nm(f.GetField("SEGNAME")): f.GetField("da_sqmi") for f in (lambda d: (_KEEP.append(d), d.GetLayerByName("streams"))[1])(ogr.Open(K + rf"\work\{b}\NonFIS_inputs.gpkg"))}
    for f in LY(K + rf"\work\{b}\runs\prof\HWM_Residuals.gpkg"):
        i = str(f.GetField("hwm_id")); w = f.GetField("fis_wse")
        if i in M and w is not None and T.get(i) is not None and w > T[i]: UA[i] = float(np.exp((np.log((w - T[i]) / 1.0887538685648146) - 1.9344502514199466) / 0.19631293822526374)); RA[i] = n.get(nm(M[i]["mapped_as"]))
u = np.array(list(UA.values())); print("unstudied marks with an area", len(u), "of", len(U), "| 0-10-50-90-95-100%:", np.percentile(u, [0, 10, 50, 90, 95, 100]).round(2))
c = [(UA[i], RA[i]) for i in UA if RA[i]]; print(len(c)); len(c) and print("check against the stream's own area (mouth), ratio 10-50-90%:", np.percentile([a / b for a, b in c], [10, 50, 90]).round(2), len(c))
Z = []
for b in ("NOL","PIG","FB","WAT"):
    for f in LY(S + rf"\hid_{b}\HWM_Residuals.gpkg"):
        r = f.items(); i = str(r["hwm_id"])
        if i in U or r["residual"] is None or str(r["quality"]).startswith(("ALTH", "At")) or SD.get(i, 999) >= 22: continue
        Z.append((b, r["path"], r["station"], r["residual"], r["sigma"] ** 2, SD[i]))
E = [0, 1, 2, 5, 10, 22, 87, 1e9]; za = np.array([x[5] for x in Z]); print("size bins", E[:-1], "unstudied", np.histogram(u, E)[0], "studied (<22)", np.histogram(za, E)[0])
def grp(rows):
    Q = {}
    for x in rows: Q.setdefault(x[:2], []).append(x[2:5])
    return [tuple(np.array(sorted(x)).T) for x in Q.values()]
def ro(gs): h, d = pairs(gs); return [(round(a), round(g, 1), c) for a, g, c in ns["fit_power_variogram"](h, d, ml)[1]]
def line(lab, add):
    gs = A + add; x, _ = fitexp(gs); print(f"{lab}: added marks {sum(len(g[0]) for g in add)} pairs {int((pairs(gs)[0] <= ml).sum())} nugget {x.c_micro+me:.2f} sill {x.c_micro+me+x.p:.2f} range {x.r} | unstudied marks: {rep(A, x)}"); return x
# Use every studied pair, weighted so the studied marks carry the same mix of watershed sizes as the unstudied marks. No random sample of marks,
# which would break up most of the close pairs.
NT = {r["hwm_id"] for r in csv.DictReader(open(C51.RESULTS + r"\_v5_runs\NoFIS_Prototype\Stage_Calibration.csv", encoding="utf-8-sig")) if r["thalweg"] in ("", "nan")}
ZI = []
for b in ("NOL","PIG","FB","WAT"):
    for f in LY(S + rf"\hid_{b}\HWM_Residuals.gpkg"):
        r = f.items(); i = str(r["hwm_id"])
        if i in U or r["residual"] is None or str(r["quality"]).startswith(("ALTH", "At")) or SD.get(i, 999) >= 22: continue
        ZI.append(i)
assert len(ZI) == len(Z); drop = [x for i, x in zip(ZI, Z) if i in NT]; Z = [x for i, x in zip(ZI, Z) if i not in NT]; za = np.array([x[5] for x in Z]); print("dropped, no lidar channel:", len(drop), "of which residual within 15 ft:", sum(abs(x[3]) <= 15 for x in drop), "| kept", len(Z), "under 5 sq mi", (za < 5).sum(), "| unstudied under 5 sq mi", (u < 5).sum(), "of", len(u))
hu = np.histogram(u, E[:6])[0] / len(u); hz = np.histogram(za, E[:6])[0] / len(za); W = hu / hz; print("weight per size bin", W.round(2)); X = [x + (W[np.searchsorted(E, x[5], side="right") - 1],) for x in Z]
big = [x for x in X if abs(x[3]) > 15]; print("studied marks with a residual over 15 ft:", len(big), [(x[0], x[1], round(x[3], 1)) for x in big][:14])
def gw(rows):
    Q = {}
    for x in rows: Q.setdefault(x[:2], []).append((x[2], x[3], x[4], x[6]))
    return [tuple(np.array(sorted(x)).T) for x in Q.values()]
def pw(gs):
    h, d, w = [], [], []
    for g in gs:
        s, r = g[0], g[1]; q = g[3] if len(g) > 3 else np.ones(len(s))
        for i in range(len(s)): h += list(np.abs(s[i + 1:] - s[i])); d += list(r[i + 1:] - r[i]); w += list(np.sqrt(q[i] * q[i + 1:]))
    h, d, w = map(np.array, (h, d, w)); m = h <= ml; return h[m], d[m], w[m]
ED = np.array([0, 100, 200, 400, 800, 1600, 3000, 5001.])
def wbins(gs):
    h, d, w = pw(gs); o = []
    for a, b in zip(ED[:-1], ED[1:]):
        m = (h >= a) & (h < b)
        if m.sum() < 8: continue
        n = w[m].sum() ** 2 / (w[m] ** 2).sum(); g = (np.average(np.sqrt(np.abs(d[m])), weights=w[m]) ** 4) / (0.457 + 0.494 / n) / 2; o.append((np.average(h[m], weights=w[m]), g, n))
    return np.array(o)
def fw(gs, on=None, nug=True):
    H, g, n = wbins(gs).T; w = n / np.maximum(g, 1e-6) ** 2; best = None
    for r in (100, 200, 300, 500, 800, 1200, 2000, 3000, 5000):
        x = 1 - np.exp(-3 * H / r); Y = np.c_[np.ones_like(H), x]; co = np.linalg.lstsq(Y * np.sqrt(w)[:, None], g * np.sqrt(w), rcond=None)[0]; c0, p = co
        if c0 < me: c0 = me; p = float((w * x * (g - me)).sum() / (w * x * x).sum())
        if p <= 0: continue
        e = float((w * (g - c0 - p * x) ** 2).sum())
        if best is None or e < best[0]: best = (e, p, r, c0)
    _, p, r, c0 = best; cm = min(ns["NUGGET_CANDIDATES"], key=lambda c: nl(SA, Exp(c, p, r))[0]) if nug else c0 - me; return Exp(cm, p, r)
SA = scr(A, v); B = gw(X); keep = gw([x for x in X if abs(x[3]) <= 15]); one = [g[:3] for g in B]
for lab, gs in (("unstudied only", A), ("all added, equal weight", A + one), ("added, weighted to matching sizes", A + B), ("same, without residuals over 15 ft", A + keep), ("studied weighted, alone", B)):
    x = fw(gs); h, d, w = pw(gs); print(f"{lab}: pairs {len(h)} effective {w.sum()**2/(w**2).sum():.0f} nugget {x.c_micro+me:.2f} sill {x.c_micro+me+x.p:.2f} range {x.r} | {rep(A, x)}"); print("   ", [(round(a), round(b, 1), round(c)) for a, b, c in wbins(gs)])
    if lab.startswith("added"): json.dump({"model": "power", "c0": x.c_micro + me, "b": x.p, "a": float(x.r), "mean_err_var": me, "fitted_on": "test", "n_pairs": len(h), "classes": {c: {"c0": x.c_micro + me, "b": x.p, "a": float(x.r), "mean_err_var": me} for c in "012"}}, open(S + r"\lid_vario.json", "w"))
rng = np.random.default_rng(4); o = []
for _ in range(60): x = fw([A[i] for i in rng.integers(0, len(A), len(A))] + [B[i] for i in rng.integers(0, len(B), len(B))], nug=False); o.append((x.c_micro + me, x.c_micro + me + x.p, x.r))
o = np.array(o); print("resampling streams (least-squares nugget) 10-50-90%:", [np.percentile(o[:, j], [10, 50, 90]).round(2).tolist() for j in range(3)]); sys.stdout.flush(); os._exit(0)