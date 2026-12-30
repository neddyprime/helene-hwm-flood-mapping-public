# Station comparison, cross-section spacing, structure spacing and junction gaps for the French Broad run of version 5.2. Repeats the profile step of the final run; writes nothing into the product.
import sys, os, io, json, pickle, contextlib, tempfile, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 1)); import release_config as C51; W = C51.W; SCR = W + r"\station_method"; os.makedirs(SCR, exist_ok=True)
sys.argv = ["run_basin.py", "FrenchBroad", "t5", "profiles"]; src = open(W + r"\code\run_basin.py", encoding="utf-8").read()
a = "import Helene_WSE_Run_Basin as RB\n"; assert src.count(a) == 1; CTX = {}
def run(cfg_extra, out_dir, tier, prof):
    ns = {"__name__": "mem"}; exec(compile(open(RB_.KRIGING, encoding="utf-8").read(), "kriging", "exec"), ns)
    class I:
        def mainWindow(self): return None
    class MB: critical = warning = information = staticmethod(lambda *a: print("MSG", a[-1])); question = staticmethod(lambda *a: 0x4000)
    ns["iface"], ns["QMessageBox"] = I(), MB; ns["write_csv"] = ns["write_points_gpkg"] = lambda *a, **k: None
    cfg = dict(ns["DEFAULTS"]); cfg.update(cfg_extra); cfg.update(out_dir=tempfile.mkdtemp(dir=SCR), tier="standard", profiles_only=True, plots=False, no_layers=True)
    b = io.StringIO()
    with contextlib.redirect_stdout(b): CTX["c"] = ns["run_helene_wse_kriging"](cfg)
    CTX["log"] = b.getvalue(); CTX["ns"] = ns
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))); import Helene_WSE_Run_Basin as RB_
RB_.run_v5 = run; src = src.replace("sys.stdout.flush(); os._exit(0)", ""); t = time.time(); exec(compile(src, W + r"\code\run_basin.py", "exec"), {"__name__": "x", "__file__": W + r"\code\run_basin.py"})
ctx, ns = CTX["c"], CTX["ns"]; print("sec %.0f" % (time.time() - t)); print("\n".join(l for l in CTX["log"].splitlines() if "RMSE" in l)[:600])
from qgis.core import QgsGeometry, QgsPointXY
xy = lambda g: np.array([(v.x(), v.y()) for v in g.vertices()]); PB = {P["id"]: P for P in ctx["paths"]}
def at(P, s): q = P["line"].interpolate(min(max(P["L"] - s if P["flip"] else s, 0), P["L"])).asPoint(); return q.x(), q.y()
M = []
for h in ctx["hwms"]:
    if not h["obs"]: continue
    pid, o = h["obs"][0]; P = PB[pid]; k = [q[0] for q in h["paths"]].index(pid); sh = h["st_shift"][k]; s = o["s"]; F = lambda z: float(np.interp(z, P["fis_st"], P["fis_w"])) if len(P["fis_st"]) > 1 else np.nan
    M.append(dict(id=h["hwm_id"], path=pid, stream=h["stream"], x=h["x"], y=h["y"], s=s, s_cl=s - sh, shift=sh, used=o["used"], F=o["F"], F_cl=F(s - sh), old=at(P, s - sh), new=at(P, s)))
D = {"marks": M, "lines": {p: (xy(P["line"]), P["flip"], P["L"]) for p, P in PB.items()}, "xs": {p: [(s, xy(x["geom"]), x["name"], x["wse"]) for x, s in P["xs"]] for p, P in PB.items()}}
pickle.dump(D, open(SCR + r"\shift_FB.pkl", "wb"))
g = []
for m in M:
    st = np.array(sorted(x[0] for x in D["xs"][m["path"]]))
    if len(st) < 2 or not st[0] <= m["s"] <= st[-1]: continue
    j = min(max(np.searchsorted(st, m["s"]), 1), len(st) - 1); g.append(st[j] - st[j - 1])
g = np.array(g); print("marks", len(M), "used", sum(m["used"] for m in M), "| gap n", len(g), "median ft", np.median(g), "share > 1000 ft %.3f" % (g > 1000).mean())
J = []
for P in ctx["paths"]:
    e = [QgsGeometry.fromPointXY(QgsPointXY(*at(P, z))) for z in (0,)]; J.append(min(Q["line"].distance(e[0]) for Q in ctx["paths"] if Q is not P))
J = np.sort(J); print("paths", len(J), "stations", sum(len(P["pred_st"]) for P in ctx["paths"] if P.get("pred_st") is not None), "mouth <= 1 ft", (J <= 1).sum(), "next", J[J > 1].round(1)[:60])
sys.stdout.flush(); os._exit(0)