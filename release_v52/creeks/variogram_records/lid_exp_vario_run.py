"""Test only: profiles for one basin with the variogram from lid_vario.json. Output in the scratch folder. Usage: own_vario_run.py <basin>"""
import sys, os, json, csv
S = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 2)); import release_config as C51; K = C51.RESULTS + r"\_Development\NonFIS_Creeks_Traced_20261228"; b = sys.argv[1]; sys.path.insert(0, K + r"\code"); sys.argv = ["x", b, "prof"]; OUT = S + rf"\lidv_{b}"
t = open(K + r"\code\step4_run.py", encoding="utf-8").read()
R = {'os.path.join(W, "runs", v)': "OUT", "os.path.dirname(os.path.abspath(__file__))": 'K + r"\\code"', "sys.stdout.flush(); os._exit(0)": "", 'variogram_file="" if C["fit"] else V5 + r"\\Variogram_Model.json"': 'variogram_file=S + r"\\lid_vario.json"'}
for a, c in R.items(): assert a in t, a; t = t.replace(a, c)
a = 'os.path.join(os.path.dirname(os.path.abspath(__file__)), "Helene_WSE_Kriging_v5_nonfis.py")'; a2 = a.replace("os.path.dirname(os.path.abspath(__file__))", 'K + r"\\code"'); assert a2 in t; t = t.replace(a2, 'S + r"\\Helene_WSE_Kriging_v5_exp.py"'); exec(compile(t, "s4", "exec"))
import numpy as np
M = {r["hwm_id"]: r for r in csv.DictReader(open(K + rf"\outputs\{b}\Marks.csv", encoding="utf-8-sig"))}
def ld(p): d = ogr.Open(p); return {str(f.GetField("hwm_id")): f.items() for f in d.GetLayer(0)}
def stat(X):
    v = [X[i] for i in M if i in X and X[i]["used"] and X[i]["loo_err"] is not None]; e = np.array([x["loo_err"] for x in v]); z = np.array([x["loo_z"] for x in v]); return {i: (X[i]["loo_err"], X[i]["loo_z"]) for i in M if i in X and X[i]["used"] and X[i]["loo_err"] is not None}
def miles(p):
    keep = {x["mapped_as"] for x in M.values()}; Q = {}; o = []
    for r in csv.DictReader(open(p)):
        if r["path"] in keep: Q.setdefault(r["path"], []).append((float(r["station"]), float(r["sd"] or "nan")))
    for lim in (2.0, 3.0): o.append(round(float(sum(np.diff(a[:, 0])[(a[1:, 1] <= lim) & (a[:-1, 1] <= lim)].sum() for a in (np.array(sorted(q)) for q in Q.values())) / 5280), 2))
    return o
def wse(p):
    Q = {}
    for r in csv.DictReader(open(p)): Q.setdefault(r["path"], []).append((float(r["station"]), float(r["wse"] or "nan"), float(r["sd"] or "nan")))
    return {k: np.array(sorted(v)) for k, v in Q.items()}
P0, P1 = K + rf"\work\{b}\runs\prof", OUT; a, c = wse(P0 + r"\Profiles.csv"), wse(P1 + r"\Profiles.csv"); d = []
for k in {x["mapped_as"] for x in M.values()}:
    if k in a and k in c: m = a[k][:, 2] <= 3; d += list(np.abs(np.interp(a[k][m, 0], c[k][:, 0], c[k][:, 1]) - a[k][m, 1]))
d = np.array(d); d = d[np.isfinite(d)]
json.dump(dict(basin=b, cur=stat(ld(P0 + r"\HWM_Residuals.gpkg")), own=stat(ld(P1 + r"\HWM_Residuals.gpkg")), mi_cur=miles(P0 + r"\Profiles.csv"), mi_own=miles(P1 + r"\Profiles.csv"), wse=[float((d <= .5).mean()), float((d <= 1).mean()), float(d.max())] if len(d) else []), open(S + rf"\lidv_{b}.json", "w")); sys.stdout.flush(); os._exit(0)
