# Flood profiles, step 1: repeats the profile step of the final v5.2 run in memory and saves, for each stream path, the profile, marks, structures and cross-sections with their FIS station and county. Usage: profiles_capture.py <basin>
import release_config as C51
import sys, os, io, pickle, contextlib, tempfile, time
import numpy as np
W = C51.W; SCR = W + r"\flood_profiles"; os.makedirs(SCR, exist_ok=True); B = sys.argv[1]
sys.argv = ["run_basin.py", B, "t5", "profiles"]; src = open(C51.CODE + r"\run_basin.py", encoding="utf-8").read(); CTX = {}
def run(cfg_extra, out_dir, tier, prof):
    ns = {"__name__": "mem"}; exec(compile(open(RB_.KRIGING, encoding="utf-8").read(), "kriging", "exec"), ns)
    class I:
        def mainWindow(self): return None
    class MB: critical = warning = information = staticmethod(lambda *a: print("MSG", a[-1])); question = staticmethod(lambda *a: 0x4000)
    ns["iface"], ns["QMessageBox"] = I(), MB; ns["write_csv"] = ns["write_points_gpkg"] = lambda *a, **k: None
    cfg = dict(ns["DEFAULTS"]); cfg.update(cfg_extra); cfg.update(out_dir=tempfile.mkdtemp(dir=SCR), tier="standard", profiles_only=True, plots=False, no_layers=True); CTX["cfg"] = cfg
    b = io.StringIO()
    with contextlib.redirect_stdout(b): CTX["c"] = ns["run_helene_wse_kriging"](cfg)
    CTX["log"] = b.getvalue()
sys.path.insert(0, C51.REPO); import Helene_WSE_Run_Basin as RB_
RB_.run_v5 = run; src = src.replace("sys.stdout.flush(); os._exit(0)", ""); t = time.time(); exec(compile(src, C51.CODE + r"\run_basin.py", "exec"), {"__name__": "x", "__file__": C51.CODE + r"\run_basin.py"})
c = CTX["c"]; X = {}
for f in CTX["cfg"]["xs"].getFeatures():
    n = f.fields().names(); g = lambda k: f[k] if k in n and f[k] not in (None,) and str(f[k]) != "NULL" else None
    X[f.id()] = dict(stn=g("STREAM_STN"), county=g("county") or g("CO_FIPS1"), study=g("study"), wtr=g("WTR_NM"), xsname=g("XSNAME"), xsid=g("XSECTID"), typ=g("XS_LN_TYP"), ltr=g("XS_LTR"))
def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items() if not hasattr(v, "asWkb") and k not in ("line", "bbox", "_xs", "_raw")}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    return o if isinstance(o, (str, int, float, bool, type(None), np.ndarray, np.generic)) else str(o)
D = []
for P in c["paths"]:
    xy = np.array([(v.x(), v.y()) for v in P["line"].vertices()]); r = {k: clean(P.get(k)) for k in ("id", "key", "sname", "flip", "L", "trend", "receiving", "recv_station", "fis_st", "fis_w", "fis_bed", "pred_st", "pred_w", "pred_sd", "mapped", "domain", "structures_plot", "struct_meta", "hwms", "thalweg", "splits")}
    r["xy"] = xy; r["xs"] = [dict(s=float(s), wse=x["wse"], bed=x["bed"], fid=x["fid"], **X[x["fid"]]) for x, s in P["xs"]]; D.append(r)
pickle.dump(D, open(SCR + rf"\{B}.pkl", "wb")); print(B, "paths", len(D), "keys", sorted(P.keys()), "sec %.0f" % (time.time() - t)); print(D[0]["struct_meta"][:1], D[0]["hwms"][:1], D[0]["xs"][:1])
sys.stdout.flush(); os._exit(0)