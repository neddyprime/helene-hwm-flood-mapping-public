"""
Helene_Parameter_Analysis.py

Data-driven parameterization of Helene_WSE_Kriging_v4.py (also works with v3).

Every tunable in the method gets an analysis that sets (or checks) its value
from the data instead of by assumption. The script drives the pipeline
itself -- the same code that makes the grids -- through parameter sweeps, and
writes a report with figures:

    <OUT_DIR>/Parameter_Analysis.md      the report (summary table first)
    <OUT_DIR>/figures/*.png              one or more figures per parameter
    <OUT_DIR>/tables/*.csv               the numbers behind every figure
    <OUT_DIR>/recommended_parameters.json  machine-readable result

Re-run it whenever the HWM set, the network or the watershed changes; the
recommendations are only as general as the data they come from.

HOW TO RUN
  * In the QGIS Python console: edit the CONFIG block below, then run.
  * Headless:  <QGIS python> Helene_Parameter_Analysis.py
Profile sweeps take a few seconds each; the whole analysis takes a few
minutes. Analyses marked (needs MAPPED_RUN_DIR) use a finished mapping
run and are skipped without one.
"""
import os
import io
import sys
import json
import math
import glob
import time
import ctypes
import datetime
import contextlib
import tracemalloc
from collections import defaultdict

import numpy as np
from osgeo import gdal, ogr
from scipy.spatial import cKDTree
from scipy.stats import norm

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qgis.core import QgsApplication, QgsVectorLayer, QgsRasterLayer, QgsGeometry, QgsPointXY

if QgsApplication.instance() is None:       # headless (not inside the QGIS GUI)
    _APP = QgsApplication([], True)
    _APP.initQgis()

gdal.UseExceptions()
ogr.UseExceptions()

# =============================================================================
# CONFIG
# =============================================================================
SCRIPT_DIR = (os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals()
              else os.environ.get("HELENE_CODE_DIR", os.getcwd()))
sys.path.insert(0, SCRIPT_DIR)
import helene_paths as HP          # data folder, results folder (helene_settings.json)
V3_SCRIPT = os.path.join(SCRIPT_DIR, "Helene_WSE_Kriging_v5.py")     # the pipeline to analyse
# French Broad defaults; Helene_WSE_Run_Basin.py replaces all of these with the basin's own inputs.
DRAINAGE_AREA = HP.results("FrenchBroad_HeleneWSE_v5_20261112", "10_Input_Data", "DrainageArea_100ft_sqmi.tif")
STREAM_SOURCE = HP.data("Inputs", "FrenchBroad", "FBR_V_E_Streamcntrlines_Network_Merge.shp")
XS_SOURCE = HP.data("Inputs", "FrenchBroad", "FBR_S_XS.shp")
HWM_SOURCE = HP.data("Raw", "HWM", "HWM_StatePlane.shp")
DEM_SOURCES = [HP.data("Raw", "DEM", "County_3ft", f"{c}_Ground_3ft.tif")     # every county DEM the network crosses
               for c in ("Buncombe", "Henderson", "Madison", "Transylvania")]
NETWORK_LABEL = "FrenchBroad"
MAPPED_RUN_DIR = os.path.join(HP.CATALOG, "Archive", "A4_Kriging_v1-v4d_2026-11", "FBR_withKriging_v4d")   # finished mapping run
                                                   # (optional; enables the mapped-extent analyses)
MEMORY_TEST_SEGMENT = "dtl_reems_crk_upper_cl.shp_550"   # one segment mapped under tracemalloc for bytes/cell
OUT_DIR = os.path.join(SCRIPT_DIR, "docs",
                       f"Parameter_Analysis_{NETWORK_LABEL}_{datetime.datetime.now():%Y%m%d}")
STRUCT_SOURCES = [HP.data("Raw", "FIS_FIRM", "Effective", f"NCFlood_Effective_{c}_GDB.gdb") + "|layername=V_E_STRUC"
                  for c in ("Buncombe", "Henderson", "Madison", "Transylvania")]   # [] = none
if len(sys.argv) > 1 and sys.argv[1]:
    OUT_DIR = sys.argv[1]
if len(sys.argv) > 2 and sys.argv[2]:
    MAPPED_RUN_DIR = sys.argv[2]
# Basin mode (Helene_WSE_Run_Basin.py): the wrapper writes the basin's inputs to a JSON and points
# HELENE_PA_JSON at it. Mapped-extent analyses are skipped (the analysis runs BEFORE mapping).
if os.environ.get("HELENE_PA_JSON"):
    _pa = json.load(open(os.environ["HELENE_PA_JSON"], encoding="utf-8-sig"))
    STREAM_SOURCE, XS_SOURCE, HWM_SOURCE = _pa["stream"], _pa["xs"], _pa["hwm"]
    DEM_SOURCES = _pa["dems"]
    STRUCT_SOURCES = _pa.get("structures", [])
    DRAINAGE_AREA = _pa.get("drainage_area", "")
    NETWORK_LABEL = _pa["label"]
    OUT_DIR = _pa["out_dir"]
    MAPPED_RUN_DIR = _pa.get("mapped_run_dir", "")
    MEMORY_TEST_SEGMENT = _pa.get("memory_test_segment", "")

# =============================================================================
# LOAD THE PIPELINE
# =============================================================================
V3 = {"__name__": "helene_v3"}
exec(compile(open(V3_SCRIPT, encoding="utf-8").read(), V3_SCRIPT, "exec"), V3)
if V3.get("iface") is None:                 # headless: progress dialogs need a parent stub
    class _Iface:
        def mainWindow(self):
            return None
    V3["iface"] = _Iface()
if "_APP" in globals():                     # headless: a modal dialog would wait forever -- print instead
    class _MsgBox:
        @staticmethod
        def critical(*a):
            print("PIPELINE ERROR:", a[-1])

        @staticmethod
        def warning(*a):
            print("PIPELINE WARNING:", a[-1])

        @staticmethod
        def information(*a):
            print("PIPELINE:", a[-1])
    V3["QMessageBox"] = _MsgBox
DEFAULTS = dict(V3["DEFAULTS"])
FIG_DIR = os.path.join(OUT_DIR, "figures")
TAB_DIR = os.path.join(OUT_DIR, "tables")
SWEEP_DIR = os.path.join(OUT_DIR, "_sweeps")
# Sweep folders are numbered per session; a previous session's folders (one holding a COMPLETED
# memory-test run) would make the pipeline refuse the folder with a modal dialog, which hangs a
# headless run. They are scratch, so start clean.
import shutil
shutil.rmtree(SWEEP_DIR, ignore_errors=True)
for d in (FIG_DIR, TAB_DIR, SWEEP_DIR):
    os.makedirs(d, exist_ok=True)

LAYERS = dict(structures=[QgsVectorLayer(p, os.path.basename(p.split("|")[0]), "ogr") for p in STRUCT_SOURCES],
              stream=QgsVectorLayer(STREAM_SOURCE, "streams", "ogr"),
              xs=QgsVectorLayer(XS_SOURCE, "xs", "ogr"),
              hwm=QgsVectorLayer(HWM_SOURCE, "hwm", "ogr"),
              dems=[QgsRasterLayer(p, os.path.basename(p)) for p in DEM_SOURCES])
_sweep_n = [0]


def run_profile(**overrides):
    """One profile-stage run of the real pipeline with parameter overrides.
    Returns a shallow copy of its CONTEXT."""
    cfg = dict(DEFAULTS)
    cfg.update(LAYERS)
    cfg.update(template="$segname_$objectid", profiles_only=True, plots=False, no_layers=True,
               variogram_file="", drainage_area=DRAINAGE_AREA)
    cfg.update(overrides)
    _sweep_n[0] += 1
    cfg["out_dir"] = os.path.join(SWEEP_DIR, f"run{_sweep_n[0]:03d}")
    with contextlib.redirect_stdout(io.StringIO()):
        ctx = V3["run_helene_wse_kriging"](cfg)
    return dict(ctx)


def save_table(name, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(os.path.join(TAB_DIR, name + ".csv"), "w", encoding="utf-8", newline="") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join("" if r.get(k) is None else str(r.get(k)) for k in keys) + "\n")


def fig(name):
    p = os.path.join(FIG_DIR, name + ".png")
    plt.tight_layout()
    plt.savefig(p, dpi=110)
    plt.close("all")
    return f"figures/{name}.png"


def groups_from(ctx, screen=None):
    """Per-path (s, r, e) arrays of the HWMs the run used."""
    out = []
    for L in ctx["obs"].values():
        U = [o for o in L if o["used"]]
        if U:
            out.append((np.array([o["s"] for o in U]), np.array([o["r"] for o in U]), np.array([o["e"] for o in U])))
    return out


def loo_table(ctx):
    rows = []
    for pid, L in ctx["obs"].items():
        for o in L:
            if o.get("loo_pred") is not None and np.isfinite(o["loo_pred"]) and o.get("loo_sd"):
                rows.append({"path": pid, "s": o["s"], "err": o["r"] - o["loo_pred"], "sd": o["loo_sd"],
                             "z": o.get("loo_z"), "e": o["e"], "used": o["used"],
                             "quality": o["h"]["quality"], "dist": o.get("dist_path")})
    return rows


def nlpd(err, var):
    return float(np.mean(0.5 * np.log(2 * np.pi * var) + 0.5 * err ** 2 / var))


def total_ram_gb():
    if not sys.platform.startswith("win"):            # macOS / Linux
        try:
            return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1e9
        except (ValueError, OSError, AttributeError):
            return 16.0
    try:
        class MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                        ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                        ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                        ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
        m = MS()
        m.dwLength = ctypes.sizeof(MS)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullTotalPhys / 1e9
    except Exception:
        return 16.0


SECTIONS, SUMMARY = [], []


def section(title, body, figures=(), params=()):
    SECTIONS.append({"title": title, "body": body, "figures": list(figures)})
    SUMMARY.extend(params)


def P(name, current, recommended, basis):
    return {"parameter": name, "current": current, "recommended": recommended, "basis": basis}


# =============================================================================
# BASELINE
# =============================================================================
t_start = time.time()
print("Baseline profile run ...")
BASE = run_profile()
vg = BASE["vg"]
rows = loo_table(BASE)
used = [r for r in rows if r["used"]]
err = np.array([r["err"] for r in used])
sd = np.array([r["sd"] for r in used])
z = np.array([r["z"] for r in used])
n_hwm = len(used)
loo_rmse = float(np.sqrt(np.mean(err ** 2)))
print(f"  {n_hwm} HWMs with leave-one-out predictions; LOO RMSE {loo_rmse:.2f} ft")

# =============================================================================
# 1. SD CUTOFF (sd_max)
# =============================================================================
sd_prof = np.concatenate([P_["pred_sd"][np.isfinite(P_["pred_r"])] for P_ in BASE["paths"]
                          if np.isfinite(P_["pred_r"]).any()])
ts = np.arange(0.5, 4.01, 0.25)
cov = [float(np.mean(sd_prof <= t)) for t in ts]
abs_err = np.abs(err)
rec_sd = round(loo_rmse * 2) / 2.0
plt.figure(figsize=(9, 4.5))
plt.plot(ts, np.array(cov) * 100, "o-", color="tab:blue", label="share of kriged profile mapped")
plt.axvline(loo_rmse, color="tab:red", ls="--", label=f"LOO RMSE {loo_rmse:.2f} ft")
plt.axvline(np.median(abs_err), color="tab:orange", ls=":", label=f"LOO median |error| {np.median(abs_err):.2f} ft")
plt.axvline(DEFAULTS["sd_max"], color="k", lw=0.8, label=f"current sd_max {DEFAULTS['sd_max']:g}")
plt.xlabel("kriging SD cutoff (ft)")
plt.ylabel("% of profile mapped")
plt.legend(fontsize=8)
plt.grid(alpha=0.3)
f1 = fig("01_sd_cutoff")
save_table("01_sd_cutoff", [{"sd_max": float(t), "share_mapped": c} for t, c in zip(ts, cov)])
section("1. Mapping cutoff on prediction uncertainty (`sd_max`)",
        f"The kriging SD is the model's own estimate of the WSE error at each station. The method's demonstrated "
        f"error, predicting each of {n_hwm} HWMs from the others, is RMSE **{loo_rmse:.2f} ft** (median "
        f"|error| {np.median(abs_err):.2f} ft). Setting the cutoff at the demonstrated RMSE maps exactly the "
        f"places where the model claims no more certainty than it has shown it can deliver; a lower cutoff "
        f"discards stations the HWMs support (at 1.0 ft only {cov[2]:.0%} of the profile survives), a higher "
        f"one maps stations less certain than the method's typical error.\n\n"
        f"**Rule:** `sd_max` = LOO RMSE rounded to the nearest 0.5 ft = **{rec_sd:g} ft** "
        f"(maps {np.mean(sd_prof <= rec_sd):.0%} of the kriged profile).",
        [f1], [P("sd_max", DEFAULTS["sd_max"], rec_sd, "= leave-one-out RMSE (rounded to 0.5 ft)")])

# =============================================================================
# 2. VARIOGRAM: max_lag, nugget
# =============================================================================
G = groups_from(BASE)
lags, diffs = BASE["pair_lags"], BASE["pair_diffs"]
mean_e = BASE["mean_err_var"]
lag_rows = []
for ml in (5000, 10000, 20000, 40000, 80000):
    fit, _ = V3["fit_power_variogram"](lags, diffs, float(ml))
    if fit is None:
        continue
    base_vg = V3["PowerVariogram"](fit[0], fit[1], fit[2], mean_e)
    vsel, nrows_, _ = V3["select_nugget"](G, base_vg, mean_e, int(DEFAULTS["krige_k"]), DEFAULTS["z_exclude"])
    e_, z_ = V3["loo_scores"](G, vsel, int(DEFAULTS["krige_k"]))
    keep = np.abs(z_) <= DEFAULTS["z_exclude"]
    var_ = (e_ / np.where(z_ != 0, z_, np.nan)) ** 2
    lag_rows.append({"max_lag_ft": ml, "b": fit[1], "a": fit[2], "microscale": vsel.c_micro,
                     "loo_rmse": float(np.sqrt(np.mean(e_ ** 2))),
                     "log_score": nlpd(e_[keep], np.where(np.isfinite(var_[keep]), var_[keep], np.nanmedian(var_)))})
save_table("02_max_lag", lag_rows)
best_lag = min(lag_rows, key=lambda r: r["log_score"])
near = [r for r in lag_rows if r["log_score"] <= best_lag["log_score"] + 0.005]
rec_lag = min(r["max_lag_ft"] for r in near)
vb = BASE["vbins"]
fig_v, ax = plt.subplots(1, 2, figsize=(13, 4.8))
hh = np.linspace(1, 20000, 300)
ax[0].scatter([b[0] for b in vb], [b[1] for b in vb], s=[20 + b[2] / 8 for b in vb], edgecolor="k", label="binned estimate")
ax[0].plot(hh, vg.c0 + vg.b * hh ** vg.a, "r", label=f"model {vg.c0:.3f} + {vg.b:.4f} h^{vg.a:.2f}")
ax[0].set_xlabel("along-stream lag (ft)")
ax[0].set_ylabel("semivariance (ft²)")
ax[0].legend(fontsize=8)
ax[0].grid(alpha=0.3)
ax[1].plot([r["max_lag_ft"] for r in lag_rows], [r["log_score"] for r in lag_rows], "o-")
ax[1].set_xscale("log")
ax[1].set_xlabel("max_lag (ft)")
ax[1].set_ylabel("LOO log score (lower = better)")
ax[1].grid(alpha=0.3)
f2 = fig("02_variogram_max_lag")
section("2. Variogram fit range (`max_lag`) and nugget",
        f"The variogram is fitted to residual pairs no farther apart than `max_lag`. Each candidate range was "
        f"refitted, its nugget re-chosen by cross-validation, and scored by the leave-one-out log score (a proper "
        f"scoring rule: it rewards accurate predictions *and* honest uncertainty).\n\n"
        + "| max_lag (ft) | exponent a | microscale nugget (ft²) | LOO RMSE (ft) | log score |\n|---|---|---|---|---|\n"
        + "\n".join(f"| {r['max_lag_ft']:,} | {r['a']:.2f} | {r['microscale']:.2f} | {r['loo_rmse']:.3f} | {r['log_score']:.4f} |"
                    for r in lag_rows)
        + f"\n\n**Rule:** the shortest range within 0.005 of the best log score = **{rec_lag:,} ft**. "
        f"Pairs much farther apart than this carry along-river drift rather than the local structure that "
        f"kriging uses. The nugget itself is chosen at run time by the same score (see `Nugget_Selection.csv` "
        f"in every run).",
        [f2], [P("max_lag", DEFAULTS["max_lag"], rec_lag, "shortest lag range within 0.005 of best LOO log score"),
               P("nugget", "chosen per run", f"{vg.c_micro:g} ft² here", "LOO log score at run time (unchanged)")])

# =============================================================================
# 3. KRIGING NEIGHBOURHOOD (krige_k)
# =============================================================================
k_rows = []
for K in (5, 10, 15, 20, 30, 40, 50, 75, 100, 200):
    t0 = time.time()
    e_, z_ = V3["loo_scores"](G, vg, K)
    dt = time.time() - t0
    keep = np.abs(z_) <= DEFAULTS["z_exclude"]
    var_ = (e_ / np.where(z_ != 0, z_, np.nan)) ** 2
    k_rows.append({"K": K, "loo_rmse": float(np.sqrt(np.mean(e_ ** 2))),
                   "log_score": nlpd(e_[keep], np.where(np.isfinite(var_[keep]), var_[keep], np.nanmedian(var_))),
                   "seconds": dt})
save_table("03_krige_k", k_rows)
best_k = min(r["log_score"] for r in k_rows)
rec_k = min(r["K"] for r in k_rows if r["log_score"] <= best_k + 0.002)
plt.figure(figsize=(9, 4))
plt.plot([r["K"] for r in k_rows], [r["log_score"] for r in k_rows], "o-")
plt.axvline(rec_k, color="tab:red", ls="--", label=f"recommended K = {rec_k}")
plt.xscale("log")
plt.xlabel("HWMs per kriging neighbourhood (K)")
plt.ylabel("LOO log score")
plt.legend()
plt.grid(alpha=0.3)
f3 = fig("03_krige_k")
section("3. Kriging neighbourhood size (`krige_k`)",
        "Local kriging uses the K HWMs nearest along the stream. Accuracy improves with K until the extra HWMs "
        "are far enough away that the power variogram gives them almost no weight.\n\n"
        "| K | LOO RMSE (ft) | log score | LOO time (s) |\n|---|---|---|---|\n"
        + "\n".join(f"| {r['K']} | {r['loo_rmse']:.3f} | {r['log_score']:.4f} | {r['seconds']:.2f} |" for r in k_rows)
        + f"\n\n**Rule:** the smallest K within 0.002 of the best log score = **{rec_k}**. Larger K costs time "
        f"(cubic in K per neighbourhood) without measurable gain.",
        [f3], [P("krige_k", DEFAULTS["krige_k"], rec_k, "smallest K within 0.002 of best LOO log score")])

# =============================================================================
# 4. FLAG / EXCLUDE THRESHOLDS (z_flag, z_exclude)
# =============================================================================
z_all = np.array([r["z"] for r in rows if r["z"] is not None and np.isfinite(r["z"])])
n_z = z_all.size
zf = float(norm.ppf(1 - 0.5 / n_z))          # expected false flags across the dataset = 1
ze = float(norm.ppf(1 - 0.025 / n_z))        # expected false exclusions = 0.05
rec_zf, rec_ze = round(zf * 2) / 2, round(ze * 2) / 2
tail = [{"threshold": t, "observed": int(np.sum(np.abs(z_all) > t)),
         "expected_if_gaussian": float(n_z * 2 * norm.sf(t))} for t in (2.0, 2.5, 3.0, 3.5, 4.0, 5.0)]
save_table("04_z_tails", tail)
qs = np.sort(z_all)
th = norm.ppf((np.arange(1, n_z + 1) - 0.5) / n_z)
plt.figure(figsize=(6, 6))
plt.plot(th, qs, ".", ms=4)
plt.plot([-4, 4], [-4, 4], "k--", lw=0.8)
for t in (rec_zf, rec_ze):
    plt.axhline(t, color="tab:red", lw=0.6)
    plt.axhline(-t, color="tab:red", lw=0.6)
plt.xlabel("Gaussian quantile")
plt.ylabel("observed LOO z")
plt.grid(alpha=0.3)
f4 = fig("04_z_qq")
section("4. Anomaly thresholds (`z_flag`, `z_exclude`)",
        f"With {n_z} HWMs tested, a threshold z gives n·P(|Z|>z) false alarms if every HWM were consistent with "
        f"its neighbours. Thresholds are set so that chance alone produces **one** flag (`z_flag`) and **0.05** "
        f"exclusions (`z_exclude`) across the whole dataset.\n\n"
        "| |z| > | observed | expected by chance |\n|---|---|---|\n"
        + "\n".join(f"| {r['threshold']:.1f} | {r['observed']} | {r['expected_if_gaussian']:.2f} |" for r in tail)
        + f"\n\nObserved tails are far heavier than chance (the QQ plot bends away from the line), so flagged HWMs are "
        f"real departures -- local anomalies, mis-located or mis-attributed marks -- not noise. "
        f"**Rule:** `z_flag` = Φ⁻¹(1 − 0.5/n) = {zf:.2f} → **{rec_zf:g}**; `z_exclude` = Φ⁻¹(1 − 0.025/n) = {ze:.2f} → "
        f"**{rec_ze:g}** (rounded to 0.5). Both grow slowly with the number of HWMs, so a larger watershed needs "
        f"slightly higher thresholds -- re-run this analysis.",
        [f4], [P("z_flag", DEFAULTS["z_flag"], rec_zf, "1 expected false flag across the dataset"),
               P("z_exclude", DEFAULTS["z_exclude"], rec_ze, "0.05 expected false exclusions")])

# =============================================================================
# 5. HWM MEASUREMENT ERROR BY QUALITY CLASS
# =============================================================================
q_rows = []
screen = np.array([abs(r["z"]) <= DEFAULTS["z_exclude"] if r["z"] is not None else False for r in used])
vk = np.maximum(np.array([r["sd"] ** 2 - r["e"] for r in used]), 1e-6)
qual = np.array([str(r["quality"]) for r in used])
grid = np.linspace(0, 3.0, 301)
rng = np.random.default_rng(0)
for q in sorted(set(qual)):
    m = (qual == q) & screen
    n = int(m.sum())
    usgs = V3["QUALITY_SIGMA"].get(q.strip().lower(), V3["DEFAULT_QUALITY_SIGMA"])
    if n < 5:
        q_rows.append({"quality": q, "n": n, "usgs_sigma": usgs, "ml_sigma": None, "ci_lo": None, "ci_hi": None})
        continue
    def ml(idx):
        sc = [nlpd(err[m][idx], vk[m][idx] + s ** 2) for s in grid]
        return float(grid[int(np.argmin(sc))])
    est = ml(np.arange(n))
    boots = [ml(rng.integers(0, n, n)) for _ in range(300)]
    q_rows.append({"quality": q, "n": n, "usgs_sigma": usgs, "ml_sigma": est,
                   "ci_lo": float(np.percentile(boots, 5)), "ci_hi": float(np.percentile(boots, 95))})
save_table("05_quality_sigma", q_rows)
rec_q = {}
for r in q_rows:
    # Only RAISE a class's sigma: the survey rating is a physical floor, and an ML estimate of 0
    # just means the microscale nugget already carries that class's scatter.
    if r["ml_sigma"] is not None and r["n"] >= 15 and r["ci_lo"] > r["usgs_sigma"]:
        rec_q[r["quality"]] = round(r["ml_sigma"], 2)
section("5. HWM measurement error by quality class (`QUALITY_SIGMA`)",
        "Each HWM's measurement error enters the kriging as variance σ². The USGS rating defaults were tested "
        "by maximum likelihood on the leave-one-out errors (error ~ N(0, kriging variance + σ²)), with a 90% "
        "bootstrap interval:\n\n"
        "| quality | n | USGS σ (ft) | data σ (ft) | 90% interval |\n|---|---|---|---|---|\n"
        + "\n".join(f"| {r['quality']} | {r['n']} | {r['usgs_sigma']:.2f} | "
                    + (f"{r['ml_sigma']:.2f} | {r['ci_lo']:.2f}–{r['ci_hi']:.2f} |" if r["ml_sigma"] is not None else "– | too few |")
                    for r in q_rows)
        + "\n\n**Rule:** raise the USGS value only where the class has ≥ 15 HWMs and its 90% interval lies "
        "entirely above it (the survey rating is a floor; a lower data σ means the microscale nugget already "
        "carries that class's scatter)"
        + (": " + ", ".join(f"{k} → {v:.2f} ft" for k, v in rec_q.items()) + "." if rec_q else
           "; no class meets that bar, so the USGS values stand.")
        + " The interval mixes measurement error with very-local hydraulics (debris lines vs mud lines, bend "
          "superelevation), so a data σ larger than the survey rating is expected for the lower classes.",
        [], [P("QUALITY_SIGMA", "USGS ratings", (", ".join(f"{k} {v:.2f}" for k, v in rec_q.items()) or "unchanged"),
               "ML on LOO errors; raised only if n ≥ 15 and CI lies above USGS")])

# =============================================================================
# 6. CROSS-VALLEY TERM (lateral)
# =============================================================================
lat = BASE["lat_model"]
dist = np.array([r["dist"] for r in used], dtype=float)
bins_ = [0, 75, 150, 250, 400, 700, 5000]
lb = []
for a_, b_ in zip(bins_[:-1], bins_[1:]):
    m = screen & (dist >= a_) & (dist < b_)
    if m.sum() >= 3:
        lb.append({"dist_from": a_, "dist_to": b_, "n": int(m.sum()), "mean_z2": float(np.mean(z[m] ** 2))})
save_table("06_lateral_bins", lb)
save_table("06_lateral_selection", lat.get("lateral_selection", []))
beyond_txt = ""
if MAPPED_RUN_DIR and os.path.isdir(MAPPED_RUN_DIR):
    segs = BASE["segments"]
    pts = []
    for s_ in segs:
        dense = s_["geom"].densifyByDistance(10.0)
        pts += [(v.x(), v.y()) for v in dense.vertices()]
    tr = cKDTree(np.array(pts))
    dd_all = []
    for p_ in glob.glob(os.path.join(MAPPED_RUN_DIR, "Depth_*.tif")):
        ds = gdal.Open(p_)
        g_ = ds.GetGeoTransform()
        a = ds.GetRasterBand(1).ReadAsArray(buf_xsize=max(1, ds.RasterXSize // 4), buf_ysize=max(1, ds.RasterYSize // 4))
        r_, c_ = np.nonzero(a > -9000)
        sx, sy = ds.RasterXSize / a.shape[1], ds.RasterYSize / a.shape[0]
        d_, _ = tr.query(np.column_stack((g_[0] + (c_ + 0.5) * sx * g_[1], g_[3] + (r_ + 0.5) * sy * g_[5])), workers=-1)
        dd_all.append(d_)
    if dd_all:
        dd_all = np.concatenate(dd_all)
        beyond = float(np.mean(dd_all > lat["lateral_d_support"]))
        beyond_txt = (f" In the mapped run, **{beyond:.1%}** of the flooded area lies farther from a centerline than "
                      f"{lat['lateral_d_support']:.0f} ft -- the part of the map whose cross-valley uncertainty "
                      f"the HWMs cannot test.")
plt.figure(figsize=(8, 4))
plt.bar(range(len(lb)), [b["mean_z2"] for b in lb], tick_label=[f"{b['dist_from']}-{b['dist_to']}\n(n={b['n']})" for b in lb])
plt.axhline(1.0, color="k", ls="--", lw=0.8, label="ideal (calibrated)")
plt.xlabel("HWM distance from its path centerline (ft)")
plt.ylabel("mean z² of LOO errors")
plt.legend()
plt.grid(alpha=0.3, axis="y")
f6 = fig("06_lateral")
section("6. Cross-valley uncertainty (`lateral`)",
        f"The method holds the water surface level along each cross-section. If that assumption added error, "
        f"HWMs farther from the channel would miss by more than the along-stream kriging predicts (mean z² rising "
        f"above 1 with distance). They do not: the figure shows no trend, and the maximum-likelihood slope of the "
        f"model `extra variance = c × distance` is **c = {lat['lateral_c']:g} ft² per ft** (see "
        f"`tables/06_lateral_selection.csv`).\n\nThe conclusion only reaches as far as the HWMs do: 95% lie within "
        f"**{lat['lateral_d_support']:.0f} ft** of a centerline.{beyond_txt} The term stays enabled so that a "
        f"watershed whose HWMs *do* show a trend gets it automatically.",
        [f6], [P("lateral", "fit per run", f"c = {lat['lateral_c']:g} here",
                 f"LOO log score; supported to {lat['lateral_d_support']:.0f} ft")])

# =============================================================================
# 7-8. STRUCTURES (struct_gap, struct_ratio, struct_min_drop, struct_test_dist)
# =============================================================================
fis_paths = [P_ for P_ in BASE["paths"] if P_["trend"] == "FIS" and len(P_["fis_st"]) >= 3]
s_rows = []
for gap in (150.0, 300.0, 500.0):
    for ratio in (2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0):
        n_s = sum(len(V3["detect_structures"](P_["fis_st"], P_["fis_w"], gap, ratio, DEFAULTS["struct_min_drop"]))
                  for P_ in fis_paths)
        s_rows.append({"struct_gap": gap, "struct_ratio": ratio, "n_structures": n_s})
save_table("07_structure_counts", s_rows)
# Ratio distribution of every short XS interval: real steps separate from the slope background.
rr = []
for P_ in fis_paths:
    st_, w_ = P_["fis_st"], P_["fis_w"]
    ds_, dw_ = np.diff(st_), np.diff(w_)
    ok = ds_ > 0
    sl = dw_[ok] / ds_[ok]
    typ = np.nanmedian(np.where(sl > 0, sl, np.nan))
    for d1, d2 in zip(ds_[ok], dw_[ok]):
        if d1 <= 300 and d2 > 0 and typ > 0:
            rr.append(d2 / (typ * d1))
rr = np.array(rr)
lr = np.log10(rr[rr > 0])
hist, edges = np.histogram(lr, bins=40)
# knee: the ratio above which the count of intervals stops falling steeply (first local minimum of the histogram above ratio 1)
centers = 0.5 * (edges[:-1] + edges[1:])
# A trough counts only if a real second mode (structures) rises after it: at least 10 intervals and
# 1.5x the trough. A unimodal histogram with a tail (no separate structure population) has no such
# trough, and the value cannot be set from the FIS profile alone.
hs_ = np.convolve(hist, np.ones(3) / 3.0, mode="same")
cand = []
for i in range(1, len(hs_) - 1):
    if centers[i] > 0 and hs_[i] <= hs_[i - 1] and hs_[i] <= hs_[i + 1]:
        right = hs_[i + 1:].max()
        if right >= max(1.5 * hs_[i], hs_[i] + 10):
            cand.append((centers[i], hs_[i]))
ratio_found = bool(cand)
rec_ratio = float(round(10 ** cand[0][0])) if cand else DEFAULTS["struct_ratio"]
plt.figure(figsize=(12, 4))
plt.subplot(1, 2, 1)
plt.hist(lr, bins=40, color="0.6")
plt.axvline(math.log10(rec_ratio), color="tab:red", ls="--", label=f"trough -> ratio {rec_ratio:g}")
plt.axvline(math.log10(DEFAULTS["struct_ratio"]), color="k", lw=0.8, label=f"current {DEFAULTS['struct_ratio']:g}")
plt.xlabel("log10( rise / (typical slope × spacing) ), XS intervals ≤ 300 ft")
plt.ylabel("intervals")
plt.legend(fontsize=8)
plt.subplot(1, 2, 2)
for gap in (150.0, 300.0, 500.0):
    sr = [r for r in s_rows if r["struct_gap"] == gap]
    plt.plot([r["struct_ratio"] for r in sr], [r["n_structures"] for r in sr], "o-", label=f"gap {gap:g} ft")
plt.xlabel("struct_ratio")
plt.ylabel("structures detected")
plt.legend(fontsize=8)
plt.grid(alpha=0.3)
f7 = fig("07_structures")
# test distance: from the variogram -- distance at which one HWM alone predicts the residual at the
# structure with SD = sd_max / sqrt(2) (so the two-sided test can resolve a jump of ~sd_max).
target = rec_sd / math.sqrt(2)
hs = np.arange(100, 20001, 100)
sds = [math.sqrt(V3["krige"]([0.0], [0.0], [mean_e], [h], vg)[1][0]) for h in hs]
single_hwm_dist = float(next((h for h, s_ in zip(hs, sds) if s_ > target), hs[-1]))
# The step test's z already divides by the kriging variance, which grows with each HWM's distance
# from the structure; distant marks therefore cannot manufacture a step -- they only add weaker
# evidence. So the window may extend as far as the z statistics stay CALIBRATED: at structures
# where Helene behaved like the 1% model, z ~ N(0,1) and median |z| = 0.674. Rule: the longest
# window whose median |z| stays within 25% of that (the median is robust to the real Helene steps).
tests = []
for td in (500.0, 1000.0, 2000.0, 3000.0, 5000.0, 8000.0):
    c_ = run_profile(struct_test_dist=td)
    zs = np.array([abs(sm["z"]) for P_ in c_["paths"] for sm in P_.get("struct_meta", [])
                   if sm.get("z") is not None])
    tests.append({"struct_test_dist": td,
                  "tested": sum(P_["n_struct_tested"] for P_ in c_["paths"]),
                  "helene_steps": sum(P_["n_helene_steps"] for P_ in c_["paths"]),
                  "median_abs_z": float(np.median(zs)) if zs.size else float("nan"),
                  "frac_abs_z_gt3": float(np.mean(zs > 3)) if zs.size else float("nan")})
save_table("08_structure_test_dist", tests)
calib = [r for r in tests if np.isfinite(r["median_abs_z"]) and r["median_abs_z"] <= 1.25 * 0.674]
rec_test = max(r["struct_test_dist"] for r in calib) if calib else DEFAULTS["struct_test_dist"]

# Calibration of struct_ratio against SURVEYED structures (when a structures layer is given):
# on paths that have surveyed structures, an XS interval is a positive if a surveyed structure
# lies in it. Precision / recall of 'ratio >= r' across r; the rule takes the r with the best F1.
cal_rows, rec_ratio_cal = [], None
sv_paths = [P_ for P_ in fis_paths if P_.get("known_struct")]
if sv_paths:
    feats_ = []
    for P_ in sv_paths:
        st_, w_ = P_["fis_st"], P_["fis_w"]
        ds_, dw_ = np.diff(st_), np.diff(w_)
        ok = ds_ > 0
        sl = np.where(ok, dw_ / np.where(ok, ds_, 1.0), np.nan)
        typ = np.nanmedian(np.where(sl > 0, sl, np.nan))
        if not np.isfinite(typ) or typ <= 0:
            continue
        ks = np.array([k["s"] for k in P_["known_struct"]])
        for i in np.nonzero(ok & (ds_ <= DEFAULTS["struct_gap"]))[0]:
            pos = bool(((ks > st_[i]) & (ks < st_[i + 1])).any())
            ratio_ = dw_[i] / (typ * ds_[i]) if dw_[i] >= DEFAULTS["struct_min_drop"] else 0.0
            feats_.append((ratio_, pos))
    fr = np.array([f[0] for f in feats_])
    fp_ = np.array([f[1] for f in feats_])
    n_pos = int(fp_.sum())
    for r_ in (1.5, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50):
        pred = fr >= r_
        tp = int((pred & fp_).sum())
        prec = tp / pred.sum() if pred.sum() else float("nan")
        rec = tp / n_pos if n_pos else float("nan")
        f1 = 2 * prec * rec / (prec + rec) if pred.sum() and n_pos and (prec + rec) > 0 else 0.0
        cal_rows.append({"struct_ratio": r_, "flagged": int(pred.sum()), "true_pos": tp,
                         "precision": prec, "recall": rec, "f1": f1})
    save_table("07b_struct_ratio_vs_surveyed", cal_rows)
    if cal_rows and max(r["f1"] for r in cal_rows) > 0:
        rec_ratio_cal = float(max(cal_rows, key=lambda r: r["f1"])["struct_ratio"])
        n_short = len(feats_)
        cal_txt = (f"\n\n**Calibration against surveyed structures.** On the {len(sv_paths)} FIS paths with surveyed "
                   f"structures, {n_pos} of {n_short} short XS intervals (≤ {DEFAULTS['struct_gap']:g} ft) contain "
                   f"one. Precision and recall of the profile rule `ratio ≥ r`:\n\n"
                   "| struct_ratio | intervals flagged | surveyed | precision | recall | F1 |\n|---|---|---|---|---|---|\n"
                   + "\n".join(f"| {r['struct_ratio']:g} | {r['flagged']} | {r['true_pos']} | {r['precision']:.2f} | "
                               f"{r['recall']:.2f} | {r['f1']:.2f} |" for r in cal_rows)
                   + f"\n\n**Rule:** the ratio with the best F1 = **{rec_ratio_cal:g}**. Recall stays well below 1 at "
                     f"any ratio because most surveyed bridges carry the 1% flow without a step -- the profile "
                     f"cannot see them, and does not need to (F(s) has no step there); the surveyed layer supplies "
                     f"them for the Helene step test. Precision is a lower bound: surveys don't cover every "
                     f"structure on these paths.")
hist_ratio, hist_found = rec_ratio, ratio_found      # what the histogram alone says
if rec_ratio_cal is not None:
    rec_ratio = rec_ratio_cal
else:
    cal_txt = ""
section("7. Structure detection (`struct_ratio`, `struct_gap`, `struct_min_drop`)",
        "In a HEC-RAS profile a bridge or culvert shows as a 1% WSE rise between two closely spaced cross-sections "
        "that is far steeper than the reach slope. The histogram of that steepness ratio over every short XS "
        "interval has a background (ordinary slope variation) and a tail (structures); the threshold belongs in "
        "the trough between them, where the detected count is least sensitive to the exact value.\n\n"
        + (f"**Histogram:** first trough above 1 that is followed by a second mode = **{hist_ratio:g}**. "
           if hist_found else
           f"**Histogram:** ONE mode with a long right tail -- no trough separates structures from ordinary "
           f"slope variation, so the FIS profile alone cannot set `struct_ratio`. The right panel shows the "
           f"count falling smoothly with the ratio (no plateau). "
           + ("A surveyed structures layer settles it (below). " if rec_ratio_cal is not None else
              f"The current **{hist_ratio:g}** is kept; a structures layer would settle it. "))
        + f"`struct_gap` "
        f"(300 ft) only needs to exceed the bracketing-XS spacing HEC-RAS uses at structures; the right panel "
        f"shows counts barely change between 300 and 500 ft. `struct_min_drop` (0.5 ft) excludes rises within "
        f"the FIS profile's own reporting precision." + cal_txt,
        [f7], [P("struct_ratio", DEFAULTS["struct_ratio"], rec_ratio,
                 "best F1 vs surveyed structures" if rec_ratio_cal is not None else
                 ("trough of the steepness-ratio histogram" if ratio_found else "no trough (unimodal): kept")),
               P("struct_gap", DEFAULTS["struct_gap"], DEFAULTS["struct_gap"], "counts stable 300-500 ft"),
               P("struct_min_drop", DEFAULTS["struct_min_drop"], DEFAULTS["struct_min_drop"], "FIS reporting precision")])
section("8. Structure test reach (`struct_test_dist`)",
        f"A structure is tested by kriging the residual to it from each side, z = (r_up − r_dn) / √(var_up + "
        f"var_dn). This is not a variogram lag: it only decides which HWMs may take part. Their distance is "
        f"already priced into the kriging variance, so a distant HWM cannot create a step; it only adds weaker "
        f"evidence (one HWM alone reaches SD {target:.2f} ft = sd_max/√2 at {single_hwm_dist:,.0f} ft). The "
        f"window can therefore extend as far as the test statistics stay calibrated: median |z| ≈ 0.674 "
        f"where Helene behaved like the 1% model.\n\n"
        "| struct_test_dist (ft) | structures tested | Helene-specific steps | median abs z | share abs z > 3 |\n"
        "|---|---|---|---|---|\n"
        + "\n".join(f"| {r['struct_test_dist']:,.0f} | {r['tested']} | {r['helene_steps']} | "
                    f"{r['median_abs_z']:.2f} | {r['frac_abs_z_gt3']:.1%} |" for r in tests)
        + f"\n\n**Rule:** the longest window whose median |z| stays within 25% of 0.674 = **{rec_test:,.0f} ft**.",
        [], [P("struct_test_dist", DEFAULTS["struct_test_dist"], rec_test, "longest window with calibrated z")])

# =============================================================================
# 9-10. FLOODPLAIN DISTANCES (xs_match_margin, xs_cap_margin)
# =============================================================================
segs = BASE["segments"]
seg_pts, seg_own = [], []
for s_ in segs:
    dense = s_["geom"].densifyByDistance(10.0)
    for v in dense.vertices():
        seg_pts.append((v.x(), v.y()))
        seg_own.append(s_["fid"])
seg_tree = cKDTree(np.array(seg_pts))
seg_own = np.array(seg_own)
reach_of = {s_["fid"]: s_["lim_match"] / DEFAULTS["xs_match_margin"] for s_ in segs}
hx = np.array([[h["x"], h["y"]] for h in BASE["hwms"]])
dh, ih = seg_tree.query(hx)
# The HWM file may cover far more than this network (HWM_StatePlane.shp is statewide). Marks more
# than a mile from every centerline are on streams this network does not contain; they say nothing
# about how far Helene reached beyond THESE floodplains.
NEAR_FT = 5280.0
near_ = dh <= NEAR_FT
n_far = int((~near_).sum())
# Marks named for a DIFFERENT stream than their nearest segment (e.g. Puncheon Camp Creek snapping to
# Clear Creek because the network has no Puncheon Camp centerline) are on water outside the network
# too: they measure the distance to the wrong channel, not how far Helene spread beyond this one.
seg_by_fid_ = {s_["fid"]: s_ for s_ in segs}
sk_ = V3["stream_key"]
other_ = np.array([bool(sk_(h["stream"])) and bool(seg_by_fid_[int(seg_own[i])]["skey"])
                   and sk_(h["stream"]) != seg_by_fid_[int(seg_own[i])]["skey"]
                   for h, i in zip(BASE["hwms"], ih)])
n_other = int((near_ & other_).sum())
near_ &= ~other_
# Marks past the free (upstream) END of a centerline are on the right stream but beyond where the
# network was digitised: their distance measures the missing centerline, not Helene's spread.
free_ends = []
for P_ in BASE["paths"]:
    for d_ in (0.0, P_["L"]):
        e_ = P_["line"].interpolate(d_).asPoint()
        eg_ = QgsGeometry.fromPointXY(e_)
        if min((Q["line"].distance(eg_) for Q in BASE["paths"] if Q is not P_), default=1e9) > 1.0:
            free_ends.append((e_.x(), e_.y()))
end_tree = cKDTree(np.array(free_ends)) if free_ends else None
past_end = np.zeros(len(BASE["hwms"]), bool)
if end_tree is not None:
    for k_, (h, i) in enumerate(zip(BASE["hwms"], ih)):
        if near_[k_]:
            q_ = seg_by_fid_[int(seg_own[i])]["geom"].nearestPoint(
                QgsGeometry.fromPointXY(QgsPointXY(h["x"], h["y"]))).asPoint()
            past_end[k_] = end_tree.query([q_.x(), q_.y()])[0] < 5.0 and dh[k_] > 1.0
n_past_end = int((near_ & past_end).sum())
near_ &= ~past_end
dh, ih = dh[near_], ih[near_]
ratio_h = dh / np.array([reach_of[int(seg_own[i])] for i in ih])
q95, q99 = float(np.percentile(ratio_h, 95)), float(np.percentile(ratio_h, 99))
rec_match = math.ceil(q99 * 4) / 4
cap_txt, rec_cap = "", DEFAULTS["xs_cap_margin"]
if MAPPED_RUN_DIR and os.path.isdir(MAPPED_RUN_DIR):
    rr_all = []
    for p_ in glob.glob(os.path.join(MAPPED_RUN_DIR, "Depth_*.tif")):
        ds = gdal.Open(p_)
        g_ = ds.GetGeoTransform()
        a = ds.GetRasterBand(1).ReadAsArray(buf_xsize=max(1, ds.RasterXSize // 4), buf_ysize=max(1, ds.RasterYSize // 4))
        r_, c_ = np.nonzero(a > -9000)
        sx, sy = ds.RasterXSize / a.shape[1], ds.RasterYSize / a.shape[0]
        d_, i_ = seg_tree.query(np.column_stack((g_[0] + (c_ + 0.5) * sx * g_[1], g_[3] + (r_ + 0.5) * sy * g_[5])), workers=-1)
        rr_all.append(d_ / np.array([reach_of[int(seg_own[k])] for k in i_]))
    if rr_all:
        rr_all = np.concatenate(rr_all)
        c995 = float(np.percentile(rr_all, 99.5))
        rec_cap = max(math.ceil(c995 * 4) / 4, rec_match)
        at_cap = float(np.mean(rr_all > 0.98 * DEFAULTS["xs_cap_margin"]))
        cap_txt = (f"\n\nIn the mapped run, flooded cells reach a median {np.median(rr_all):.2f}× and a 99.5th "
                   f"percentile {c995:.2f}× of their segment's widest XS reach; {at_cap:.2%} sit within 2% of the "
                   f"current cap ({DEFAULTS['xs_cap_margin']:g}×), i.e. are being cut by it. **Rule:** cap = "
                   f"99.5th percentile rounded up to 0.25 = **{rec_cap:g}×** (never below the scoring margin).")
plt.figure(figsize=(9, 4))
xs_ = np.sort(ratio_h)
plt.plot(xs_, np.arange(1, xs_.size + 1) / xs_.size * 100)
plt.axvline(q99, color="tab:red", ls="--", label=f"99th pct {q99:.2f}")
plt.axvline(DEFAULTS["xs_match_margin"], color="k", lw=0.8, label=f"current {DEFAULTS['xs_match_margin']:g}")
plt.xlabel("HWM distance to nearest centerline ÷ that segment's widest XS reach")
plt.ylabel("cumulative % of HWMs")
plt.legend()
plt.grid(alpha=0.3)
f9 = fig("09_xs_margins")
section("9. Floodplain distances (`xs_match_margin`, `xs_cap_margin`)",
        f"Distances are expressed as multiples of each segment's widest FIS cross-section reach (the mapped 1% "
        f"floodplain). HWMs record where Helene actually reached, so their distribution says how far beyond the "
        f"1% floodplain the scoring distance must extend. The HWM file covers other basins too, so it is "
        f"clipped to marks on this network's streams: {n_far} marks more than a mile from every centerline and "
        f"{n_other} named for a different stream than their nearest segment are left out, as are {n_past_end} "
        f"past the free upstream end of a centerline (the right stream, beyond where it was digitised), leaving "
        f"{ratio_h.size}. Of those, 95% lie within {q95:.2f}× and "
        f"99% within {q99:.2f}× of "
        f"the reach. **Rule:** `xs_match_margin` = 99th percentile rounded up to 0.25 = **{rec_match:g}×**."
        + cap_txt,
        [f9], [P("xs_match_margin", DEFAULTS["xs_match_margin"], rec_match, "99th pct of HWM distance ÷ XS reach"),
               P("xs_cap_margin", DEFAULTS["xs_cap_margin"], rec_cap,
                 "99.5th pct of mapped-cell distance ÷ XS reach" if cap_txt else "needs MAPPED_RUN_DIR")])

# =============================================================================
# 11. NAME-AWARE ASSOCIATION (name_ratio)
# =============================================================================
nm = [h for h in BASE["hwms"] if h.get("same_name_dist") is not None and h.get("dist_cl")]
ratios = np.sort(np.array([h["same_name_dist"] / max(h["dist_cl"], 1.0) for h in nm]))
ratios = ratios[np.isfinite(ratios) & (ratios > 0)]
below5 = ratios[ratios < 5]
if below5.size >= 2:
    gaps = np.diff(np.log10(ratios))
    i_gap = int(np.argmax(np.where(ratios[:-1] < 5, gaps, -1)))
    rec_name = float(round(math.sqrt(ratios[i_gap] * ratios[i_gap + 1]), 1))
    gap_txt = (f"The threshold belongs in the widest gap between them below 5: between {ratios[i_gap]:.2f} and "
               f"{ratios[i_gap + 1]:.2f}. **Rule:** geometric middle of that gap = **{rec_name:g}**.")
else:
    rec_name = DEFAULTS["name_ratio"]
    gap_txt = (f"Only {ratios.size} such HWM(s) ({below5.size} below a ratio of 5): too few to locate a gap, so "
               f"the current value **{rec_name:g}** is kept.")
plt.figure(figsize=(9, 3.5))
if ratios.size:
    plt.plot(ratios, np.zeros_like(ratios), "|", ms=30)
plt.axvline(rec_name, color="tab:red", ls="--", label=f"widest gap -> {rec_name:g}")
plt.xscale("log")
plt.xlabel("distance to same-named segment ÷ distance to nearest segment (HWMs whose Stream name differs)")
plt.yticks([])
plt.legend()
f11 = fig("11_name_ratio")
save_table("11_name_ratio", [{"ratio": float(r)} for r in ratios])
section("10. Name-aware HWM association (`name_ratio`)",
        f"For the {ratios.size} HWMs whose Stream name differs from their nearest segment, the ratio of the distance "
        f"to the nearest same-named segment over the distance to the nearest segment separates two groups: "
        f"confluence marks where both channels are about equally close (ratio near 1), and marks clearly on "
        f"the other stream or carrying a label quirk (large ratios). " + gap_txt,
        [f11], [P("name_ratio", DEFAULTS["name_ratio"], rec_name, "widest gap in the distance-ratio distribution")])

# =============================================================================
# 12. JUNCTIONS (junction_snap)
# =============================================================================
mouth_d = []
for P_ in BASE["paths"]:
    s0 = P_["L"] if P_["flip"] else 0.0
    m_ = QgsGeometry.fromPointXY(P_["line"].interpolate(min(s0, P_["L"])).asPoint())
    others = [Q["line"].distance(m_) for Q in BASE["paths"] if Q is not P_]
    if others:
        mouth_d.append(min(others))
mouth_d = np.sort(np.array(mouth_d))
close = mouth_d[mouth_d < 1000]
# Distances under 1 ft are all 'touching' at DEM resolution: floor there, or the step from 0.0 to
# 0.1 ft (a factor of 10 on a log scale) masquerades as the gap between junctions and non-junctions.
lgm = np.log10(np.maximum(close, 1.0))
gi = int(np.argmax(np.diff(lgm))) if close.size > 1 else 0
rec_snap = float(round(max(2 * close[gi], 10.0), -1)) if close.size > 1 else DEFAULTS["junction_snap"]
save_table("12_junction_distances", [{"mouth_to_nearest_path_ft": float(d)} for d in mouth_d])
n_touch = int((close < 1.0).sum())
section("11. Tributary junctions (`junction_snap`)",
        "Each path's mouth was measured to the nearest other path. True junctions cluster at the digitizing "
        "tolerance; paths that leave the network do not. Distances below 1,000 ft: "
        + (f"{n_touch} under 1 ft (touching); then "
           + ", ".join(f"{d:.1f}" for d in close[close >= 1.0])
           + f" ft (full list in `tables/12_junction_distances.csv`). On a log scale the widest gap is after "
             f"{close[gi]:.1f} ft (next: {close[gi + 1]:.1f} ft). "
           if close.size > 1 else "too few. ")
        + f"**Rule:** twice the largest junction-cluster distance, at least 10 ft = **{rec_snap:g} ft**.",
        [], [P("junction_snap", DEFAULTS["junction_snap"], rec_snap, "2 × largest distance in the junction cluster")])

# =============================================================================
# 13. PROFILE REVERSALS (reversal_tol) and PROFILE SPACING (profile_step)
# =============================================================================
noise_sd = math.sqrt(vg.c0)
rec_rev = round(1.96 * math.sqrt(2) * noise_sd, 1)
step_rows = []
fine = run_profile(profile_step=2.5)
fine_map = {P_["id"]: P_ for P_ in fine["paths"]}
for stp in (5.0, 10.0, 25.0, 50.0, 100.0):
    c_ = run_profile(profile_step=stp)
    errs = []
    for P_ in c_["paths"]:
        F_ = fine_map.get(P_["id"])
        if F_ is None or not np.isfinite(P_["pred_w"]).any():
            continue
        okf = np.isfinite(F_["pred_w"])
        wi = V3["interp_nan"](F_["pred_st"][okf], P_["pred_st"], P_["pred_w"])
        d_ = np.abs(wi - F_["pred_w"][okf])
        errs.append(d_[np.isfinite(d_)])
    e_ = np.concatenate(errs) if errs else np.array([0.0])
    step_rows.append({"profile_step": stp, "max_interp_err_ft": float(e_.max()), "p99_interp_err_ft": float(np.percentile(e_, 99))})
save_table("13_profile_step", step_rows)
rec_step = max([r["profile_step"] for r in step_rows if r["p99_interp_err_ft"] <= 0.01] or [5.0])
section("12. Profile reversals (`reversal_tol`) and station spacing (`profile_step`)",
        f"**Reversals.** A modelled surface that rises downstream is only meaningful if the rise exceeds what two "
        f"independent observations could produce by noise: 1.96·√2·σ, with σ = √(nugget) = {noise_sd:.2f} ft. "
        f"**Rule:** `reversal_tol` = **{rec_rev:g} ft**.\n\n"
        f"**Station spacing.** The profile is evaluated every `profile_step` ft and interpolated linearly to cells. "
        f"Against a 2.5 ft reference:\n\n| profile_step (ft) | max error (ft) | 99th pct (ft) |\n|---|---|---|\n"
        + "\n".join(f"| {r['profile_step']:g} | {r['max_interp_err_ft']:.4f} | {r['p99_interp_err_ft']:.4f} |" for r in step_rows)
        + f"\n\n**Rule:** the largest spacing whose 99th-percentile error stays ≤ 0.01 ft = **{rec_step:g} ft** "
          f"(maxima sit at FIS structure steps, where the profile is deliberately sharp).",
        [], [P("reversal_tol", DEFAULTS["reversal_tol"], rec_rev, "1.96·√2·√nugget"),
             P("profile_step", DEFAULTS["profile_step"], rec_step, "largest spacing with 99th-pct error ≤ 0.01 ft")])

# =============================================================================
# 14. MEMORY / RUN-SIZE / PIECE LENGTH
# =============================================================================
ram = total_ram_gb()
mem_txt, rec_win = "", DEFAULTS["max_window_mcells"]
try:
    cfg = dict(DEFAULTS)
    cfg.update(LAYERS)
    cfg.update(template="$segname_$objectid", profiles_only=False, plots=False, no_layers=True,
               variogram_file="", drainage_area=DRAINAGE_AREA, only_segments=[MEMORY_TEST_SEGMENT])
    if not MEMORY_TEST_SEGMENT:
        raise RuntimeError("no memory-test segment set (basin mode keeps the machine's budget)")
    _sweep_n[0] += 1
    cfg["out_dir"] = os.path.join(SWEEP_DIR, f"mem{_sweep_n[0]:03d}")
    V3["TIMING"].clear()
    tracemalloc.start()
    with contextlib.redirect_stdout(io.StringIO()):
        V3["run_helene_wse_kriging"](cfg)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    seg_ = next(s_ for s_ in BASE["segments"] if s_["name"] == MEMORY_TEST_SEGMENT)
    bb = seg_["geom"].boundingBox()
    capv = max(s_["lim_cap"] for s_ in BASE["segments"] if s_.get("path") == seg_.get("path"))
    win_cells = (bb.width() + 2 * capv) * (bb.height() + 2 * capv) / BASE["rx"] ** 2
    bpc = peak / win_cells
    rec_win = round(0.10 * ram * 1e9 / bpc / 1e6 / 10) * 10
    tm = V3["TIMING"]
    mem_txt = (f"Mapping `{MEMORY_TEST_SEGMENT}` (window {win_cells / 1e6:.1f} M cells) peaked at "
               f"{peak / 1e9:.2f} GB of Python/NumPy memory = **{bpc:.0f} bytes per window cell** "
               f"(GDAL's own buffers come on top; they are small for tiled DEMs). On this machine "
               f"({ram:.0f} GB RAM), a budget of 10% of RAM gives **{rec_win:g} M cells**, leaving ample room for "
               f"QGIS. Mapping time by step: " + ", ".join(f"{k} {v[0]:.1f}s" for k, v in tm.items()) + ".")
except Exception as ex:
    mem_txt = f"(memory test failed: {ex})"
caps = np.array([s_["lim_cap"] for s_ in BASE["segments"]])
med_cap = float(np.median(caps))
rec_piece = float(round(med_cap / 100) * 100)
section("13. Memory budget and pieces (`max_window_mcells`, `min_piece_ft`, `max_run_mcells`)",
        mem_txt + f"\n\nA window spans the piece plus the floodplain reach on every side, so its area is about "
                  f"(L + 2·cap)². Once a piece is shorter than about one cap ({med_cap:.0f} ft median here), halving "
                  f"it barely shrinks the window but doubles the pieces. **Rule:** `min_piece_ft` ≈ median cap, "
                  f"rounded = **{rec_piece:g} ft**.\n\n`max_run_mcells` only controls output file size (run grids "
                  f"are streamed, never held in memory). 400 M cells ≈ 1.6 GB per uncompressed float band, "
                  f"typically 5–20× smaller compressed and sparse -- a size QGIS opens comfortably. Kept at "
                  f"**{DEFAULTS['max_run_mcells']:g} M**.",
        [], [P("max_window_mcells", DEFAULTS["max_window_mcells"], rec_win, "10% of RAM ÷ measured bytes per cell"),
             P("min_piece_ft", DEFAULTS["min_piece_ft"], rec_piece, "≈ median floodplain cap"),
             P("max_run_mcells", DEFAULTS["max_run_mcells"], DEFAULTS["max_run_mcells"], "file size only")])

# =============================================================================
# REPORT
# =============================================================================
rec = {r["parameter"]: r["recommended"] for r in SUMMARY}
with open(os.path.join(OUT_DIR, "recommended_parameters.json"), "w", encoding="utf-8") as fh:
    json.dump({"network": NETWORK_LABEL, "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
               "n_hwm": n_hwm, "loo_rmse_ft": loo_rmse, "recommended": rec,
               "summary": SUMMARY}, fh, indent=2, default=str)
_DOCP = {"__name__": "helene_doc_print"}
exec(compile(open(os.path.join(SCRIPT_DIR, "Helene_Doc_Print.py"), encoding="utf-8").read(),
             "Helene_Doc_Print.py", "exec"), _DOCP)
lines = [f"# Parameter analysis -- Helene WSE kriging ({os.path.basename(V3_SCRIPT)}), {NETWORK_LABEL}",
         "",
         _DOCP["page_note"](landscape=True),
         "",
         f"Generated {datetime.datetime.now():%Y-%m-%d %H:%M} by `Helene_Parameter_Analysis.py` from "
         f"`{os.path.basename(V3_SCRIPT)}`. Inputs: `{STREAM_SOURCE}`, `{XS_SOURCE}`, `{HWM_SOURCE}`; DEM(s): "
         + ", ".join(f"`{os.path.basename(p)}`" for p in DEM_SOURCES)
         + (f"; mapped run `{MAPPED_RUN_DIR}`." if MAPPED_RUN_DIR else "."),
         "",
         "Every parameter below is set from the data by a stated rule, so the same analysis can be re-run on "
         "another watershed and will produce that watershed's values. "
         f"Baseline: {n_hwm} HWMs, leave-one-out RMSE {loo_rmse:.2f} ft.",
         "",
         "## Summary",
         "",
         "| Parameter | Current default | Data-driven value | Basis |",
         "|---|---|---|---|"]
lines += [f"| `{r['parameter']}` | {r['current']} | **{r['recommended']}** | {r['basis']} |" for r in SUMMARY]
for s_ in SECTIONS:
    lines += ["", f"## {s_['title']}", "", s_["body"], ""]
    lines += [f"![{s_['title']}]({f})" for f in s_["figures"]]
lines += ["", "## Not tuned here", "",
          "* `OWNERSHIP_SAMPLE_STEP` (10 ft): centerline sampling for nearest-segment ownership; location error "
          "≤ 5 ft, under two 3.125-ft cells. Finer sampling changes ownership only at cell scale.",
          "* `NODE_SNAP_TOLERANCE` (2 ft): segment end-to-end connectivity for joining runs; network topology "
          "tolerance, not a modelling choice.",
          "* `STREAM_NAME_ALIASES`: data cleaning for abbreviated SEGNAMEs; reviewed by hand.",
          "", f"_Analysis time {time.time() - t_start:.0f} s._"]
with open(os.path.join(OUT_DIR, "Parameter_Analysis.md"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines))
_pdf, _np = _DOCP["md_to_letter_pdf"](os.path.join(OUT_DIR, "Parameter_Analysis.md"), landscape=True)
print(f"Report: {os.path.join(OUT_DIR, 'Parameter_Analysis.md')}  + PDF ({_np} pages, US Letter landscape)  "
      f"({time.time() - t_start:.0f} s)")
