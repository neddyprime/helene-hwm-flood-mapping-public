"""
Helene_Stage_Model_Fit.py -- fit the Helene stage-above-channel model used by the v5 "stage_model" option.

    ln(stage) = a + b * ln(DA)      stage = HWM elevation - DEM thalweg (ft), DA in sq mi
    prediction = bias * exp(a + b ln DA),  bias = exp(var(ln residual) / 2)  (mean-unbiased)

Input: Results\\_v5_runs\\NoFIS_Prototype\\Stage_Calibration.csv (Helene_Stage_Calibration.py).
Writes, in the same folder:
  Stage_Model_all.json             fitted to every basin (for mapping streams with no FIS study)
  Stage_Model_without_<basin>.json fitted without that basin (for honest hidden-FIS tests)
  Stage_Model_LeaveBasinOut.csv    leave-basin-out errors by basin and drainage-area class
Each JSON also carries the leave-basin-out RMSE per drainage-area class: the SD to attach to a
trend-only ("Modeled") surface.

Run: python (QGIS's Python works) Helene_Stage_Model_Fit.py
"""
import csv
import json
import os

import numpy as np

import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import helene_paths as HP          # data and results folders (helene_settings.json)
D = HP.results("_v5_runs", "NoFIS_Prototype")
BREAKS = (22.0, 87.0)
R = list(csv.DictReader(open(os.path.join(D, "Stage_Calibration.csv"))))


def col(k):
    return np.array([float(r[k]) if r[k] not in ("", "nan", "None") else np.nan for r in R])


st, da = col("stage"), col("da_sqmi")
B = np.array([r["basin"] for r in R])
ok = np.isfinite(st) & np.isfinite(da) & (st > 0) & (da > 0)
cls = np.digitize(da, BREAKS)


def fit(m):
    X = np.column_stack([np.ones(m.sum()), np.log(np.maximum(da[m], 0.05))])
    y = np.log(st[m])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    return {"a": float(coef[0]), "b": float(coef[1]), "bias": float(np.exp(np.var(y - X @ coef) / 2)),
            "n": int(m.sum())}


def predict(M, d):
    return M["bias"] * np.exp(M["a"] + M["b"] * np.log(np.maximum(d, 0.05)))


pred = np.full(len(R), np.nan)
models = {}
for b in np.unique(B):
    M = fit(ok & (B != b))
    models[b] = M
    pred[ok & (B == b)] = predict(M, da[ok & (B == b)])
err = st - pred
rows = []
for b in list(np.unique(B)) + ["ALL"]:
    for c in (0, 1, 2, "all"):
        k = ok & ((B == b) if b != "ALL" else True) & ((cls == c) if c != "all" else True)
        if k.sum():
            rows.append({"basin": b, "da_class": c, "n": int(k.sum()), "rmse_ft": float(np.sqrt(np.mean(err[k] ** 2))),
                         "median_abs_ft": float(np.median(np.abs(err[k]))), "bias_ft": float(np.mean(err[k]))})
with open(os.path.join(D, "Stage_Model_LeaveBasinOut.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
cls_rmse = {str(r["da_class"]): r["rmse_ft"] for r in rows if r["basin"] == "ALL" and r["da_class"] != "all"}
note = ("ln(stage) = a + b ln(DA); stage = HWM - DEM thalweg (ft); prediction = bias*exp(a + b ln DA). "
        "lbo_rmse_by_class: leave-basin-out RMSE (ft) by drainage-area class (<22, 22-87, >87 sq mi).")
for b, M in models.items():
    json.dump(dict(M, excluded_basin=b, lbo_rmse_by_class=cls_rmse, note=note),
              open(os.path.join(D, f"Stage_Model_without_{b}.json"), "w"), indent=2)
M = fit(ok)
json.dump(dict(M, excluded_basin="", lbo_rmse_by_class=cls_rmse, note=note),
          open(os.path.join(D, "Stage_Model_all.json"), "w"), indent=2)
print("all-basin model", M)
for r in rows:
    if r["da_class"] == "all" or r["basin"] == "ALL":
        print(f"{r['basin']:16s} class {r['da_class']!s:4s} n={r['n']:4d} RMSE {r['rmse_ft']:5.2f}  "
              f"median|e| {r['median_abs_ft']:5.2f}  bias {r['bias_ft']:+5.2f}")
