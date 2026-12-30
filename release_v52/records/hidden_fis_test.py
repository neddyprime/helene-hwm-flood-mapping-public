# Hidden flood-study test on Pigeon streams with the version 5.2 code, marks and settings: with the FIS 1% levels, and with a starting level from lidar and watershed area (relation fitted without Pigeon marks).
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 1)); import release_config as C51; W = C51.W; v = sys.argv[1]; O = W + rf"\hidden_fis_test\{v}"; os.makedirs(os.path.dirname(O), exist_ok=True)
E = {"fis": {}, "dem_stage": {"trend_mode": "dem", "stage_model": C51.RESULTS + r"\_v5_runs\NoFIS_Prototype\Stage_Model_without_Pigeon.json"}}
E["dem_stage_s300"] = dict(E["dem_stage"], thalweg_smooth_ft=300.0)
sys.argv = ["run_basin.py", "Pigeon", "t5", "profiles"]; src = open(W + r"\code\run_basin.py", encoding="utf-8").read(); a = "RB.run_v5(base, out,"; assert src.count(a) == 1
src = src.replace(a, "base.update(EXTRA); RB.run_v5(base, OUT,"); exec(compile(src, W + r"\code\run_basin.py", "exec"), {"__name__": "x", "__file__": W + r"\code\run_basin.py", "EXTRA": E[v], "OUT": O})