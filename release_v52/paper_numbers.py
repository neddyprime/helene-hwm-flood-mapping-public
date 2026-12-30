# Every number of the manuscript that comes from the maps, for v5.2, in the paper's units. Reads finished runs only. Writes _Working\paper_numbers.json and prints them.
import release_config as C51
import csv, glob, json, os, sqlite3, sys
import numpy as np
from osgeo import gdal
gdal.UseExceptions(); W = C51.W; B = os.path.dirname(W); FT = .3048006; J = {}
BAS = ("FrenchBroad", "Nolichucky", "Pigeon", "TuckasegeeOconaluftee", "WataugaElk", "LittleTennessee")
for b in BAS:
    run = rf"{W}\runs\{b}_t5_standard"; c = sqlite3.connect(run + r"\HWM_Residuals.gpkg"); q = c.execute("select used, loo_err, loo_z, residual, flag from HWM_Residuals").fetchall()
    e = np.array([r[1] for r in q if r[0] and r[1] is not None]); z = np.array([r[2] for r in q if r[0] and r[1] is not None]); p = json.load(open(run + r"\run_signature.json"))["params"]; v = json.load(open(run + r"\Variogram_Model.json"))
    P = list(csv.DictReader(open(run + r"\Path_Summary.csv"))); g = lambda m: dict(nugget_ft2=round(m["c0"] - m["mean_err_var"], 4), nugget_m2=float("%.3g" % ((m["c0"] - m["mean_err_var"]) * FT ** 2)), b_ft=float("%.3g" % m["b"]), b_m=float("%.3g" % (m["b"] * FT ** 2 / FT ** m["a"])), a=round(m["a"], 2))
    J[b] = dict(used=sum(bool(r[0]) for r in q), rmse_m=round(float(np.sqrt((e ** 2).mean())) * FT, 2), n=len(e), in95=round(float((abs(z) <= 1.96).mean()), 3), flagged3=int((abs(z) > 3).sum()), settings={k: p[k] for k in ("krige_k", "struct_ratio", "struct_test_dist", "reversal_tol")}, scale=v.get("borrow_scale"), pooled=g(v), classes={k: g(m) for k, m in (v.get("classes") or {}).items()}, breaks=v.get("da_class_breaks"),
                mapped_km=round(sum(float(r["mapped_ft"]) for r in P) * FT / 1000, 1), paths=len(P))
def sdstat(kind):          # area by SD, French Broad quarry mask not needed for the SD
    H = np.zeros(5001, np.int64)
    A = {}
    for b in BAS:
        h0 = H.sum()
        for f in glob.glob(rf"{W}\runs\{b}_t5_{kind}\SD_*.tif"):
            d = gdal.Open(f); B_ = d.GetRasterBand(1)
            for y in range(0, d.RasterYSize, 2048):
                for x in range(0, d.RasterXSize, 2048):
                    w, h = min(2048, d.RasterXSize - x), min(2048, d.RasterYSize - y)
                    if not B_.GetDataCoverageStatus(x, y, w, h)[0] & gdal.GDAL_DATA_COVERAGE_STATUS_DATA: continue
                    a = B_.ReadAsArray(x, y, w, h); a = a[a > -9000]; H += np.bincount(np.clip((a * 1000).astype(int), 0, 5000), minlength=5001)
        A[b] = round(float(H.sum() - h0) * 3.125 ** 2 / 43560 * .4046873, 1)
    c = np.cumsum(H) / H.sum(); q = lambda p: round(int(np.searchsorted(c, p)) / 1000 * FT, 2); return dict(median_m=q(.5), p5_m=q(.05), p95_m=q(.95), over_half_ft=round(float(H[501:].sum() / H.sum()), 4), hectares=round(H.sum() * 3.125 ** 2 / 43560 * .4046873), hectares_by_basin=A)
J["sd_standard"], J["sd_low"] = sdstat("standard"), sdstat("lowconf")
json.dump(J, open(W + r"\paper_numbers.json", "w"), indent=1)
for k, v in J.items(): print(k, json.dumps(v))
print("total used", sum(J[b]["used"] for b in BAS), "flagged |z| > 3:", sum(J[b]["flagged3"] for b in BAS)); sys.stdout.flush(); os._exit(0)
