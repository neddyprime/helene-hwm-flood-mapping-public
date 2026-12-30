# Final layer for creeks with no flood study: grids, marks, streams, README. Reads the finished runs only.
import release_config as C51
import collections, csv, glob, json, os, shutil, sys
import numpy as np
from osgeo import gdal, ogr
gdal.UseExceptions(); ogr.UseExceptions(); W = C51.W; B = os.path.dirname(W); O = B + r"\Creeks_No_Flood_Study"; K = C51.CREEKS; FT = .3048006
N = {"NOL": ("Nolichucky", "Nolichucky"), "PIG": ("Pigeon", "Pigeon"), "FB": ("FrenchBroad", "French Broad"), "WAT": ("WataugaElk", "Watauga"), "TUC": ("TuckasegeeOconaluftee", "Tuckasegee")}
def hw(p): d = ogr.Open(p); return {str(f.GetField("hwm_id")): dict(f.items(), x=f.GetGeometryRef().GetX(), y=f.GetGeometryRef().GetY()) for f in d.GetLayer(0)}
tot = collections.Counter(); E, rows, SR = [], [], []
for k, (fold, name) in N.items():
    M, P = rf"{W}\runs\Creeks_{k}_map", rf"{W}\runs\Creeks_{k}_prof_auto0"; assert os.path.isfile(M + r"\RUN_COMPLETE.json"), M
    dst = rf"{O}\{fold}"; os.makedirs(dst, exist_ok=True); H, T = hw(P + r"\HWM_Residuals.gpkg"), {r["path"]: r for r in csv.DictReader(open(P + r"\Path_Summary.csv"))}; S = {r["path"]: r for r in csv.DictReader(open(M + r"\Path_Summary.csv"))}
    G = []
    for kind in ("Depth", "WSE", "SD"):
        fs = sorted(glob.glob(rf"{M}\{kind}_*.tif")); os.makedirs(rf"{dst}\{kind}", exist_ok=True); names = []
        for f in fs:
            n = os.path.basename(f); shutil.copy2(f, rf"{dst}\{kind}\{n}"); names.append(n)
            if kind == "Depth": d = gdal.Open(f); G.append((d.GetGeoTransform(), d.ReadAsArray()))
        os.chdir(rf"{dst}\{kind}"); v = gdal.BuildVRT(f"{kind}_all_creeks.vrt", names, options=gdal.BuildVRTOptions(srcNodata=-9999, VRTNodata=-9999)); v = None; os.chdir(W)
    # area, and the part that the studied-stream maps also cover
    acres = over = 0.
    for h, z in G:
        wet = z > -9000; a = abs(h[1] * h[5]) / 43560; acres += wet.sum() * a; ny, nx = z.shape; m = np.zeros(z.shape, bool)
        for sub in (rf"{W}\runs\{fold}_t5_standard", rf"{W}\runs\{fold}_t5_lowconf"):
            for f in glob.glob(sub + r"\Depth_*.tif"):
                q = gdal.Open(f); g = q.GetGeoTransform(); x0, y0 = round((g[0] - h[0]) / h[1]), round((g[3] - h[3]) / h[5]); c0, c1, r0, r1 = max(x0, 0), min(x0 + q.RasterXSize, nx), max(y0, 0), min(y0 + q.RasterYSize, ny)
                if c0 < c1 and r0 < r1: m[r0:r1, c0:c1] |= q.ReadAsArray(c0 - x0, r0 - y0, c1 - c0, r1 - r0) > -9000
        over += (wet & m).sum() * a
    new = [i for i, r in H.items() if r["path"] and T[r["path"]]["trend"] != "FIS"]
    for i in new:
        r = H[i]; wetat = False
        for h, z in G:
            c, q = int((r["x"] - h[0]) / h[1]), int((r["y"] - h[3]) / h[5]); a = z[max(q - 1, 0):q + 2, max(c - 1, 0):c + 2] if q >= 0 and c >= 0 else z[:0]
            wetat |= bool((a > -9000).any())
        if r["used"] and r["loo_err"] is not None: E.append((r["loo_err"], r["loo_z"]))
        rd = lambda v, n=2: None if v is None else round(v, n)
        rows.append(dict(basin=name, hwm_id=i, survey_stream=r["stream"], mapped_as=r["path"], quality=r["quality"], elev_ft=round(r["elev"], 2), elev_m=round(r["elev"] * FT, 2), used=int(bool(r["used"])), error_m=None if r["loo_err"] is None else round(r["loo_err"] * FT, 2), predicted_sd_m=None if r["loo_sd"] is None else round(r["loo_sd"] * FT, 2), error_in_sd=rd(r["loo_z"]), water_mapped_at_mark=int(wetat), flag=r["flag"], x_ft=round(r["x"], 1), y_ft=round(r["y"], 1)))
    mi = 0.
    for p, v in T.items():
        if v["trend"] == "FIS": continue
        q = float(S.get(p, v)["mapped_ft"]) if p in S else 0.; mi += q / 5280; SR.append(dict(basin=name, stream=p, marks=sum(H[i]["path"] == p for i in new), marks_used=int(v["n_hwm_used"]), length_km=round(float(v["length_ft"]) * FT / 1000, 2), mapped_km=round(q * FT / 1000, 2)))
    shutil.copy2(K + rf"\work\{k}\NonFIS_inputs.gpkg", dst + r"\Streams_and_inputs.gpkg"); tot.update(marks=len(new), used=sum(bool(H[i]["used"]) for i in new), mi=mi, acres=acres, over=over, streams=sum(t["trend"] != "FIS" for t in T.values()), grids=len(G))
    print(f"{name}: creeks {sum(t['trend'] != 'FIS' for t in T.values())}, marks {len(new)}, mapped {mi * 1.609347:.1f} km, {acres * .404687:.0f} ha, of it also in the studied-stream maps {over * .404687:.0f} ha", flush=True)
for n, X in (("Marks.csv", rows), ("Streams.csv", SR)):
    with open(rf"{O}\{n}", "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(X[0])); w.writeheader(); w.writerows(X)
E = np.array(E); s = dict(streams=tot["streams"], marks=tot["marks"], marks_used=tot["used"], marks_with_error=len(E), rmse_m=round(float(np.sqrt((E[:, 0] ** 2).mean())) * FT, 2), median_abs_error_m=round(float(np.median(abs(E[:, 0]))) * FT, 2), bias_m=round(float(E[:, 0].mean()) * FT, 2), share_in_95_range=round(float((abs(E[:, 1]) <= 1.96).mean()), 3),
         mapped_km=round(tot["mi"] * 1.609347, 1), mapped_mi=round(tot["mi"], 1), area_ha=round(tot["acres"] * .404687), area_also_in_studied_maps_ha=round(tot["over"] * .404687), water_at_marks=sum(r["water_mapped_at_mark"] for r in rows))
json.dump(s, open(O + r"\Summary.json", "w"), indent=1); print(s)
open(O + r"\README.md", "w", encoding="utf-8").write(f"""# Creeks with no flood study, v5.2 (2026-12-29)

**These maps are less certain than the maps of the studied streams.** There is no FIS 1% level on these creeks. The water surface is the lidar channel plus an expected Helene height for the size of the watershed, adjusted to the high-water marks by kriging along the creek.

- **Uncertainty model:** exponential variogram (nugget 0.20 m2, sill 0.59 m2, range about 900 m). It was made from 524 marks on studied streams treated as if they had no flood study, weighted to match the sizes of these creeks.
- **Limit:** mapped where the kriging SD is at most 0.9 m (3 ft).
- **Coverage:** {s['streams']} creeks, {s['marks']} marks ({s['marks_used']} used), {s['mapped_km']:g} km ({s['mapped_mi']:g} miles), {s['area_ha']:,} ha.
- **Leave-one-out test:** root-mean-square error {s['rmse_m']:.2f} m, median error {s['median_abs_error_m']:.2f} m; {s['share_in_95_range']:.0%} of the marks fall inside the predicted 95% range ({s['marks_with_error']} marks).
- **Overlap:** {s['area_also_in_studied_maps_ha']:,} ha are also covered by the maps of the studied streams. Use the studied-stream value there.
- **Channel lines:** traced on the lidar terrain available on 2026-12-28. In the French Broad and Tuckasegee basins that terrain is older than the 2025 terrain used for the depths.

Each basin folder holds Depth, WSE and SD grids (US survey feet, EPSG:6543, NAVD88) and `Streams_and_inputs.gpkg`. `Marks.csv` and `Streams.csv` are in meters unless the column name says otherwise.
"""); sys.stdout.flush(); os._exit(0)
