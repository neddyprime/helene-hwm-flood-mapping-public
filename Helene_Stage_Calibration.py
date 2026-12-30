"""
Helene_Stage_Calibration.py -- Helene stage above the DEM channel at every HWM used by the v5 products.

Prototype step for streams with no FIS study (2026-11-14). For each product in PRODUCTS it reads
HWM_Residuals.gpkg (HWMs used in the kriging, no ALTH marks) and, from the run's own inputs
(05_Tables/run_signature.json: streams, DEMs, drainage-area raster), measures at the channel point
nearest each mark on the mark's own path:
  thalweg   DEM channel bottom: minimum of a 7 x 7 cell neighbourhood (as v5 thalweg_at)
  da_sqmi   drainage area: largest value within 250 ft (as v5 DA_SNAP_FT)
  slope     channel slope: least-squares slope of the thalweg sampled every 100 ft within +/- SLOPE_HALF_FT
  stage     HWM elevation - thalweg  (Helene water height above the DEM channel)
  fis_stage FIS 1% WSE at the mark's station - thalweg (for comparison only)
Writes Results\\_v5_runs\\NoFIS_Prototype\\Stage_Calibration.csv.

Run: <QGIS python> Helene_Stage_Calibration.py
"""
import csv
import json
import os

import numpy as np
from osgeo import gdal, ogr
from qgis.core import QgsApplication, QgsVectorLayer, QgsGeometry, QgsPointXY, QgsFeatureRequest, QgsRectangle

gdal.UseExceptions()
ogr.UseExceptions()
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import helene_paths as HP          # data and results folders (helene_settings.json)
RESULTS = HP.RESULTS_ROOT
OUT_DIR = os.path.join(RESULTS, "_v5_runs", "NoFIS_Prototype")
PRODUCTS = {
    "FrenchBroad": r"FrenchBroad_HeleneWSE_v5_20261112",
    "HaywoodFBTribs": "FrenchBroad_HeleneWSE_v5_20261112/11_Haywood_Tributaries_v5",
    "Pigeon": r"Pigeon_HeleneWSE_v5_20261114",
    "Nolichucky": r"Nolichucky_HeleneWSE_v5_20261114",
    "WataugaElk": r"WataugaElk_HeleneWSE_v5_20261114",
    "LittleTennessee": r"LittleTennessee_Franklin_HeleneWSE_v5_20261113",
}
WIN = 7
DA_SNAP_FT = 250.0
SLOPE_HALF_FT = 1000.0
SLOPE_STEP_FT = 100.0


class Rasters:
    """Point / window reads from the first raster in a list that has data there."""

    def __init__(self, paths):
        self.ds = [gdal.Open(p) for p in paths if p and os.path.exists(p.split("|")[0])]

    def window(self, x, y, half_ft, reducer):
        for d in self.ds:
            g = d.GetGeoTransform()
            c, r = int((x - g[0]) / g[1]), int((y - g[3]) / g[5])
            h = max(1, int(round(half_ft / abs(g[1]))))
            c0, r0 = max(c - h, 0), max(r - h, 0)
            c1, r1 = min(c + h + 1, d.RasterXSize), min(r + h + 1, d.RasterYSize)
            if c1 <= c0 or r1 <= r0:
                continue
            b = d.GetRasterBand(1)
            a = b.ReadAsArray(c0, r0, c1 - c0, r1 - r0).astype(float)
            nd = b.GetNoDataValue()
            if nd is not None:
                a[a == nd] = np.nan
            a[a < -100000] = np.nan
            if np.isfinite(a).any():
                return reducer(a)
        return np.nan


def main():
    app = QgsApplication([], False)
    app.initQgis()
    os.makedirs(OUT_DIR, exist_ok=True)
    rows = []
    for basin, folder in PRODUCTS.items():
        P = os.path.join(RESULTS, folder)
        sig = json.load(open(os.path.join(P, "05_Tables", "run_signature.json")))
        da_path = os.path.join(P, "10_Input_Data", "DrainageArea_100ft_sqmi.tif")
        if not os.path.exists(da_path):
            da_path = sig["drainage_area"]
        dem = Rasters(sig["dems"])
        da = Rasters([da_path])
        cell = abs(dem.ds[0].GetGeoTransform()[1])
        streams = QgsVectorLayer(sig["stream"], "s", "ogr")
        feats = {f.id(): QgsGeometry(f.geometry()) for f in streams.getFeatures()}
        from qgis.core import QgsSpatialIndex
        idx = QgsSpatialIndex()
        for fid, g in feats.items():
            idx.addFeature(fid, g.boundingBox())
        hds = ogr.Open(os.path.join(P, "04_HWMs_and_Flags", "HWM_Residuals.gpkg"))
        h = hds.GetLayer(0)
        n0 = len(rows)
        for f in h:
            if not f.GetField("used") or f.GetGeometryRef() is None:
                continue
            q = str(f.GetField("quality") or "").lower()
            if "least" in q or "alth" in q:
                continue
            x, y = f.GetGeometryRef().GetX(), f.GetGeometryRef().GetY()
            pt = QgsGeometry.fromPointXY(QgsPointXY(x, y))
            dpath = f.GetField("dist_path")
            dpath = float(dpath) if dpath is not None else float(f.GetField("dist_cl") or 0)
            rad = max(dpath, 1.0) + 60.0
            cands = idx.intersects(QgsRectangle(x - rad, y - rad, x + rad, y + rad))
            best = None
            for fid in cands:
                d = feats[fid].distance(pt)
                if abs(d - dpath) <= 5.0 and (best is None or abs(d - dpath) < best[0]):
                    best = (abs(d - dpath), fid)
            if best is None:
                continue
            line = feats[best[1]]
            m = line.lineLocatePoint(pt)
            gc = line.interpolate(m) if m >= 0 else QgsGeometry()
            if gc.isNull() or gc.isEmpty():
                gc = line.nearestPoint(pt)
            c = gc.asPoint()
            z0 = dem.window(c.x(), c.y(), cell * (WIN // 2), np.nanmin)
            dmax = da.window(c.x(), c.y(), DA_SNAP_FT, lambda a: np.nanmax(np.abs(a)))   # negative = lower bound
            L = line.length()
            ss, zz = [], []
            for s in np.arange(max(m - SLOPE_HALF_FT, 0.0), min(m + SLOPE_HALF_FT, L) + 0.1, SLOPE_STEP_FT):
                gi = line.interpolate(float(s))
                if gi.isNull() or gi.isEmpty():
                    continue
                p = gi.asPoint()
                ss.append(s)
                zz.append(dem.window(p.x(), p.y(), cell * (WIN // 2), np.nanmin))
            ss, zz = np.array(ss), np.array(zz)
            ok = np.isfinite(zz)
            slope = abs(np.polyfit(ss[ok], zz[ok], 1)[0]) if ok.sum() >= 5 and np.ptp(ss[ok]) >= 400 else np.nan
            elev = float(f.GetField("elev"))
            fis = f.GetField("fis_wse")
            rows.append({"basin": basin, "hwm_id": f.GetField("hwm_id"), "path": f.GetField("path"),
                         "stream": f.GetField("stream"), "quality": f.GetField("quality"),
                         "sigma": f.GetField("sigma"), "x": x, "y": y, "dist_path": dpath,
                         "elev": elev, "thalweg": z0, "da_sqmi": dmax, "slope": slope,
                         "stage": elev - z0, "fis_stage": (float(fis) - z0) if fis is not None else np.nan,
                         "residual_v5": f.GetField("residual"), "loo_err_v5": f.GetField("loo_err")})
        print(f"{basin:16s} {len(rows) - n0:4d} HWMs", flush=True)
    with open(os.path.join(OUT_DIR, "Stage_Calibration.csv"), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", len(rows), "rows", flush=True)
    os._exit(0)


if __name__ == "__main__":
    main()
