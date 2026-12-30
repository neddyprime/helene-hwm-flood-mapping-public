# Step 3c: does each new stream rise from its mouth (first point) to its head? Lists every stream with lidar channel levels along it. Read only.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from basins import cfg
from osgeo import gdal, ogr
gdal.UseExceptions(); C = cfg(sys.argv[1]); W = C["W"]; dem = gdal.BuildVRT("", C["county"] or [W + r"\terrain_nonfis.vrt"]); g = dem.GetGeoTransform()
F = ogr.Geometry(ogr.wkbMultiLineString); d = ogr.Open(W + r"\NonFIS_inputs.gpkg"); N = []
for f in d.GetLayerByName("streams"):
    q = f.GetGeometryRef()
    if q is None: continue
    if f.GetField("source") == "DEM": N.append((f.GetField("SEGNAME"), q.Clone()))
    else: [F.AddGeometry(q.GetGeometryRef(k) if q.GetGeometryCount() else q) for k in range(max(1, q.GetGeometryCount()))]
def z(x, y):
    a = dem.ReadAsArray(int((x - g[0]) / g[1]) - 5, int((y - g[3]) / g[5]) - 5, 11, 11).astype(float); a[(a < 100) | (a > 9000)] = np.nan
    return float(np.nanmin(a)) if np.isfinite(a).any() else np.nan
bad = 0
for n, q in N:
    s = np.linspace(0, q.Length(), 9); v = np.array([z(q.Value(float(t)).GetX(), q.Value(float(t)).GetY()) for t in s]); p = q.Value(0.0)
    o = [m for m, r in N if m != n and r.Distance(p) < 30]; dF = p.Distance(F); m = np.maximum.accumulate(v) - v; fl = "  <-- FALLS going upstream by %.0f ft" % np.nanmax(m) if np.nanmax(m) > 5 else ""; j = "" if dF < 30 or o else "  <-- mouth joins nothing (%.0f ft from a studied stream)" % dF
    if fl or j: bad += 1; print(C["key"], n, np.round(v).tolist(), "mouth on", o, fl, j)
print(C["key"], "streams", len(N), "to look at", bad); sys.stdout.flush(); os._exit(0)
