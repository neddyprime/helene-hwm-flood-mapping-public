"""Overlay building footprints on the final v5 depth grids.   Overlay_Depth.py <buildings.gpkg> <out.csv>

Every 3.125-ft depth cell whose center is inside a footprint is read. One row per building and tier (main = kriging SD <= 2 ft, low = LowConfidence):
wet cells, mean and maximum depth, kriging SD at the deepest cell. The quarry-pit mask is applied. Work is split over processes by grid tile.
"""
import os as _os; _ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."] * 4)).replace("\\", "/"); REL51 = _os.environ.get("HELENE_RELEASE_REL", "v5.2"); T25 = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Inputs/v5.1_Sources/terrain_2025"; PIT = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Results/" + REL51 + "/_Working/dem"
import collections, csv, glob, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from osgeo import gdal, ogr
gdal.UseExceptions(); ogr.UseExceptions(); gdal.SetCacheMax(256 * 2 ** 20)
R = os.environ.get("HELENE_DATA_ROOT", _ROOT).rstrip("/") + "/Results/"; FB = REL51 + "/FrenchBroad"
P = [FB, REL51 + "/LittleTennessee", REL51 + "/TuckasegeeOconaluftee",
     REL51 + "/Pigeon", REL51 + "/Nolichucky", REL51 + "/WataugaElk"]
MASK = R + FB + "/10_Input_Data/Masks/FrenchBroad_QuarryPit_Mask.gpkg"; N = 2048


def grids():
    for p in P:
        for tier, a in (("main", ""), ("low", "/09_LowConfidence")):
            for f in glob.glob(R + p + a + "/01_Depth/Depth_*.tif"):
                run = os.path.basename(f)[len("Depth_"):]
                s = [q for q in glob.glob(R + p + a + "/03_Kriging_SD/*.tif") if os.path.basename(q).split("SD_", 1)[-1] == run]
                yield p, tier, f, s


def tile(a):
    B, p, tier, f, sdf, x0, y0, w, h = a; g = gdal.Open(f); D = g.GetRasterBand(1).ReadAsArray(x0, y0, w, h); wet = (D != -9999) & np.isfinite(D)
    nw = int(wet.sum())
    if not nw: return [], 0, 0
    t = g.GetGeoTransform(); X, Y = t[0] + x0 * t[1], t[3] + y0 * t[5]; bad = int((D[wet] <= 0).sum())

    def burn(path, **k):
        d = ogr.Open(path); l = d.GetLayer(0); l.SetSpatialFilterRect(X, Y + h * t[5], X + w * t[1], Y)
        m = gdal.GetDriverByName("MEM").Create("", w, h, 1, gdal.GDT_Int32); m.SetGeoTransform((X, t[1], 0, Y, 0, t[5])); m.SetProjection(g.GetProjection())
        if l.GetFeatureCount(): gdal.RasterizeLayer(m, [1], l, **k)
        return m.ReadAsArray()
    wet &= (D > 0) & (D < 100)     # 100 ft and over: a ground-elevation gap in the DEM (one building, Nolichucky), not water
    if "FrenchBroad" in p: wet &= burn(MASK, burn_values=[1]) == 0
    I = burn(B, options=["ATTRIBUTE=bid"]); k = wet & (I > 0)
    if not k.any(): return [], nw, bad
    gs = gdal.Open(sdf); S = gs.GetRasterBand(1).ReadAsArray(x0, y0, w, h)[k]; i, d = I[k], D[k]; o = np.lexsort((d, i)); i, d, S = i[o], d[o], S[o]
    u, st, n = np.unique(i, return_index=True, return_counts=True); e = st + n - 1; s = np.add.reduceat(d.astype(float), st)
    return [(int(b), tier, p.rsplit("/", 1)[1], int(c), float(q), float(m), float(v)) for b, c, q, m, v in zip(u, n, s, d[e], S[e])], nw, bad


if __name__ == "__main__":
    src, out = sys.argv[1], sys.argv[2]; W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/working/"; os.makedirs(W, exist_ok=True); B = W + os.path.basename(out)[:-4] + "_ids.gpkg"
    if not os.path.exists(B): gdal.VectorTranslate(B, src, format="GPKG", layerName="b", SQLStatement="SELECT fid + 0 AS bid, geom FROM structures", SQLDialect="SQLITE")
    _d = ogr.Open(B); assert _d.GetLayer(0).GetLayerDefn().GetFieldIndex("bid") >= 0, "bid field missing"; _d = None
    jobs, k = [], collections.Counter()
    for p, tier, f, s in grids():
        assert len(s) == 1, (f, s)
        g, q = gdal.Open(f), gdal.Open(s[0]); assert g.GetGeoTransform() == q.GetGeoTransform() and g.RasterXSize == q.RasterXSize, f
        for y in range(0, g.RasterYSize, N):
            for x in range(0, g.RasterXSize, N):
                w, h = min(N, g.RasterXSize - x), min(N, g.RasterYSize - y)
                if g.GetRasterBand(1).GetDataCoverageStatus(x, y, w, h)[0] & gdal.GDAL_DATA_COVERAGE_STATUS_DATA: jobs.append((B, p, tier, f, s[0], x, y, w, h))
    A = {}
    with ProcessPoolExecutor(min(8, max(2, os.cpu_count() // 2))) as ex:
        for j, (rows, nw, bad) in zip(jobs, ex.map(tile, jobs, chunksize=4)):
            k[j[1], j[2], "wet acres"] += nw * 9.765625 / 43560; k["cells <= 0"] += bad
            for b, t, pr, n, q, m, v in rows:
                a = A.get((b, t))
                if a is None: A[b, t] = [pr, n, q, m, v]
                else:
                    a[1] += n; a[2] += q
                    if m > a[3]: a[0], a[3], a[4] = pr, m, v
    with open(out, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["bid", "tier", "product", "wet_cells", "mean_depth_ft", "max_depth_ft", "sd_at_max_ft"])
        for (b, t), a in sorted(A.items()): w.writerow([b, t, a[0], a[1], round(a[2] / a[1], 3), round(a[3], 3), round(a[4], 3)])
    print(len(jobs), "tiles", len(A), "rows")
    for a, v in k.items(): print(" ", a, round(v, 1))
