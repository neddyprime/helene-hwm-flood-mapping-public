r"""Compares two release folders. Usage: compare_releases.py <folder A> <folder B> [profiles,tables,grids]
Profiles and tables: rows that differ. Grids: cells that differ. Folders are relative to the results folder. Writes nothing."""
import csv, glob, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from osgeo import gdal, ogr
import release_config as C
gdal.UseExceptions(); ogr.UseExceptions(); gdal.SetCacheMax(256 * 2 ** 20)
BASINS = ["FrenchBroad", "Nolichucky", "Pigeon", "TuckasegeeOconaluftee", "WataugaElk", "LittleTennessee"]


def rows(p): return list(csv.reader(open(p, encoding="utf-8-sig", errors="replace")))


def table(q):
    a, b, n = q; x, y = rows(a), rows(b)
    if x == y: return n, "same", len(x)
    d = sum(p != r for p, r in zip(x, y)) + abs(len(x) - len(y)); big = 0.0
    for p, r in zip(x, y):
        for u, v in zip(p, r):
            if u != v:
                try: big = max(big, abs(float(u) - float(v)))
                except ValueError: big = float("inf")
    return n, f"{d} rows differ of {len(x)} and {len(y)}; largest difference of a number {big:g} (inf: text)", len(x)


def grid(q):
    a, b, n = q; x, y = gdal.Open(a), gdal.Open(b)
    if (x.RasterXSize, x.RasterYSize, x.GetGeoTransform()) != (y.RasterXSize, y.RasterYSize, y.GetGeoTransform()): return n, "different size or position", 0
    d = t = 0; m = 0.0
    for r in range(0, x.RasterYSize, 1024):
        k = min(1024, x.RasterYSize - r); u, v = x.ReadAsArray(0, r, x.RasterXSize, k), y.ReadAsArray(0, r, x.RasterXSize, k); e = u != v; t += int((u != -9999).sum())
        if e.any(): d += int(e.sum()); m = max(m, float(np.abs(u[e].astype(float) - v[e]).max()))
    return n, "same" if d == 0 else f"{d} cells differ, largest {m:g}", t


def pairs(A, B, pat):
    f = lambda R: {os.path.relpath(p, R): p for q in pat for p in glob.glob(os.path.join(R, q), recursive=True)}
    a, b = f(A), f(B); only = sorted(set(a) ^ set(b)); return [(a[k], b[k], k) for k in sorted(set(a) & set(b))], only


if __name__ == "__main__":
    A, B = [os.path.join(C.RESULTS, x) for x in sys.argv[1:3]]; K = (sys.argv[3] if len(sys.argv) > 3 else "profiles,tables,grids").split(","); J = []
    if "profiles" in K: J.append(("profiles", table, *pairs(A, B, [rf"_Working\runs\{b}_t5_{k}\{f}.csv" for b in BASINS for k in ("profiles", "standard", "lowconf") for f in ("Profiles", "Structures", "Path_Summary", "XS_Review")] + [rf"_Working\runs\Creeks_*_{k}\{f}.csv" for k in ("map", "prof_auto0") for f in ("Profiles", "Path_Summary")])))
    if "tables" in K: J.append(("tables", table, *pairs(A, B, [f"{d}\\**\\*.csv" for d in ["Buildings", "Creeks_No_Flood_Study", "Figures", "Flood_Profiles", "Gauges", "HWM_Tables", "Quality_Checks", "Roads_and_Structures"] + BASINS])))
    if "grids" in K: J.append(("grids", grid, *pairs(A, B, [f"{b}\\{s}{k}\\*.tif" for b in BASINS for s in ("", "09_LowConfidence\\") for k in ("01_Depth", "02_WSE", "03_Kriging_SD")] + [r"Creeks_No_Flood_Study\*\*\*.tif"])))
    with ProcessPoolExecutor(8) as ex:
        for name, fn, P, only in J:
            R = list(ex.map(fn, P)); s = [r for r in R if r[1] == "same"]; print(f"{name}: {len(R)} files in both, {len(s)} the same ({sum(r[2] for r in s):,} {'cells with a value' if fn is grid else 'rows'}); in one folder only: {len(only)}")
            for r in R:
                if r[1] != "same": print("   ", r[0], "|", r[1])
            for o in only[:40]: print("    only in one:", o)
    sys.stdout.flush(); os._exit(0)
