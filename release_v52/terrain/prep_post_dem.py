# Prepares the post-Helene terrain for the v5 engine. Usage: prep_post_dem.py LTR|TUCK|FB
# Copies cells unchanged (nearest, same 3.125-ft grid) and only converts the nodata value (3.4e38 to -9999) and drops the vertical part of the CRS.
# Prints a difference summary against the terrain used in v5. Writes the rasters and terrain_2025.json in Inputs\v5.1_Sources\terrain_2025.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import glob, json, os, sys
import numpy as np
from osgeo import gdal
gdal.UseExceptions(); gdal.SetCacheMax(2 << 30)
b = sys.argv[1]; W = C51.TERRAIN; os.makedirs(W, exist_ok=True)
S = C51.RAW + r"\DEM\SDD_QL1_2025_CountyRasters"; V = C51.V5RUNS; O = C51.RAW + r"\DEM\County_3ft"
new = lambda c: next(p for p in glob.glob(rf"{S}\{c}\raster\{c}_*_03ft_CountywideRaster.tif"))   # Henderson is named QL1_2025, the others 2025_QL1
FBC = ("Buncombe", "Henderson", "Madison", "Transylvania"); CO = ["COMPRESS=LZW", "PREDICTOR=3", "TILED=YES", "BIGTIFF=YES", "NUM_THREADS=ALL_CPUS"]


def copy(src, dst, bounds=None):
    d = gdal.Open(src); g = d.GetGeoTransform(); nd = d.GetRasterBand(1).GetNoDataValue(); bounds = bounds or [g[0], g[3] - 3.125 * d.RasterYSize, g[0] + 3.125 * d.RasterXSize, g[3]]
    for v in (g[0], g[3]):   # some county grids (old and new) start 0.01 ft off the lattice; nearest-cell copying still takes the same cell
        assert abs(v - 3.125 * round(v / 3.125)) < 0.02, ("grid is not on the 3.125-ft lattice", src, v)
    bounds = [round(v / 3.125) * 3.125 for v in bounds]; tmp = dst + ".tmp.tif"
    gdal.Warp(tmp, src, format="GTiff", srcSRS="EPSG:6543", dstSRS="EPSG:6543", outputBounds=bounds, xRes=3.125, yRes=3.125, resampleAlg="near", srcNodata=nd, dstNodata=-9999, creationOptions=CO, multithread=True, warpMemoryLimit=2048)
    os.replace(tmp, dst)


def summary(new_, old_):
    """New minus old on every 8th cell of the old grid."""
    a, o = gdal.Open(new_), gdal.Open(old_); g = o.GetGeoTransform(); nx, ny = o.RasterXSize // 8, o.RasterYSize // 8
    bb = [g[0], g[3] - ny * 25.0, g[0] + nx * 25.0, g[3]]; R = [gdal.Warp("", d, format="MEM", outputBounds=bb, width=nx, height=ny, resampleAlg="near", dstNodata=-9999).ReadAsArray() for d in (a, o)]
    v = [(r > 0) & (r < 8000) for r in R]; k = v[0] & v[1]; d = (R[0] - R[1])[k]
    print(os.path.basename(new_), "| odd values in new:", int(((R[0] != -9999) & ~v[0]).sum()), "| cells old", int(v[1].sum()), "new", int(v[0].sum()), "old only", int((v[1] & ~v[0]).sum()),
          "| new minus old: median", round(float(np.median(d)), 3), "p5/p95", np.round(np.percentile(d, [5, 95]), 2), "| share identical (under 0.001 ft)", round(float((np.abs(d) < 0.001).mean()), 3), "| share over 1 ft", round(float((np.abs(d) > 1).mean()), 3), flush=True)


if b == "LTR":
    old = V + r"\LittleTennessee_Franklin\_dem\LittleTennessee_Franklin_DEM03_3ft.tif"; p = W + r"\Macon_2025_Franklin.tif"
    copy(new("Macon"), p, [685000, 537500, 703125, 565625]); summary(p, old); paths = [p]
elif b == "TUCK":
    old = V + r"\TuckasegeeOconaluftee\_dem\dem03_tiles\dem03_gaps.vrt"; p = W + r"\Swain_2025_Tuckasegee.tif"; bb = [618750, 543750, 800000, 700000]
    copy(new("Swain"), p, bb); summary(p, old); q = W + r"\Swain_2025_with_Jackson_2025.vrt"
    gdal.BuildVRT(q, [old, p], srcNodata=-9999, VRTNodata=-9999, outputBounds=bb, xRes=3.125, yRes=3.125).FlushCache(); summary(q, old); paths = [q]   # the last source (Swain 2025) is on top
else:
    paths = []
    only = sys.argv[2:]                                      # optional county names: prepare just those (so counties can run side by side), then stop
    for c in only or FBC:
        p = rf"{W}\{c}_2025.tif"; paths.append(p)
        if only or not os.path.exists(p): copy(new(c), p); summary(p, rf"{O}\{c}_Ground_3ft.tif")
    if only: sys.stdout.flush(); os._exit(0)
J = W + r"\terrain_2025.json"; j = json.load(open(J, encoding="utf-8-sig")) if os.path.exists(J) else {}; j[b] = [os.path.basename(p) for p in paths]; json.dump(j, open(J, "w"), indent=1); print(paths); sys.stdout.flush(); os._exit(0)
