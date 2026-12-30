# Two false pits in the French Broad River in the 2025 Buncombe raster (ground as low as 1,093 ft where the river is near 1,890 ft).
# Writes a small patch raster in which cells more than 3 ft below the river surface around each pit are filled from their surroundings.
# The county raster is not changed; the patch is listed after it, so it wins in the mosaic.
import release_config as C51
import os, sys
import numpy as np
from osgeo import gdal
from scipy import ndimage
gdal.UseExceptions()
W = C51.W
SRC = (C51.TERRAIN + r"\Buncombe_2025.tif")
d = gdal.Open(SRC); g = d.GetGeoTransform(); X0, X1, Y0, Y1 = 929900, 931300, 710900, 712000
c0, r0 = int((X0 - g[0]) / g[1]), int((Y1 - g[3]) / g[5]); nc, nr = int((X1 - X0) / g[1]), int((Y1 - Y0) / g[1])
a = d.GetRasterBand(1).ReadAsArray(c0, r0, nc, nr).astype(np.float32); f = a.copy()
lab, n = ndimage.label(a < 1850)                       # nothing real is this low here; the river is near 1,890 to 1,905 ft
print("pits", n)
bad = np.zeros(a.shape, bool)
for i in range(1, n + 1):
    core = lab == i; ring = ndimage.binary_dilation(core, iterations=30) & ~ndimage.binary_dilation(core, iterations=15)
    river = float(np.percentile(a[ring], 10))          # river surface around the pit
    grown = ndimage.binary_dilation(core, iterations=30) & (a < river - 3)
    bad |= grown; r, c = np.nonzero(grown)
    print(f"  pit {i}: {int(grown.sum())} cells, lowest {a[core].min():.0f} ft, river near {river:.1f} ft, x {g[0] + (c0 + c.min()) * g[1]:.0f}, y {g[3] + (r0 + r.min()) * g[5]:.0f}")
idx = ndimage.distance_transform_edt(bad, return_distances=False, return_indices=True); f[bad] = a[tuple(idx)][bad]
os.makedirs(W + r"\dem", exist_ok=True); out = W + r"\dem\Buncombe_2025_pit_patch.tif"
t = gdal.GetDriverByName("GTiff").Create(out, nc, nr, 1, gdal.GDT_Float32, ["COMPRESS=LZW", "TILED=YES"])
t.SetGeoTransform((g[0] + c0 * g[1], g[1], 0, g[3] + r0 * g[5], 0, g[5])); t.SetProjection(d.GetProjection())
t.GetRasterBand(1).SetNoDataValue(-9999); t.GetRasterBand(1).WriteArray(f); t = None
print("lowest ground before, after:", float(a.min()), float(f.min()), "| cells changed", int(bad.sum()))
sys.stdout.flush(); os._exit(0)
