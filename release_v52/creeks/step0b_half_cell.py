# Step 0b: copies of the 100 ft terrain and watershed-area grids, moved 50 ft west and 50 ft north (half a cell). Cell values do not change.
# Usage: step0b_half_cell.py <basin>. Reads the v5 run files, writes ..\\work\\<basin> only.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from basins import cfg
from osgeo import gdal
gdal.UseExceptions(); gdal.SetConfigOption("GDAL_PAM_ENABLED", "NO"); C = cfg(sys.argv[1])
if C["key"] == "FB": print("FB: county rasters, no correction")
else:
    for a, b in ((C["dem100_v5"], C["dem100"]), (C["da_v5"], C["da"])):
        d = gdal.Open(a); g = d.GetGeoTransform(); assert g[1] == 100 and g[5] == -100
        x, y = g[0] - 50, g[3] + 50
        gdal.Translate(b, d, outputBounds=[x, y, x + 100 * d.RasterXSize, y - 100 * d.RasterYSize], creationOptions=["COMPRESS=LZW", "TILED=YES"])
        e = gdal.Open(b); assert e.RasterXSize == d.RasterXSize and e.GetGeoTransform()[0] == x and e.GetGeoTransform()[3] == y and np.array_equal(e.ReadAsArray(), d.ReadAsArray(), equal_nan=True); print(C["key"], os.path.basename(b), e.GetGeoTransform())
sys.stdout.flush(); os._exit(0)
