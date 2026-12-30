# Mosaic of the Avery County tiles that v5 did not have, and the tiles next to them. Writes Inputs\v5.1_Sources\watauga_gap\terrain_gap.vrt.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import glob, os, sys
from osgeo import gdal
gdal.UseExceptions(); G = os.path.join(C51.SRC, "watauga_gap"); T = sorted(glob.glob(os.path.join(G, "dem03_new", "dem03_*.tif")))
if not any("1131250_893750" in t for t in T): T += glob.glob(os.path.join(C51.V5RUNS, "*", "_dem", "dem03_tiles", "dem03_1131250_893750.tif"))[:1]
v = gdal.BuildVRT(os.path.join(G, "terrain_gap.vrt"), T); v = None; print(len(T), "tiles"); sys.stdout.flush(); os._exit(0)
