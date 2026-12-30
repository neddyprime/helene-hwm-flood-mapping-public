# Downloads the 9 missing NC OneMap DEM03 tiles for Avery County. Usage: fetch_tiles.py <index 0-8>
# Writes only Inputs\v5.1_Sources\watauga_gap\dem03_new. Uses the project's own tile routine, NC OneMap only.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import os, sys
import Helene_WSE_Run_Basin as RB
D = os.path.join(C51.SRC, "watauga_gap", "dem03_new"); S = 6250.0
x, y = [(1137500, 887500), (1137500, 893750), (1143750, 881250), (1143750, 887500), (1150000, 881250), (1150000, 887500), (1150000, 893750), (1156250, 881250), (1156250, 887500)][int(sys.argv[1])]; p = os.path.join(D, f"dem03_{x}_{y}.tif")
if not os.path.isfile(p): RB._dem_tile(p, (x, y, x + S, y + S), 2000, "RSP_NearestNeighbor", "nconemap")
a = RB._read_raw(p); ok = a[a > -9998]; print(os.path.basename(p), f"{os.path.getsize(p) / 1e6:.1f} MB, no data {100 * (a <= -9998).mean():.0f}%, {ok.min() if ok.size else 0:.0f} to {ok.max() if ok.size else 0:.0f} ft"); sys.stdout.flush(); os._exit(0)