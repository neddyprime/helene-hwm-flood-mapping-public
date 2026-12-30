# Step 1: channels from the 100 ft terrain (0.25 sq mi and larger) and the candidate marks of one basin. Usage: step1_extract.py <basin>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import collections, csv, os, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from basins import cfg; C = cfg(sys.argv[1]); W = C["W"]; B = C["key"]
sys.path.insert(0, C51.REPO); import helene_paths as HP
from osgeo import gdal, ogr
gdal.UseExceptions(); D = C51.CREEKS
if B == "FB" and not os.path.isfile(C["dem100"]):
    a = gdal.Open(C["da"]); g = a.GetGeoTransform(); v = gdal.BuildVRT("", C["county"]); print("projection match", a.GetProjection()[:60], "|", v.GetProjection()[:60])
    gdal.Warp(C["dem100"], v, outputBounds=[g[0], g[3] - 100 * a.RasterYSize, g[0] + 100 * a.RasterXSize, g[3]], xRes=100, yRes=100, resampleAlg="bilinear", dstNodata=-9999, outputType=gdal.GDT_Float32, multithread=True, warpMemoryLimit=1000)
o = os.path.join(W, "streams_raw_0.25sqmi.gpkg")
if not os.path.isfile(o):
    p = subprocess.run([HP.QGIS_PROCESS, "run", "grass:r.stream.extract", "--", "elevation=" + C["dem100"], f"threshold={round(.25 * 2787.84)}", "d8cut=0", f"stream_vector={o}", "GRASS_REGION_CELLSIZE_PARAMETER=100", "GRASS_OUTPUT_TYPE_PARAMETER=2"], stdout=open(o + ".log", "w"), stderr=subprocess.STDOUT)
inv = list(csv.DictReader(open(D + r"\work\inventory.csv", encoding="utf-8-sig")))
def basin(r):      # the creek decides, not the nearest studied stream
    if r["stream"] in ("Indian Creek", "Price Creek") and r["county"] == "Yancey": return "NOL"
    if r["stream"] == "Crabtree Creek" and r["county"] == "Haywood": return "PIG"
    return r["basin"]
ids = {r["hwm_id"] for r in inv if basin(r) == B} | C["move"]
if B == "NOL": ids |= {r["hwm_id"] for r in csv.DictReader(open(C51.SRC + r"\creeks\nolichucky_first_pass\candidate_marks.csv", encoding="utf-8-sig"))}
ds = ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")); H = {str(f.GetField("HWM_ID")): (f.items(), f.GetGeometryRef().Clone()) for f in ds.GetLayer(0)}
d = ogr.Open(o); S = [f.GetGeometryRef().Clone() for f in d.GetLayer(0) if f.GetGeometryRef() is not None and f.GetGeometryRef().Length() > 0]; rows = []
for i in sorted(ids, key=int):
    a, g = H[i]; rows.append(dict(hwm_id=i, stream=a["Stream"], quality=a["HWM_Qualit"], elev=a["HWM_Elevat"], county=a["County"], to_channel_ft=round(min(g.Distance(x) for x in S)), note=a["Descriptio"]))
fo = open(os.path.join(W, "candidate_marks.csv"), "w", newline="", encoding="utf-8-sig"); w = csv.DictWriter(fo, list(rows[0])); w.writeheader(); w.writerows(rows); fo.close()
print(B, "candidates", len(rows), collections.Counter(r["stream"] for r in rows), "| farther than 300 ft from a channel", [(r["hwm_id"], r["to_channel_ft"]) for r in rows if r["to_channel_ft"] > 300]); sys.stdout.flush(); os._exit(0)
