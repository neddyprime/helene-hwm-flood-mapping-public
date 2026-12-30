# Step 0: which marks have no FIS station in any v5 run, by nearest basin, and what each basin has on file. Read only.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import collections, csv, glob, json, os, sys
import numpy as np
from osgeo import gdal, ogr
gdal.UseExceptions(); ogr.UseExceptions()
R = C51.V5PRODUCTS; V = C51.V5RUNS; W = os.path.join(C51.CREEKS, "work"); os.makedirs(W, exist_ok=True)
RUN = {"FB": R + r"\FrenchBroad_HeleneWSE_v5_20261112", "HAY": R + r"\FrenchBroad_HeleneWSE_v5_20261112\11_Haywood_Tributaries_v5", "LTR": R + r"\LittleTennessee_Franklin_HeleneWSE_v5_20261113",
       "NOL": R + r"\Nolichucky_HeleneWSE_v5_20261114", "PIG": R + r"\Pigeon_HeleneWSE_v5_20261114", "TUC": R + r"\TuckasegeeOconaluftee_HeleneWSE_v5_20261114", "WAT": R + r"\WataugaElk_HeleneWSE_v5_20261114"}
SRC = {"FB": ((C51.INPUTS + r"\FrenchBroad\FBR_V_E_Streamcntrlines_Network_Merge.shp"), None), "HAY": (V + r"\Haywood_FrenchBroadTribs\inputs\Haywood_FrenchBroadTribs_FIRM.gpkg", "streams"), "NOL": (V + r"\Nolichucky\inputs\Nolichucky_FIRM.gpkg", "streams"),
       "PIG": (V + r"\Pigeon\inputs\Pigeon_FIRM.gpkg", "streams"), "TUC": (V + r"\TuckasegeeOconaluftee\inputs\TuckasegeeOconaluftee_FIRM.gpkg", "streams"), "WAT": (V + r"\WataugaElk\inputs\WataugaElk_FIRM.gpkg", "streams")}
ds = ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")); H = {str(f.GetField("HWM_ID")): (f.items(), f.GetGeometryRef().Clone()) for f in ds.GetLayer(0)}
inrun, used, G, K = collections.defaultdict(dict), set(), {}, {}
for b, p in RUN.items():
    d = ogr.Open(p + r"\04_HWMs_and_Flags\HWM_Residuals.gpkg")
    for f in d.GetLayer(0):
        if f.GetField("path"): inrun[b][str(f.GetField("hwm_id"))] = f.items()
        if f.GetField("used"): used.add(str(f.GetField("hwm_id")))
    s = json.load(open(p + r"\05_Tables\run_signature.json")); print(b, "in run", len(inrun[b]), "| signature keys", list(s), "| drainage", s.get("drainage_area"), "| dems", s.get("dems")); print("   params", s.get("params"))
    if b in SRC:
        q = ogr.Open(SRC[b][0]); L = q.GetLayerByName(SRC[b][1]) if SRC[b][1] else q.GetLayer(0); G[b] = [f.GetGeometryRef().Clone() for f in L if f.GetGeometryRef() is not None]; print("   streams", len(G[b]), [x.name for x in L.schema][:12], [q.GetLayer(i).GetName() for i in range(q.GetLayerCount())])
ltr = glob.glob(V + r"\LittleTennessee_Franklin\inputs\*"); print("LTR inputs", ltr)
for p in glob.glob(V + r"\*\DrainageArea*.tif") + glob.glob(V + r"\*\dem100*.tif") + glob.glob(V + r"\*\*\DrainageArea*.tif"): d = gdal.Open(p); g = d.GetGeoTransform(); print(p[len(V):], d.RasterXSize, d.RasterYSize, [round(g[0]), round(g[3]), g[1]])
sheds = set().union(*[set(x) for x in inrun.values()]); rows = []
nofis = set()
for r in csv.DictReader(open(C51.SRC + r"\creeks\nolichucky_first_pass\candidate_marks.csv", encoding="utf-8-sig")): nofis.add(r["hwm_id"])
EXTRA = {"1643", "1755", "491", "39", "2102", "2103", "2104", "2340", "2542", "2543"}
for i, (a, g) in H.items():
    if (i in sheds and i not in EXTRA) or i in nofis: continue
    dd = {b: min(g.Distance(x) for x in v) for b, v in G.items()}; b = min(dd, key=dd.get); rows.append((b, a["Stream"], i, round(dd[b]), a["HWM_Qualit"], a["County"]))
rows.sort(); fo = open(W + r"\inventory.csv", "w", newline="", encoding="utf-8-sig"); w = csv.writer(fo); w.writerow(["basin", "stream", "hwm_id", "to_fis_ft", "quality", "county"]); w.writerows(rows); fo.close()
print("no station anywhere (without Nolichucky):", len(rows), collections.Counter(r[0] for r in rows)); by = collections.defaultdict(list)
for r in rows: by[r[0], r[1]].append(r)
for k, v in by.items(): print(k, len(v), [(r[2], r[3]) for r in v][:14], sorted({r[5] for r in v}))
sys.stdout.flush(); os._exit(0)
