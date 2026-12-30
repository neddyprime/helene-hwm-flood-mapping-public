# Made by make_scripts.py. Usage: step2_select.py <basin>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); from basins import cfg; C = cfg(sys.argv[1])
# Step 2: keep only the reaches the marks need: from each mark down to the FIS network (or the end of the extraction),
# plus UP_FT up the main stem beyond the uppermost mark. Then count terrain tiles needed / on disk. No downloads.
# Reads v5 and raw data only. Writes ..\work\selected_reaches.gpkg, tiles_needed.csv. Run with python-qgis-ltr.bat.
import collections, csv, glob, math, os, sys
import numpy as np
from osgeo import gdal, ogr, osr
gdal.UseExceptions(); ogr.UseExceptions()
NOL = C51.V5RUNS + r"\Nolichucky"
W = C["W"]
LIM, MARK_FT, UP_FT, FIS_FT, BUF = "0.25", 600.0, 5000.0, 300.0, 1500.0
marks = list(csv.DictReader(open(os.path.join(W, "candidate_marks.csv"), encoding="utf-8-sig")))
hd = ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")); H = {str(f.GetField("HWM_ID")): f.GetGeometryRef().Clone() for f in hd.GetLayer(0)}
fd = ogr.Open(C["streams"][0]); fl = fd.GetLayerByName(C["streams"][1]); fn = [fl.GetLayerDefn().GetFieldDefn(i).GetName() for i in range(fl.GetLayerDefn().GetFieldCount())]
print("FIS stream fields", fn)
F = ogr.Geometry(ogr.wkbMultiLineString); names = collections.Counter()
for f in fl:
    g = f.GetGeometryRef()
    for k in range(max(1, g.GetGeometryCount())): F.AddGeometry(g.GetGeometryRef(k) if g.GetGeometryCount() else g)
    names[" / ".join(str(f.GetField(n)) for n in fn if n.lower() in ("segname", "wtr_nm", "name", "stream_nm"))] += 1
FB = F.Buffer(FIS_FT)
da = gdal.Open(C["da"]); gt = da.GetGeoTransform(); D = np.abs(da.GetRasterBand(1).ReadAsArray()); D[D > 9000] = 0
def da_at(p, r=1):
    c, w = int((p[0] - gt[0]) / gt[1]), int((p[1] - gt[3]) / gt[5]); a = D[max(w - r, 0):w + r + 1, max(c - r, 0):c + r + 1]
    return float(a.max()) if a.size else 0.0
sd = ogr.Open(os.path.join(W, f"streams_raw_{LIM}sqmi.gpkg")); G = []
xy = np.array([(H[m["hwm_id"]].GetX(), H[m["hwm_id"]].GetY()) for m in marks]); lo, hi = xy.min(0) - 60000, xy.max(0) + 60000
for f in sd.GetLayer(0):
    g = f.GetGeometryRef()
    if g is None or g.GetGeometryType() == ogr.wkbPoint: continue
    if g.GetGeometryCount(): g = g.GetGeometryRef(0)
    p = g.GetPoints()
    if len(p) < 2 or not (lo[0] < p[0][0] < hi[0] and lo[1] < p[0][1] < hi[1]): continue
    # lines are already drawn downstream by r.stream.extract (checked against the terrain: 98 to 99%); comparing drainage areas at the two ends turned a few the wrong way
    q = ogr.Geometry(ogr.wkbLineString); [q.AddPoint_2D(*t[:2]) for t in p]; G.append(q)
key = lambda p: (round(p[0]), round(p[1])); start, end = collections.defaultdict(list), collections.defaultdict(list)
for i, g in enumerate(G): start[key(g.GetPoint_2D(0))].append(i); end[key(g.GetPoint_2D(g.GetPointCount() - 1))].append(i)
down = lambda i: [j for j in start[key(G[i].GetPoint_2D(G[i].GetPointCount() - 1))] if j != i]
ups = lambda i: [j for j in end[key(G[i].GetPoint_2D(0))] if j != i]
def sub(g, a, b):   # piece of line from a to b ft
    P = np.array(g.GetPoints())[:, :2]; s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; t = np.r_[a, s[(s > a) & (s < b)], b]
    q = ogr.Geometry(ogr.wkbLineString); [q.AddPoint_2D(float(np.interp(v, s, P[:, 0])), float(np.interp(v, s, P[:, 1]))) for v in t]; return q
keep = {}; info = []          # reach -> upstream start distance kept
TRIB = [i for i, g in enumerate(G) if g.Difference(FB).Length() > 300]        # reaches that are not the studied stream itself
for m in marks:
    h = H[m["hwm_id"]]; d = [h.Distance(g) for g in G]; i = int(np.argmin(d)) if m["hwm_id"] not in C["side"] else min(TRIB, key=lambda k: d[k])
    if d[i] > MARK_FT: info.append((m["hwm_id"], m["stream"], round(d[i]), "no stream near")); continue
    if h.Distance(F) < 60 and m["hwm_id"] in ("1544", "1545"): pass
    P = np.array(G[i].GetPoints())[:, :2]; s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; at = float(s[np.argmin(np.hypot(*(P - [h.GetX(), h.GetY()]).T))])
    # downstream to the FIS network
    j, path, n = i, [], 0
    while True:
        path.append(j); keep[j] = 0.0 if j != i else keep.get(j, 1e9)
        if G[j].Intersects(FB) and j != i: break
        nx = down(j); n += 1
        if not nx or n > 500: break
        j = nx[0]
    # upstream along the main stem
    room, j = UP_FT, i; keep[i] = min(keep[i], max(0.0, at - room)); room -= at
    while room > 0:
        u = ups(j)
        if not u: break
        j = max(u, key=lambda k: da_at(G[k].GetPoint_2D(max(0, G[k].GetPointCount() - 2)))); L = G[j].Length(); keep[j] = min(keep.get(j, 1e9), max(0.0, L - room)); room -= L
    info.append((m["hwm_id"], m["stream"], round(d[i]), "ends at FIS" if G[path[-1]].Intersects(FB) else "does not reach an FIS stream"))
srs = osr.SpatialReference(); srs.ImportFromEPSG(6543); o = os.path.join(W, "selected_reaches.gpkg")
if os.path.isfile(o): os.remove(o)
od = ogr.GetDriverByName("GPKG").CreateDataSource(o); ol = od.CreateLayer("reaches", srs, ogr.wkbLineString); ol.CreateField(ogr.FieldDefn("raw_id", ogr.OFTInteger)); ol.CreateField(ogr.FieldDefn("da_sqmi", ogr.OFTReal))
sel = []
for i, a in keep.items():
    g = sub(G[i], a, G[i].Length()) if a > 1 else G[i]; g = g.Difference(FB)
    if g is None or g.IsEmpty(): continue
    for k in range(max(1, g.GetGeometryCount())):
        q = (g.GetGeometryRef(k) if g.GetGeometryCount() else g).Clone()
        if q.Length() < 100: continue
        f = ogr.Feature(ol.GetLayerDefn()); f.SetField("raw_id", i); f.SetField("da_sqmi", da_at(q.GetPoint_2D(q.GetPointCount() - 1))); f.SetGeometry(q); ol.CreateFeature(f); sel.append(q)
od = None
step = 6250.0; need = set()
for g in sel:
    x0, x1, y0, y1 = g.GetEnvelope()
    for i in range(math.floor((x0 - BUF) / step), math.floor((x1 + BUF) / step) + 1):
        for j in range(math.floor((y0 - BUF) / step), math.floor((y1 + BUF) / step) + 1):
            b = ogr.CreateGeometryFromWkt(f"POLYGON(({i*step} {j*step},{(i+1)*step} {j*step},{(i+1)*step} {(j+1)*step},{i*step} {(j+1)*step},{i*step} {j*step}))")
            if g.Distance(b) <= BUF: need.add((i, j))
disk = {os.path.basename(p): p for d in glob.glob(C51.V5RUNS + r"\*\_dem\dem03_tiles") for p in glob.glob(d + r"\dem03_*.tif")}
disk.update({os.path.basename(p): p for p in glob.glob((C51.RAW + r"\DEM\DEM03_QL1_2025\**\dem03_*.tif"), recursive=True)})
rows = [(i, j, f"dem03_{int(i*step)}_{int(j*step)}.tif") for i, j in sorted(need)]
with open(os.path.join(W, "tiles_needed.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["i", "j", "tile", "on_disk"]); w.writerows([(*r, disk.get(r[2], "")) for r in rows])
miss = [r for r in rows if r[2] not in disk]
print("reaches kept", len(sel), "miles", round(sum(g.Length() for g in sel) / 5280, 1), "| tiles needed", len(rows), "on disk", len(rows) - len(miss), "missing", len(miss))
if disk: print("mean tile MB", round(np.mean([os.path.getsize(p) for p in list(disk.values())[:200]]) / 1e6, 1))
mt = {r[2] for r in miss}; bad = []
for m in marks:
    h = H[m["hwm_id"]]; t = f"dem03_{int(math.floor(h.GetX()/step)*step)}_{int(math.floor(h.GetY()/step)*step)}.tif"
    if t in mt or t not in disk: bad.append(m["hwm_id"] + " " + m["stream"])
print("marks whose own tile is not on disk:", len(bad), collections.Counter(b.split(" ", 1)[1] for b in bad))
print([x for x in info if x[3] != "ends at FIS"])
T = {t.lower() for t in {m["stream"] for m in marks}}; print("FIS names matching:", [n for n in names if any(t.split()[0] in n.lower() for t in T)])
sys.stdout.flush(); os._exit(0)
