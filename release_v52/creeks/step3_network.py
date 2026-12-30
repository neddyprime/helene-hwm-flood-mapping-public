# Made by make_scripts.py. Usage: step3_network.py <basin>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); from basins import cfg; C = cfg(sys.argv[1])
# Step 3: join the selected reaches into streams, move them onto the 3 ft lidar channel, name them from the marks, and write
# the input GeoPackage. Uses only terrain already on disk; a stream is kept only where terrain is continuous.
# Method follows Helene_NoFIS_Network.py (snap 75 ft, step 20 ft, 7-point average, simplify 3 ft). Writes ..\work only.
import collections, csv, glob, json, os, re, sys
import numpy as np
from osgeo import gdal, ogr, osr
gdal.UseExceptions(); ogr.UseExceptions()
sys.path.insert(0, C51.REPO)
FIRM = C51.V5RUNS + r"\Nolichucky\inputs\Nolichucky_FIRM.gpkg"
W = C["W"]
# v5's own name rules, taken from the v5 script without running it
src = open(sys.path[0] + r"\Helene_WSE_Kriging_v5.py", encoding="utf-8").read()
import ast
tree = ast.parse(src); want = {"_name_tokens", "_name_core", "stream_key", "path_key"}; ns = {"re": re}
for n in tree.body:
    nm = [t.id for t in n.targets if isinstance(t, ast.Name)] if isinstance(n, ast.Assign) else []
    if (isinstance(n, ast.FunctionDef) and n.name in want) or any(x.startswith(("NAME_", "GENERIC_", "STREAM_NAME", "DIRECTION_")) for x in nm):
        exec(compile(ast.Module([n], []), "v5", "exec"), ns)
path_key = ns["path_key"]
tiles = [r["on_disk"] for r in csv.DictReader(open(os.path.join(W, "tiles_needed.csv"))) if r["on_disk"]]
tiles += glob.glob(os.path.join(W, "dem03_new", "dem03_*.tif")) + C["new_tiles"]
if C["county"]: tiles = C["county"]
vrt = os.path.join(W, "terrain_nonfis.vrt"); v = gdal.BuildVRT(vrt, C["under"] + sorted(set(tiles))); v = None
dem = gdal.Open(vrt); gt = dem.GetGeoTransform(); B = dem.GetRasterBand(1); nd = B.GetNoDataValue()
def win(x, y, rad):
    c0, r0 = int((x - rad - gt[0]) / gt[1]), int((y + rad - gt[3]) / gt[5]); n = int(2 * rad / gt[1]) + 1
    c1, r1 = min(c0 + n, dem.RasterXSize), min(r0 + n, dem.RasterYSize); c0, r0 = max(c0, 0), max(r0, 0)
    if c1 <= c0 or r1 <= r0: return None
    a = B.ReadAsArray(c0, r0, c1 - c0, r1 - r0).astype(float); a[(a < 100) | (a > 9000)] = np.nan
    if nd is not None: a[a == nd] = np.nan
    yy, xx = np.mgrid[r0:r1, c0:c1]; px, py = gt[0] + (xx + .5) * gt[1], gt[3] + (yy + .5) * gt[5]; a[(px - x) ** 2 + (py - y) ** 2 > rad ** 2] = np.nan
    return (a, px, py) if np.isfinite(a).any() else None
fd = ogr.Open(C["streams"][0]); F = ogr.Geometry(ogr.wkbMultiLineString); fkeys = set()
fl = fd.GetLayerByName(C["streams"][1]); has = [x.name for x in fl.schema]
for f in fl:
    g = f.GetGeometryRef(); [F.AddGeometry(g.GetGeometryRef(k) if g.GetGeometryCount() else g) for k in range(max(1, g.GetGeometryCount()))]
    fkeys |= {path_key(f.GetField(n)) for n in ("SEGNAME", "WTR_NM") if n in has}
xd = ogr.Open(C["xs"][0]); xl = xd.GetLayerByName(C["xs"][1]); xf = [xl.GetLayerDefn().GetFieldDefn(i).GetName() for i in range(xl.GetLayerDefn().GetFieldCount())]
for f in xl: fkeys |= {path_key(f.GetField(n)) for n in xf if n.lower() in ("wtr_nm", "stream_nm", "name")}
sd = ogr.Open(os.path.join(W, "selected_reaches.gpkg")); S = [(np.array(f.GetGeometryRef().GetPoints())[:, :2], f.GetField("da_sqmi")) for f in sd.GetLayer(0)]
key = lambda p: (round(p[0]), round(p[1])); end = collections.defaultdict(list); start = collections.defaultdict(list)
for i, (p, a) in enumerate(S): end[key(p[-1])].append(i); start[key(p[0])].append(i)
used, stems = set(), []; todo = [i for i, (p, a) in enumerate(S) if not start[key(p[-1])]]
while todo:
    i = todo.pop(0)
    if i in used: continue
    chain = [i]; used.add(i)
    while True:
        u = [j for j in end[key(S[chain[-1]][0][0])] if j not in used]
        if not u: break
        j = max(u, key=lambda k: S[k][1]); used.add(j); chain.append(j); todo += [k for k in u if k != j]
    stems.append((np.vstack([S[k][0] for k in chain[::-1]])[::-1], S[i][1]))       # mouth first
assert len(used) == len(S), (len(used), len(S))
marks = list(csv.DictReader(open(os.path.join(W, "candidate_marks.csv"), encoding="utf-8-sig")))
hd = ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")); H = {str(f.GetField("HWM_ID")): f.GetGeometryRef().Clone() for f in hd.GetLayer(0)}
def line(P): g = ogr.Geometry(ogr.wkbLineString); [g.AddPoint_2D(float(a), float(b)) for a, b in P]; return g
near = collections.defaultdict(list); L0 = [line(p) for p, _ in stems]
for m in marks:
    d = [H[m["hwm_id"]].Distance(g) for g in L0]; k = int(np.argmin(d))
    if d[k] <= 600: near[k].append(m)
out, n_un = [], 0; taken = set()
for k, (P, a) in enumerate(stems):
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; t = np.append(np.arange(0, s[-1] - 10, 20.0), s[-1]); X = np.c_[np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])]
    if len(t) < 5: continue
    ok, Y = np.zeros(len(t), bool), X.copy()
    for i, (x, y) in enumerate(X):
        w = win(x, y, 75.0)
        if w: j = np.nanargmin(w[0]); Y[i] = w[1].flat[j], w[2].flat[j]; ok[i] = True
    pos = {m["hwm_id"]: int(np.argmin(np.hypot(*(X - [H[m["hwm_id"]].GetX(), H[m["hwm_id"]].GetY()]).T))) for m in near[k]}
    runs, i = [], 0
    while i < len(t):
        if ok[i]:
            j = i
            while j + 1 < len(t) and ok[j + 1]: j += 1
            runs.append((i, j)); i = j + 1
        else: i += 1
    kept = 0
    for i, j in runs:
        ms = [m for m in near[k] if i <= pos[m["hwm_id"]] <= j]; touches = i == 0
        if (t[j] - t[i] < 300) or (not ms and not (touches and near[k])): continue
        if not ms: continue
        q = Y[i:j + 1]; ker = np.ones(7) / 7; q2 = np.c_[[np.convolve(np.pad(q[:, c], 3, mode="edge"), ker, "valid") for c in (0, 1)]].T; q2[0], q2[-1] = q[0], q[-1]
        if touches:
            p0 = ogr.Geometry(ogr.wkbPoint); p0.AddPoint_2D(*map(float, q2[0])); dd = p0.Distance(F)
            if dd <= 400:
                best = min(((F.GetGeometryRef(n).Distance(p0), n) for n in range(F.GetGeometryCount()))); import shapely.wkb as sw, shapely.ops as so
                c = so.nearest_points(sw.loads(bytes(F.GetGeometryRef(best[1]).ExportToWkb())), sw.loads(bytes(p0.ExportToWkb())))[0]; q2 = np.vstack([[c.x, c.y], q2])
        nm = collections.Counter(m["stream"] for m in ms).most_common(1)[0][0]; base = nm; kk = path_key(nm)
        if kk in fkeys or kk in taken or not kk:
            n_un += 1; nm = f"{base} Trib {900 + n_un}"; kk = path_key(nm)
        taken.add(kk); out.append(dict(name=nm, base=base, geom=line(q2).Simplify(3.0), da=a, marks=[m["hwm_id"] for m in ms], length=round(t[j] - t[i]), at_mouth=bool(touches), names=dict(collections.Counter(m["stream"] for m in ms)))); kept += len(ms)
    if kept < len(near[k]): print(f"  not covered by terrain on file: stem {k} ({collections.Counter(m['stream'] for m in near[k]).most_common(2)}), {len(near[k]) - kept} of {len(near[k])} marks; terrain on {100 * ok.mean():.0f}% of {t[-1] / 5280:.1f} mi")
o = os.path.join(W, "NonFIS_inputs.gpkg")
if os.path.isfile(o): os.remove(o)
srs = osr.SpatialReference(); srs.ImportFromEPSG(6543); od = ogr.GetDriverByName("GPKG").CreateDataSource(o)
for lname in ("streams", "nonfis_streams"):
    l = od.CreateLayer(lname, srs, ogr.wkbLineString)
    for n, ty in (("SEGNAME", ogr.OFTString), ("source", ogr.OFTString), ("da_sqmi", ogr.OFTReal)): l.CreateField(ogr.FieldDefn(n, ty))
    if lname == "streams":
        fl.ResetReading()
        for f in fl:
            q = ogr.Feature(l.GetLayerDefn()); q.SetField("SEGNAME", f.GetField("SEGNAME")); q.SetField("source", "FIS"); q.SetGeometry(f.GetGeometryRef()); l.CreateFeature(q)
    for r in out:
        q = ogr.Feature(l.GetLayerDefn()); q.SetField("SEGNAME", r["name"]); q.SetField("source", "DEM"); q.SetField("da_sqmi", r["da"]); q.SetGeometry(r["geom"]); l.CreateFeature(q)
od = None
json.dump(sorted(r["name"].replace(" ", "_") + "_objectid" for r in out), open(os.path.join(W, "segments_nonfis.json"), "w"))
json.dump([{k: v for k, v in r.items() if k != "geom"} for r in out], open(os.path.join(W, "network.json"), "w"), indent=1)
print("streams", len(out), "miles", round(sum(r["length"] for r in out) / 5280, 1), "marks", sum(len(r["marks"]) for r in out))
for r in out: print(f"  {r['name']:32s} {r['length'] / 5280:5.2f} mi  DA {r['da']:6.2f}  mouth {r['at_mouth']}  marks {len(r['marks'])} {r['names'] if len(r['names']) > 1 else ''}")
sys.stdout.flush(); os._exit(0)
