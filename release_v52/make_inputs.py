# v5.2 inputs: French Broad network with the Haywood part of Hominy Creek; watershed-area grids moved half a cell.
# Reads v5 inputs; writes only to the 'inputs' folder beside 'code'.
import release_config as C51
import os, sys
import numpy as np
from osgeo import ogr, gdal
ogr.UseExceptions(); gdal.UseExceptions(); gdal.SetConfigOption("GDAL_PAM_ENABLED", "NO")
W = C51.W; O = os.path.join(W, "inputs")
R = C51.V5PRODUCTS; V = C51.V5RUNS; I = (C51.INPUTS + r"\FrenchBroad")
HF = V + r"\Haywood_FrenchBroadTribs\inputs\Haywood_FrenchBroadTribs_FIRM.gpkg"
out = O + r"\FrenchBroad_FIS.gpkg"
os.makedirs(O, exist_ok=True)
if os.path.exists(out): os.remove(out)
OFF = 900000                                  # Haywood feature ids are offset, so French Broad ids stay as in v5
D = ogr.GetDriverByName("GPKG").CreateDataSource(out)
H = ogr.Open(HF); FS = ogr.Open(I + r"\FBR_V_E_Streamcntrlines_Network_Merge.shp"); FX = ogr.Open(I + r"\FBR_S_XS.shp")
srs = FS.GetLayer(0).GetSpatialRef()


def new(name, layer):
    L = D.CreateLayer(name, srs, ogr.wkbUnknown, ["FID=fid"]); d = layer.GetLayerDefn()
    for i in range(d.GetFieldCount()):
        L.CreateField(d.GetFieldDefn(i))
    L.CreateField(ogr.FieldDefn("SOURCE_RUN", ogr.OFTString))
    return L


def copy(src, L, run, off=0, over=None, geom=None):
    d = L.GetLayerDefn(); have = {d.GetFieldDefn(i).GetName() for i in range(d.GetFieldCount())}; n = 0
    D.StartTransaction()
    for f in src:
        g = ogr.Feature(d); g.SetFID(f.GetFID() + off)
        for k, v in f.items().items():
            if k in have and v is not None:
                g.SetField(k, v)
        for k, v in (over(f) if over else {}).items():
            g.SetField(k, v)
        g.SetField("SOURCE_RUN", run)
        q = f.GetGeometryRef(); q = q.Clone() if q else None
        g.SetGeometry(geom(f, q) if geom and q else q)
        L.CreateFeature(g); n += 1
    D.CommitTransaction()
    return n


# Buncombe line 368 (Hominy Creek at the county line) is a closed loop: the channel plus a straight line back to its start. The straight
# part is dropped. The Haywood line ends about 7 ft from the channel end, so that end is moved and Hominy Creek becomes one path.
LOOP = 368


def open_loop(f, g):
    if f.GetFID() != LOOP:
        return g
    p = [g.GetPoint_2D(i) for i in range(g.GetPointCount())]; assert p[0] == p[-1] and len(p) == 93
    q = ogr.Geometry(ogr.wkbLineString)
    for a in p[1:]:
        q.AddPoint_2D(*a)
    return q


fl = FS.GetLayer(0); ends = []
for f in fl:
    if (f.GetField("SEGNAME") or "").lower().startswith("dtl_hominy"):
        g = f.GetGeometryRef(); parts = [g] if g.GetGeometryCount() == 0 else [g.GetGeometryRef(i) for i in range(g.GetGeometryCount())]
        for p in parts:
            ends += [p.GetPoint_2D(1 if f.GetFID() == LOOP else 0), p.GetPoint_2D(p.GetPointCount() - 1)]
fl.ResetReading()


def snap(f, g):
    if g.GetGeometryCount():
        g = ogr.ForceToLineString(g)
    if g.GetGeometryCount():
        return g
    g.FlattenTo2D()
    for i in (0, g.GetPointCount() - 1):
        x, y = g.GetPoint_2D(i); d, e = min((np.hypot(a[0] - x, a[1] - y), a) for a in ends)
        if 0 < d < 50:
            print("  joined", f.GetField("SEGNAME"), "gap", round(float(d), 2), "ft"); g.SetPoint_2D(i, *e)
    return g


L = new("streams", fl)
print("streams", copy(fl, L, "French Broad v5", geom=open_loop), copy(H.GetLayerByName("streams"), L, "Haywood v5", OFF, lambda f: {"OBJECTID": OFF + f.GetFID()}, snap))
X = new("xs", FX.GetLayer(0))
print("cross-sections", copy(FX.GetLayer(0), X, "French Broad v5"), copy(H.GetLayerByName("xs"), X, "Haywood v5", OFF))
env = [f.GetGeometryRef().GetEnvelope() for f in H.GetLayerByName("streams")]
L = X = None; D = None


def moved(a, b):          # half a cell west and north; values unchanged
    d = gdal.Open(a); g = d.GetGeoTransform(); assert g[1] == 100 and g[5] == -100
    x, y = g[0] - 50, g[3] + 50
    gdal.Translate(b, d, outputBounds=[x, y, x + 100 * d.RasterXSize, y - 100 * d.RasterYSize], creationOptions=["COMPRESS=LZW", "TILED=YES"])


for n, v in (("Nolichucky", "Nolichucky"), ("Pigeon", "Pigeon"), ("WataugaElk", "WataugaElk"), ("TuckasegeeOconaluftee", "TuckasegeeOconaluftee"),
             ("LittleTennessee", "LittleTennessee_Franklin"), ("_Haywood", "Haywood_FrenchBroadTribs")):
    moved(rf"{V}\{v}\DrainageArea_100ft_sqmi.tif", rf"{O}\DrainageArea_{n}.tif")

# French Broad: the county grid (correct position) lacks the Haywood headwaters of Hominy Creek. Both grids are lower bounds where a
# catchment runs past their edge, so the larger value is taken.
a = gdal.Open(R + r"\FrenchBroad_HeleneWSE_v5_20261112\10_Input_Data\DrainageArea_100ft_sqmi.tif"); g = a.GetGeoTransform()
x0, x1, y1, y0 = g[0], g[0] + 100 * a.RasterXSize, g[3], g[3] - 100 * a.RasterYSize
west = min(e[0] for e in env) - 5000; x0n = x0 - 100 * max(0, np.ceil((x0 - west) / 100))
arr = []
for s in (a, O + r"\DrainageArea__Haywood.tif"):
    w = gdal.Warp("", s, format="MEM", outputBounds=[x0n, y0, x1, y1], xRes=100, yRes=100, resampleAlg="near", dstNodata=-9999)
    v = w.GetRasterBand(1).ReadAsArray(); arr.append(np.where((v == -9999) | ~np.isfinite(v), 0, np.abs(v))); gt, wkt = w.GetGeoTransform(), w.GetProjection()
m = np.maximum(*arr); m[m == 0] = -9999
t = gdal.GetDriverByName("GTiff").Create(O + r"\DrainageArea_FrenchBroad.tif", m.shape[1], m.shape[0], 1, gdal.GDT_Float32, ["COMPRESS=LZW", "TILED=YES"])
t.SetGeoTransform(gt); t.SetProjection(wkt); t.GetRasterBand(1).SetNoDataValue(-9999); t.GetRasterBand(1).WriteArray(m); t = None
ch = arr[0] > 1
print("grid", m.shape, "| cells over 1 sq mi raised by more than 5%:", int((ch & (m > arr[0] * 1.05)).sum()), "of", int(ch.sum()))
print(sorted(os.listdir(O))); sys.stdout.flush(); os._exit(0)
