"""Figure 1: study-area plate (overview map + four equal-scale reach panels).

Run with QGIS's Python:  python-qgis-ltr.bat Make_Figure1.py [dpi]
Every layer is project data; data/ holds the layers prepared by Prep_Basins.py and Prep_Buildings.py.
Horizontal: EPSG:6543 (NAD83(2011) / North Carolina, US ft). Elevations: ft NAVD88.
"""
import os as _os; _ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."] * 4)).replace("\\", "/"); REL51 = _os.environ.get("HELENE_RELEASE_REL", "v5.2"); T25 = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Inputs/v5.1_Sources/terrain_2025"; PIT = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Results/" + REL51 + "/_Working/dem"
import glob, json, os, sys
import numpy as np
from osgeo import gdal, ogr, osr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LightSource, LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

gdal.UseExceptions(); osr.UseExceptions()
HERE = os.path.dirname(os.path.abspath(__file__)); D = HERE + "/data/"
sys.path.insert(0, os.path.dirname(HERE)); from basin_style import COLOR, ORDER, key   # the paper's basin colors
R = os.environ.get("HELENE_DATA_ROOT", _ROOT).rstrip("/") + "/"
DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 600
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": .6, "pdf.fonttype": 42, "hatch.linewidth": .45})
INK, SUB = "#1c1c1c", "#555555"
WATER, HWM_C, GAUGE_C = "#1f4e79", "#c2183c", "#F0E442"
BASE = .38                                     # opacity of terrain and tint on white
fade = lambda c, o=BASE: 1 - o * (1 - np.asarray(c))
PRE_CO = {"Macon", "Swain", "Madison", "Transylvania"}   # DEM03 serves the pre-Helene Ground_3ft raster here (catalog read 2026-12-23)
halo = lambda w=1.6, c="white": [pe.withStroke(linewidth=w, foreground=c)]

W_IN, H_IN = 240 / 25.4, 180 / 25.4           # full landscape page width (240 mm)
SCALE = 24000                                  # inset scale at that print size
MAJOR_SQMI = 22                                # main-map streams: the study's own drainage-area class break
PROD = {"French Broad River": REL51 + "/FrenchBroad", "Nolichucky River": REL51 + "/Nolichucky",
        "Tuckasegee River": REL51 + "/TuckasegeeOconaluftee"}
RUNS = R + "Inputs/v5.1_Sources/v5_inputs/runs/"
PANELS = [  # letter, title, basin, main stream, centre, DEM, FIRM database(s)
    ("b", "Broad alluvial mainstem", "French Broad River at Asheville", "French Broad River", "French Broad River", (938500, 680000),
     [R + "Raw/DEM/County_3ft/Buncombe_Ground_3ft.tif"], ["Effective/NCFlood_Effective_Buncombe_GDB"], "FB", "pre"),
    ("c", "Confined high-energy gorge", "Nolichucky River below Cane River", "Nolichucky River", "Nolichucky River", (1013400, 848800),
     RUNS + "NorthernMountains/_dem/dem03_tiles/*.tif", ["Preliminary/NCFlood_Prelim_Mitchell_GDB", "Preliminary/NCFlood_Prelim_Yancey_GDB"], "NOL", "post"),
    ("d", "Headwater / urban tributary", "Swannanoa River at the North Fork", "French Broad River", "Swannanoa River", (999500, 692200),
     [R + "Raw/DEM/County_3ft/Buncombe_Ground_3ft.tif"], ["Effective/NCFlood_Effective_Buncombe_GDB"], "SWA", "pre"),
    ("e", "Lower-exceedance basin", "Tuckasegee River at Bryson City", "Tuckasegee River", "Tuckasegee River", (678600, 641200),
     RUNS + "TuckasegeeOconaluftee/_dem/dem03_tiles/*.tif", ["Preliminary/NCFlood_Prelim_Swain_GDB"], "TUC", "pre"),
]
CLS = [(-99, 0, "#ffffff", "below"), (0, 5, "#fecc5c", "0 to 5"), (5, 10, "#f0672c", "5 to 10"), (10, 999, "#8b0a1a", "above 10")]
srs = osr.SpatialReference(); srs.ImportFromEPSG(6543); srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
ll = osr.SpatialReference(); ll.ImportFromEPSG(4326); ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
to_xy, to_ll = osr.CoordinateTransformation(ll, srs), osr.CoordinateTransformation(srs, ll)


def lines(g):
    """All line parts / polygon rings of a geometry as (n, 2) arrays."""
    if g is None: return []
    if g.GetGeometryCount(): return [p for i in range(g.GetGeometryCount()) for p in lines(g.GetGeometryRef(i))]
    return [np.array(g.GetPoints())[:, :2]] if g.GetPointCount() > 1 else []


def warp(src, b, res, how="average"):
    src = sorted(glob.glob(src)) if isinstance(src, str) and "*" in src else src
    return gdal.Warp("", src, format="MEM", outputBounds=b, xRes=res, yRes=res, resampleAlg=how, dstNodata=-9999).ReadAsArray()


# ------------------------------------------------------------------ project data
ds = ogr.Open(R + "Inputs/HWM/Helene_HWM.gpkg")
H = []
for f in ds.GetLayerByName("hwm"):
    x, y = f.GetGeometryRef().GetPoint_2D()
    H.append(dict(x=x, y=y, basin=f["Watershed"], county=f["County"], stream=f["fis_stream"], ok=f["stn_status"] == "ok", d=f["hwm_minus_fis_1pct_ft"]))
hx = np.array([(h["x"], h["y"]) for h in H])
assert len(H) == 2193 and len({h["basin"] for h in H}) == 6 and len({h["county"] for h in H}) == 12
med = {b: np.median([h["d"] for h in H if h["ok"] and h["basin"] == b]) for b in {h["basin"] for h in H}}
print("basin medians (HWM - FIS 1%, marks stationed on their own stream):", {b: (round(v, 1), sum(h["ok"] and h["basin"] == b for h in H)) for b, v in med.items()})
# Streamgages: NWS locations and USGS stations with a standard (8- or 10-digit) number; the 15-digit USGS
# identifiers are miscellaneous bridge sites, not gauges, and are left out.
nws, usgs = {}, {}
for f in ds.GetLayerByName("gauges"):
    p = tuple(round(v) for v in f.GetGeometryRef().GetPoint_2D())
    if f["nws_lid"]: nws[p] = f["name"]
    elif f["usgs_site"] and len(str(f["usgs_site"])) <= 10: usgs[p] = f["name"]
usgs = {p: n for p, n in usgs.items() if not any(np.hypot(p[0] - q[0], p[1] - q[1]) < 500 for q in nws)}
print("gauges plotted: NWS", len(nws), "USGS only", len(usgs))
A = gdal.Open(D + "acc.tif"); agt = A.GetGeoTransform(); acc = np.abs(A.ReadAsArray()) * 4e4 / 27878400


def da(x, y, w=1):
    c, r = int((x - agt[0]) / agt[1]), int((y - agt[3]) / agt[5]); return acc[r - w:r + w + 1, c - w:c + w + 1].max()


BAS = []
def outer(g):
    """Outer rings only: the interior slivers are hairline gaps between the county polygons used for the state line."""
    o = ogr.Geometry(ogr.wkbMultiPolygon)
    for i in range(g.GetGeometryCount()):
        p = ogr.Geometry(ogr.wkbPolygon); p.AddGeometry(g.GetGeometryRef(i).GetGeometryRef(0)); o.AddGeometry(p) if p.Area() > 5e7 else None
    return o
_b = ogr.Open(D + "basins.gpkg")
for f in _b.GetLayer(0): BAS.append((f["basin"], f["area_sqmi"], outer(f.GetGeometryRef())))
dom = ogr.Geometry(ogr.wkbMultiPolygon)
for *_, g in BAS:
    for i in range(g.GetGeometryCount()): dom.AddGeometry(g.GetGeometryRef(i))
dom = outer(ogr.ForceToMultiPolygon(dom.Buffer(400).Buffer(-400)))
STREAMS = []
for p in sorted(glob.glob(R + "Results/" + REL51 + "/*/10_Input_Data/*Stream_Centerlines.gpkg")):
    if "NoFIS" in p or "NorthernMountains" in p: continue
    q = ogr.Open(p)
    for f in q.GetLayer(0):
        for a in lines(f.GetGeometryRef()):
            s = a[np.linspace(0, len(a) - 1, min(9, len(a))).astype(int)]
            STREAMS.append((float(np.median([da(*v) for v in s])), a))
def in_dom(a):
    p = ogr.Geometry(ogr.wkbPoint); p.AddPoint_2D(*map(float, a[len(a) // 2])); return dom.Contains(p)


major = [(d, a) for d, a in STREAMS if d >= MAJOR_SQMI and in_dom(a)]   # a few French Broad inputs lie across the divide
print("FIS centerline parts", len(STREAMS), "major", len(major), "miles", round(sum(np.hypot(*np.diff(a, axis=0).T).sum() for _, a in major) / 5280))
CTY = []; _c = ogr.Open(R + "Raw/Boundaries/NC_State_County_Boundary_NAD832011/NC_State_County_Boundary_NAD832011.shp")
for f in _c.GetLayer(0):
    if f.GetGeometryRef().GetEnvelope()[0] < 1300000: CTY.append((f["County"].title(), f.GetGeometryRef().Clone()))
study = {h["county"] for h in H}


def parts(g): return [g] if g.GetGeometryName() == "POLYGON" else [q for i in range(g.GetGeometryCount()) for q in parts(g.GetGeometryRef(i)) if g.GetGeometryRef(i).GetGeometryName() in ("POLYGON", "MULTIPOLYGON")]


def path_of(g):
    rs = [a for p in parts(g) for a in lines(p)]; return Path(np.vstack(rs), np.hstack([[Path.MOVETO] + [Path.LINETO] * (len(a) - 2) + [Path.CLOSEPOLY] for a in rs]))


# Terrain under the depth grids: French Broad used pre-Helene county DEMs except its Haywood County tributaries;
# every other basin used NC OneMap DEM03, which is 2025 post-Helene lidar except in PRE_CO.
cg = {n: g.Buffer(0) for n, g in CTY}; pre = ogr.Geometry(ogr.wkbMultiPolygon)
for n, _, g in BAS:
    g = g.Buffer(0); q = g.Difference(cg["Haywood"]) if n == "French Broad River" else None
    for w in ([q] if q else [g.Intersection(cg[c]) for c in PRE_CO]):
        for s in parts(w) if w and not w.IsEmpty() else []:
            if s.Area() > 3e7: pre.AddGeometry(s)
pre = pre.Buffer(300).Buffer(-300)
for n, _, g in BAS: print("pre-Helene share of basin area", n, round(g.Buffer(0).Intersection(pre).Area() / g.Area(), 2), "| marks on pre-Helene terrain", sum(h["basin"] == n and (h["county"] in PRE_CO or (n == "French Broad River" and h["county"] != "Haywood")) for h in H), "of", sum(h["basin"] == n for h in H))

fig = plt.figure(figsize=(W_IN, H_IN), facecolor="white")
ax_at = lambda x, y, w, h, **k: fig.add_axes([x / W_IN, y / H_IN, w / W_IN, h / H_IN], **k)   # inches from lower left

# ------------------------------------------------------------------ a: overview
MW, MH, MX, MY = 5.42, 4.93, .30, H_IN - .25 - 4.93
e = dom.GetEnvelope(); cx, cy = (e[0] + e[1]) / 2, (e[2] + e[3]) / 2
wft = (e[1] - e[0]) * 1.05; hft = wft * MH / MW; cy -= hft * .055; b = (cx - wft / 2, cy - hft / 2, cx + wft / 2, cy + hft / 2)
print("main map scale 1:%d" % (wft * 12 / MW))
ax = ax_at(MX, MY, MW, MH)
gt = gdal.Open(D + "dem200.tif").GetGeoTransform(); z = gdal.Open(D + "dem200.tif").ReadAsArray(); ny, nx = z.shape
ext = (gt[0], gt[0] + nx * gt[1], gt[3] + ny * gt[5], gt[3]); ok = z > 0
hs = LightSource(315, 45).hillshade(np.where(ok, z, np.median(z[ok])), vert_exag=2.2, dx=200, dy=200)
HYP = LinearSegmentedColormap.from_list("hyp", ["#a9bfa0", "#cdd3ae", "#e6dcb8", "#d9c09a", "#bd9c7c", "#a58a78", "#eeeae6"])
norm = Normalize(1200, 6600)
m = ogr.GetDriverByName("MEM").CreateDataSource("m"); ml = m.CreateLayer("a", srs, ogr.wkbUnknown); ff = ogr.Feature(ml.GetLayerDefn()); ff.SetGeometry(dom); ml.CreateFeature(ff)
t = gdal.GetDriverByName("MEM").Create("", nx, ny, 1); t.SetGeoTransform(gt); t.SetProjection(srs.ExportToWkt()); gdal.RasterizeLayer(t, [1], ml, burn_values=[1]); inside = t.ReadAsArray() > 0
rgb = HYP(norm(z))[..., :3] * (.40 + .65 * hs[..., None]); rgb = fade(rgb.clip(0, 1)); g = np.full(rgb.shape, .965)
img = np.where(inside[..., None], rgb, g).clip(0, 1)
ax.set_facecolor("#f6f6f6"); ax.imshow(img, extent=ext, interpolation="bilinear", zorder=0)
for n, g in CTY:
    ax.add_collection(LineCollection(lines(g), colors="#8f8f8f" if n in study else "#c4c4c4", lw=.45 if n in study else .3, linestyles=(0, (5, 1.6)), zorder=2))
ax.add_collection(LineCollection([a for _, a in major], colors=WATER, lw=[.55 + .5 * np.log10(d / MAJOR_SQMI) for d, _ in major], zorder=3, capstyle="round"))
for n, _, g in BAS: ax.add_collection(LineCollection(lines(g), colors=INK, lw=1.0, zorder=4))
ax.scatter(hx[:, 0], hx[:, 1], s=4.5, c=HWM_C, ec="white", lw=.15, zorder=6)
ax.scatter(*np.array(list(usgs)).T, marker="^", s=9, c="white", ec=INK, lw=.5, zorder=7)
ax.scatter(*np.array(list(nws)).T, marker="^", s=11, c=GAUGE_C, ec=INK, lw=.5, zorder=8)
CPOS = {"Swain": (664000, 668000), "Macon": (640000, 535000), "Jackson": (757000, 560000), "Haywood": (793000, 652000), "Transylvania": (862000, 553000),
        "Henderson": (1000000, 571000), "Buncombe": (905000, 657000), "Madison": (878000, 777000), "Yancey": (1020000, 772000), "Mitchell": (1062000, 868000), "Avery": (1128000, 838000), "Watauga": (1172000, 966000)}
for n, (x, y) in CPOS.items(): ax.text(x, y, n, fontsize=6, style="italic", color="#666666", ha="center", va="center", path_effects=halo(1.3), zorder=5.5)
BPOS = {"French Broad River": (938000, 789000, "FRENCH\nBROAD"), "Pigeon River": (788000, 784000, "PIGEON"), "Nolichucky River": (1027000, 909000, "NOLICHUCKY"),
        "Watauga River": (1090000, 940000, "WATAUGA"), "Tuckasegee River": (640000, 733000, "TUCKASEGEE"), "Little Tennessee River": (652000, 590000, "LITTLE\nTENNESSEE")}
TAGS = {}
for n, (x, y, s) in BPOS.items():                  # the small square is the basin's color in Figure 2
    TAGS[n] = ax.text(x, y, s, fontsize=7, weight="bold", color="#111111", ha="center", va="center", linespacing=.95, zorder=10, path_effects=halo(2))
    ax.scatter(x - 3900 * max(map(len, s.split("\n"))) - 5000, y, marker="s", s=15, c=COLOR[key(n)], ec="white", lw=.5, zorder=10)
LOFF = {"b": (-52000, 27000), "c": (-46000, 40000), "d": (56000, 14000), "e": (-8000, 56000)}
for p in PANELS:
    x, y = p[5]; dx, dy = LOFF[p[0]]
    ax.plot([x, x + dx], [y, y + dy], c=INK, lw=.8, zorder=11); ax.add_patch(Rectangle((x - 3720, y - 1500), 7440, 3000, fc="none", ec=INK, lw=.9, zorder=11))
    ax.text(x + dx, y + dy, p[0], fontsize=8, weight="bold", color="white", ha="center", va="center", zorder=12, bbox=dict(boxstyle="circle,pad=.22", fc=INK, ec="white", lw=.6))
for lon in np.arange(-84, -81, .5):
    q = np.array([to_xy.TransformPoint(float(lon), float(v))[:2] for v in np.linspace(34.5, 37, 40)]); ax.plot(*q.T, c="#7a8a99", lw=.25, alpha=.6, zorder=1)
    x = np.interp(b[1], q[:, 1], q[:, 0])
    if b[0] < x < b[2]: ax.text(x, b[1] - hft * .008, f"{abs(lon):.1f}°W", fontsize=6, ha="center", va="top", color=SUB)
for lat in np.arange(35, 37, .5):
    q = np.array([to_xy.TransformPoint(float(v), float(lat))[:2] for v in np.linspace(-85, -81, 40)]); ax.plot(*q.T, c="#7a8a99", lw=.25, alpha=.6, zorder=1)
    y = np.interp(b[0], q[:, 0], q[:, 1])
    if b[1] < y < b[3]: ax.text(b[0] - wft * .008, y, f"{lat:.1f}°N", fontsize=6, ha="right", va="center", rotation=90, color=SUB)
ax.set_xlim(b[0], b[2]); ax.set_ylim(b[1], b[3]); ax.set_xticks([]); ax.set_yticks([])
ax.text(0, 1.012, "a", transform=ax.transAxes, fontsize=9, weight="bold", va="bottom"); ax.text(.028, 1.014, "Study domain: six basins, 12 counties, 2,193 high-water marks", transform=ax.transAxes, fontsize=8, weight="bold", va="bottom")
ax.text(905000, 880000, "TENNESSEE", fontsize=6.5, color="#8a8a8a", ha="center"); ax.text(925000, 478000, "SOUTH CAROLINA", fontsize=6.5, color="#8a8a8a", ha="center"); ax.text(655000, 461000, "GEORGIA", fontsize=6.5, color="#8a8a8a", ha="center")


def bar(ax, x, y, n, unit_ft, label, h):
    for i in range(2): ax.add_patch(Rectangle((x + i * n * unit_ft / 2, y), n * unit_ft / 2, h, fc=INK if i == 0 else "white", ec=INK, lw=.5, zorder=20))
    ax.text(x, y + h * 1.5, "0", fontsize=6, ha="center", zorder=20); ax.text(x + n * unit_ft, y + h * 1.5, f"{n} {label}", fontsize=6, ha="center", zorder=20)


# legend block in the empty south-east corner
lg = ax.inset_axes([.705, .010, .287, .432], zorder=30); lg.set_xlim(0, 1); lg.set_ylim(0, 1); lg.set_xticks([]); lg.set_yticks([]); lg.set_facecolor("white")
[s.set_linewidth(.5) for s in lg.spines.values()]
ent = [(dict(color=INK, lw=1.0), "Basin boundary"), (dict(color="#8f8f8f", lw=.7, ls=(0, (5, 1.6))), "County boundary"), (dict(color=WATER, lw=1.2), f"FIS stream (≥{MAJOR_SQMI} mi²)"),
       (dict(marker="^", color="none", mfc=GAUGE_C, mec=INK, mew=.6, ms=4.2), f"NWS gauge ({len(nws)})"), (dict(marker="^", color="none", mfc="white", mec=INK, mew=.6, ms=3.8), f"USGS gauge only ({len(usgs)})"),
       (dict(marker="o", color="none", mfc=HWM_C, mec="none", ms=3.0), "High-water mark (2,193)")]
for i, (k, s) in enumerate(ent):
    y = .955 - i * .083
    k = dict(k); mk = k.get("marker"); lg.plot([.09] if mk else [.03, .15], [y] if mk else [y, y], **k); lg.text(.19, y, s, fontsize=6.1, va="center")
cb = lg.inset_axes([.05, .300, .88, .042]); cb.imshow(fade(HYP(np.linspace(0, 1, 256))[None, :, :3]), aspect="auto", extent=(1200, 6600, 0, 1)); cb.set_yticks([]); cb.set_xticks([1500, 3000, 4500, 6000], ["1,500", "3,000", "4,500", "6,000"], fontsize=6); cb.tick_params(length=1.8, width=.5, pad=1)
lg.text(.05, .352, "Elevation (ft NAVD88)", fontsize=6.4, va="bottom")
u = wft * .287
for y, n, un, s in ((.110, 15, 5280, "mi"), (.030, 25, 3280.84, "km")):
    w = n * un / u
    for i in range(2): lg.add_patch(Rectangle((.06 + i * w / 2, y), w / 2, .022, fc=INK if i == 0 else "white", ec=INK, lw=.5))
    lg.text(.06 + w + .025, y + .011, f"{n} {s}", fontsize=6, va="center")
lg.annotate("", (.90, .165), (.90, .035), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9, mutation_scale=7)); lg.text(.90, .168, "N", fontsize=6.5, weight="bold", ha="center", va="bottom")

# regional locator, north-west corner
lo = ax.inset_axes([.01, .70, .36, .29], zorder=30); lo.set_facecolor("#dfe9f0"); w = ogr.Open(glob.glob(os.path.join(sys.prefix, "..", "*", "resources", "data", "world_map.gpkg"))[0])
sl = w.GetLayerByName("states_provinces"); sl.SetSpatialFilterRect(-91, 30, -74, 41); keys = [x.name for x in sl.schema]
SA = {"North Carolina": (-79.0, 35.45, "NC"), "Tennessee": (-86.6, 35.75, "TN"), "Georgia": (-83.4, 32.9, "GA"), "South Carolina": (-80.7, 33.75, "SC"), "Virginia": (-78.4, 37.3, "VA"), "Kentucky": (-85.4, 37.5, "KY"), "West Virginia": (-81.0, 38.5, "WV"), "Alabama": (-86.8, 33.0, "AL")}
k = np.cos(np.radians(35.5))
for f in sl:
    nm = next((f[c] for c in keys if c.lower() in ("name", "name_en") and f[c]), "")
    lo.add_collection(PolyCollection([a * (k, 1) for a in lines(f.GetGeometryRef())], fc="#f3efe4" if nm == "North Carolina" else "#fbfbf9", ec="#8c8c8c", lw=.35))
for x, y, s in SA.values(): lo.text(x * k, y, s, fontsize=6, color=SUB, ha="center", va="center")
for n, _, g in BAS:
    g = g.Simplify(1500); g.AssignSpatialReference(None); g.Transform(osr.CoordinateTransformation(srs, ll)); lo.add_collection(PolyCollection([a * (k, 1) for a in lines(g)], fc=COLOR[key(n)], ec="white", lw=.25, zorder=5))
lo.text(-82.15 * k, 36.95, "Southern Appalachians", fontsize=5.8, style="italic", rotation=36, ha="center", va="center", color="#5b4a36", path_effects=halo(1.2), zorder=6)
lo.set_xlim(-88.3 * k, -75.3 * k); lo.set_ylim(31.4, 39.1); lo.set_aspect("auto"); lo.set_xticks([]); lo.set_yticks([]); [s.set_linewidth(.5) for s in lo.spines.values()]

# ------------------------------------------------------------------ b-e: reaches, one scale
PW, PH, PX = 3.42, 1.47, W_IN - .06 - 3.42; gap = (H_IN - .25 - .06 - 4 * PH) / 3
wf, hf = PW * SCALE / 12, PH * SCALE / 12
DEP = LinearSegmentedColormap.from_list("dep", ["#c6dbef", "#6baed6", "#3f86c2", "#2a5f9e"]); dn = Normalize(0, 30)
BLD = json.load(open(D + "bld.json")); rows = []
xs = ds.GetLayerByName("xs"); RIVERS = []
for i, (let, kind, name, basin, stream, (x, y), dem, firms, bk, vint) in enumerate(PANELS):
    bb = (x - wf / 2, y - hf / 2, x + wf / 2, y + hf / 2); ex = (bb[0], bb[2], bb[1], bb[3]); pr = R + "Results/" + PROD[basin]
    ay = H_IN - .25 - PH - i * (PH + gap); a = ax_at(PX, ay, PW, PH); r = 5.0
    zz = warp(dem, bb, r); assert (zz > 0).all(), "DEM gap in panel " + let
    a.imshow(1 - .40 * (1 - LightSource(315, 45).hillshade(zz, vert_exag=1.4, dx=r, dy=r)), cmap="gray", vmin=0, vmax=1, extent=ex, interpolation="bilinear", zorder=0)
    a.add_collection(PolyCollection([np.array(q) for q in BLD[bk]], fc="#8d867e", ec="none", zorder=1))
    d1 = warp([pr + "/01_Depth/Depth_all_runs.vrt"], bb, r); f2 = pr + "/09_LowConfidence/01_Depth/Depth_LowConfidence_all_runs.vrt"
    d2 = warp([f2], bb, r) if os.path.exists(f2) else d1 * 0; low = (d2 > 0) & ~(d1 > 0); dd = np.where(d1 > 0, d1, np.where(d2 > 0, d2, np.nan))
    a.imshow(dd, cmap=DEP, norm=dn, extent=ex, alpha=.80, zorder=2)
    if low.any(): a.contourf(low[::-1].astype(float), levels=[.5, 1.5], colors="none", hatches=["////"], extent=ex, zorder=3)
    un = ogr.Geometry(ogr.wkbMultiPolygon)                # all counties together, so the county line is not drawn as a floodplain edge
    for fb in firms:
        q = ogr.Open(R + "Raw/FIS_FIRM/" + fb + ".gdb"); L = next(q.GetLayer(j) for j in range(q.GetLayerCount()) if q.GetLayer(j).GetName().endswith("FLD_HAZ_AR")); L.SetSpatialFilterRect(*bb); zs = {}
        for f in L:
            v = str(f["ZONE_LID_VALUE"]); zs[v] = zs.get(v, 0) + 1
            if v.upper().startswith("A") or f["SFHA_TF"] in ("T", "Y"):
                gg = f.GetGeometryRef().GetLinearGeometry()
                for j in range(gg.GetGeometryCount() if gg.GetGeometryName().startswith("MULTI") else 1): un.AddGeometry(gg.GetGeometryRef(j) if gg.GetGeometryName().startswith("MULTI") else gg)
        print(let, fb, zs)
    a.add_collection(LineCollection(lines(un.UnionCascaded()), colors="white", lw=1.7, alpha=.8, zorder=4)); a.add_collection(LineCollection(lines(un.UnionCascaded()), colors="#111111", lw=.75, linestyles=(0, (4, 1.5)), zorder=5))
    near = [h for h in H if bb[0] < h["x"] < bb[2] and bb[1] < h["y"] < bb[3]]
    for lo_, hi, c, _ in CLS:
        s = [h for h in near if h["ok"] and lo_ <= h["d"] < hi]
        if s: a.scatter([h["x"] for h in s], [h["y"] for h in s], s=19, c=c, ec=INK, lw=.65, zorder=8, clip_on=True)
    un_ = [h for h in near if not h["ok"]]
    if un_: a.scatter([h["x"] for h in un_], [h["y"] for h in un_], s=12, marker="x", c=INK, lw=.8, zorder=8)
    # reach statistics, all measured inside the panel
    xs.SetAttributeFilter("WTR_NM = '%s'" % stream); xs.SetSpatialFilterRect(*bb); sw = {}
    for f in xs:
        if f["STREAM_STN"] is not None and f["WSEL1PCT"] and f["WSEL1PCT"] > 0: sw.setdefault((f["product"], f["study"], f["station_system"]), []).append((f["STREAM_STN"], f["WSEL1PCT"]))
    best = np.array(max(sw.values(), key=len)); slope = abs(np.polyfit(best[:, 0], best[:, 1], 1)[0]) * 5280
    on = [h for h in near if h["ok"]]; md = np.median([h["d"] for h in on]); rows.append([let, name, kind, np.nan, slope, len(best), np.nanmedian(dd), len(near), md, min(h["d"] for h in on), max(h["d"] for h in on), basin])
    print(let, name, "slope", round(slope, 1), "n_xs", len(best), {k: len(v) for k, v in sw.items()}, "marks", len(near), "ok", len(on), "median", round(md, 1), "range", round(rows[-1][9], 1), round(rows[-1][10], 1), "median depth", round(rows[-1][6], 1), "low-conf share of wet", round(low.sum() / np.isfinite(dd).sum(), 2), "relief", round(zz.max() - zz.min()))
    L = 1000; x0, y0 = bb[2] - L - 480, bb[1] + 130; a.add_patch(Rectangle((x0 - 130, y0 - 80), L + 540, 330, fc="white", ec="none", alpha=.85, zorder=15))
    for j in range(2): a.add_patch(Rectangle((x0 + j * L / 2, y0), L / 2, 50, fc=INK if j == 0 else "white", ec=INK, lw=.5, zorder=16))
    a.text(x0, y0 + 75, "0", fontsize=6, ha="center", zorder=16); a.text(x0 + L, y0 + 75, "1,000 ft", fontsize=6, ha="center", zorder=16)
    a.set_xlim(bb[0], bb[2]); a.set_ylim(bb[1], bb[3]); a.set_xticks([]); a.set_yticks([])
    a.text(0, 1.025, let, transform=a.transAxes, fontsize=9, weight="bold", va="bottom"); a.text(.042, 1.03, kind, transform=a.transAxes, fontsize=7.6, weight="bold", va="bottom"); a.text(1, 1.03, name, transform=a.transAxes, fontsize=7, color=SUB, ha="right", va="bottom")
    # river names, with a flow arrow whose direction comes from the FIS stationing (stations rise upstream)
    best_key = max(sw, key=lambda k_: len(sw[k_])); xs.ResetReading()
    P = sorted((f["STREAM_STN"], *np.vstack(lines(f.GetGeometryRef())).mean(0)) for f in xs if (f["product"], f["study"], f["station_system"]) == best_key and f["STREAM_STN"] is not None)
    for tx, ty, s, rot, main in {"b": [(937150, 679800, "French Broad R.", 5, 1), (940930, 679130, "Swannanoa R.", 0, 0)], "c": [(1012930, 848620, "Nolichucky R.", 79, 1)], "d": [(997200, 691500, "Swannanoa R.", 14, 1), (999900, 693330, "North Fork", 30, 0)], "e": [(680300, 642170, "Tuckasegee R.", -3, 1)]}[let]:
        a.text(tx, ty, s, fontsize=6.3, style="italic", color="#08306b", rotation=rot, ha="center", va="center", path_effects=halo(1.5), zorder=12)
        RIVERS.append([let, tx, ty, s, rot, None])
        if main:
            v = np.array([np.cos(np.radians(rot)), np.sin(np.radians(rot))]); k_ = int(np.argmin([np.hypot(p_[1] - tx, p_[2] - ty) for p_ in P])); up, dn_ = P[min(k_ + 2, len(P) - 1)], P[max(k_ - 2, 0)]
            sg_ = np.sign(np.dot(np.array(dn_[1:]) - np.array(up[1:]), v)); c_ = np.array([tx, ty]) + v * sg_ * 700; print("  flow vector", let, v * sg_)
            RIVERS[-1][5] = (tuple(c_), tuple(c_ + v * sg_ * 420))
            a.annotate("", c_ + v * sg_ * 420, c_, arrowprops=dict(arrowstyle="-|>", color="#08306b", lw=1.1, mutation_scale=7, shrinkA=0, shrinkB=0, path_effects=halo(2)), zorder=12)
    q_ = to_ll.TransformPoint(float(x), float(y)); print("  centre lat/lon", round(q_[1], 4), round(q_[0], 4))

# ------------------------------------------------------------------ inset key and reach table under the overview
kx = ax_at(MX, .06, MW, 1.60); kx.axis("off"); kx.set_xlim(0, MW); kx.set_ylim(0, 1.60)
kx.text(0, 1.54, "Panels b–e  (all at 1:24,000 when printed 240 mm wide)", fontsize=7.4, weight="bold", va="center")
kx.text(0, 1.37, "HWM elevation minus FIS 1% (ft)", fontsize=6.4, va="center")
for j, (_, _, c, s) in enumerate(CLS): kx.scatter([.07 + j * .5], [1.22], s=19, c=c, ec=INK, lw=.65); kx.text(.14 + j * .5, 1.22, s, fontsize=6.3, va="center")
kx.text(2.24, 1.37, "Helene peak depth (ft)", fontsize=6.4, va="center"); c2 = kx.inset_axes([2.24, 1.19, 1.05, .08], transform=kx.transData)
c2.imshow(np.linspace(0, 30, 256)[None], cmap=DEP, norm=dn, aspect="auto", extent=(0, 30, 0, 1), alpha=.85); c2.set_yticks([]); c2.set_xticks([0, 10, 20, 30], ["0", "10", "20", "30+"], fontsize=6); c2.tick_params(length=1.5, width=.5, pad=1)
kx.add_patch(Rectangle((3.50, 1.33), .2, .09, fc="#6baed6", ec=INK, lw=.3, hatch="//////")); kx.text(3.76, 1.37, "Kriging SD above 2 ft", fontsize=6.3, va="center")
kx.plot([3.50, 3.70], [1.20, 1.20], c="#111111", lw=.9, ls=(0, (4, 1.5))); kx.text(3.76, 1.20, "FIS 1% floodplain", fontsize=6.3, va="center")
kx.add_patch(Rectangle((4.72, 1.33), .12, .09, fc="#8d867e", ec="none")); kx.text(4.90, 1.37, "Building", fontsize=6.3, va="center")
cols = [(.0, "left", "Reach"), (2.22, "right", "Reach slope\n(ft/mi)"), (2.88, "right", "Mapped depth,\nmedian (ft)"), (3.36, "right", "Marks in\npanel"), (4.30, "right", "Median HWM minus\nFIS 1%, panel (ft)"), (5.40, "right", "Median HWM minus\nFIS 1%, whole basin (ft)")]
for x, h_, s in cols: kx.text(x, .92, s, fontsize=6.3, ha=h_, va="center", color=SUB, linespacing=1.05)
kx.plot([0, MW], [.77, .77], c=INK, lw=.6)
sg = lambda v: f"{v:+.1f}".replace("-", "−")
for j, w_ in enumerate(rows):
    y = .65 - j * .175; kx.text(0, y, w_[0], fontsize=7, weight="bold", va="center"); kx.text(.14, y, w_[1], fontsize=6.8, va="center")
    kx.add_patch(Rectangle((4.40, y - .035), .07, .07, fc=COLOR[key(w_[11])], ec="none"))
    for x, s in zip((2.22, 2.88, 3.36, 4.30, 5.40), (f"{w_[4]:.0f}", f"{w_[6]:.0f}", str(w_[7]), sg(w_[8]), f"{sg(med[w_[11]])}  ({w_[11].replace(' River', '')})")): kx.text(x, y, s, fontsize=6.8, ha="right", va="center")
kx.plot([0, MW], [.015, .015], c=INK, lw=.6)
fig.canvas.draw(); gz = np.array(list(nws) + list(usgs))
for n, q_ in TAGS.items():                         # no basin tag may hide a mark or a gauge
    bx_ = q_.get_window_extent(); hid = [int(bx_.contains(*v)) for v in ax.transData.transform(np.vstack([hx, gz]))]; print("tag", n, "covers", sum(hid[:len(hx)]), "marks", sum(hid[len(hx):]), "gauges")
out = HERE + "/Figure1_StudyArea"
fig.savefig(out + ("_preview" if DPI < 300 else "") + ".png", dpi=DPI)
if DPI >= 300: fig.savefig(out + ".pdf", dpi=DPI)
print("saved", out)
