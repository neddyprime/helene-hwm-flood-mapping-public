"""Builds Helene_Figures.qgz: the layers, styles and print layouts of Figure 1 and Figure 2.

    python-qgis-ltr.bat Build_QGIS_Project.py          writes the project, its data folder and a PNG of each layout

Make_Figure1.py is run first, so the project uses the same filtered layers, positions and numbers as the figure.
Rebuilding overwrites Helene_Figures.qgz: save your own edits to the project under another name.
"""
import glob, os, runpy, sys
import numpy as np
from osgeo import gdal, ogr, osr
from qgis.PyQt.QtCore import QRectF, QSizeF, Qt, QVariant
from qgis.PyQt.QtGui import QColor, QFont
from qgis.core import *

gdal.UseExceptions(); ogr.UseExceptions()
HERE = os.path.dirname(os.path.abspath(__file__)).replace(os.sep, "/"); FIG = os.path.dirname(HERE); D = HERE + "/data/"; os.makedirs(D, exist_ok=True)
sys.argv = ["Make_Figure1.py", "60"]; N = runpy.run_path(FIG + "/Figure2_StudyArea/Make_Figure1.py")
if os.path.exists(FIG + "/Figure2_StudyArea/Figure1_StudyArea_preview.png"): os.remove(FIG + "/Figure2_StudyArea/Figure1_StudyArea_preview.png")
R, COLOR, key, ORDER = N["R"], N["COLOR"], N["key"], N["ORDER"]; INK, SUB = N["INK"], N["SUB"]
app = QgsApplication.instance() or QgsApplication([], True); app.initQgis()

# ---------------------------------------------------------------- data/figure_layers.gpkg and panel rasters
GP = D + "figure_layers.gpkg"
if os.path.exists(GP): os.remove(GP)
G = ogr.GetDriverByName("GPKG").CreateDataSource(GP); srs, ll = N["srs"], N["ll"]
pt = lambda x, y: ogr.CreateGeometryFromWkt(f"POINT({x} {y})")
line = lambda *p: ogr.CreateGeometryFromWkt("LINESTRING(" + ",".join(f"{a} {b}" for a, b in p) + ")")
poly = lambda a: ogr.CreateGeometryFromWkt("POLYGON((" + ",".join(f"{x} {y}" for x, y in list(a) + [a[0]]) + "))")
box = lambda x0, y0, x1, y1: poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])


def put(name, kind, fields, rows, ref=srs):
    L = G.CreateLayer(name, ref, kind); G.StartTransaction()
    for f, t in fields: L.CreateField(ogr.FieldDefn(f, {str: ogr.OFTString, float: ogr.OFTReal, int: ogr.OFTInteger}[t]))
    for g, *v in rows:
        o = ogr.Feature(L.GetLayerDefn()); o.SetGeometry(ogr.ForceToMultiPolygon(g.Clone()) if kind == ogr.wkbMultiPolygon else g)
        for (f, _), x in zip(fields, v):
            if x is not None: o[f] = x
        L.CreateFeature(o)
    G.CommitTransaction()


put("basins", ogr.wkbMultiPolygon, [("basin", str), ("area_sqmi", float)], [(g, key(n), a) for n, a, g in N["BAS"]])
put("counties", ogr.wkbMultiPolygon, [("county", str), ("study", int)], [(g, n, int(n in N["study"])) for n, g in N["CTY"]])
put("fis_streams", ogr.wkbLineString, [("drainage_sqmi", float)], [(line(*a), d) for d, a in N["major"]])
put("gauges", ogr.wkbPoint, [("name", str), ("type", str)], [(pt(*p), n, "USGS") for p, n in N["usgs"].items()] + [(pt(*p), n, "NWS") for p, n in N["nws"].items()])
put("hwm", ogr.wkbPoint, [("basin", str), ("county", str), ("fis_stream", str), ("on_stream", int), ("minus_fis1", float)], [(pt(h["x"], h["y"]), key(h["basin"]), h["county"], h["stream"], int(h["ok"]), h["d"]) for h in N["H"]])
put("buildings", ogr.wkbPolygon, [("panel", str)], [(poly(q), k) for k, v in N["BLD"].items() for q in v if len(q) > 2])
hw, hh = N["wf"] / 2, N["hf"] / 2; PB = {p[0]: (p[5][0] - hw, p[5][1] - hh, p[5][0] + hw, p[5][1] + hh) for p in N["PANELS"]}
fp1, fp2, low = [], [], []
for p in N["PANELS"]:
    let, b, r = p[0], PB[p[0]], 5.0; pad = (b[0] - 1500, b[1] - 1500, b[2] + 1500, b[3] + 1500); clip = box(*pad); a1, a2 = ogr.Geometry(ogr.wkbMultiPolygon), ogr.Geometry(ogr.wkbMultiPolygon)
    for fb in p[7]:
        q = ogr.Open(R + "Raw/FIS_FIRM/" + fb + ".gdb"); L = next(q.GetLayer(j) for j in range(q.GetLayerCount()) if q.GetLayer(j).GetName().endswith("FLD_HAZ_AR")); L.SetSpatialFilterRect(*pad)
        for f in L:
            z = str(f["ZONE_LID_VALUE"]).upper(); tgt = a1 if z.startswith("A") else a2 if z.startswith("0.2") else None
            if tgt is not None: [tgt.AddGeometry(s) for s in N["parts"](f.GetGeometryRef().GetLinearGeometry())]
    for a, out in ((a1, fp1), (a2, fp2)):
        if a.GetGeometryCount(): out.append((a.UnionCascaded().Intersection(clip), let))
    src = N["glob"].glob(p[6]) if isinstance(p[6], str) else p[6]
    gdal.Warp(D + f"terrain_{let}.tif", src, outputBounds=pad, xRes=r, yRes=r, resampleAlg="average", dstNodata=-9999, creationOptions=["COMPRESS=DEFLATE", "PREDICTOR=3"])
    pr = R + "Results/" + N["PROD"][p[3]]; dd = lambda f: gdal.Warp("", f, format="MEM", outputBounds=pad, xRes=r, yRes=r, resampleAlg="average", dstNodata=-9999)
    m = dd(pr + "/01_Depth/Depth_all_runs.vrt"); lo = pr + "/09_LowConfidence/01_Depth/Depth_LowConfidence_all_runs.vrt"
    A = m.ReadAsArray(); B = dd(lo).ReadAsArray() if os.path.exists(lo) else A * 0 - 9999; mask = ((B > 0) & ~(A > 0)).astype("uint8")
    out = gdal.GetDriverByName("GTiff").CreateCopy(D + f"depth_{let}.tif", m, options=["COMPRESS=DEFLATE", "PREDICTOR=3"]); out.GetRasterBand(1).WriteArray(np.where(A > 0, A, np.where(B > 0, B, -9999))); out = None
    k = gdal.GetDriverByName("MEM").Create("", m.RasterXSize, m.RasterYSize, 1, gdal.GDT_Byte); k.SetGeoTransform(m.GetGeoTransform()); k.SetProjection(srs.ExportToWkt()); k.GetRasterBand(1).WriteArray(mask)
    v = ogr.GetDriverByName("MEM").CreateDataSource("v"); vl = v.CreateLayer("v", srs, ogr.wkbPolygon); gdal.Polygonize(k.GetRasterBand(1), k.GetRasterBand(1), vl, -1); low += [(f.GetGeometryRef().Clone(), let) for f in vl if f.GetGeometryRef().Area() > 2000]
put("fis_1pct_floodplain", ogr.wkbMultiPolygon, [("panel", str)], fp1); put("fis_0_2pct_floodplain", ogr.wkbMultiPolygon, [("panel", str)], fp2); put("sd_above_2ft", ogr.wkbPolygon, [("panel", str)], low)
put("panel_boxes", ogr.wkbPolygon, [("panel", str)], [(box(p[5][0] - 3720, p[5][1] - 1500, p[5][0] + 3720, p[5][1] + 1500), p[0]) for p in N["PANELS"]])
off = {p[0]: (p[5], (p[5][0] + N["LOFF"][p[0]][0], p[5][1] + N["LOFF"][p[0]][1])) for p in N["PANELS"]}
put("panel_leaders", ogr.wkbLineString, [("panel", str)], [(line(*v), k) for k, v in off.items()]); put("panel_letters", ogr.wkbPoint, [("label", str)], [(pt(*v[1]), k) for k, v in off.items()])
put("basin_labels", ogr.wkbPoint, [("label", str), ("basin", str)], [(pt(x, y), s, key(n)) for n, (x, y, s) in N["BPOS"].items()])
put("place_labels", ogr.wkbPoint, [("label", str), ("kind", str)], [(pt(x, y), n, "county") for n, (x, y) in N["CPOS"].items()] + [(pt(905000, 884000), "TENNESSEE", "state"), (pt(925000, 482000), "SOUTH CAROLINA", "state"), (pt(655000, 465000), "GEORGIA", "state")])
put("river_labels", ogr.wkbPoint, [("label", str), ("rotation", float)], [(pt(x, y), s, float(-rot)) for _, x, y, s, rot, _ in N["RIVERS"]]); put("flow_arrows", ogr.wkbLineString, [("panel", str)], [(line(*r_[5]), r_[0]) for r_ in N["RIVERS"] if r_[5]])
wm = ogr.Open(glob.glob(os.path.join(sys.prefix, "..", "*", "resources", "data", "world_map.gpkg"))[0]); sl = wm.GetLayerByName("states_provinces"); sl.SetSpatialFilterRect(-91, 30, -74, 41); nm = next(x.name for x in sl.schema if x.name.lower() in ("name", "name_en"))
put("states", ogr.wkbMultiPolygon, [("name", str)], [(f.GetGeometryRef().Clone(), f[nm]) for f in sl], ll)
put("state_labels", ogr.wkbPoint, [("label", str), ("rotation", float)], [(pt(x, y), s, 0.) for x, y, s in N["SA"].values()] + [(pt(-82.15, 36.95), "Southern Appalachians", -36.)], ll); G = None
z = gdal.Open(FIG + "/Figure2_StudyArea/data/dem200.tif"); o = gdal.GetDriverByName("GTiff").CreateCopy(D + "elevation_200ft.tif", z, options=["COMPRESS=DEFLATE", "PREDICTOR=3"]); a = z.ReadAsArray(); o.GetRasterBand(1).WriteArray(np.where(N["inside"] & (a > 0), a, -9999)); o.GetRasterBand(1).SetNoDataValue(-9999); o = None

# ---------------------------------------------------------------- layers and styles
P = QgsProject.instance(); P.clear(); P.setCrs(QgsCoordinateReferenceSystem("EPSG:6543")); P.setTitle("Helene peak flood paper: Figures 1 and 2"); P.setFilePathStorage(Qgis.FilePathType.Relative)
P.setFileName(HERE + "/Helene_Figures.qgz"); root = P.layerTreeRoot(); LY = {}
MM = 25.4 / 72     # points to mm


def fmt(size, color=INK, bold=False, italic=False, halo=0):
    t = QgsTextFormat(); f = QFont("Arial"); f.setBold(bold); f.setItalic(italic); t.setFont(f); t.setSize(size); t.setSizeUnit(QgsUnitTypes.RenderPoints); t.setColor(QColor(color)); t.setLineHeight(.95)
    if halo: b = QgsTextBufferSettings(); b.setEnabled(True); b.setSize(halo * MM / 2); b.setSizeUnit(QgsUnitTypes.RenderMillimeters); b.setColor(QColor("white")); t.setBuffer(b)
    return t


def vec(name, title, group, sym=None, label=None, flt=None, rot=None, renderer=None):
    l = QgsVectorLayer(f"{GP}|layername={name}" + (f"|subset={flt}" if flt else ""), title, "ogr"); assert l.isValid() and l.featureCount(), name
    if renderer: l.setRenderer(renderer)
    elif sym: l.setRenderer(QgsSingleSymbolRenderer(sym))
    else: l.setRenderer(QgsNullSymbolRenderer())
    if label:
        s = QgsPalLayerSettings(); s.fieldName = "label"; s.setFormat(label); s.placement = Qgis.LabelPlacement.OverPoint; s.multilineAlign = Qgis.LabelMultiLineAlignment.Center; s.placementSettings().setOverlapHandling(Qgis.LabelOverlapHandling.AllowOverlapIfRequired); s.obstacleSettings().setIsObstacle(False)
        if rot: s.dataDefinedProperties().setProperty(QgsPalLayerSettings.Property.LabelRotation, QgsProperty.fromField("rotation"))
        l.setLabeling(QgsVectorLayerSimpleLabeling(s)); l.setLabelsEnabled(True)
    P.addMapLayer(l, False); group.addLayer(l); LY[title] = l; return l


def ras(path, title, group, renderer, opacity=1, mult=False):
    l = QgsRasterLayer(path, title); assert l.isValid(), path
    l.setRenderer(renderer(l)); l.setOpacity(opacity); l.setBlendMode(6 and __import__("qgis.PyQt.QtGui", fromlist=["QPainter"]).QPainter.CompositionMode.CompositionMode_Multiply) if mult else None
    l.resampleFilter().setZoomedInResampler(QgsBilinearRasterResampler()); l.resampleFilter().setZoomedOutResampler(QgsBilinearRasterResampler()); l.resampleFilter().setMaxOversampling(4)
    P.addMapLayer(l, False); group.addLayer(l); LY[title] = l; return l


hexs = lambda c: c if isinstance(c, str) else "#%02x%02x%02x" % tuple(int(round(v * 255)) for v in c[:3])
def ramp(cmap, lo, hi, n=9):
    def f(l):
        it = [QgsColorRampShader.ColorRampItem(lo + (hi - lo) * i / (n - 1), QColor(hexs(cmap(i / (n - 1)))), f"{lo + (hi - lo) * i / (n - 1):,.0f}") for i in range(n)]
        g = QgsGradientColorRamp(it[0].color, it[-1].color, False, [QgsGradientStop(i / (n - 1), it[i].color) for i in range(1, n - 1)])
        c = QgsColorRampShader(lo, hi, g, QgsColorRampShader.Interpolated); c.setColorRampItemList(it); st = QgsColorRampLegendNodeSettings(); st.setOrientation(Qt.Orientation.Horizontal); st.setUseContinuousLegend(True); c.setLegendSettings(st)
        s = QgsRasterShader(lo, hi); s.setRasterShaderFunction(c); q = QgsSingleBandPseudoColorRenderer(l.dataProvider(), 1, s); q.setClassificationMin(lo); q.setClassificationMax(hi); return q
    return f


def shade(zf):
    def f(l): h = QgsHillshadeRenderer(l.dataProvider(), 1, 315, 45); h.setZFactor(zf); return h
    return f


ln = lambda c, w, **k: QgsLineSymbol.createSimple({"line_color": c, "line_width": str(w * MM), "capstyle": "round", "joinstyle": "round", **k})
fill = lambda c, oc, w, **k: QgsFillSymbol.createSimple({"color": c, "outline_color": oc, "outline_width": str(w * MM), **k})
mark = lambda shape, c, size, oc=INK, w=.5: QgsMarkerSymbol.createSimple({"name": shape, "color": c, "outline_color": oc, "outline_width": str(w * MM), "size": str(size * MM)})
dash = lambda a, b: {"use_custom_dash": "1", "customdash": f"{a * MM};{b * MM}", "customdash_unit": "MM", "capstyle": "flat"}
def wrap(sym, sl_): sym.changeSymbolLayer(0, sl_); return sym
def outline(c, w, **k): keep = ln(c, w, **k); return wrap(QgsFillSymbol.createSimple({}), keep.symbolLayer(0).clone())
cat = lambda field, items: QgsCategorizedSymbolRenderer(field, [QgsRendererCategory(v, s, t) for v, s, t in items])

A = root.addGroup("Figure 1a: study area"); B = root.addGroup("Figure 1b-e: reach panels"); C = root.addGroup("Figure 1a: locator"); T = root.addGroup("Figure 2: basin data")
vec("panel_letters", "Panel letters", A, mark("circle", INK, 13, "white", .6), fmt(8, "white", True)); vec("panel_boxes", "Panel locations", A, outline(INK, .9)); vec("panel_leaders", "Panel leaders", A, ln(INK, .8))
bl = vec("basin_labels", "Basin names", A, None, fmt(7, "#111111", True, halo=2), renderer=cat("basin", [(b, mark("square", COLOR[b], 3.9, "white", .5), b) for b in ORDER]))
for c in bl.renderer().categories():
    s = c.symbol().clone(); n = max(map(len, next(v[2] for k_, v in N["BPOS"].items() if key(k_) == c.value()).split("\n"))); s.symbolLayer(0).setOffset(__import__("qgis.PyQt.QtCore", fromlist=["QPointF"]).QPointF(-(n * 3900 + 5000) * .3048 * 1000 / N["wft"] / .3048 / 1000 * N["MW"] * 25.4, 0)); bl.renderer().updateCategorySymbol(ORDER.index(c.value()), s)
vec("gauges", "Gauges", A, renderer=cat("type", [("NWS", mark("triangle", N["GAUGE_C"], 4.0), f"NWS gauge ({len(N['nws'])})"), ("USGS", mark("triangle", "white", 3.6), f"USGS gauge only ({len(N['usgs'])})")]))
vec("hwm", "High-water mark (2,193)", A, mark("circle", N["HWM_C"], 2.2, "white", .15))
vec("place_labels", "County names", A, None, fmt(6, "#666666", italic=True, halo=1.3), "kind = 'county'"); vec("place_labels", "Neighboring states", A, None, fmt(6.5, "#8a8a8a"), "kind = 'state'")
vec("basins", "Basin boundary", A, outline(INK, 1.0)); s = ln(N["WATER"], 1.0); s.symbolLayer(0).setDataDefinedProperty(QgsSymbolLayer.PropertyStrokeWidth, QgsProperty.fromExpression(f'{MM} * (0.55 + 0.5 * log10("drainage_sqmi" / {N["MAJOR_SQMI"]}))'))
vec("fis_streams", f"FIS stream (\u2265{N['MAJOR_SQMI']} mi\u00b2)", A, s)
vec("counties", "County boundary", A, renderer=cat("study", [(1, outline("#8f8f8f", .45, **dash(2.6, 1)), "County boundary"), (0, outline("#c4c4c4", .3, **dash(1.8, .7)), "Other county")]))
ras(D + "elevation_200ft.tif", "Hillshade", A, shade(2.2), .17, True); ras(D + "elevation_200ft.tif", "Elevation (ft NAVD88)", A, ramp(N["HYP"], 1200, 6600), N["BASE"])

vec("river_labels", "River names", B, None, fmt(6.3, "#08306b", italic=True, halo=1.5), rot=True)
ar = QgsArrowSymbolLayer.create({"arrow_width": str(1.1 * MM), "arrow_start_width": str(1.1 * MM), "head_length": str(4 * MM), "head_thickness": str(2 * MM), "is_curved": "0", "is_repeated": "0"}); ar.setSubSymbol(fill("#08306b", "#08306b", .1)); vec("flow_arrows", "Flow direction", B, wrap(QgsLineSymbol.createSimple({}), ar))
rb = QgsRuleBasedRenderer.Rule(None)
for lo_, hi, c, t in N["CLS"]: rb.appendChild(QgsRuleBasedRenderer.Rule(mark("circle", c, 4.8, INK, .65), filterExp=f'"on_stream" = 1 AND "minus_fis1" >= {lo_} AND "minus_fis1" < {hi}', label=t))
vec("hwm", "HWM elevation minus FIS 1% (ft)", B, renderer=QgsRuleBasedRenderer(rb))
vec("fis_1pct_floodplain", "FIS 1% floodplain", B, outline("#111111", .8, **dash(3.2, 1.3)))
f02 = vec("fis_0_2pct_floodplain", "FIS 0.2% flood hazard zone (off by default)", B, outline("#c2410c", .8))
h = QgsLinePatternFillSymbolLayer(); h.setLineAngle(45); h.setDistance(1.0); h.setSubSymbol(ln(INK, .45)); vec("sd_above_2ft", "Kriging SD above 2 ft", B, wrap(QgsFillSymbol.createSimple({}), h))
for p in "bcde": ras(D + f"depth_{p}.tif", f"Helene peak depth (ft), panel {p}", B, ramp(N["DEP"], 0, 30, 4), .8)
vec("buildings", "Building", B, fill("#8d867e", "#8d867e", 0, outline_style="no"))
for p in "bcde": ras(D + f"terrain_{p}.tif", f"Hillshade, panel {p}", B, shade(1.4), .40)
vec("state_labels", "State names", C, None, fmt(6, SUB), rot=True); vec("basins", "Basins by color", C, renderer=cat("basin", [(b, fill(COLOR[b], "white", .25), b) for b in ORDER]))
vec("states", "States", C, renderer=cat("name", [("North Carolina", fill("#f3efe4", "#8c8c8c", .35), "North Carolina"), (None, fill("#fbfbf9", "#8c8c8c", .35), "Other states")]))
for f, t in (("summary/Basin_Summary_Stats", "Basin summary statistics"),):
    l = QgsVectorLayer(FIG + f"/Figure3_BasinSummary/{f}.csv", t, "ogr"); assert l.isValid(); P.addMapLayer(l, False); T.addLayer(l)

model, themes = QgsLayerTreeModel(root), P.mapThemeCollection()
for name, g in (("Figure 1a overview", A), ("Figure 1b-e panels", B), ("Figure 1a locator", C)):
    for q in (A, B, C, T): q.setItemVisibilityCheckedRecursive(q is g)
    root.findLayer(f02.id()).setItemVisibilityChecked(False); themes.insert(name, QgsMapThemeCollection.createThemeFromCurrentState(root, model))
for q in (B, C, T): q.setItemVisibilityCheckedRecursive(False)
A.setItemVisibilityCheckedRecursive(True); [q.setExpanded(False) for q in (B, C, T)]

# ---------------------------------------------------------------- layouts (inches from the lower left, as in the figure)
W_, H_, mm = N["W_IN"], N["H_IN"], 25.4


def layout(name, w, h):
    L = QgsPrintLayout(P); L.initializeDefaults(); L.setName(name); L.pageCollection().page(0).setPageSize(QgsLayoutSize(w * mm, h * mm)); L.renderContext().setDpi(600); P.layoutManager().addLayout(L); return L


def place(L, it, x, y, w, h, H, name):
    L.addLayoutItem(it); it.attemptMove(QgsLayoutPoint(x * mm, (H - y - h) * mm)); it.attemptResize(QgsLayoutSize(w * mm, h * mm)); it.setId(name); return it


def text(L, s, x, y, w, size, H, bold=False, color=INK, right=False, h=.16, center=False):
    t = QgsLayoutItemLabel(L); t.setText(s); t.setTextFormat(fmt(size, color, bold)); t.setMarginX(0); t.setMarginY(0); t.setVAlign(Qt.AlignmentFlag.AlignVCenter); t.setHAlign(Qt.AlignmentFlag.AlignRight if right else Qt.AlignmentFlag.AlignHCenter if center else Qt.AlignmentFlag.AlignLeft)
    return place(L, t, x, y - h / 2, w, h, H, s[:40].replace("\n", " "))


def mapitem(L, theme, x, y, w, h, ext, name, bg="white", crs=None):
    m = QgsLayoutItemMap(L); place(L, m, x, y, w, h, H_, name)
    if crs: m.setCrs(crs)
    m.setExtent(QgsRectangle(*ext)); m.setFollowVisibilityPreset(True); m.setFollowVisibilityPresetName(theme); m.setBackgroundColor(QColor(bg)); m.setFrameEnabled(True); m.setFrameStrokeWidth(QgsLayoutMeasurement(.7 * MM)); return m


def scalebar(L, m, unit, per, seg, label, x, y, name, size=6):
    s = QgsLayoutItemScaleBar(L); L.addLayoutItem(s); s.setLinkedMap(m); s.setStyle("Single Box"); s.setUnits(unit); s.setUnitsPerSegment(seg); s.setNumberOfSegments(2); s.setNumberOfSegmentsLeft(0); s.setUnitLabel(label); s.setHeight(.9); s.setTextFormat(fmt(size)); s.setLabelBarSpace(.6); s.setBoxContentSpace(.5)
    s.setLineWidth(.15) if hasattr(s, "setLineWidth") else None; s.update(); s.setId(name); s.attemptMove(QgsLayoutPoint(x * mm, (H_ - y) * mm)); return s


def legend(L, m, items, x, y, name, cols=1, size=6.2, sw=6, top=1.35):
    g = QgsLayoutItemLegend(L); L.addLayoutItem(g); g.setId(name); g.setAutoUpdateModel(False); g.setLinkedMap(m); r_ = g.model().rootGroup(); r_.removeAllChildren()
    for t, new in items:
        n = r_.addLayer(LY[t]); n.setCustomProperty("legend/title-label", new) if new is not None else None
        if isinstance(LY[t], QgsVectorLayer) and LY[t].renderer().type() == "categorizedSymbol" or new == "": QgsLegendRenderer.setNodeLegendStyle(n, QgsLegendStyle.Hidden)
        if isinstance(LY[t], QgsRasterLayer): QgsMapLayerLegendUtils.setLegendNodeOrder(n, [1]); g.model().refreshLayerLegend(n)
        if t == "County boundary": QgsMapLayerLegendUtils.setLegendNodeOrder(n, [0]); g.model().refreshLayerLegend(n)
    for st in (QgsLegendStyle.Title, QgsLegendStyle.Group, QgsLegendStyle.Subgroup, QgsLegendStyle.SymbolLabel): q = g.style(st); q.setTextFormat(fmt(size)); q.setMargin(QgsLegendStyle.Top, .9 if st == QgsLegendStyle.SymbolLabel else 0); g.setStyle(st, q)
    q = g.style(QgsLegendStyle.Symbol); q.setMargin(QgsLegendStyle.Top, top); g.setStyle(QgsLegendStyle.Symbol, q)
    g.setColumnCount(cols); g.setSplitLayer(True) if cols > 1 else None; g.setSymbolWidth(sw); g.setColumnSpace(1.2); g.setSymbolHeight(2.4); g.setBoxSpace(.8); g.setBackgroundEnabled(False); g.setStyleMargin(QgsLegendStyle.Symbol, .9) if hasattr(g, "setStyleMargin") else None
    g.attemptMove(QgsLayoutPoint(x * mm, (H_ - y) * mm)); g.refresh(); g.adjustBoxSize(); return g


L1 = layout("Figure 1 - Study area", W_, H_); MX, MY, MW, MH, b = N["MX"], N["MY"], N["MW"], N["MH"], N["b"]
om = mapitem(L1, "Figure 1a overview", MX, MY, MW, MH, b, "Map a: overview", "#f6f6f6")
gr = QgsLayoutItemMapGrid("Latitude / longitude", om); om.grids().addGrid(gr); gr.setCrs(QgsCoordinateReferenceSystem("EPSG:4326")); gr.setIntervalX(.5); gr.setIntervalY(.5); gr.setLineSymbol(ln("122,138,153,150", .25)); gr.setAnnotationEnabled(True); gr.setAnnotationTextFormat(fmt(6, SUB)); gr.setAnnotationFormat(QgsLayoutItemMapGrid.CustomFormat); gr.setAnnotationExpression("format_number(abs(@grid_number),1) || '\u00b0' || if(@grid_axis = 'x','W','N')"); gr.setAnnotationFrameDistance(.7)
for side in (QgsLayoutItemMapGrid.Top, QgsLayoutItemMapGrid.Right): gr.setAnnotationDisplay(QgsLayoutItemMapGrid.HideAll, side)
gr.setAnnotationDisplay(QgsLayoutItemMapGrid.LongitudeOnly, QgsLayoutItemMapGrid.Bottom); gr.setAnnotationDisplay(QgsLayoutItemMapGrid.LatitudeOnly, QgsLayoutItemMapGrid.Left); gr.setAnnotationDirection(QgsLayoutItemMapGrid.Vertical, QgsLayoutItemMapGrid.Left)
text(L1, "a", MX, H_ - .13, .15, 9, H_, True); text(L1, "Study domain: six basins, 12 counties, 2,193 high-water marks", MX + .15, H_ - .13, 5, 8, H_, True)
eq = QgsCoordinateReferenceSystem.fromProj("+proj=eqc +lat_ts=35.5 +lon_0=0 +datum=WGS84 +units=m"); rad = 6378137 * np.pi / 180; k = np.cos(np.radians(35.5))
mapitem(L1, "Figure 1a locator", MX + .01 * MW, MY + .70 * MH, .36 * MW, .29 * MH, (-88.3 * k * rad, 31.4 * rad, -75.3 * k * rad, 39.1 * rad), "Map a: regional locator", "#dfe9f0", eq)
lx, ly, lw, lh = MX + .705 * MW, MY + .010 * MH, .287 * MW, .432 * MH
bx = QgsLayoutItemShape(L1); bx.setShapeType(QgsLayoutItemShape.Rectangle); bx.setSymbol(fill("white", INK, .5)); place(L1, bx, lx, ly, lw, lh, H_, "Legend box")
legend(L1, om, [("Basin boundary", ""), ("County boundary", None), (f"FIS stream (\u2265{N['MAJOR_SQMI']} mi\u00b2)", ""), ("Gauges", None), ("High-water mark (2,193)", "")], lx + .03, ly + lh - .03, "Legend a")
legend(L1, om, [("Elevation (ft NAVD88)", "Elevation (ft NAVD88)")], lx + .03, ly + 1.20, "Legend a: elevation", sw=34, top=.6)
scalebar(L1, om, QgsUnitTypes.DistanceMiles, 1, 7.5, "mi", lx + .06, ly + .56, "Scale bar (mi)"); scalebar(L1, om, QgsUnitTypes.DistanceKilometers, 1, 12.5, "km", lx + .06, ly + .30, "Scale bar (km)")
na = QgsLayoutItemPicture(L1); na.setPicturePath(next((f"{q}/arrows/NorthArrow_02.svg" for q in QgsApplication.svgPaths() if os.path.exists(f"{q}/arrows/NorthArrow_02.svg")), "")); na.setLinkedMap(om); place(L1, na, lx + lw - .30, ly + .12, .22, .42, H_, "North arrow")
PW, PH, PX, gap = N["PW"], N["PH"], N["PX"], N["gap"]
for i, p in enumerate(N["PANELS"]):
    y = H_ - .25 - PH - i * (PH + gap); m = mapitem(L1, "Figure 1b-e panels", PX, y, PW, PH, PB[p[0]], f"Map {p[0]}: {p[2]}"); text(L1, p[0], PX, y + PH + .10, .15, 9, H_, True); text(L1, p[1], PX + .144, y + PH + .10, 1.9, 7.6, H_, True); text(L1, p[2], PX + 1.4, y + PH + .10, PW - 1.4, 7, H_, color=SUB, right=True)
    s = scalebar(L1, m, QgsUnitTypes.DistanceFeet, 1, 500, "ft", PX + PW - .80, y + .25, f"Scale bar {p[0]}"); s.setTextFormat(fmt(6, halo=1.8)); pm = m
text(L1, "Panels b\u2013e  (all at 1:24,000 when printed 240 mm wide)", MX, 1.60, 4, 7.4, H_, True)
text(L1, "HWM elevation minus FIS 1% (ft)", MX, 1.43, 2, 6.4, H_); legend(L1, pm, [("HWM elevation minus FIS 1% (ft)", "")], MX - .03, 1.48, "Legend: HWM classes", 4, sw=1.8, top=.3)
legend(L1, pm, [("Helene peak depth (ft), panel b", "Helene peak depth (ft)")], MX + 2.3, 1.61, "Legend: depth", sw=24, top=.3); legend(L1, pm, [("Kriging SD above 2 ft", ""), ("FIS 1% floodplain", ""), ("Building", "")], MX + 3.55, 1.60, "Legend: panel symbols", 2, sw=5)
heads = [h for _, _, h in N["cols"]]; sg = N["sg"]; tab = QgsLayoutItemManualTable.create(L1); L1.addMultiFrame(tab); cw = [2.22 - .55, .55, .66, .48, .94, 1.10]; al = [Qt.AlignmentFlag.AlignLeft] + [Qt.AlignmentFlag.AlignRight] * 5


def cell(s, j, size=6.8, color=INK): c = QgsTableCell(s); c.setTextFormat(fmt(size, color)); c.setHorizontalAlignment(al[j]); c.setVerticalAlignment(Qt.AlignmentFlag.AlignVCenter); return c


body = [[f"{w[0]}   {w[1]}", f"{w[4]:.0f}", f"{w[6]:.0f}", str(w[7]), sg(w[8]), f"{sg(N['med'][w[11]])}  ({w[11].replace(' River', '')})"] for w in N["rows"]]
tab.setTableContents([[cell(s, j, 6.3, SUB) for j, s in enumerate(heads)]] + [[cell(s, j) for j, s in enumerate(r_)] for r_ in body]); tab.setColumnWidths([w * mm - .66 for w in cw]); tab.setRowHeights([.25 * mm] + [.15 * mm] * 4); tab.setCellMargin(.25); tab.setGridStrokeWidth(.15); tab.setVerticalGrid(False); tab.setHorizontalGrid(True); tab.setGridColor(QColor("#c8c8c8"))
fr = QgsLayoutFrame(L1, tab); fr.setId("Reach table"); tab.addFrame(fr); fr.attemptMove(QgsLayoutPoint(MX * mm, (H_ - 1.03) * mm)); fr.attemptResize(QgsLayoutSize((sum(cw) + .02) * mm, 1.02 * mm)); tab.recalculateFrameSizes()

W2, H2 = 240 / 25.4, 78 / 25.4; L2 = layout("Figure 2 - Basin summary", W2, H2); pic = QgsLayoutItemPicture(L2); pic.setPicturePath(FIG + "/Figure3_BasinSummary/Figure3_BasinSummary.png"); place(L2, pic, 0, 0, W2, H2, H2, "Basin summary chart (from Make_Figure3.py)")

e = QgsReferencedRectangle(QgsRectangle(*b), P.crs()); P.viewSettings().setDefaultViewExtent(e); P.viewSettings().setPresetFullExtent(e); assert P.write(), P.error()
P.clear(); assert P.read(HERE + "/Helene_Figures.qgz"); bad = [l.name() for l in P.mapLayers().values() if not l.isValid()]; print("reopened: layers", len(P.mapLayers()), "invalid", bad, "layouts", [l.name() for l in P.layoutManager().printLayouts()])
for L in P.layoutManager().printLayouts():
    s = QgsLayoutExporter.ImageExportSettings(); s.dpi = 220; print(L.name(), QgsLayoutExporter(L).exportToImage(f"{HERE}/{L.name().split(' - ')[0].replace(' ', '')}_from_QGIS.png", s))
    for it in L.items():
        if isinstance(it, QgsLayoutItemMap): print("  ", it.id(), "1:%.0f" % it.scale())
