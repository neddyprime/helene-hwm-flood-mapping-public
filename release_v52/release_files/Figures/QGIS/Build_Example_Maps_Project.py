"""Builds Helene_Study_Area_and_Example_Maps.qgz: a study-area layout and an atlas layout with one page per example map.

    python-qgis-ltr.bat Build_Example_Maps_Project.py

Layer styles are copied from Helene_Figures.qgz, which is only read. Run Build_QGIS_Project.py first if that file does not exist.
Rebuilding overwrites Helene_Study_Area_and_Example_Maps.qgz: save your own edits under another name.
"""
import os, runpy, sys
import numpy as np
from osgeo import gdal, ogr
from qgis.PyQt.QtCore import Qt
from qgis.PyQt.QtGui import QColor, QFont
from qgis.core import *
gdal.UseExceptions(); ogr.UseExceptions()
HERE = os.path.dirname(os.path.abspath(__file__)).replace(os.sep, "/"); FIG = os.path.dirname(HERE); D = HERE + "/data/examples/"; os.makedirs(D, exist_ok=True); OUT = HERE + "/Helene_Study_Area_and_Example_Maps.qgz"
sys.argv = ["Make_Example_Maps.py", "40"]; E = runpy.run_path(FIG + "/Example_Maps/Make_Example_Maps.py"); N, R, srs = E["N"], E["R"], E["srs"]
app = QgsApplication.instance() or QgsApplication([], True); app.initQgis()

# ---------------------------------------------------------------- data
GP = D + "example_layers.gpkg"
if os.path.exists(GP): os.remove(GP)
G = ogr.GetDriverByName("GPKG").CreateDataSource(GP); wkt = ogr.CreateGeometryFromWkt
pt = lambda x, y: wkt(f"POINT({x} {y})"); line = lambda *p: wkt("LINESTRING(" + ",".join(f"{a} {b}" for a, b in p) + ")"); poly = lambda a: wkt("POLYGON((" + ",".join(f"{x} {y}" for x, y in list(a) + [a[0]]) + "))"); box = lambda a, b, c, d: poly([(a, b), (c, b), (c, d), (a, d)])


def put(name, kind, fields, rows):
    L = G.CreateLayer(name, srs, kind); G.StartTransaction()
    for f, t in fields: L.CreateField(ogr.FieldDefn(f, {str: ogr.OFTString, float: ogr.OFTReal, int: ogr.OFTInteger}[t]))
    for g, *v in rows:
        o = ogr.Feature(L.GetLayerDefn()); o.SetGeometry(ogr.ForceToMultiPolygon(g.Clone()) if kind == ogr.wkbMultiPolygon else g)
        for (f, t), x in zip(fields, v): o[f] = t(x)
        L.CreateFeature(o)
    G.CommitTransaction()


maps, fps, low, lab, arr, bld, Ter, Dep = [], [], [], [], [], [], [], []; sg = E["sg"]
for m in E["MAPS"]:
    no, title, kind, basin, stream, c, dem, firms, prod, bk, vint = m; f, row, info = E["example"](*m); E["plt"].close(f); bb = info["bb"]; pad = (bb[0] - 300, bb[1] - 300, bb[2] + 300, bb[3] + 300); sl = info["slope"]
    maps.append((box(*bb), no, title, kind, row[2], f"{sl:.0f} ft/mi" if sl >= 9.5 else f"{sl:.1f} ft/mi", f"{row[8]:.0f} ft", str(row[9]), sg(row[11]) + " ft", f"{sg(row[12])} to {sg(row[13])} ft", sg(E["med"][basin]) + " ft", vint))
    fps.append((E["floodplain"](firms, pad).Intersection(box(*pad)), no)); lab += [(pt(x, y), s, float(-ro), no) for x, y, s, ro in info["labels"]]; arr.append((line(*info["arrow"]), no)); bld += [(poly(q), no) for q in E["BLD"][bk] if len(q) > 2 and pad[0] < q[0][0] < pad[2] and pad[1] < q[0][1] < pad[3]]
    src = sorted(N["glob"].glob(dem)) if isinstance(dem, str) else dem; o = dict(outputBounds=pad, xRes=3, yRes=3, resampleAlg="average", dstNodata=-9999)
    gdal.Warp(D + f"terrain_{no:02d}.tif", src, creationOptions=["COMPRESS=DEFLATE", "PREDICTOR=3"], **o); pr = R + "Results/" + prod; k = gdal.Warp("", pr + "/01_Depth/Depth_all_runs.vrt", format="MEM", **o); A = k.ReadAsArray(); p2 = pr + "/09_LowConfidence/01_Depth/Depth_LowConfidence_all_runs.vrt"; B = gdal.Warp("", p2, format="MEM", **o).ReadAsArray() if os.path.exists(p2) else A * 0 - 9999
    q = gdal.GetDriverByName("GTiff").CreateCopy(D + f"depth_{no:02d}.tif", k, options=["COMPRESS=DEFLATE", "PREDICTOR=3"]); q.GetRasterBand(1).WriteArray(np.where(A > 0, A, np.where(B > 0, B, -9999))); q = None
    mk = gdal.GetDriverByName("MEM").Create("", k.RasterXSize, k.RasterYSize, 1, gdal.GDT_Byte); mk.SetGeoTransform(k.GetGeoTransform()); mk.SetProjection(srs.ExportToWkt()); mk.GetRasterBand(1).WriteArray(((B > 0) & ~(A > 0)).astype("uint8")); v = ogr.GetDriverByName("MEM").CreateDataSource("v"); vl = v.CreateLayer("v", srs, ogr.wkbPolygon); gdal.Polygonize(mk.GetRasterBand(1), mk.GetRasterBand(1), vl, -1); low += [(g.GetGeometryRef().Clone(), no) for g in vl if g.GetGeometryRef().Area() > 1500]
put("example_maps", ogr.wkbPolygon, [("map", int), ("title", str), ("setting", str), ("basin", str), ("slope", str), ("depth", str), ("marks", str), ("med", str), ("range", str), ("basin_med", str), ("terrain", str)], maps)
put("fis_1pct_floodplain", ogr.wkbMultiPolygon, [("map", int)], fps); put("sd_above_2ft", ogr.wkbPolygon, [("map", int)], low); put("river_labels", ogr.wkbPoint, [("label", str), ("rotation", float), ("map", int)], lab); put("flow_arrows", ogr.wkbLineString, [("map", int)], arr); put("buildings", ogr.wkbPolygon, [("map", int)], bld); put("basin_names", ogr.wkbPoint, [("label", str), ("size", float)], [(pt(x, y), s, fs) for x, y, s, fs in E["BNAME"].values()]); G = None
for n in ("terrain", "depth"): gdal.BuildVRT(D + n + ".vrt", [D + f"{n}_{m[0]:02d}.tif" for m in E["MAPS"]]).FlushCache()

# ---------------------------------------------------------------- layers: styles from Helene_Figures.qgz
P = QgsProject.instance(); assert P.read(HERE + "/Helene_Figures.qgz"); P.setFileName(OUT); P.setTitle("Helene study area and example reach maps"); P.setFilePathStorage(Qgis.FilePathType.Relative)
root = P.layerTreeRoot(); name = lambda s: next(l for l in P.mapLayers().values() if l.name() == s); A, B, C, T = [root.findGroup(s) for s in ("Figure 1a: study area", "Figure 1b-e: reach panels", "Figure 1a: locator", "Figure 2: basin data")]
A.setName("Study area"); C.setName("Regional locator"); X = root.insertGroup(1, "Example maps"); I = root.insertGroup(2, "Location inset"); LY = {}


def add(src, title, group, style, provider="ogr"):
    l = QgsVectorLayer(src, title, "ogr") if provider == "ogr" else QgsRasterLayer(src, title); assert l.isValid(), src; l.setRenderer(style.renderer().clone())
    if provider == "ogr" and style.labelsEnabled(): l.setLabeling(style.labeling().clone()); l.setLabelsEnabled(True)
    if provider != "ogr":
        if style.renderer().type() == "singlebandpseudocolor":     # the copy loses its limits on a virtual raster: set them again
            fn = style.renderer().shader().rasterShaderFunction(); lo_, hi_ = fn.colorRampItemList()[0].value, fn.colorRampItemList()[-1].value; c = QgsColorRampShader(lo_, hi_, fn.sourceColorRamp().clone(), QgsColorRampShader.Interpolated); c.setColorRampItemList(fn.colorRampItemList()); g_ = QgsColorRampLegendNodeSettings(); g_.setOrientation(Qt.Orientation.Horizontal); g_.setUseContinuousLegend(True); c.setLegendSettings(g_)
            h_ = QgsRasterShader(lo_, hi_); h_.setRasterShaderFunction(c); z_ = QgsSingleBandPseudoColorRenderer(l.dataProvider(), 1, h_); z_.setClassificationMin(lo_); z_.setClassificationMax(hi_); l.setRenderer(z_)
        l.setOpacity(style.opacity()); l.setBlendMode(style.blendMode())
        for w in (l.resampleFilter().setZoomedInResampler, l.resampleFilter().setZoomedOutResampler): w(QgsBilinearRasterResampler())
    P.addMapLayer(l, False); group.addLayer(l); LY[title] = l; return l


gp = lambda n: f"{GP}|layername={n}"; hw = "HWM elevation minus FIS 1% (ft)"
add(gp("river_labels"), "River names", X, name("River names")); add(gp("flow_arrows"), "Flow direction", X, name("Flow direction")); add(name(hw).source(), hw + " ", X, name(hw)); add(gp("fis_1pct_floodplain"), "FIS 1% floodplain ", X, name("FIS 1% floodplain")); add(gp("sd_above_2ft"), "Kriging SD above 2 ft ", X, name("Kriging SD above 2 ft"))
add(D + "depth.vrt", "Helene peak depth (ft)", X, name("Helene peak depth (ft), panel b"), "gdal"); add(gp("buildings"), "Building ", X, name("Building")); add(D + "terrain.vrt", "Hillshade ", X, name("Hillshade, panel b"), "gdal")
mm = 25.4; MM = mm / 72
s = LY["River names"].labeling().settings(); w = s.format(); w.setSize(8); s.setFormat(w); LY["River names"].setLabeling(QgsVectorLayerSimpleLabeling(s))
# study-area style: names inside the basins, one terrain tone, thin boundaries
ink = N["INK"]; hexc = lambda c: "#%02x%02x%02x" % tuple(int(round(v * 255)) for v in c)
o_ = name("Basin names"); bn = add(gp("basin_names"), "Basin names ", A, o_); s = bn.labeling().settings(); s.dataDefinedProperties().setProperty(QgsPalLayerSettings.Property.Size, QgsProperty.fromField("size")); bn.setLabeling(QgsVectorLayerSimpleLabeling(s)); bn.setRenderer(QgsNullSymbolRenderer()); P.removeMapLayer(o_.id()); n_ = root.findLayer(bn.id()); A.insertChildNode(0, n_.clone()); A.removeChildNode(n_)
w = name("Basin boundary").renderer().symbol().clone(); w.symbolLayer(0).setWidth(.75 * MM); name("Basin boundary").setRenderer(QgsSingleSymbolRenderer(w))
for n_, c, oc in (("Basins by color", hexc(E["TONE"]), ink), ("States", "#fbfbf9", "#8c8c8c")): name(n_).setRenderer(QgsSingleSymbolRenderer(QgsFillSymbol.createSimple({"color": c, "outline_color": oc, "outline_width": str(.4 * MM)})))
name("Basins by color").setName("Study basins")
r_ = name("High-water mark (2,193)"); w = r_.renderer().symbol().clone(); w.setSize(2.9 * MM); r_.setRenderer(QgsSingleSymbolRenderer(w))
loc = add(gp("example_maps"), "Example map locations", I, name("Panel locations")); rb = QgsRuleBasedRenderer.Rule(None); s = QgsFillSymbol.createSimple({}); cf = QgsCentroidFillSymbolLayer(); cf.setSubSymbol(QgsMarkerSymbol.createSimple({"name": "square", "color": N["HWM_C"], "outline_color": "white", "outline_width": str(.9 * MM), "size": str(5.6 * MM)})); s.changeSymbolLayer(0, cf)
rb.appendChild(QgsRuleBasedRenderer.Rule(s, filterExp="$id = @atlas_featureid", label="This map")); loc.setRenderer(QgsRuleBasedRenderer(rb))
bs = name("Basin boundary"); ol = add(bs.source(), "Basin outline (inset)", I, bs); w = ol.renderer().symbol().clone(); w.symbolLayer(0).setWidth(.45 * MM); ol.setRenderer(QgsSingleSymbolRenderer(w)); st = name("FIS stream (\u226522 mi\u00b2)"); add(st.source(), "FIS stream (inset)", I, st); st2 = LY["FIS stream (inset)"].renderer().symbol().clone(); st2.symbolLayer(0).setDataDefinedProperty(QgsSymbolLayer.PropertyStrokeWidth, QgsProperty()); st2.setWidth(.5 * MM); LY["FIS stream (inset)"].setRenderer(QgsSingleSymbolRenderer(st2))
hb = add(bs.source(), "Basin of this map", I, bs); rb = QgsRuleBasedRenderer.Rule(None)
for n in E["COLOR"]: q = QColor(E["SHADE"]); q.setAlphaF(.62); fs = QgsFillSymbol.createSimple({"outline_style": "no"}); fs.setColor(q); rb.appendChild(QgsRuleBasedRenderer.Rule(fs, filterExp=f"\"basin\" = '{n}' AND \"basin\" = attribute(@atlas_feature, 'basin')", label=n))
hb.setRenderer(QgsRuleBasedRenderer(rb))
for n in ("Hillshade", "Elevation (ft NAVD88)"): add(name(n).source(), n + " (inset)", I, name(n), "gdal")
P.removeMapLayers([l.layerId() for g in (B, T) for l in g.findLayers()]); [root.removeChildNode(g) for g in (B, T)]
P.removeMapLayers([name(n).id() for n in ("Panel letters", "Panel locations", "Panel leaders")])
th = P.mapThemeCollection(); [th.removeMapTheme(n) for n in list(th.mapThemes())]; model = QgsLayerTreeModel(root)
for n, g in (("Study area", A), ("Example map", X), ("Location inset", I), ("Regional locator", C)):
    for q in (A, X, I, C): q.setItemVisibilityCheckedRecursive(q is g)
    th.insert(n, QgsMapThemeCollection.createThemeFromCurrentState(root, model))
for q in (A, X, I, C): q.setItemVisibilityCheckedRecursive(q in (A,)); q.setExpanded(q is X)

# ---------------------------------------------------------------- study-area layout: Figure 1(a) alone, enlarged
LM = P.layoutManager(); old = {l.name()[:8]: l for l in LM.printLayouts()}; L = LM.duplicateLayout(old["Figure 1"], "Study area"); LM.removeLayout(old["Figure 1"]); LM.removeLayout(old["Figure 2"])
W, H, M, TOP = 8.4, 7.67, .30, .32; mw, mh = 8.0, 7.05
it = {i.id(): i for i in L.items() if isinstance(i, QgsLayoutItem) and i.id()}; keep = ("Map a: overview", "Map a: regional locator", "Legend box", "Legend a", "Legend a: elevation", "Scale bar (mi)", "Scale bar (km)", "North arrow"); [L.removeLayoutItem(i) for n, i in it.items() if n not in keep]
for i in [i for i in L.items() if isinstance(i, QgsLayoutFrame)]: L.removeLayoutItem(i)
L.pageCollection().page(0).setPageSize(QgsLayoutSize(W * mm, H * mm)); L.removeMultiFrame(L.multiFrames()[0]) if L.multiFrames() else None


def fmt(size, color=N["INK"], bold=False): t = QgsTextFormat(); f = QFont("Arial"); f.setBold(bold); t.setFont(f); t.setSize(size); t.setSizeUnit(QgsUnitTypes.RenderPoints); t.setColor(QColor(color)); return t
def at(i, x, y, w=None, h=None): i.attemptMove(QgsLayoutPoint(x * mm, y * mm)); i.attemptResize(QgsLayoutSize(w * mm, h * mm)) if w else None; return i          # inches from the upper left


def text(L, s, x, y, w, size, bold=False, color=N["INK"], right=False, h=.17):
    t = QgsLayoutItemLabel(L); t.setText(s); t.setTextFormat(fmt(size, color, bold)); t.setMarginX(0); t.setMarginY(0); t.setVAlign(Qt.AlignmentFlag.AlignVCenter); t.setHAlign(Qt.AlignmentFlag.AlignRight if right else Qt.AlignmentFlag.AlignLeft); L.addLayoutItem(t); t.setId(s[:40]); return at(t, x, y - h / 2, w, h)


def refont(g, size):
    for k in (QgsLegendStyle.Title, QgsLegendStyle.Group, QgsLegendStyle.Subgroup, QgsLegendStyle.SymbolLabel): q = g.style(k); q.setTextFormat(fmt(size)); g.setStyle(k, q)


a = it["Map a: overview"]; e = N["dom"].GetEnvelope(); wf = (e[1] - e[0]) * 1.05; hf = wf * mh / mw; cx, cy = (e[0] + e[1]) / 2, (e[2] + e[3]) / 2 - hf * .035; at(a, M, TOP, mw, mh); a.setExtent(QgsRectangle(cx - wf / 2, cy - hf / 2, cx + wf / 2, cy + hf / 2)); a.setFollowVisibilityPresetName("Study area"); a.grids().grid(0).setAnnotationTextFormat(fmt(7, N["SUB"]))
lo = it["Map a: regional locator"]; x_ = lo.extent(); at(lo, M + .08, TOP + .07, .36 * mw, .29 * mh); lo.setExtent(x_); lo.setFollowVisibilityPresetName("Regional locator")
lx, ly = M + mw * .735, TOP + mh * .615; at(it["Legend box"], lx, ly, .257 * mw, .375 * mh); g = it["Legend a"]; refont(g, 7.6); at(g, lx + .03, ly + .03); g = it["Legend a: elevation"]; refont(g, 7.6); at(g, lx + .03, ly + 1.45); [i.setTextFormat(fmt(7)) for i in (it["Scale bar (mi)"], it["Scale bar (km)"])]; at(it["Scale bar (mi)"], lx + .06, ly + 2.02); at(it["Scale bar (km)"], lx + .06, ly + 2.31); at(it["North arrow"], lx + 1.75, ly + 2.05, .24, .46)
text(L, "Study area: six basins, 12 counties, 2,193 high-water marks", M, .16, 7, 10.5, True)

# ---------------------------------------------------------------- atlas layout: one page per example map
Q = QgsPrintLayout(P); Q.initializeDefaults(); Q.setName("Example maps (atlas)"); LM.addLayout(Q); W2, H2, MW, MH = E["W"], E["HT"], E["MW"], E["MH"]; Q.pageCollection().page(0).setPageSize(QgsLayoutSize(W2 * mm, H2 * mm)); Q.renderContext().setDpi(600)
t_ = Q.atlas(); t_.setCoverageLayer(loc); t_.setEnabled(True); t_.setSortFeatures(True); t_.setSortExpression('"map"'); t_.setPageNameExpression('"title"'); t_.setFilenameExpression("'Example_' || lpad(\"map\", 2, '0')")
y0 = H2 - .06 - MH; bb = maps[0][0].GetEnvelope()


def mapitem(theme, x, y, w, h, ext, id_): m = QgsLayoutItemMap(Q); Q.addLayoutItem(m); at(m, x, y, w, h); m.setExtent(QgsRectangle(*ext)); m.setFollowVisibilityPreset(True); m.setFollowVisibilityPresetName(theme); m.setFrameEnabled(True); m.setFrameStrokeWidth(QgsLayoutMeasurement(.7 * MM)); m.setId(id_); return m


m = mapitem("Example map", .06, y0, MW, MH, (bb[0], bb[2], bb[1], bb[3]), "Example map"); m.setAtlasDriven(True); m.setAtlasScalingMode(QgsLayoutItemMap.Fixed)
text(Q, '[% "title" %]', .06, .17, 4.2, 11, True, h=.2); text(Q, '[% "setting" %]', 3.4, .17, MW + .06 - 3.4, 8.5, color=N["SUB"], right=True, h=.2)
sx, sw = .06 + MW + .14, W2 - MW - .26; pad = (e[1] - e[0]) * .03; sh = sw * (e[3] - e[2] + 2 * pad) / (e[1] - e[0] + 2 * pad); o = mapitem("Location inset", sx, y0, sw, sh, (e[0] - pad, e[2] - pad, e[1] + pad, e[3] + pad), "Location inset"); o.setBackgroundColor(QColor("#f6f6f6"))
text(Q, "Location", sx + .06, y0 + .12, 1, 7.5, True); text(Q, '[% "basin" %] basin', sx + .06, y0 + .26, 1.5, 7.5); y = y0 + sh + .20
for a_, f_ in (("Reach slope (FIS 1%)", "slope"), ("Median mapped depth", "depth"), ("High-water marks", "marks"), ("Median HWM minus FIS 1%", "med"), ("   range", "range"), ("   whole basin, median", "basin_med"), ("Terrain under depth", "terrain")): text(Q, a_, sx, y, 1.5, 7.5, color=N["SUB"]); text(Q, f'[% "{f_}" %]', sx + .9, y, sw - .9, 7.5, right=True); y += .158


def legend(items, y, id_, sw_=5, cols=1, top=.9):
    g = QgsLayoutItemLegend(Q); Q.addLayoutItem(g); g.setId(id_); g.setAutoUpdateModel(False); g.setLinkedMap(m); r = g.model().rootGroup(); r.removeAllChildren()
    for n, hide in items:
        k = r.addLayer(LY[n]); QgsLegendRenderer.setNodeLegendStyle(k, QgsLegendStyle.Hidden) if hide else None
        if isinstance(LY[n], QgsRasterLayer): QgsMapLayerLegendUtils.setLegendNodeOrder(k, [1]); g.model().refreshLayerLegend(k)
    refont(g, 7.5); q = g.style(QgsLegendStyle.Symbol); q.setMargin(QgsLegendStyle.Top, top); g.setStyle(QgsLegendStyle.Symbol, q); g.setColumnCount(cols); g.setSplitLayer(cols > 1); g.setColumnSpace(1); g.setSymbolWidth(sw_); g.setSymbolHeight(2.4); g.setBoxSpace(.3); g.setBackgroundEnabled(False); at(g, sx, y); g.refresh(); g.adjustBoxSize()


text(Q, hw, sx, y + .06, sw, 7.5); legend([(hw + " ", True)], y + .06, "Legend: HWM classes", 1.8, 4, .3); legend([("Helene peak depth (ft)", False)], y + .40, "Legend: depth", 50, top=.4); legend([("FIS 1% floodplain ", True), ("Building ", True), ("Kriging SD above 2 ft ", True)], y + .84, "Legend: symbols", 6)
b = QgsLayoutItemScaleBar(Q); Q.addLayoutItem(b); b.setLinkedMap(m); b.setStyle("Single Box"); b.setUnits(QgsUnitTypes.DistanceFeet); b.setUnitsPerSegment(500); b.setNumberOfSegments(2); b.setNumberOfSegmentsLeft(0); b.setUnitLabel("ft"); b.setHeight(.9); b.setTextFormat(fmt(7)); b.setLabelBarSpace(.6); b.setBoxContentSpace(.8); b.setBackgroundEnabled(True); b.setBackgroundColor(QColor(255, 255, 255, 225)); b.setId("Scale bar"); b.update(); at(b, .06 + MW - 1.40, H2 - .36)
na = QgsLayoutItemPicture(Q); na.setPicturePath(it["North arrow"].picturePath()); na.setLinkedMap(m); Q.addLayoutItem(na); at(na, .06 + MW - .30, y0 + .08, .22, .42); na.setId("North arrow")

# ---------------------------------------------------------------- save, reopen, export
assert P.write(), P.error(); P.clear(); assert P.read(OUT); print("reopened: layers", len(P.mapLayers()), "invalid", [l.name() for l in P.mapLayers().values() if not l.isValid()], [l.name() for l in P.layoutManager().printLayouts()])
s = QgsLayoutExporter.ImageExportSettings(); s.dpi = 130; os.makedirs(HERE + "/exports", exist_ok=True); L, Q = P.layoutManager().layoutByName("Study area"), P.layoutManager().layoutByName("Example maps (atlas)")
print("study area", QgsLayoutExporter(L).exportToImage(HERE + "/exports/Study_Area.png", s)); t_ = Q.atlas(); t_.beginRender(); n = 0
while t_.next(): n += 1; print(t_.currentFilename(), QgsLayoutExporter(Q).exportToImage(f"{HERE}/exports/{t_.currentFilename()}.png", s), "1:%.0f" % Q.itemById("Example map").scale())
t_.endRender(); print("atlas pages", n)
