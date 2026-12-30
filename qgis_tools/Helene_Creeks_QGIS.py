"""
Helene_Creeks_QGIS.py -- two QGIS projects of v5.2 that Helene_Combine_QGIS.py also puts into the all-basins project.

Writes, in Results\\v5.2\\QGIS (relative paths; the v5.2 folder can be moved as a whole):
    Helene_v5.2_Creeks_No_Flood_Study.qgz   creeks that have marks but no flood study: marks, channel lines,
                                            depth, WSE and SD (mosaic and one grid per creek)
    Helene_v5.2_Context.qgz                 layers that explain the maps: decisions on marks and cross-sections, FIS
                                            cross-sections, gauges, exposed buildings, marks near roads and structures
    Context_Layers.gpkg                     the layers made here from tables and from the FIS input data

Run: <QGIS python> Helene_Creeks_QGIS.py, then Helene_Combine_QGIS.py and Helene_Overview_QGIS.py
"""
import csv
import glob
import json
import ctypes
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "release_v52"))
from release_config import current                                                             # noqa: E402
from osgeo import ogr, osr                                                                    # noqa: E402
from qgis.core import (QgsApplication, QgsProject, QgsRasterLayer, QgsVectorLayer, QgsLineSymbol,  # noqa: E402
                       QgsMarkerSymbol, QgsFillSymbol, QgsSingleSymbolRenderer, QgsRuleBasedRenderer,
                       QgsCategorizedSymbolRenderer, QgsRendererCategory, QgsReferencedRectangle)
from Helene_Combine_QGIS import RESULTS, OUT_DIR, REL, RELEASE                                     # noqa: E402

ogr.UseExceptions()
assert RELEASE == "v5.2"
V = os.path.join(RESULTS, REL)
CREEKS = os.path.join(V, "Creeks_No_Flood_Study")
GP = os.path.join(OUT_DIR, "Context_Layers.gpkg")
BASINS = {"FrenchBroad": "French Broad", "Pigeon": "Pigeon", "Nolichucky": "Nolichucky",
          "WataugaElk": "Watauga + Elk", "TuckasegeeOconaluftee": "Tuckasegee + Oconaluftee",
          "LittleTennessee": "Little Tennessee at Franklin"}


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def put_table(ds, srs, name, table, where, kind=ogr.wkbPoint):
    """Write a list of dictionaries as a layer; where(row) gives the geometry (or None: the row is left out)."""
    layer = ds.CreateLayer(name, srs, kind)
    keys = list(table[0])
    is_num = {k: all(number(r[k]) is not None for r in table if r[k] not in ("", None)) and k not in ("hwm_id", "id", "Mark")
              for k in keys}
    for k in keys:
        layer.CreateField(ogr.FieldDefn(k, ogr.OFTReal if is_num[k] else ogr.OFTString))
    n = 0
    layer.StartTransaction()
    for r in table:
        geom = where(r)
        if geom is None:
            continue
        f = ogr.Feature(layer.GetLayerDefn())
        for i, k in enumerate(keys):
            if r[k] not in ("", None):
                f.SetField(i, number(r[k]) if is_num[k] else str(r[k]))
        f.SetGeometry(geom)
        layer.CreateFeature(f)
        n += 1
    layer.CommitTransaction()
    print(f"  {name}: {n} of {len(table)} rows have a position")


def build_layers():
    if os.path.exists(GP):
        ogr.GetDriverByName("GPKG").DeleteDataSource(GP)
    ds = ogr.GetDriverByName("GPKG").CreateDataSource(GP)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(6543)

    def point(x, y):
        g = ogr.Geometry(ogr.wkbPoint)
        g.AddPoint_2D(x, y)
        return g

    marks = {}
    d = ogr.Open(os.path.join(V, "FrenchBroad", "04_HWMs_and_Flags", "HWM_Residuals.gpkg"))
    for f in d.GetLayer(0):
        g = f.GetGeometryRef()
        marks[str(f.GetField("hwm_id"))] = (g.GetX(), g.GetY())
    d = None

    def at_mark(key):
        return lambda r: point(*marks[r[key]]) if r[key] in marks else None

    put_table(ds, srs, "creek_marks", rows(os.path.join(CREEKS, "Marks.csv")), lambda r: point(float(r["x_ft"]), float(r["y_ft"])))
    decisions = rows(os.path.join(V, "_Decisions", "Decisions_v5.2.csv")) + rows(os.path.join(V, "_Decisions", "Decisions_creeks_v5.2.csv"))
    put_table(ds, srs, "decisions_marks", [r for r in decisions if r["kind"] == "hwm"], at_mark("id"))
    put_table(ds, srs, "marks_roads_and_structures", rows(os.path.join(V, "Roads_and_Structures", "Marks_roads_and_structures.csv")), at_mark("hwm_id"))

    # FIS cross-sections of every basin, from the files that the runs read
    xs = ds.CreateLayer("fis_cross_sections", srs, ogr.wkbMultiLineString)
    for n, t in (("basin", ogr.OFTString), ("xs_id", ogr.OFTInteger), ("stream", ogr.OFTString), ("station_ft", ogr.OFTReal),
                 ("wse_1pct_ft", ogr.OFTReal), ("wse_1pct_m", ogr.OFTReal), ("decision", ogr.OFTString), ("reason", ogr.OFTString)):
        xs.CreateField(ogr.FieldDefn(n, t))
    left_out = {(r["layer"], int(r["id"])): r for r in decisions if r["kind"] == "xs"}
    found = 0
    for b, label in BASINS.items():
        with open(os.path.join(V, b, "05_Tables", "run_signature.json"), encoding="utf-8") as fh:
            path, _, name = current(json.load(fh)["xs"]).partition("|layername=")
        src = ogr.Open(path)
        layer = src.GetLayerByName(name)
        have = {layer.GetLayerDefn().GetFieldDefn(i).GetName().upper(): i for i in range(layer.GetLayerDefn().GetFieldCount())}
        xs.StartTransaction()
        n = 0
        for f in layer:
            g = f.GetGeometryRef()
            if g is None:
                continue
            g = ogr.ForceToMultiLineString(g.GetLinearGeometry())
            g.FlattenTo2D()
            o = ogr.Feature(xs.GetLayerDefn())
            dec = left_out.get((os.path.basename(path), f.GetFID()))
            level = f.GetField(have["WSEL1PCT"]) if "WSEL1PCT" in have else None
            vals = dict(basin=label, xs_id=f.GetFID(), stream=f.GetField(have["WTR_NM"]) if "WTR_NM" in have else None,
                        station_ft=f.GetField(have["STREAM_STN"]) if "STREAM_STN" in have else None, wse_1pct_ft=level,
                        wse_1pct_m=None if level is None else round(float(level) * 0.3048006, 3),
                        decision=dec["decision"] if dec else "used", reason=dec["reason"] if dec else None)
            found += bool(dec)
            for k, v in vals.items():
                if v is not None:
                    o.SetField(k, v)
            o.SetGeometry(g)
            xs.CreateFeature(o)
            n += 1
        xs.CommitTransaction()
        print(f"  cross-sections, {label}: {n}")
        layer = src = None
    print(f"  cross-sections left out: {found} of {len(left_out)} decisions found")
    if found != len(left_out):
        raise RuntimeError("a decision names a cross-section that is not in the input data")
    xs = ds = None


def marker(color, size="2.6", shape="circle"):
    return QgsMarkerSymbol.createSimple({"name": shape, "color": color, "size": size, "outline_color": "40,40,40", "outline_width": "0.2"})


def rules(layer, items):
    root = QgsRuleBasedRenderer.Rule(None)
    for label, expr, symbol in items:
        root.appendChild(QgsRuleBasedRenderer.Rule(symbol, filterExp=expr, label=label))
    layer.setRenderer(QgsRuleBasedRenderer(root))


def start(title, crs):
    p = QgsProject()
    p.writeEntryBool("Paths", "/Absolute", False)
    p.setTitle(title)
    p.setCrs(crs)
    return p


def add(prj, group, layer, on=True):
    if not layer.isValid():
        raise RuntimeError("not readable: " + layer.source())
    prj.addMapLayer(layer, False)
    node = group.addLayer(layer)
    node.setItemVisibilityChecked(on)
    node.setExpanded(False)
    return layer


def save(prj, name, extent):
    extent.scale(1.03)
    prj.viewSettings().setDefaultViewExtent(QgsReferencedRectangle(extent, prj.crs()))
    out = os.path.join(OUT_DIR, name)
    if not prj.write(out):
        raise RuntimeError("cannot write " + out)
    print("wrote", out, "with", len(prj.mapLayers()), "layers", flush=True)


def vector(name, title):
    return QgsVectorLayer(f"{GP}|layername={name}", title, "ogr")


def creek_project():
    marks = vector("creek_marks", "Creek marks")
    prj = start("Helene peak WSE / depth - creeks with no flood study (v5.2)", marks.crs())
    root = prj.layerTreeRoot()
    rules(marks, [("Used", '"used" = 1', marker("26,150,65")), ("Left out by review", '"used" = 0 AND "flag" LIKE \'LEFT_OUT_BY_REVIEW%\'', marker("215,25,28", "3.2", "diamond")),
                  ("Not used, other reason", 'ELSE', marker("170,170,170"))])
    add(prj, root, marks)
    extent = marks.extent()
    for b, label in BASINS.items():
        folder = os.path.join(CREEKS, b)
        if not os.path.isdir(folder):
            continue
        g = root.addGroup(label)
        g.setExpanded(False)
        lines = QgsVectorLayer(os.path.join(folder, "Streams_and_inputs.gpkg") + "|layername=nonfis_streams", label + " creek channel lines", "ogr")
        lines.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({"color": "120,60,160", "width": "0.5"})))
        add(prj, g, lines)
        for kind, unit in (("Depth", "ft"), ("WSE", "ft NAVD88"), ("SD", "ft")):
            h = g.addGroup(f"{kind} ({unit})")
            h.setExpanded(False)
            h.setItemVisibilityChecked(kind == "Depth")
            style = os.path.join(V, b, "08_QGIS", kind + ".qml")
            mosaic = QgsRasterLayer(os.path.join(folder, kind, f"{kind}_all_creeks.vrt"), f"{kind} - all creeks (mosaic)")
            mosaic.loadNamedStyle(style)
            add(prj, h, mosaic)
            each = h.addGroup(f"{kind} by creek")
            each.setExpanded(False)
            each.setItemVisibilityChecked(False)
            for path in sorted(glob.glob(os.path.join(folder, kind, kind + "_*.tif"))):
                one = QgsRasterLayer(path, os.path.basename(path)[:-4])
                one.loadNamedStyle(style)
                add(prj, each, one)
    save(prj, "Helene_v5.2_Creeks_No_Flood_Study.qgz", extent)


def context_project():
    marks = vector("decisions_marks", "Decisions on high-water marks")
    prj = start("Helene v5.2 - context layers", marks.crs())
    root = prj.layerTreeRoot()
    rules(marks, [("Left out", '"decision" = \'leave out\'', marker("215,25,28", "3.4", "diamond")),
                  ("Used on a creek with no flood study", '"decision" = \'other creek\'', marker("120,60,160", "3.4", "diamond"))])
    add(prj, root, marks)
    left = vector("fis_cross_sections", "FIS cross-sections left out")
    left.setSubsetString("\"decision\" = 'leave out'")
    left.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({"color": "215,25,28", "width": "0.9"})))
    add(prj, root, left)
    xs = vector("fis_cross_sections", "FIS cross-sections (all)")
    xs.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({"color": "110,110,110", "width": "0.25"})))
    xs.setScaleBasedVisibility(True)
    xs.setMinimumScale(150000)
    add(prj, root, xs, False)
    gauges = QgsVectorLayer(os.path.join(V, "Gauges", "Gauge_Stages.gpkg") + "|layername=gauge_stages", "Stream gauges", "ogr")
    rules(gauges, [("Compared with the maps", '"model_minus_obs_ft" IS NOT NULL', marker("33,102,172", "3.4", "triangle")),
                   ("Not compared", "ELSE", marker("200,200,200", "2.4", "triangle"))])
    add(prj, root, gauges, False)
    roads = vector("marks_roads_and_structures", "Marks: distance to roads, bridges, culverts and dams")
    rules(roads, [("Predicted poorly from the other marks", '"poor_fit" = 1', marker("253,141,60")), ("Other marks", "ELSE", marker("220,220,220", "1.8"))])
    add(prj, root, roads, False)
    houses = QgsVectorLayer(os.path.join(V, "Buildings", "Exposed_Buildings.gpkg") + "|layername=exposed_buildings", "Buildings in mapped water", "ogr")
    houses.setRenderer(QgsCategorizedSymbolRenderer("tier", [QgsRendererCategory(v, QgsFillSymbol.createSimple({"color": c, "outline_color": "60,60,60", "outline_width": "0.1"}), str(v))
                                                           for v, c in zip(sorted(houses.uniqueValues(houses.fields().indexOf("tier"))), ("178,24,43", "244,165,130", "200,200,200"))]))
    add(prj, root, houses, False)
    save(prj, "Helene_v5.2_Context.qgz", xs.extent())


if __name__ == "__main__":
    app = QgsApplication([], False)
    app.initQgis()
    os.makedirs(OUT_DIR, exist_ok=True)
    build_layers()
    creek_project()
    context_project()
    sys.stdout.flush()
    sys.stdout.flush(); ctypes.windll.kernel32.TerminateProcess(ctypes.c_void_p(-1), 0)   # ends at once: GDAL crashes while it unloads after many layers          # QgsApplication.exitQgis() crashes after many layers
