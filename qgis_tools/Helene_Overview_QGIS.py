"""
Helene_Overview_QGIS.py -- a simple QGIS project of the current Helene products, for sharing (2026-11-14).

Writes Results\\v5.2\\QGIS\\Helene_v5.2_Overview.qgz (relative paths; share the whole v5.2 folder):
    Stream centerlines                  one layer per basin, plain blue line
    Helene flood depth (ft)             one seamless mosaic per basin (main tier, kriging SD <= 2 ft)
    Helene flood depth, lower confidence    the LowConfidence tier, switched off
No high-water marks, flags, WSE, SD or per-run grids: those stay in each product's own project and in
the all-basins project. The product list is CURRENT in Helene_Combine_QGIS.py.

Run: <QGIS python> Helene_Overview_QGIS.py
"""
import glob
import ctypes
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qgis.core import (QgsApplication, QgsProject, QgsRasterLayer, QgsVectorLayer, QgsLineSymbol,  # noqa: E402
                       QgsSingleSymbolRenderer, QgsRectangle, QgsCoordinateTransform, QgsReferencedRectangle)
from Helene_Combine_QGIS import CURRENT, RESULTS, OUT_DIR, REL, RELEASE                                  # noqa: E402

OUT = os.path.join(OUT_DIR, "Helene_v5.2_Overview.qgz" if RELEASE == "v5.2" else "Helene_HeleneWSE_Overview.qgz")


def short(label):
    return label.split(" (v5")[0]


def main():
    app = QgsApplication([], False)
    app.initQgis()
    prj = QgsProject.instance()
    prj.clear()
    prj.writeEntryBool("Paths", "/Absolute", False)
    prj.setTitle("Helene peak flood depth - overview")
    root = prj.layerTreeRoot()
    g_st = root.addGroup("Stream centerlines")
    g_d = root.addGroup("Helene flood depth (ft)")
    g_lc = root.addGroup("Helene flood depth (ft), lower confidence (between HWMs)")
    g_lc.setItemVisibilityChecked(False)
    g_lc.setExpanded(False)
    extent, crs = QgsRectangle(), None
    for folder, label in CURRENT:
        prod = os.path.join(RESULTS, os.path.dirname(folder))
        name = short(label)
        dep = os.path.join(prod, "01_Depth", "Depth_all_runs.vrt")
        lc = os.path.join(prod, "09_LowConfidence", "01_Depth", "Depth_LowConfidence_all_runs.vrt")
        sty = os.path.join(prod, "08_QGIS")
        gp = sorted(glob.glob(os.path.join(prod, "10_Input_Data", "*Stream_Centerlines.gpkg")))
        if gp:
            sl = QgsVectorLayer(gp[0] + "|layername=stream_centerlines", name, "ogr")
            if sl.isValid():
                sl.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple(
                    {"color": "31,90,160", "width": "0.4", "capstyle": "round", "joinstyle": "round"})))
                prj.addMapLayer(sl, False)
                g_st.addLayer(sl)
                if crs is None:
                    crs = sl.crs()
                    prj.setCrs(crs)
                extent.combineExtentWith(QgsCoordinateTransform(sl.crs(), crs, prj).transformBoundingBox(sl.extent()))
            else:
                print("streams not readable:", gp[0])
        for path, grp, qml in ((dep, g_d, "Depth.qml"), (lc, g_lc, "Depth_LowConfidence.qml")):
            if not os.path.isfile(path):
                continue
            rl = QgsRasterLayer(path, name)
            if os.path.isfile(os.path.join(sty, qml)):
                rl.loadNamedStyle(os.path.join(sty, qml))
            prj.addMapLayer(rl, False)
            grp.addLayer(rl)
            if not rl.isValid():
                print("raster not readable:", path)
        print(f"{name:45s} streams {'yes' if gp else 'NO'}; depth {'yes' if os.path.isfile(dep) else 'NO'}; "
              f"lower confidence {'yes' if os.path.isfile(lc) else 'no'}")
    creeks = os.path.join(RESULTS, REL, "Creeks_No_Flood_Study")
    if RELEASE == "v5.2":                                 # the separate layer for creeks with no flood study
        g_c = root.insertGroup(2, "Helene flood depth (ft), creeks with no flood study")
        for path in sorted(glob.glob(os.path.join(creeks, "*", "Depth", "Depth_all_creeks.vrt"))):
            b = os.path.basename(os.path.dirname(os.path.dirname(path)))
            sl = QgsVectorLayer(os.path.join(creeks, b, "Streams_and_inputs.gpkg") + "|layername=nonfis_streams", b + " creeks", "ogr")
            sl.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({"color": "120,60,160", "width": "0.4"})))
            rl = QgsRasterLayer(path, b + " creeks, depth")
            rl.loadNamedStyle(os.path.join(RESULTS, REL, b, "08_QGIS", "Depth.qml"))
            for lyr, grp in ((sl, g_st), (rl, g_c)):
                prj.addMapLayer(lyr, False)
                grp.addLayer(lyr)
                if not lyr.isValid():
                    print("not readable:", lyr.source())
    if not extent.isEmpty():
        extent.scale(1.03)
        prj.viewSettings().setDefaultViewExtent(QgsReferencedRectangle(extent, crs))
    ok = prj.write(OUT)
    print(("wrote " if ok else "FAILED ") + OUT, "with", len(prj.mapLayers()), "layers", flush=True)
    sys.stdout.flush(); ctypes.windll.kernel32.TerminateProcess(ctypes.c_void_p(-1), 0)   # ends at once: GDAL crashes while it unloads after many layers


if __name__ == "__main__":
    main()
