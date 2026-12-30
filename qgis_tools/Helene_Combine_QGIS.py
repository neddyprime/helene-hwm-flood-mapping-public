"""
Helene_Combine_QGIS.py -- one QGIS project holding every Helene WSE product of version 5.2.

Each product keeps its own data and its own 08_QGIS project; nothing is copied or moved. This script reads
each product project, clones its layer tree (groups, layers, styles, visibility) into one group per product,
and saves Results\\v5.2\\QGIS\\Helene_v5.2_All_Basins.qgz with relative paths, so the v5.2 folder can be
moved or shared as a whole.

Run:  <QGIS python> Helene_Combine_QGIS.py
Re-run whenever a product is added or rebuilt (edit CURRENT below).
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))) if _os.path.basename(_os.path.dirname(_os.path.abspath(__file__))) == "qgis_tools" else _os.path.dirname(_os.path.abspath(__file__)))
import helene_paths as HP          # data, results and QGIS locations (helene_settings.json)
import glob
import ctypes
import os
import sys

from qgis.core import (QgsApplication, QgsProject, QgsLayerTreeGroup, QgsLayerTreeLayer, QgsRasterLayer,
                       QgsRectangle, QgsCoordinateTransform, QgsReferencedRectangle)

RESULTS = HP.RESULTS_ROOT
RELEASE = "v5.2"
REL = os.environ.get("HELENE_RELEASE_REL", "v5.2")       # its folder inside the results folder; release_v52/run_all.py sets it for a test copy

# (folder of the product project, group label).
OUT_DIR = os.path.join(RESULTS, REL, "QGIS")
OUT = os.path.join(OUT_DIR, "Helene_v5.2_All_Basins.qgz")
CURRENT = [(REL + "/FrenchBroad/08_QGIS", "French Broad (v5.2)"),
           (REL + "/Pigeon/08_QGIS", "Pigeon (v5.2)"),
           (REL + "/Nolichucky/08_QGIS", "Nolichucky (v5.2)"),
           (REL + "/WataugaElk/08_QGIS", "Watauga + Elk (v5.2)"),
           (REL + "/LittleTennessee/08_QGIS", "Little Tennessee at Franklin (v5.2)"),
           (REL + "/TuckasegeeOconaluftee/08_QGIS", "Tuckasegee + Oconaluftee (v5.2)")]
# Built first by Helene_Creeks_QGIS.py: the creeks with no flood study, and layers that explain the maps.
EXTRA = [(REL + "/QGIS/Helene_v5.2_Creeks_No_Flood_Study.qgz", "Creeks with no flood study (v5.2)"),
         (REL + "/QGIS/Helene_v5.2_Context.qgz", "Context: decisions, cross-sections, gauges, buildings, roads (v5.2)")]


def find_qgz(folder):
    if folder.endswith(".qgz"):
        return os.path.join(RESULTS, folder)
    hits = glob.glob(os.path.join(RESULTS, folder, "*.qgz"))
    if len(hits) != 1:
        raise RuntimeError(f"expected one .qgz in {folder}, found {len(hits)}")
    return hits[0]


def copy_tree(src_group, dst_group, src_proj, dst_proj, stats):
    for node in src_group.children():
        if isinstance(node, QgsLayerTreeGroup):
            if not node.findLayers():
                continue                       # a basin with no lower-confidence maps has an empty group
            g = dst_group.addGroup(node.name())
            g.setItemVisibilityChecked(node.itemVisibilityChecked())
            g.setExpanded(node.isExpanded())
            copy_tree(node, g, src_proj, dst_proj, stats)
        elif isinstance(node, QgsLayerTreeLayer):
            lyr = node.layer()
            if lyr is None:
                stats["missing"].append(node.name())
                continue
            if not lyr.isValid():
                stats["invalid"].append(lyr.source())
            c = lyr.clone()
            c.setName(lyr.name())
            dst_proj.addMapLayer(c, False)
            n = dst_group.addLayer(c)
            n.setItemVisibilityChecked(node.itemVisibilityChecked())
            n.setExpanded(node.isExpanded())
            stats["layers"] += 1


def main():
    app = QgsApplication([], False)
    app.initQgis()
    os.makedirs(OUT_DIR, exist_ok=True)
    dst = QgsProject.instance()
    dst.clear()
    dst.writeEntryBool("Paths", "/Absolute", False)
    root = dst.layerTreeRoot()
    extent = QgsRectangle()
    crs = None

    sets = [("Current products", CURRENT + EXTRA, True)]
    for set_name, items, on in [s for s in sets if s[1]]:
        top = root.addGroup(set_name)
        top.setItemVisibilityChecked(on)
        top.setExpanded(on)
        for folder, label in items:
            path = find_qgz(folder)
            src = QgsProject()
            if not src.read(path):
                raise RuntimeError(f"cannot read {path}")
            if crs is None:
                crs = src.crs()
                dst.setCrs(crs)
            stats = {"layers": 0, "missing": [], "invalid": []}
            g = top.addGroup(label)
            g.setItemVisibilityChecked(True)
            g.setExpanded(False)
            # Each product project has one top group (its title) holding everything; unwrap it.
            kids = src.layerTreeRoot().children()
            body = kids[0] if len(kids) == 1 and isinstance(kids[0], QgsLayerTreeGroup) else src.layerTreeRoot()
            copy_tree(body, g, src, dst, stats)
            if on:
                for lyr in src.mapLayers().values():
                    if lyr.isValid() and lyr.crs().isValid():
                        e = QgsCoordinateTransform(lyr.crs(), crs, dst).transformBoundingBox(lyr.extent())
                        if lyr.type() == lyr.VectorLayer:      # vector extents = the mapped area
                            extent.combineExtentWith(e)
            print(f"{label:60s} {stats['layers']:4d} layers"
                  + (f"; {len(stats['invalid'])} invalid: {stats['invalid'][:3]}" if stats["invalid"] else "")
                  + (f"; {len(stats['missing'])} missing" if stats["missing"] else ""))
            src.clear()

    if RELEASE == "v5.2":                      # base maps, as in the v5 project; need an internet connection
        for name, code, zmax in (("Google Maps", "m", 19), ("Google Hybrid", "y", 20)):
            uri = f"type=xyz&url=https://mt1.google.com/vt/lyrs%3D{code}%26x%3D%7Bx%7D%26y%3D%7By%7D%26z%3D%7Bz%7D&zmax={zmax}&zmin=0&crs=EPSG:3857"
            bm = QgsRasterLayer(uri, name, "wms")
            dst.addMapLayer(bm, False)
            root.addLayer(bm).setItemVisibilityChecked(False)
    if not extent.isEmpty():
        dst.viewSettings().setDefaultViewExtent(QgsReferencedRectangle(extent, crs))
    dst.setTitle(f"Helene peak WSE / depth - all basins ({RELEASE})")
    if not dst.write(OUT):
        raise RuntimeError(f"cannot write {OUT}")
    print("wrote", OUT, "with", len(dst.mapLayers()), "layers", flush=True)
    sys.stdout.flush(); ctypes.windll.kernel32.TerminateProcess(ctypes.c_void_p(-1), 0)   # ends at once: GDAL crashes while it unloads after many layers          # QgsApplication.exitQgis() crashes (access violation) after cloning many layers


if __name__ == "__main__":
    sys.exit(main())
