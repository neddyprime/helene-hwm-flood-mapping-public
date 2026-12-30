"""Split a merged multi-county FIRM network (Helene_Merge_County_FIRM.py output) into basin groups and build
one wrapper-ready .qgz + .basin.json per group.

Groups are made from network connectivity (stream ends within SNAP_FT of another centerline join it), then
each connected piece is labelled by the 'Watershed' attribute of the HWMs nearest to it (within 1 mile).
Pieces with no HWMs are dropped: v5 maps nothing without HWMs.
Cross-sections and structures follow the nearest centerline.

The DEMs (project rasters + an already-fetched DEM03 gap VRT) and the drainage-area grids of the parent run
are reused, so the group runs download nothing.

Usage (<QGIS python>):
  Helene_Split_Basin_Inputs.py <split.json>
split.json:
  {"merged_gpkg": "...FIRM.gpkg", "hwm": "...HWM_StatePlane.shp", "dems": ["county.tif", "dem03_gaps.vrt"],
   "parent_work": "...\\_v5_runs\\NorthernMountains", "results_root": "...Results",
   "groups": {"WataugaElk": {"watersheds": ["Watauga River"], "basin": {...basin.json settings...}},
              "Nolichucky": {"watersheds": ["Nolichucky River"], "basin": {...}}}}
"""
import collections, json, os, shutil, sys
from qgis.core import (QgsApplication, QgsProject, QgsVectorLayer, QgsRasterLayer, QgsCoordinateReferenceSystem,
                       QgsSpatialIndex, QgsFeature, QgsGeometry, QgsPointXY, QgsVectorFileWriter,
                       QgsCoordinateTransformContext, QgsRectangle, QgsFeatureRequest)

SNAP_FT = 200.0
HWM_MAX_FT = 5280.0
app = QgsApplication([], False); app.initQgis()
cfg = json.load(open(sys.argv[1], encoding="utf-8-sig"))
G = cfg["merged_gpkg"]
st = QgsVectorLayer(G + "|layername=streams", "streams", "ogr")
xs = QgsVectorLayer(G + "|layername=xs", "xs", "ogr")
sc = QgsVectorLayer(G + "|layername=structures", "structures", "ogr")
hw = QgsVectorLayer(cfg["hwm"], "hwm", "ogr")
for l in (st, xs, sc, hw):
    assert l.isValid(), l.source()

feats = {f.id(): f for f in st.getFeatures()}
geoms = {i: QgsGeometry(f.geometry()) for i, f in feats.items()}
idx = QgsSpatialIndex()
for i, g in geoms.items():
    ft = QgsFeature(i); ft.setGeometry(g); idx.addFeature(ft)

# union-find over centerlines: an end within SNAP_FT of another centerline joins it
par = {i: i for i in geoms}
def find(i):
    while par[i] != i:
        par[i] = par[par[i]]; i = par[i]
    return i
for i, g in geoms.items():
    verts = list(g.vertices())
    if not verts:
        continue
    for v in (verts[0], verts[-1]):
        p = QgsGeometry.fromPointXY(QgsPointXY(v.x(), v.y()))
        r = p.boundingBox(); r.grow(SNAP_FT)
        for j in idx.intersects(r):
            if j != i and geoms[j].distance(p) <= SNAP_FT:
                par[find(i)] = find(j)
comp = {i: find(i) for i in geoms}

def nearest_stream(g, maxd):
    c = g.centroid().asPoint() if g.type() != 0 else g.asPoint()
    best, bd = None, maxd
    for j in idx.nearestNeighbor(QgsPointXY(c), 5, maxd):
        d = geoms[j].distance(g)
        if d < bd:
            best, bd = j, d
    return best

votes = collections.defaultdict(collections.Counter)
ext = st.extent(); ext.grow(HWM_MAX_FT)
for f in hw.getFeatures(QgsFeatureRequest().setFilterRect(ext)):
    j = nearest_stream(f.geometry(), HWM_MAX_FT)
    if j is not None:
        votes[comp[j]][f["Watershed"]] += 1

label = {}
report = []
names = collections.defaultdict(collections.Counter)
for i, f in feats.items():
    names[comp[i]][f"{f['county']}: {f['SEGNAME']}"] += 1
for c in sorted(set(comp.values()), key=lambda c: -sum(names[c].values())):
    v = votes.get(c)
    ws = v.most_common(1)[0][0] if v else None
    label[c] = ws
    report.append(f"piece {c}: {sum(names[c].values())} centerlines, HWM votes {dict(v) if v else {}} -> {ws or 'DROPPED'}; "
                  + ", ".join(n for n, _ in names[c].most_common(6)))
for r in report:
    print(r)

def write(layer, ids_ok, path, lname, keyfun):
    opts = QgsVectorFileWriter.SaveVectorOptions()
    opts.driverName = "GPKG"; opts.layerName = lname
    opts.actionOnExistingFile = (QgsVectorFileWriter.CreateOrOverwriteLayer if os.path.isfile(path)
                                 else QgsVectorFileWriter.CreateOrOverwriteFile)
    keep = [f.id() for f in layer.getFeatures() if keyfun(f) in ids_ok]
    sel = QgsVectorLayer(layer.source(), lname, "ogr")
    sel.setSubsetString("")
    req_ids = set(keep)
    tmp = sel.materialize(QgsFeatureRequest().setFilterFids(list(req_ids)))
    err = QgsVectorFileWriter.writeAsVectorFormatV3(tmp, path, QgsCoordinateTransformContext(), opts)
    assert err[0] == QgsVectorFileWriter.NoError, err
    return len(keep)

xs_owner = {f.id(): nearest_stream(f.geometry(), 3000.0) for f in xs.getFeatures()}
sc_owner = {f.id(): nearest_stream(f.geometry(), 3000.0) for f in sc.getFeatures()}
root_out = cfg["results_root"]
for name, gc in cfg["groups"].items():
    pieces = {c for c, ws in label.items() if ws in gc["watersheds"]}
    sids = {i for i in geoms if comp[i] in pieces}
    work = os.path.join(root_out, "_v5_runs", name)
    ind = os.path.join(work, "inputs"); os.makedirs(ind, exist_ok=True)
    out = os.path.join(ind, f"{name}_FIRM.gpkg")
    if os.path.isfile(out):
        os.remove(out)
    n_s = write(st, sids, out, "streams", lambda f: f.id())
    n_x = write(xs, sids, out, "xs", lambda f: xs_owner.get(f.id()))
    n_c = write(sc, sids, out, "structures", lambda f: sc_owner.get(f.id()))
    prj = QgsProject(); prj.setCrs(QgsCoordinateReferenceSystem("EPSG:6543"))
    rt = prj.layerTreeRoot()
    for grp, src, nm in (("Streams", out + "|layername=streams", f"{name} stream centerlines"),
                         ("XS", out + "|layername=xs", "FIS cross-sections"),
                         ("HWMs", cfg["hwm"], os.path.splitext(os.path.basename(cfg["hwm"]))[0]),
                         ("Structures", out + "|layername=structures", "Structures")):
        l = QgsVectorLayer(src, nm, "ogr"); assert l.isValid(), src
        prj.addMapLayer(l, False); rt.addGroup(grp).addLayer(l)
    dg = rt.addGroup("DEM")
    for d in cfg["dems"]:
        r = QgsRasterLayer(d, os.path.splitext(os.path.basename(d))[0]); assert r.isValid(), d
        prj.addMapLayer(r, False); dg.addLayer(r)
    q = os.path.join(ind, f"{name}.qgz")
    prj.write(q)
    b = dict(gc.get("basin", {})); b["name"] = name; b.setdefault("fetch_dem", False)
    json.dump(b, open(os.path.join(ind, f"{name}.basin.json"), "w"), indent=2)
    for fn in ("DrainageArea_100ft_sqmi.tif", "FlowAccumulation_100ft_cells.tif", "FlowAccumulation_100ft_cells.tfw",
               "dem100_for_drainage_area.tif"):
        s = os.path.join(cfg["parent_work"], fn)
        if os.path.isfile(s) and not os.path.isfile(os.path.join(work, fn)):
            shutil.copy2(s, os.path.join(work, fn))
    open(os.path.join(ind, "split_report.txt"), "w", encoding="utf-8").write(
        f"{name}: watersheds {gc['watersheds']}\n{n_s} centerlines, {n_x} cross-sections, {n_c} structures\n"
        f"from {G}\n\nAll connected pieces of the merged network:\n" + "\n".join(report) + "\n")
    print(f"{name}: {n_s} centerlines, {n_x} XS, {n_c} structures -> {q}")
sys.stdout.flush(); os._exit(0)
