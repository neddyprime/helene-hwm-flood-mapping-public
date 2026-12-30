r"""
Helene_Get_Data.py -- fetch the inputs the pipeline needs into the data folder (see helene_paths.py).

    <QGIS python> Helene_Get_Data.py hwm [--zip PATH_OR_URL] [--state NC|TN|VA|ALL] [--force]
    <QGIS python> Helene_Get_Data.py status

hwm     The USACE Nashville District "Final Hurricane Helene HWM Products" package
        (https://www.usace.army.mil/Helene/). The package holds the high-water marks for NC, TN and VA as
        shapefiles in NC State Plane ft (NAD83(2011), EPSG:6543). This step writes the chosen state's marks to
        <data_root>/Raw/HWM/HWM_StatePlane.shp, the file every script reads. It renames 'Collection' to
        'Date_Colle', the name the code expects.
        --zip    the package: a local .zip, or a direct download URL. Default: hwm_zip_url in
                 helene_settings.json, else <data_root>/Raw/HWM/FINAL_HURRICANE_HELENE_HWM_PRODUCTS.zip if it is
                 there, else the USACE download (HWM_ZIP_URL below), which is saved to that location.
        --force  replace an existing HWM_StatePlane.shp (the old one is kept as HWM_StatePlane_previous.*).

status  Lists each input the pipeline needs, whether it is present, and how to get the missing ones.

Other inputs:
  DEMs         Helene_WSE_Run_Basin.py --fetch-dem downloads NC OneMap DEM03 for a basin.
  FIRM data    Download each county's geodatabase from NC FRIS (https://fris.nc.gov/fris/Download.aspx?ST=NC).
               Unzip it to <data_root>/Raw/FIS_FIRM/Effective/NCFlood_Effective_<County>_GDB.gdb.
  Gauges       release_v52/gauges.py downloads them itself.

Needs only GDAL (osgeo) and the standard library, so it runs in QGIS's Python on Windows, macOS and Linux.
"""
import argparse
import glob
import os
import shutil
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import helene_paths as HP

from osgeo import gdal, ogr, osr

gdal.UseExceptions()
ogr.UseExceptions()

HWM_DIR = HP.data("Raw", "HWM")
HWM_OUT = os.path.join(HWM_DIR, "HWM_StatePlane.shp")
HWM_ZIP_DEFAULT = os.path.join(HWM_DIR, "FINAL_HURRICANE_HELENE_HWM_PRODUCTS.zip")
# The package's direct link on the USACE Helene page (published 2025-08-08, about 35 MB).
HWM_ZIP_URL = ("https://media.defense.gov/2025/Aug/08/2003775269/-1/-1/1/FINAL_HURRICANE_HELENE_HWM_PRODUCTS.ZIP/"
               "FINAL_HURRICANE_HELENE_HWM_PRODUCTS.ZIP")
HWM_IN_ZIP = "04_GIS_SHAPEFILES/Hurricane_Helene_HWM_Database_{}_Features.shp"
EPSG_NC_FT = 6543           # NAD83(2011) / North Carolina (ftUS), the CRS of every Helene input
RENAME = {"Collection": "Date_Colle"}


def download(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    print(f"Downloading {url}\n         -> {dest}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (helene-hwm-flood-mapping)"})
    tmp = dest + ".part"
    with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, 1 << 20)
    os.replace(tmp, dest)


def find_in_zip(zip_path, state):
    """The /vsizip/ path of the state's HWM shapefile, wherever the package's top folder is."""
    want = HWM_IN_ZIP.format(state).lower()
    for name in gdal.ReadDirRecursive("/vsizip/" + zip_path) or []:
        if name.replace("\\", "/").lower().endswith(want):
            return "/vsizip/" + zip_path + "/" + name
    raise SystemExit(f"{HWM_IN_ZIP.format(state)} not found in {zip_path}")


def get_hwm(a):
    src = a.zip or HP._settings.get("hwm_zip_url")
    if not src:     # a package already in Raw/HWM, else the USACE download
        src = HWM_ZIP_DEFAULT if os.path.exists(HWM_ZIP_DEFAULT) else HWM_ZIP_URL
    if src.lower().startswith(("http://", "https://")):
        zip_path = HWM_ZIP_DEFAULT
        if a.force or not os.path.exists(zip_path):
            try:
                download(src, zip_path)
            except Exception as e:      # the defense.gov host may refuse scripted downloads (HTTP 403)
                raise SystemExit(
                    f"\nThe download failed ({e}).\nThe USACE server may only allow downloads from a web browser. "
                    f"Open this link in a browser:\n  {src}\nsave the zip as\n  {zip_path}\nand run this "
                    "command again; it will use the saved zip.")
    else:
        zip_path = os.path.abspath(src)
    if not os.path.exists(zip_path):
        raise SystemExit(
            f"No HWM package at {zip_path}.\nDownload 'Final Hurricane Helene HWM Products' from "
            "https://www.usace.army.mil/Helene/ and pass it with --zip, or put its direct link in "
            "helene_settings.json as \"hwm_zip_url\".")
    out = os.path.abspath(a.out) if a.out else HWM_OUT
    if os.path.exists(out):
        if not a.force:
            print(f"{out} already exists; use --force to replace it.")
            return
        for f in glob.glob(os.path.splitext(out)[0] + ".*"):
            stem, ext = os.path.splitext(f)
            os.replace(f, stem + "_previous" + ext)
    os.makedirs(os.path.dirname(out), exist_ok=True)

    state = a.state.upper()
    shp = find_in_zip(zip_path.replace("\\", "/"), "All" if state == "ALL" else state)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(EPSG_NC_FT)
    gdal.VectorTranslate(out, shp, format="ESRI Shapefile", dstSRS=srs, layerName=os.path.splitext(os.path.basename(out))[0],
                         layerCreationOptions=["ENCODING=UTF-8"])
    ds = ogr.Open(out, 1)
    lyr = ds.GetLayer()
    defn = lyr.GetLayerDefn()
    for old, new in RENAME.items():
        i = defn.GetFieldIndex(old)
        if i >= 0 and defn.GetFieldIndex(new) < 0:
            fd = ogr.FieldDefn(new, defn.GetFieldDefn(i).GetType())
            lyr.AlterFieldDefn(i, fd, ogr.ALTER_NAME_FLAG)
    n = lyr.GetFeatureCount()
    ds = None
    print(f"Wrote {n} high-water marks ({state}) to {out}")


# ---- FEMA National Flood Hazard Layer (any state) ------------------------------------------------------------
NFHL = "https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer"
# NFHL layer id -> layer name in the output GeoPackage (the names Helene_Split_Basin_Inputs.py and the
# QGIS-project workflow use for the county FIRM merge, so either source feeds the same next steps)
NFHL_LAYERS = {14: "xs", 17: "streams", 24: "structures"}


def _arcgis(url, params, tries=4):
    import json, time, urllib.parse
    q = urllib.parse.urlencode(params)
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(f"{url}?{q}", headers={"User-Agent": "gis-client"})
            d = json.load(urllib.request.urlopen(req, timeout=300))
            if "error" in d:
                raise RuntimeError(d["error"])
            return d
        except Exception as e:
            last = e
            time.sleep(5 * (k + 1))
    raise SystemExit(f"FEMA NFHL request failed: {last}")


def nfhl_layer(lid, bbox, where, dst_gpkg, out_name, chunk=200):
    """Every feature of NFHL layer lid in bbox (EPSG:6543 ft) matching where -> layer out_name of dst_gpkg."""
    import json, tempfile
    base = f"{NFHL}/{lid}/query"
    geo = {"geometry": ",".join(str(v) for v in bbox), "geometryType": "esriGeometryEnvelope", "inSR": EPSG_NC_FT,
           "spatialRel": "esriSpatialRelIntersects", "where": where or "1=1"}
    ids = sorted(_arcgis(base, dict(geo, returnIdsOnly="true", f="json")).get("objectIds") or [])
    if not ids:
        return 0
    srs = osr.SpatialReference(); srs.ImportFromEPSG(EPSG_NC_FT)
    tmp = tempfile.mkdtemp(prefix="nfhl_")
    first = not (os.path.exists(dst_gpkg) and out_name in [dst_l.GetName() for dst_l in ogr.Open(dst_gpkg)])
    for i in range(0, len(ids), chunk):
        page = _arcgis(base, {"objectIds": ",".join(map(str, ids[i:i + chunk])), "outFields": "*",
                              "returnGeometry": "true", "outSR": EPSG_NC_FT, "f": "json"})
        p = os.path.join(tmp, f"p{i}.json")
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(page, fh)
        mode = "append" if not first else ("update" if os.path.exists(dst_gpkg) else None)
        gdal.VectorTranslate(dst_gpkg, p, format="GPKG", layerName=out_name, dstSRS=srs, srcSRS=srs,
                             accessMode=mode, geometryType="PROMOTE_TO_MULTI",
                             layerCreationOptions=["SPATIAL_INDEX=YES"] if first else None)
        first = False
    shutil.rmtree(tmp, ignore_errors=True)
    return len(ids)


def _nc_names(dst_gpkg):
    """Add the NC FIRM field names (WSEL1PCT, BED_ELEV) beside FEMA's (WSEL_REG, STRMBED_EL), so the scripts that
    read the NC names (stationing, HWM database) work on NFHL data too; drop cross-sections with no 1% WSE."""
    ds = ogr.Open(dst_gpkg, 1)
    ds.ExecuteSQL("DELETE FROM xs WHERE WSEL_REG IS NULL OR WSEL_REG <= 0")
    lyr = ds.GetLayerByName("xs")
    for new, old in (("WSEL1PCT", "WSEL_REG"), ("BED_ELEV", "STRMBED_EL")):
        if lyr.GetLayerDefn().GetFieldIndex(new) < 0:
            lyr.CreateField(ogr.FieldDefn(new, ogr.OFTReal))
        ds.ExecuteSQL(f"UPDATE xs SET {new} = CASE WHEN {old} > 0 THEN {old} ELSE NULL END")
    r = ds.ExecuteSQL("SELECT V_DATUM, COUNT(*) FROM xs GROUP BY V_DATUM")
    datums = {f.GetField(0): f.GetField(1) for f in r}
    ds.ReleaseResultSet(r)
    ds = None
    return datums


def _fix_baseline_names(dst_gpkg, min_xs=3, share=0.8):
    """NFHL profile baselines are sometimes labelled with another stream's name (Unicoi Co., TN: Martin Creek's
    baseline is 'Odom Branch'). v5 ties HWMs and cross-sections to a path by name, so a baseline whose name no
    cross-section carries takes the name of the cross-sections it crosses, when at least min_xs cross it and
    share of them agree. The FEMA name is kept in WTR_NM_NFHL. Returns [(old, new, n_crossing)]."""
    import collections
    ds = ogr.Open(dst_gpkg, 1)
    xs = [(f["WTR_NM"], f.GetGeometryRef().Clone()) for f in ds.GetLayerByName("xs")]
    xs_names = {n for n, _ in xs if n}
    st = ds.GetLayerByName("streams")
    if st.GetLayerDefn().GetFieldIndex("WTR_NM_NFHL") < 0:
        st.CreateField(ogr.FieldDefn("WTR_NM_NFHL", ogr.OFTString))
    changes = []
    feats = list(st)
    for f in feats:
        nm = f["WTR_NM"]
        if nm in xs_names:
            continue
        g = f.GetGeometryRef()
        c = collections.Counter(n for n, x in xs if n and x.Intersects(g))
        if not c:
            continue
        best, k = c.most_common(1)[0]
        if k >= min_xs and k >= share * sum(c.values()):
            f.SetField("WTR_NM_NFHL", nm)
            f.SetField("WTR_NM", best)
            st.SetFeature(f)
            changes.append((nm, best, k))
    ds = None
    return changes


def get_nfhl(a):
    bbox = [float(v) for v in a.bbox.split(",")]
    if a.bbox_srs != EPSG_NC_FT:
        s = osr.SpatialReference(); s.ImportFromEPSG(a.bbox_srs); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        d = osr.SpatialReference(); d.ImportFromEPSG(EPSG_NC_FT); d.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        t = osr.CoordinateTransformation(s, d)
        bbox = list(t.TransformBounds(*bbox, 21))
    where = None
    if a.dfirm:
        where = "DFIRM_ID IN (" + ",".join(f"'{x.strip()}'" for x in a.dfirm.split(",")) + ")"
    out = os.path.abspath(a.out)
    if os.path.exists(out):
        if not a.force:
            raise SystemExit(f"{out} exists; use --force to replace it.")
        os.remove(out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    print(f"FEMA NFHL over {[round(v) for v in bbox]} (EPSG:{EPSG_NC_FT})" + (f", {where}" if where else ""))
    for lid, nm in NFHL_LAYERS.items():
        n = nfhl_layer(lid, bbox, where, out, nm)
        print(f"  {nm:10s} {n} features")
        if n == 0 and nm in ("xs", "streams"):
            raise SystemExit(f"No NFHL {nm} here: the area may have no detailed flood study.")
    datums = _nc_names(out)
    print(f"  cross-sections with a 1% WSE, by vertical datum: {datums}")
    for old, new, k in _fix_baseline_names(out):
        print(f"  stream baseline '{old}' renamed '{new}' ({k} of its cross-sections are '{new}'; FEMA name kept in WTR_NM_NFHL)")
    if any(k and k.upper() != "NAVD88" for k in datums):
        print("  WARNING: some cross-sections are not on NAVD88 (e.g. NGVD29). The HWMs and DEMs are NAVD88, so those\n"
              "  1% elevations need a datum shift (NOAA VDatum) before mapping.")
    print(f"Wrote {out}")
    if a.qgz:
        write_basin_qgz(out, os.path.abspath(a.qgz), a.name, a.hwm or HWM_OUT)


def write_basin_qgz(gpkg, qgz, name, hwm):
    """A basin project for Helene_WSE_Run_Basin.py: groups Streams, XS, HWMs, Structures; no DEM (fetched)."""
    import json
    from qgis.core import QgsApplication, QgsProject, QgsVectorLayer, QgsCoordinateReferenceSystem
    app = QgsApplication([], False); app.initQgis()
    prj = QgsProject(); prj.setCrs(QgsCoordinateReferenceSystem(f"EPSG:{EPSG_NC_FT}"))
    rt = prj.layerTreeRoot()
    for grp, src, nm in (("Streams", gpkg + "|layername=streams", "NFHL profile baselines"),
                         ("XS", gpkg + "|layername=xs", "NFHL cross-sections"),
                         ("HWMs", hwm, "Helene HWMs"),
                         ("Structures", gpkg + "|layername=structures", "NFHL structures")):
        l = QgsVectorLayer(src, nm, "ogr")
        if not l.isValid() or (grp == "Structures" and l.featureCount() == 0):
            if grp != "Structures":
                raise SystemExit(f"Not readable: {src}")
            continue
        prj.addMapLayer(l, False); rt.addGroup(grp).addLayer(l)
    rt.addGroup("DEM")
    os.makedirs(os.path.dirname(qgz), exist_ok=True)
    prj.write(qgz)
    side = os.path.splitext(qgz)[0] + ".basin.json"
    if not os.path.exists(side):
        with open(side, "w", encoding="utf-8") as fh:
            json.dump({"name": name or os.path.splitext(os.path.basename(qgz))[0], "fetch_dem": True,
                       "dem_source": "auto", "variogram": "auto"}, fh, indent=2)
    print(f"Wrote {qgz} (+ {os.path.basename(side)}); run: <QGIS python> Helene_WSE_Run_Basin.py {qgz}")


def status(_a):
    checks = [
        ("High-water marks", HWM_OUT, "Helene_Get_Data.py hwm"),
        ("FIRM geodatabases", HP.data("Raw", "FIS_FIRM", "*", "*.gdb"),
         "download each county from https://fris.nc.gov/fris/Download.aspx?ST=NC into Raw/FIS_FIRM/Effective/"),
        ("County 3 ft DEMs (optional)", HP.data("Raw", "DEM", "County_3ft", "*.tif"),
         "optional: Helene_WSE_Run_Basin.py --fetch-dem downloads NC OneMap DEM03 instead"),
    ]
    print(f"data_root: {HP.DATA_ROOT}\nQGIS:      {HP.QGIS_PROCESS}\n")
    for label, pattern, how in checks:
        found = glob.glob(pattern)
        print(f"  [{'ok' if found else '--'}] {label}: {len(found)} found" + ("" if found else f"   -> {how}"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("hwm", help="high-water marks from the USACE Helene HWM package")
    h.add_argument("--zip", help="the package: a local .zip or a direct download URL")
    h.add_argument("--state", default="NC", choices=["NC", "TN", "VA", "ALL", "nc", "tn", "va", "all"])
    h.add_argument("--out", help="output shapefile (default: Raw/HWM/HWM_StatePlane.shp)")
    h.add_argument("--force", action="store_true", help="replace an existing output (kept as *_previous)")
    h.set_defaults(func=get_hwm)
    n = sub.add_parser("nfhl", help="FEMA NFHL cross-sections, profile baselines and structures for an area")
    n.add_argument("--bbox", required=True, help="xmin,ymin,xmax,ymax (EPSG:6543 ft unless --bbox-srs)")
    n.add_argument("--bbox-srs", type=int, default=EPSG_NC_FT, help="EPSG code of --bbox, e.g. 4326 for lon/lat")
    n.add_argument("--dfirm", help="only these study ids, e.g. 47171C (Unicoi Co., TN)")
    n.add_argument("--out", required=True, help="output GeoPackage (layers streams, xs, structures)")
    n.add_argument("--qgz", help="also write a basin project for Helene_WSE_Run_Basin.py")
    n.add_argument("--name", help="basin / product name for the .basin.json")
    n.add_argument("--hwm", help="HWM layer for the project (default: Raw/HWM/HWM_StatePlane.shp)")
    n.add_argument("--force", action="store_true")
    n.set_defaults(func=get_nfhl)
    s = sub.add_parser("status", help="which inputs are present")
    s.set_defaults(func=status)
    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
