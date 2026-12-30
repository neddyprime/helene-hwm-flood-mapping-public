r"""
Helene_Get_Data.py -- finds and downloads the public data that the pipeline needs. DATA.md describes every source.

    <QGIS python> Helene_Get_Data.py status      what is present, what is missing and how to get it
    <QGIS python> Helene_Get_Data.py all         every small download below (about 200 MB): hwm, firm, boundary, roads
    <QGIS python> Helene_Get_Data.py hwm         high-water marks (USACE)      [--state NC|TN|VA|ALL] [--zip FILE_OR_URL]
    <QGIS python> Helene_Get_Data.py firm        flood-study databases (NC)    [--county Macon,Swain] [--edition effective|preliminary]
    <QGIS python> Helene_Get_Data.py boundary    county boundaries (NC)
    <QGIS python> Helene_Get_Data.py roads       roads (US Census)             [--county Macon,Swain]
    <QGIS python> Helene_Get_Data.py terrain     2025 county lidar (NC), 4 to 8 GB a county   --county Macon --yes
    <QGIS python> Helene_Get_Data.py buildings   building outlines (FEMA), optional           [--county Macon]
    <QGIS python> Helene_Get_Data.py nfhl        FEMA flood-study lines for any area in the country (see --help)

Files go to the data folder set in helene_settings.json (see helene_paths.py), where the other scripts look for them.
Files that are already there are kept. An interrupted terrain download continues where it stopped.

Two inputs are downloaded by the scripts that use them: stream gauges (release_v52/gauges.py) and, for a new basin,
terrain tiles (Helene_WSE_Run_Basin.py --fetch-dem).

Needs only GDAL (osgeo) and the standard library, so it runs in QGIS's Python on Windows, macOS and Linux.
"""
import argparse
import glob
import json
import os
import shutil
import sys
import threading
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor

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
AGENT = {"User-Agent": "gis-client"}

# ---- Public sources (DATA.md gives the owner and the citation of each) -----------------------------------------
FIRM_URL = "https://fris.nc.gov/fris_hardfiles/nc/hardfiles/{}GDB/NCFlood_{}_{}_GDB.zip"     # letter, edition, county
FIRM_PAGE = "https://fris.nc.gov/fris/Download.aspx?ST=NC"
FIRM = {"Effective": ["Avery", "Buncombe", "Haywood", "Henderson", "Jackson", "Macon", "Madison", "Mitchell", "Swain",
                      "Transylvania", "Yancey"],
        "Preliminary": ["Haywood", "Mitchell", "Swain", "Watauga", "Yancey"]}                # the databases of version 5.2
FIRM_NAME = {"Effective": ("E", "Effective"), "Preliminary": ("P", "Prelim")}
ROADS_URL = "https://www2.census.gov/geo/tiger/TIGER2024/ROADS/tl_2024_{}_roads.zip"
FIPS = {"Avery": "37011", "Buncombe": "37021", "Haywood": "37087", "Henderson": "37089", "Jackson": "37099", "Macon": "37113",
        "Madison": "37115", "Mitchell": "37121", "Swain": "37173", "Transylvania": "37175", "Watauga": "37189", "Yancey": "37199"}
TERRAIN_URL = ("https://sdd.nc.gov/downloads/public/DEMMosaicsbyCounty/DEM03_CountywideRasters/"
               "{}_2025_QL1_03ft_CountywideRaster.zip")
TERRAIN_PAGE = "https://sdd.nc.gov/DEM03"
TERRAIN = ["Buncombe", "Henderson", "Macon", "Madison", "Swain", "Transylvania", "Watauga"]   # the counties of version 5.2
BOUNDARY = "https://services1.arcgis.com/YBWrN5qiESVpqi92/arcgis/rest/services/ncgs_state_county_boundary/FeatureServer/0"
BUILDINGS = "https://services2.arcgis.com/FiaPA4ga0iQKduv3/arcgis/rest/services/USA_Structures_View/FeatureServer/0"
BUILDING_FIELDS = "BUILD_ID,OCC_CLS,PRIM_OCC,SEC_OCC,OUTBLDG,SQFEET,FIPS,IMAGE_NAME,IMAGE_DATE,PROD_DATE,SOURCE,VAL_METHOD,UUID"   # no street addresses

FIRM_DIR = HP.data("Raw", "FIS_FIRM")
ROADS_DIR = HP.data("Raw", "Roads", "Census_TIGER_2024")
BOUNDARY_SHP = HP.data("Raw", "Boundaries", "NC_State_County_Boundary_NAD832011", "NC_State_County_Boundary_NAD832011.shp")
BUILDINGS_GPKG = HP.data("Raw", "Buildings", "FEMA_USA_Structures", "USA_Structures_WNC.gpkg")


def firm_gdb(edition, county):
    return os.path.join(FIRM_DIR, edition, f"NCFlood_{FIRM_NAME[edition][1]}_{county}_GDB.gdb")


def terrain_tif(county):
    """Where the other scripts look for the county raster; None while it is missing."""
    if county == "Watauga":
        p = HP.data("Raw", "DEM", "County_3ft", "Watauga_QL1_2025_03ft_CountywideRaster.tif")
        return p if os.path.exists(p) else None
    p = glob.glob(HP.data("Raw", "DEM", "SDD_QL1_2025_CountyRasters", county, "raster", f"{county}_*_03ft_CountywideRaster.tif"))
    return p[0] if p else None


def pick(text, known, what):
    """The counties named on the command line, or all of them."""
    if not text:
        return list(known)
    names = [x.strip().title() for x in text.split(",") if x.strip()]
    bad = [x for x in names if x not in known]
    if bad:
        raise SystemExit(f"No {what} listed for {', '.join(bad)}. Choose from: {', '.join(known)}")
    return names


def download(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    print(f"Downloading {url}\n         -> {dest}")
    req = urllib.request.Request(url, headers=AGENT)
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


# ---- North Carolina flood-study databases, boundaries, roads, terrain; FEMA buildings --------------------------
def get_firm(a):
    editions = [a.edition.title()] if a.edition else list(FIRM)
    known = sorted({c for e in editions for c in FIRM[e]})
    counties, failed = pick(a.county, known, "flood-study database"), []
    for e in editions:
        for c in [c for c in counties if c in FIRM[e]]:
            gdb = firm_gdb(e, c)
            if os.path.isdir(gdb):
                print(f"{os.path.basename(gdb)} is already there")
                continue
            letter, word = FIRM_NAME[e]
            url, z = FIRM_URL.format(letter, word, c), gdb[:-4] + ".zip"
            try:
                download(url, z)
                unpack_gdb(z, gdb)
                os.remove(z)
            except Exception as err:
                failed.append(f"  {url}\n     -> {gdb}   ({err})")
    if failed:
        raise SystemExit("\nThese databases could not be downloaded. Get them from " + FIRM_PAGE
                         + " (choose the county, File Geodatabase) and unzip them to:\n" + "\n".join(failed))


def unpack_gdb(zip_path, gdb):
    """The files of the geodatabase in the zip -> the folder gdb. Paths inside the zip are not used."""
    tmp = gdb + ".part"
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    with zipfile.ZipFile(zip_path) as z:
        n = 0
        for m in z.infolist():
            parts = m.filename.replace("\\", "/").split("/")
            if m.is_dir() or len(parts) < 2 or not parts[-2].lower().endswith(".gdb"):
                continue
            with z.open(m) as src, open(os.path.join(tmp, os.path.basename(parts[-1])), "wb") as dst:
                shutil.copyfileobj(src, dst, 1 << 20)
            n += 1
    if not n:
        shutil.rmtree(tmp)
        raise RuntimeError("no geodatabase in " + zip_path)
    os.replace(tmp, gdb)
    print(f"Wrote {gdb} ({ogr.Open(gdb).GetLayerCount()} layers)")


def get_boundary(_a):
    if os.path.exists(BOUNDARY_SHP):
        print(f"{BOUNDARY_SHP} is already there")
        return
    os.makedirs(os.path.dirname(BOUNDARY_SHP), exist_ok=True)
    n = arcgis_layer(BOUNDARY, {"where": "1=1"}, BOUNDARY_SHP, os.path.splitext(os.path.basename(BOUNDARY_SHP))[0], "ESRI Shapefile")
    print(f"Wrote {n} counties to {BOUNDARY_SHP}")


def get_roads(a):
    for c in pick(a.county, FIPS, "road file"):
        p = os.path.join(ROADS_DIR, os.path.basename(ROADS_URL.format(FIPS[c])))
        if os.path.exists(p):
            print(f"{os.path.basename(p)} ({c}) is already there")
        else:
            download(ROADS_URL.format(FIPS[c]), p)


def get_buildings(a):
    out = BUILDINGS_GPKG
    if os.path.exists(out):
        print(f"{out} is already there")
        return
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp, done = out + ".part.gpkg", {}
    if os.path.exists(tmp):
        os.remove(tmp)
    for c in pick(a.county, FIPS, "county"):
        n = arcgis_layer(BUILDINGS, {"where": f"FIPS LIKE '{FIPS[c]}%'"}, tmp, "structures", "GPKG", 1000, BUILDING_FIELDS)
        done[c] = {"ids": n, "written": n}
        print(f"  {c}: {n} buildings", flush=True)
    os.replace(tmp, out)
    with open(os.path.join(os.path.dirname(out), "download_log.json"), "w", encoding="utf-8") as fh:
        json.dump({"service": BUILDINGS + "/query", "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                   "counties": done}, fh, indent=1)
    print(f"Wrote {out}")


def get_terrain(a):
    todo = [c for c in pick(a.county, TERRAIN, "2025 lidar raster") if not terrain_tif(c)]
    if not todo:
        print("The 2025 county rasters asked for are already there.")
        return
    size = {c: remote_size(TERRAIN_URL.format(c)) for c in todo}
    for c in todo:
        print(f"  {c:13s} {size[c] / 1e9:5.1f} GB   {TERRAIN_URL.format(c)}")
    os.makedirs(HP.DATA_ROOT, exist_ok=True)
    need, free = sum(size.values()) + 2.1 * max(size.values()), shutil.disk_usage(HP.DATA_ROOT).free
    print(f"Download: {sum(size.values()) / 1e9:.1f} GB. Disk space needed: about {need / 1e9:.0f} GB; free: {free / 1e9:.0f} GB.")
    if free < need:
        raise SystemExit("Not enough disk space. Ask for fewer counties with --county.")
    if not a.yes:
        raise SystemExit("Nothing was downloaded. Add --yes to start.")
    for c in todo:
        d = HP.data("Raw", "DEM", "SDD_QL1_2025_CountyRasters", c)
        z = os.path.join(d, os.path.basename(TERRAIN_URL.format(c)))
        if not os.path.exists(z):
            download_parts(TERRAIN_URL.format(c), z, size[c])
        unpack_raster(z, os.path.join(d, "raster"))
        if c == "Watauga":                 # the scripts read this county from another folder
            to = HP.data("Raw", "DEM", "County_3ft")
            os.makedirs(to, exist_ok=True)
            for p in glob.glob(os.path.join(d, "raster", "*_03ft_CountywideRaster.*")):
                os.replace(p, os.path.join(to, "Watauga_QL1_2025_03ft_CountywideRaster." + os.path.basename(p).split(".", 1)[1]))
        os.remove(z)
        print(f"Ready: {terrain_tif(c)}")
    print("For version 5.2, prepare the rasters next with release_v52/terrain/prep_post_dem.py (see release_v52/RUN_GUIDE.md).")


def remote_size(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT, method="HEAD"), timeout=60) as r:
        return int(r.headers["Content-Length"])


def download_parts(url, dest, size, part=64 << 20, workers=8, tries=6):
    """A large file in parts, several at a time. The finished parts are listed beside the file, so a stopped download continues."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp, note, lock = dest + ".part", dest + ".part.json", threading.Lock()
    done = set()
    if os.path.exists(tmp) and os.path.exists(note):
        with open(note, encoding="utf-8") as fh:
            old = json.load(fh)
        if old["size"] == size and old["part"] == part:
            done = set(old["done"])
    if not done:
        with open(tmp, "wb") as fh:
            fh.truncate(size)
    n = -(-size // part)
    print(f"Downloading {url}\n         -> {dest}" + (f"   (continuing, {len(done)} of {n} parts are there)" if done else ""), flush=True)

    def get(k):
        a, b = k * part, min(size, (k + 1) * part) - 1
        for t in range(tries):
            try:
                req = urllib.request.Request(url, headers=dict(AGENT, Range=f"bytes={a}-{b}"))
                with urllib.request.urlopen(req, timeout=120) as r:
                    if r.status != 206:
                        raise RuntimeError("the server does not send parts of a file")
                    got = 0
                    with open(tmp, "r+b") as fh:
                        fh.seek(a)
                        while True:
                            x = r.read(1 << 20)
                            if not x:
                                break
                            fh.write(x)
                            got += len(x)
                if got != b - a + 1:
                    raise RuntimeError(f"{got} of {b - a + 1} bytes")
                break
            except Exception:
                if t == tries - 1:
                    raise
                time.sleep(3 * (t + 1))
        with lock:
            done.add(k)
            with open(note + ".new", "w", encoding="utf-8") as fh:
                json.dump({"size": size, "part": part, "done": sorted(done)}, fh)
            os.replace(note + ".new", note)
            if len(done) % 8 == 0 or len(done) == n:
                print(f"  {100 * len(done) / n:3.0f}%", flush=True)

    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(get, [k for k in range(n) if k not in done]))
    os.replace(tmp, dest)
    os.remove(note)


def unpack_raster(zip_path, out):
    """The raster files in the zip -> the folder out. Reading a zip member also checks its checksum."""
    os.makedirs(out, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        for m in z.infolist():
            name = os.path.basename(m.filename.replace("\\", "/"))
            if m.is_dir() or not name.lower().endswith((".tif", ".tfw", ".xml", ".ovr", ".prj", ".txt", ".pdf")):
                continue
            with z.open(m) as src, open(os.path.join(out, name + ".part"), "wb") as dst:
                shutil.copyfileobj(src, dst, 16 << 20)
            os.replace(os.path.join(out, name + ".part"), os.path.join(out, name))


def get_all(a):
    """The small downloads. One that fails does not stop the others."""
    left = []
    for name, fn in (("hwm", get_hwm), ("firm", get_firm), ("boundary", get_boundary), ("roads", get_roads)):
        print(f"\n== {name}")
        try:
            fn(a)
        except (Exception, SystemExit) as err:
            print(err)
            left.append(name)
    print()
    status(a)
    if left:
        raise SystemExit(f"\nNot finished: {', '.join(left)}. The messages above say what to do.")


# ---- FEMA National Flood Hazard Layer (any state) ------------------------------------------------------------
NFHL = "https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer"
# NFHL layer id -> layer name in the output GeoPackage (the names Helene_Split_Basin_Inputs.py and the
# QGIS-project workflow use for the county FIRM merge, so either source feeds the same next steps)
NFHL_LAYERS = {14: "xs", 17: "streams", 24: "structures"}


def _arcgis(url, params, tries=8):
    import urllib.parse
    q = urllib.parse.urlencode(params)
    long = len(q) > 1500                                 # a long list of ids does not fit in an address and is sent as a form
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url if long else f"{url}?{q}", data=q.encode() if long else None, headers=AGENT)
            d = json.load(urllib.request.urlopen(req, timeout=300))
            if "error" in d:
                raise RuntimeError(d["error"])
            return d
        except Exception as e:
            last = e
            if k < tries - 1:
                time.sleep(2 * (k + 1))
    raise SystemExit(f"The request to {url} failed {tries} times: {last}\nThe service may be busy. Run the command again later.")


def arcgis_layer(url, query, dst, name, fmt="GPKG", chunk=200, fields="*"):
    """Every feature of an ArcGIS layer that matches the query -> layer name of dst (EPSG:6543). Returns their number."""
    import tempfile
    base = url + "/query"
    ids = sorted(_arcgis(base, dict(query, returnIdsOnly="true", f="json")).get("objectIds") or [])
    if not ids:
        return 0
    srs = osr.SpatialReference(); srs.ImportFromEPSG(EPSG_NC_FT)
    tmp = tempfile.mkdtemp(prefix="arcgis_")
    first = not (os.path.exists(dst) and name in [dst_l.GetName() for dst_l in ogr.Open(dst)])
    for i in range(0, len(ids), chunk):
        page = _arcgis(base, {"objectIds": ",".join(map(str, ids[i:i + chunk])), "outFields": fields,
                              "returnGeometry": "true", "outSR": EPSG_NC_FT, "f": "json"})
        p = os.path.join(tmp, f"p{i}.json")
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(page, fh)
        mode = "append" if not first else ("update" if os.path.exists(dst) else None)
        gdal.VectorTranslate(dst, p, format=fmt, layerName=name, dstSRS=srs, srcSRS=srs,
                             accessMode=mode, geometryType="PROMOTE_TO_MULTI",
                             layerCreationOptions=["SPATIAL_INDEX=YES"] if first else None)
        first = False
    shutil.rmtree(tmp, ignore_errors=True)
    return len(ids)


def nfhl_layer(lid, bbox, where, dst_gpkg, out_name):
    """Every feature of NFHL layer lid in bbox (EPSG:6543 ft) matching where -> layer out_name of dst_gpkg."""
    return arcgis_layer(f"{NFHL}/{lid}", {"geometry": ",".join(str(v) for v in bbox), "geometryType": "esriGeometryEnvelope",
                                          "inSR": EPSG_NC_FT, "spatialRel": "esriSpatialRelIntersects", "where": where or "1=1"},
                        dst_gpkg, out_name)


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
    firm = [(e, c) for e in FIRM for c in FIRM[e]]
    rows = [   # label, present, expected, how to get it
        ("High-water marks (USACE)", int(os.path.exists(HWM_OUT)), 1, "Helene_Get_Data.py hwm"),
        ("Flood-study databases (NC)", sum(os.path.isdir(firm_gdb(*x)) for x in firm), len(firm), "Helene_Get_Data.py firm"),
        ("County boundaries (NC)", int(os.path.exists(BOUNDARY_SHP)), 1, "Helene_Get_Data.py boundary"),
        ("Roads (US Census)", sum(os.path.exists(os.path.join(ROADS_DIR, os.path.basename(ROADS_URL.format(f)))) for f in FIPS.values()),
         len(FIPS), "Helene_Get_Data.py roads"),
        ("2025 county lidar (NC), 37 GB", sum(bool(terrain_tif(c)) for c in TERRAIN), len(TERRAIN), "Helene_Get_Data.py terrain --yes"),
        ("Building outlines (FEMA), optional", int(os.path.exists(BUILDINGS_GPKG)), 1, "Helene_Get_Data.py buildings"),
        ("Prepared inputs of version 5.2", int(os.path.isdir(HP.data("Inputs", "v5.1_Sources"))), 1, "not a public download; see DATA.md"),
    ]
    print(f"Data folder: {HP.DATA_ROOT}\nQGIS:        {HP.QGIS_PROCESS}\n")
    for label, n, want, how in rows:
        print(f"  [{'ok' if n >= want else '--'}] {label:36s} {n:2d} of {want:2d}" + ("" if n >= want else f"   {how}"))
    print("\nA new basin needs only the high-water marks and a flood study; its terrain is downloaded when it runs.")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("hwm", help="high-water marks from the USACE Helene HWM package")
    h.add_argument("--zip", help="the package: a local .zip or a direct download URL")
    h.add_argument("--state", default="NC", choices=["NC", "TN", "VA", "ALL", "nc", "tn", "va", "all"])
    h.add_argument("--out", help="output shapefile (default: Raw/HWM/HWM_StatePlane.shp)")
    h.add_argument("--force", action="store_true", help="replace an existing output (kept as *_previous)")
    h.set_defaults(func=get_hwm)
    c = "counties, separated by commas (default: all counties of version 5.2)"
    x = sub.add_parser("all", help="high-water marks, flood-study databases, boundaries and roads (about 200 MB)")
    x.set_defaults(func=get_all, zip=None, state="NC", out=None, force=False, county=None, edition=None)
    x = sub.add_parser("firm", help="North Carolina flood-study databases")
    x.add_argument("--county", help=c)
    x.add_argument("--edition", choices=["effective", "preliminary"], help="default: both")
    x.set_defaults(func=get_firm)
    x = sub.add_parser("boundary", help="North Carolina county boundaries")
    x.set_defaults(func=get_boundary)
    x = sub.add_parser("roads", help="US Census roads")
    x.add_argument("--county", help=c)
    x.set_defaults(func=get_roads)
    x = sub.add_parser("terrain", help="2025 county lidar, 4 to 8 GB a county")
    x.add_argument("--county", help=c)
    x.add_argument("--yes", action="store_true", help="start the download; without it only the sizes are shown")
    x.set_defaults(func=get_terrain)
    x = sub.add_parser("buildings", help="FEMA building outlines (only for the building step)")
    x.add_argument("--county", help=c)
    x.set_defaults(func=get_buildings)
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
    argv = sys.argv[1:]
    if "--bbox" in argv[:-1]:                 # a western longitude starts with a minus sign, which argparse takes for an option
        k = argv.index("--bbox")
        argv[k:k + 2] = ["--bbox=" + argv[k + 1]]
    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
