r"""
Helene_WSE_Run_Basin.py -- run the v5 Helene WSE analysis for ANY basin from a QGIS project (.qgz).

    <QGIS python> Helene_WSE_Run_Basin.py <basin.qgz> [options]
    <QGIS python> Helene_WSE_Run_Basin.py --batch <list.txt>      (one .qgz per line; # = comment)

What it does (each step is skipped when its output already exists, so a run can be resumed):
  1. Reads the .qgz and finds the inputs by GROUP name, falling back to the fields each layer has
     (BASIN_QGZ_GUIDE.md explains how to build the project):
        Streams     line layer, stream name field (SEGNAME ...)
        XS          FIS cross-sections, line layer with WSEL1PCT
        HWMs        high-water marks, point layer with HWM_Elevat (+ HWM_Qualit, Stream)
        Structures  optional: V_E_STRUC layers (bridges, culverts, dams)
        DEM         bare-earth DEM rasters (ft, NAVD88), same CRS family as the vectors
  2. DEM: the rasters in the DEM group; or, with --fetch-dem, NC OneMap DEM03 (3.125 ft), filled from USGS 3DEP outside
     North Carolina (--dem-source), for the stream
     network's extent + a floodplain buffer (written to <basin>\_dem\).
  3. Drainage area (sq mi) for the variogram classes: GRASS r.watershed on the DEMs averaged to 100 ft
     over the network + DA_BUFFER_MI. Where the catchment runs past the DEM edge the area is a lower
     bound (a mainstem lower bound above 87 sq mi still classifies correctly); --fetch-dem also fetches
     a 100 ft DEM over the wider area for this step.
  4. Variogram: fitted from the basin's own HWMs when it has enough (>= MIN_HWM_TO_FIT used marks),
     otherwise BORROWED from the French Broad v5 calibration (models\FrenchBroad_v5_Variogram_Model.json).
     --variogram fit|borrow|<model.json> overrides.
  5. Runs Helene_WSE_Kriging_v5.py: the main tier, then the LowConfidence tier.
  6. Organises the product with Helene_Results_Manager.py into <results-root>\<Name>_HeleneWSE_v5_<date>\
     (grids, VRT mosaics, styles, a QGIS project, README, tables, long profiles, inputs).

Options:
  --name NAME            product / folder name (default: the .qgz file name)
  --work DIR             run folders, DEMs, drainage area (default: <results-root>\_v5_runs\<name>)
  --results-root DIR     product location (default: results_root in helene_settings.json, see helene_paths.py)
  --fetch-dem            download a DEM when the project has none (or fill the gaps of the project's DEMs)
  --dem-source SRC       auto (NC OneMap DEM03, no-data filled from USGS 3DEP) | nconemap | 3dep
  --variogram MODE       auto (default) | fit | borrow | path to a Variogram_Model.json
  --profiles-only        stop after the profile stage (no grids): a quick check of the inputs
  --tiers LIST           standard,lowconf (default) | standard
  --set key=value        override a v5 parameter (repeatable), e.g. --set sd_max=2.5
Settings can also go in <qgz name>.basin.json beside the .qgz, e.g.
  {"name": "LittleTennessee", "fetch_dem": true, "variogram": "auto", "set": {"sd_max": 2.0}}
"""
import argparse, datetime, glob, json, math, os, subprocess, sys, time, urllib.parse, urllib.request

PY = os.path.dirname(os.path.abspath(__file__))
KRIGING = os.path.join(PY, "Helene_WSE_Kriging_v5.py")
MANAGER = os.path.join(PY, "Helene_Results_Manager.py")
BORROW_MODEL = os.path.join(PY, "models", "FrenchBroad_v5_Variogram_Model.json")
sys.path.insert(0, PY)
import helene_paths as HP          # data folder, results folder, QGIS install (helene_settings.json)
METHOD_DOCS = [HP.results("FrenchBroad_HeleneWSE_v5_20261112", "07_Documentation", "DrainageArea_Test"),
               HP.results("FrenchBroad_HeleneWSE_v5_20261112", "07_Documentation", "MediumStreams_Test")]
DOCS = [os.path.join(PY, "docs", "Kriging_Concepts.md"), os.path.join(PY, "docs", "Kriging_Concepts.pdf"),
        os.path.join(PY, "BASIN_QGZ_GUIDE.md")]
QGIS_PROCESS = HP.QGIS_PROCESS
DEM03 = "https://services.nconemap.gov/secure/rest/services/Elevation/DEM03/ImageServer/exportImage"
# USGS 3DEP seamless bare-earth DEM (metres NAVD88; best available resolution, 1 m where lidar exists). Used outside
# North Carolina, e.g. Tennessee.
DEM_3DEP = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage"
M_PER_USFT = 1200.0 / 3937.0
MIN_HWM_TO_FIT = 60          # used HWMs needed to fit the basin's own variogram (French Broad: 682)
PARAM_ANALYSIS = os.path.join(PY, "Helene_Parameter_Analysis.py")
PA_MIN_HWM = 150             # HWMs needed for a basin's own parameter analysis to be adopted
PA_MIN_CHANGE = 0.10         # adopt a basin value only if it differs from the default by more than this
# Data-driven parameters a basin may set for itself. Never adopted: sd_max (the mapping standard, the same in
# every product), the variogram/nugget/lateral term (already fitted in every run), numerical and memory settings.
PA_ADOPT = ("krige_k", "z_flag", "z_exclude", "struct_ratio", "struct_test_dist", "name_ratio",
            "junction_snap", "reversal_tol")
FLOODPLAIN_BUFFER_FT = 3000  # DEM beyond the cross-sections' extent (the floodplain cap reaches past the XS)
DA_BUFFER_MI = 15.0          # extra area for the drainage-area DEM (upstream catchments)
GROUPS = {"streams": ("streams", "stream", "centerlines", "stream_centerlines"),
          "xs": ("xs", "cross_sections", "cross-sections", "crosssections", "fis_xs"),
          "hwm": ("hwm", "hwms", "high_water_marks", "high-water marks"),
          "structures": ("structures", "structure", "struc"),
          "dem": ("dem", "dems", "elevation")}

from qgis.core import (QgsApplication, QgsProject, QgsVectorLayer, QgsRasterLayer, QgsLayerTreeGroup,
                       QgsLayerTreeLayer, QgsWkbTypes, QgsRectangle)
app = QgsApplication([], False)
app.initQgis()
from osgeo import gdal, osr
gdal.UseExceptions()


def log(msg):
    print(f"[{datetime.datetime.now():%H:%M:%S}] {msg}")
    sys.stdout.flush()


def fields_of(l):
    return {f.name().lower() for f in l.fields()}


# ---- 1. inputs from the .qgz --------------------------------------------------------------------
def find_inputs(qgz):
    prj = QgsProject.instance()
    if not prj.read(qgz):
        raise SystemExit(f"Cannot read {qgz}")
    by_group = {k: [] for k in GROUPS}
    all_layers = []

    def walk(node, role):
        for ch in node.children():
            if isinstance(ch, QgsLayerTreeGroup):
                nm = ch.name().strip().lower()
                r = next((k for k, names in GROUPS.items() if nm in names), role)
                walk(ch, r)
            elif isinstance(ch, QgsLayerTreeLayer) and ch.layer() is not None:
                all_layers.append(ch.layer())
                if role:
                    by_group[role].append(ch.layer())
    walk(prj.layerTreeRoot(), None)

    def is_line(l):
        return isinstance(l, QgsVectorLayer) and QgsWkbTypes.geometryType(l.wkbType()) == QgsWkbTypes.LineGeometry

    def is_point(l):
        return isinstance(l, QgsVectorLayer) and QgsWkbTypes.geometryType(l.wkbType()) == QgsWkbTypes.PointGeometry

    def is_dem(l):
        return (isinstance(l, QgsRasterLayer) and l.providerType() == "gdal" and l.bandCount() == 1
                and os.path.isfile(l.source().split("|")[0]))
    vec = [l for l in all_layers if isinstance(l, QgsVectorLayer) and l.isValid()]
    pick = {}
    pick["xs"] = [l for l in (by_group["xs"] or vec) if is_line(l) and fields_of(l) & {"wsel1pct", "wsel_reg", "wsel"}]
    pick["streams"] = [l for l in (by_group["streams"] or vec) if is_line(l) and l not in pick["xs"]
                       and fields_of(l) & {"segname", "wtr_nm", "stream", "name"}]
    pick["hwm"] = [l for l in (by_group["hwm"] or vec) if is_point(l)
                   and fields_of(l) & {"hwm_elevat", "hwm_elevation", "elev_ft", "elevation"}]
    pick["structures"] = [l for l in (by_group["structures"] or vec)
                          if fields_of(l) & {"struc_id", "struct_id", "v_struc_id"}]
    pick["dem"] = [l for l in (by_group["dem"] or all_layers) if is_dem(l)]
    for k in ("xs", "streams", "hwm"):
        if len(pick[k]) != 1:
            names = ", ".join(l.name() for l in pick[k]) or "none"
            raise SystemExit(f"Need exactly one {k} layer; found: {names}. Put the right one in a group named "
                             f"'{GROUPS[k][0].title()}' (see BASIN_QGZ_GUIDE.md).")
    return {k: (v[0] if k in ("xs", "streams", "hwm") else v) for k, v in pick.items()}, prj


def network_extent(layers):
    r = QgsRectangle()
    r.setMinimal()
    for l in layers:
        r.combineExtentWith(l.extent())
    return r


# ---- 2. DEM from NC OneMap (North Carolina) and USGS 3DEP (everywhere else) ------------------------------
def _export_image(url, b, tile_px, interp, extra=None, tries=5):
    """One ImageServer exportImage tile over b (EPSG:6543 ft) -> GeoTIFF bytes. f=json: the server writes the
    tile and returns its URL (f=image is refused for large float tiles)."""
    p = {"bbox": ",".join(f"{v:.1f}" for v in b), "bboxSR": 6543, "imageSR": 6543,
         "size": f"{tile_px},{tile_px}", "format": "tiff", "pixelType": "F32",
         "noData": -9999, "interpolation": interp, "f": "json"}
    p.update(extra or {})
    q = urllib.parse.urlencode(p)
    last = None
    for attempt in range(tries):
        try:
            hdr = {"User-Agent": "gis-client"}
            meta = json.loads(urllib.request.urlopen(urllib.request.Request(f"{url}?{q}", headers=hdr),
                                                     timeout=300).read())
            if "href" not in meta:
                raise RuntimeError(str(meta)[:300])
            data = urllib.request.urlopen(urllib.request.Request(meta["href"], headers=hdr), timeout=300).read()
            if data[:2] not in (b"II", b"MM"):
                raise RuntimeError(data[:200])
            return data
        except Exception as e:
            last = e
            log(f"  DEM tile retry: {e}")
            time.sleep(5 * (attempt + 1))
    raise SystemExit(f"DEM tile {b} failed ({last}); re-run to resume")


def _read_raw(p):
    ds = gdal.Open(p)      # keep the dataset alive while its band is read
    if ds is None:
        raise SystemExit(f"unreadable DEM tile {p}")
    a = ds.GetRasterBand(1).ReadAsArray()
    ds = None
    return a


def _dem_tile(t, b, tile_px, interp, source):
    """Write one DEM tile (ft NAVD88, EPSG:6543) to t. source: nconemap | 3dep | auto. auto = NC OneMap DEM03
    (the 2025 QL1 lidar in western NC), with any no-data cells (outside North Carolina) filled from USGS 3DEP."""
    import numpy as np
    raw = t[:-4] + "_raw.tif"
    arr = None
    if source == "nconemap":
        open(raw, "wb").write(_export_image(DEM03, b, tile_px, interp))
        arr = _read_raw(raw).astype("float32")
    elif source == "auto":
        try:            # NC OneMap answers outside NC with no-data, or (along the state line) sometimes an error
            open(raw, "wb").write(_export_image(DEM03, b, tile_px, interp, tries=2))
            arr = _read_raw(raw).astype("float32")
        except SystemExit:
            arr = None
    if source == "3dep" or (source == "auto" and (arr is None or (arr <= -9998).any())):
        open(raw, "wb").write(_export_image(DEM_3DEP, b, tile_px, interp,
                                            {"renderingRule": json.dumps({"rasterFunction": "None"})}))
        d = _read_raw(raw).astype("float32")
        d = np.where(d <= -9998, -9999, d / M_PER_USFT).astype("float32")      # metres -> US survey feet
        arr = d if arr is None else np.where(arr <= -9998, d, arr)
    drv = gdal.GetDriverByName("GTiff").Create(t, tile_px, tile_px, 1, gdal.GDT_Float32,
                                               options=["COMPRESS=LZW", "TILED=YES", "PREDICTOR=3"])
    res = (b[2] - b[0]) / tile_px
    drv.SetGeoTransform((b[0], res, 0, b[3], 0, -res))
    s = osr.SpatialReference(); s.ImportFromEPSG(6543)
    drv.SetProjection(s.ExportToWkt())
    drv.GetRasterBand(1).WriteArray(arr); drv.GetRasterBand(1).SetNoDataValue(-9999)
    drv = None
    os.remove(raw)


def fetch_dem(rect, res, out_tif, tile_px=2000, source="auto"):
    """DEM (EPSG:6543, ft NAVD88) over rect at res ft -> GeoTIFF (tiles + mosaic). See _dem_tile for source."""
    if os.path.isfile(out_tif):
        return out_tif
    tdir = out_tif[:-4] + "_tiles"
    os.makedirs(tdir, exist_ok=True)
    step = tile_px * res
    nx, ny = math.ceil(rect.width() / step), math.ceil(rect.height() / step)
    tiles = []
    for i in range(nx):
        for j in range(ny):
            b = (rect.xMinimum() + i * step, rect.yMinimum() + j * step,
                 rect.xMinimum() + (i + 1) * step, rect.yMinimum() + (j + 1) * step)
            t = os.path.join(tdir, f"t_{i:02d}_{j:02d}.tif")
            tiles.append(t)
            if os.path.isfile(t):
                continue
            _dem_tile(t, b, tile_px, "RSP_BilinearInterpolation", source)
            log(f"  DEM tile {i + 1},{j + 1} of {nx},{ny}")
            time.sleep(1.0)
    vrt = out_tif[:-4] + ".vrt"
    gdal.BuildVRT(vrt, tiles)
    gdal.Translate(out_tif, vrt, options=gdal.TranslateOptions(
        projWin=[rect.xMinimum(), rect.yMaximum(), rect.xMaximum(), rect.yMinimum()],
        creationOptions=["COMPRESS=LZW", "TILED=YES", "PREDICTOR=3", "BIGTIFF=IF_SAFER"]))
    ds = gdal.Open(out_tif)
    ds.BuildOverviews("AVERAGE", [2, 4, 8, 16, 32])
    ds = None
    return out_tif


def fetch_dem_gaps(boxes, covered, out_dir, res=3.125, tile_px=2000, source="auto"):
    """DEM03 tiles (on a fixed grid) that touch any floodplain box and are NOT inside a DEM the project
    already has. Returns a VRT of the fetched tiles (or None). NC OneMap's DEM03 is the 2025 QL1 surface
    in western NC (checked against the Watauga 2025 QL1 countywide raster: identical)."""
    from qgis.core import QgsSpatialIndex, QgsFeature, QgsGeometry
    idx = QgsSpatialIndex()
    for i, b in enumerate(boxes):
        f = QgsFeature(i); f.setGeometry(QgsGeometry.fromRect(b)); idx.addFeature(f)
    e = QgsRectangle(); e.setMinimal()
    for b in boxes:
        e.combineExtentWith(b)
    step = tile_px * res
    todo = []
    x = math.floor(e.xMinimum() / step) * step
    while x < e.xMaximum():
        y = math.floor(e.yMinimum() / step) * step
        while y < e.yMaximum():
            r = QgsRectangle(x, y, x + step, y + step)
            if idx.intersects(r) and not any(c.contains(r) for c in covered):
                todo.append(r)
            y += step
        x += step
    if not todo:
        return None
    os.makedirs(out_dir, exist_ok=True)
    tiles = []
    n_new = 0
    for k, r in enumerate(todo):
        t = os.path.join(out_dir, f"dem03_{int(r.xMinimum())}_{int(r.yMinimum())}.tif")
        tiles.append(t)
        if os.path.isfile(t):
            continue
        b = (r.xMinimum(), r.yMinimum(), r.xMaximum(), r.yMaximum())
        _dem_tile(t, b, tile_px, "RSP_NearestNeighbor", source)
        n_new += 1
        if n_new % 10 == 0 or k == len(todo) - 1:
            log(f"  DEM03 tiles: {k + 1} of {len(todo)}")
        time.sleep(0.5)
    vrt = os.path.join(out_dir, "dem03_gaps.vrt")
    gdal.BuildVRT(vrt, tiles)
    return vrt


# ---- 3. drainage area ---------------------------------------------------------------------------------
def drainage_area(dem_paths, rect, work, corner_values=False):
    """Drainage area, sq mi, on a 100 ft grid. corner_values: the 100 ft DEM came from NC OneMap DEM03, whose coarse
    exports hold the ground level at each cell's upper-left corner, not at its center. The finished grid is then moved
    half a cell (50 ft) west and north and tagged. A grid made before this correction has no tag: it is kept under
    another name and the grid is made again. The 3.125 ft tiles do not need this."""
    out = os.path.join(work, "DrainageArea_100ft_sqmi.tif")
    if os.path.isfile(out):
        ds = gdal.Open(out); centered = ds.GetMetadataItem("HALF_CELL_CORRECTED") == "YES"; ds = None
        if centered or not corner_values:
            return out
        os.replace(out, out[:-4] + "_before_half_cell_correction.tif")
        log("  drainage area: made again, because the old grid was half a cell off")
    dem100 = os.path.join(work, "dem100_for_drainage_area.tif")
    if not os.path.isfile(dem100):
        gdal.Warp(dem100, dem_paths, options=gdal.WarpOptions(
            outputBounds=[rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum()], xRes=100, yRes=100,
            dstSRS="EPSG:6543", resampleAlg="average", dstNodata=-9999, outputType=gdal.GDT_Float32,
            targetAlignedPixels=True, multithread=True, creationOptions=["COMPRESS=LZW", "TILED=YES"]))
    acc = os.path.join(work, "FlowAccumulation_100ft_cells.tif")
    if not os.path.isfile(acc):
        log("  GRASS r.watershed (multiple flow direction) ...")
        cmd = [QGIS_PROCESS, "run", "grass:r.watershed", "--", f"elevation={dem100}", f"accumulation={acc}",
               "GRASS_REGION_CELLSIZE_PARAMETER=100", "-s=false", "-m=false", "-a=false"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if not os.path.isfile(acc):
            raise SystemExit("r.watershed failed:\n" + r.stdout[-2000:] + r.stderr[-2000:])
    ds = gdal.Open(acc)
    a = ds.GetRasterBand(1).ReadAsArray().astype("float32")
    ndv = ds.GetRasterBand(1).GetNoDataValue()
    da = a * (100.0 * 100.0) / 27878400.0         # cells -> sq mi (negative = lower bound at the DEM edge)
    if ndv is not None:
        da[a == ndv] = -9999
    drv = gdal.GetDriverByName("GTiff").Create(out, ds.RasterXSize, ds.RasterYSize, 1, gdal.GDT_Float32,
                                               options=["COMPRESS=LZW", "TILED=YES"])
    gt = list(ds.GetGeoTransform())
    if corner_values:
        gt[0] -= gt[1] / 2; gt[3] -= gt[5] / 2
        drv.SetMetadataItem("HALF_CELL_CORRECTED", "YES")
    drv.SetGeoTransform(gt); drv.SetProjection(ds.GetProjection())
    drv.GetRasterBand(1).WriteArray(da); drv.GetRasterBand(1).SetNoDataValue(-9999)
    drv = None; ds = None
    return out


# ---- 5. the v5 run --------------------------------------------------------------------------------------
def run_v5(cfg_extra, out_dir, tier, profiles_only):
    if os.path.isfile(os.path.join(out_dir, "RUN_COMPLETE.json")):
        log(f"  {out_dir} already complete -- kept")
        return
    ns = {"__name__": "helene_v5"}
    exec(compile(open(KRIGING, encoding="utf-8").read(), KRIGING, "exec"), ns)

    class _I:
        def mainWindow(self): return None
    ns["iface"] = _I()

    class _MB:
        @staticmethod
        def critical(*a): print("CRITICAL:", a[-1])

        @staticmethod
        def warning(*a): print("WARNING:", a[-1])

        @staticmethod
        def information(*a): print("INFO:", a[-1])

        @staticmethod
        def question(*a): return 0x00004000      # Yes
    ns["QMessageBox"] = _MB
    cfg = dict(ns["DEFAULTS"])
    cfg.update(cfg_extra)
    cfg.update(out_dir=out_dir, tier=tier, profiles_only=profiles_only, plots=True, no_layers=True)
    t = time.time()
    ns["run_helene_wse_kriging"](cfg)
    log(f"  {tier} tier: {time.time() - t:.0f} s")


def main():
    ap = argparse.ArgumentParser(description="Run the v5 Helene WSE analysis for a basin .qgz")
    ap.add_argument("qgz", nargs="?")
    ap.add_argument("--batch")
    ap.add_argument("--name")
    ap.add_argument("--work")
    ap.add_argument("--results-root", default=HP.RESULTS_ROOT)
    ap.add_argument("--fetch-dem", action="store_true")
    ap.add_argument("--dem-source", default=None, help="auto (default: NC OneMap, gaps from USGS 3DEP) | nconemap | 3dep")
    ap.add_argument("--variogram", default=None)
    ap.add_argument("--profiles-only", action="store_true")
    ap.add_argument("--tiers", default="standard,lowconf")
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--parameter-analysis", default=None, help="auto (default) | adopt | report | off")
    a = ap.parse_args()
    if a.batch:
        items = [ln.strip() for ln in open(a.batch, encoding="utf-8") if ln.strip() and not ln.strip().startswith("#")]
        for q in items:
            log(f"=== BATCH: {q}")
            subprocess.run([sys.executable, os.path.abspath(__file__), q]
                           + [x for x in sys.argv[1:] if x not in ("--batch", a.batch)])
        return
    if not a.qgz:
        ap.error("give a .qgz (or --batch list.txt)")
    qgz = os.path.abspath(a.qgz)
    side = os.path.splitext(qgz)[0] + ".basin.json"
    opt = json.load(open(side, encoding="utf-8-sig")) if os.path.isfile(side) else {}   # -sig: Notepad/PowerShell BOMs
    name = a.name or opt.get("name") or os.path.splitext(os.path.basename(qgz))[0]
    fetch = a.fetch_dem or bool(opt.get("fetch_dem"))
    dem_src = (a.dem_source or opt.get("dem_source") or "auto").lower()
    vmode = a.variogram or opt.get("variogram", "auto")
    sets = dict(opt.get("set", {}))
    for kv in a.set:
        k, v = kv.split("=", 1)
        try:
            sets[k] = float(v)
        except ValueError:
            sets[k] = v                  # text settings, e.g. trend_mode=dem, stage_model=<json>

    work = os.path.abspath(a.work or opt.get("work") or os.path.join(a.results_root, "_v5_runs", name))
    os.makedirs(work, exist_ok=True)
    log(f"Basin '{name}' from {qgz}\n  work folder {work}")

    inp, prj = find_inputs(qgz)
    log(f"  streams: {inp['streams'].name()} ({inp['streams'].featureCount()})")
    log(f"  cross-sections: {inp['xs'].name()} ({inp['xs'].featureCount()})")
    log(f"  HWMs: {inp['hwm'].name()} ({inp['hwm'].featureCount()})")
    for uri in opt.get("structures", []):          # extra structure layers named in <qgz>.basin.json
        uri = os.path.join(HP.DATA_ROOT, uri)      # a relative path starts at the data folder
        sl = QgsVectorLayer(uri, os.path.basename(uri.split("|")[0]), "ogr")
        if sl.isValid():
            inp["structures"].append(sl)
        else:
            log(f"  WARNING: structure layer not readable: {uri}")
    log(f"  structures: " + (", ".join(f"{l.name()} ({l.featureCount()})" for l in inp["structures"]) or "none"))
    log(f"  DEMs in the project: " + (", ".join(l.name() for l in inp["dem"]) or "none"))
    net = network_extent([inp["streams"], inp["xs"]])
    if net.isEmpty():
        raise SystemExit("Empty stream / XS extent.")

    # DEM
    dem_paths = [l.source().split("|")[0] for l in inp["dem"]]
    da_paths = list(dem_paths)
    if not dem_paths and a.profiles_only and not fetch:
        log("  no DEM: profiles-only check without terrain (no drainage area, no DEM orientation)")
        base = dict(stream=inp["streams"], xs=inp["xs"], hwm=inp["hwm"], structures=inp["structures"], dems=[],
                    template="$segname_$objectid", variogram_file=BORROW_MODEL if vmode in ("auto", "borrow") else
                    ("" if vmode == "fit" else os.path.abspath(vmode)), drainage_area="")
        base.update(sets)
        run_v5(base, os.path.join(work, f"{name}_withKriging_v5_profiles"), "standard", True)
        log(f"Profiles-only run done: {os.path.join(work, name + '_withKriging_v5_profiles')}")
        return
    if not dem_paths:
        if not fetch:
            raise SystemExit("The project has no DEM. Add the bare-earth DEM(s) to a group named 'DEM', or run with "
                             "--fetch-dem to download a DEM (NC OneMap DEM03, or USGS 3DEP outside NC) for the network extent.")
        p3 = os.path.join(work, "_dem", f"{name}_DEM03_3ft.tif")
        if os.path.isfile(p3):                       # basins fetched before 2026-11-14 (one rectangle)
            log("  DEM03 (3.125 ft): reused " + p3)
            dem_paths = [p3]
        else:
            # Only the floodplain tiles (network features + FLOODPLAIN_BUFFER_FT), not the network's whole
            # bounding rectangle: a county-sized network would otherwise be tens of GB.
            boxes = []
            for lyr in (inp["streams"], inp["xs"]):
                for f in lyr.getFeatures():
                    bb = f.geometry().boundingBox(); bb.grow(FLOODPLAIN_BUFFER_FT); boxes.append(bb)
            log(f"  DEM03 (3.125 ft): fetching the floodplain tiles of {len(boxes)} features ...")
            dem_paths = [fetch_dem_gaps(boxes, [], os.path.join(work, "_dem", "dem03_tiles"), source=dem_src)]
        rd = QgsRectangle(net); rd.grow(DA_BUFFER_MI * 5280)
        p100 = os.path.join(work, "_dem", f"{name}_DEM03_100ft.tif")
        log(f"  100 ft DEM for drainage area: " + ("reused " + p100 if os.path.isfile(p100) else
                                                    f"fetching over {rd.width() / 5280:.0f} x {rd.height() / 5280:.0f} mi ..."))
        da_paths = [fetch_dem(rd, 100.0, p100, source=dem_src)]
    elif fetch:
        # The project has DEMs, but they may not cover every floodplain (e.g. one county's raster for a
        # multi-county network): fetch DEM03 only for the floodplain tiles the project's DEMs do not cover.
        boxes = []
        for lyr in (inp["streams"], inp["xs"]):
            for f in lyr.getFeatures():
                bb = f.geometry().boundingBox(); bb.grow(FLOODPLAIN_BUFFER_FT); boxes.append(bb)
        covered = [l.extent() for l in inp["dem"]]
        log(f"  checking DEM coverage of {len(boxes)} floodplain boxes against the project's DEMs ...")
        gv = fetch_dem_gaps(boxes, covered, os.path.join(work, "_dem", "dem03_tiles"), source=dem_src)
        if gv:
            dem_paths = dem_paths + [gv]
            log(f"  DEM03 fills the gaps: {gv}")
        rd = QgsRectangle(net); rd.grow(DA_BUFFER_MI * 5280)
        p100 = os.path.join(work, "_dem", f"{name}_DEM03_100ft.tif")
        log(f"  100 ft DEM for drainage area: " + ("reused " + p100 if os.path.isfile(p100) else "fetching ..."))
        da_paths = [fetch_dem(rd, 100.0, p100, source=dem_src)]
    dem_layers = [QgsRasterLayer(p, os.path.basename(p)) for p in dem_paths]
    for l in dem_layers:
        if not l.isValid():
            raise SystemExit(f"DEM not readable: {l.source()}")

    # Drainage area
    rd = QgsRectangle(net); rd.grow(DA_BUFFER_MI * 5280)
    da = drainage_area(da_paths, rd, work, corner_values=fetch and dem_src != "3dep")
    log(f"  drainage area: {da}")

    # HWMs that can matter here: within a mile of the network's extent (a statewide HWM file is fine)
    from qgis.core import QgsFeatureRequest, QgsCoordinateTransform
    rh = QgsRectangle(net); rh.grow(5280)
    if inp["hwm"].crs() != inp["streams"].crs():
        rh = QgsCoordinateTransform(inp["streams"].crs(), inp["hwm"].crs(), QgsProject.instance()).transformBoundingBox(rh)
    n_hwm = sum(1 for _ in inp["hwm"].getFeatures(QgsFeatureRequest().setFilterRect(rh).setNoAttributes()))
    log(f"  HWMs near the network: {n_hwm}")

    # Parameter analysis: with enough HWMs, the basin's own data set the data-driven parameters
    pa_mode = (a.parameter_analysis or opt.get("parameter_analysis", "auto")).lower()
    adopted = {}
    pa_dir = os.path.join(work, "Parameter_Analysis")
    if pa_mode != "off" and (pa_mode in ("report", "adopt") or n_hwm >= PA_MIN_HWM):
        rec_json = os.path.join(pa_dir, "recommended_parameters.json")
        if not os.path.isfile(rec_json):
            pj = os.path.join(work, f"{name}_parameter_analysis.json")
            json.dump({"stream": inp["streams"].source(), "xs": inp["xs"].source(), "hwm": inp["hwm"].source(),
                       "dems": dem_paths, "structures": [l.source() for l in inp["structures"]],
                       "drainage_area": da, "label": name, "out_dir": pa_dir}, open(pj, "w"), indent=2)
            log(f"  parameter analysis on {n_hwm} HWMs (profile sweeps; several minutes) ...")
            r = subprocess.run([sys.executable, PARAM_ANALYSIS], env=dict(os.environ, HELENE_PA_JSON=pj),
                               capture_output=True, text=True)
            if not os.path.isfile(rec_json):
                log("  WARNING: parameter analysis failed; French Broad defaults kept.\n" + r.stdout[-1500:] + r.stderr[-1500:])
        if os.path.isfile(rec_json):
            ra = json.load(open(rec_json, encoding="utf-8"))
            ns_ = {"__name__": "defaults_only"}
            exec(compile(open(KRIGING, encoding="utf-8").read(), KRIGING, "exec"), ns_)
            d0 = {k_: float(v_) for k_, v_ in ns_["DEFAULTS"].items() if isinstance(v_, (int, float))}
            n_used = int(ra.get("n_hwm", 0))
            rows_ = []
            for p_ in PA_ADOPT:
                cur, rv = d0.get(p_), ra.get("recommended", {}).get(p_)
                try:
                    rv = float(rv)
                except (TypeError, ValueError):
                    rv = None
                take = (pa_mode != "report" and n_used >= PA_MIN_HWM and rv is not None and cur is not None
                        and abs(rv - cur) > PA_MIN_CHANGE * max(abs(cur), 1e-9) and p_ not in sets)
                if take:
                    adopted[p_] = rv
                rows_.append(f"    {p_:18s} default {cur!s:>8}  basin {rv!s:>8}  -> {'ADOPTED' if take else 'kept'}")
            log(f"  parameter analysis: {n_used} HWMs used, LOO RMSE {ra.get('loo_rmse_ft', float('nan')):.2f} ft"
                + ("" if n_used >= PA_MIN_HWM else f" (< {PA_MIN_HWM}: nothing adopted)") + "\n" + "\n".join(rows_))
            json.dump({"mode": pa_mode, "n_hwm_used": n_used, "adopted": adopted, "rule":
                       f"whitelist {list(PA_ADOPT)}; adopted when >= {PA_MIN_HWM} HWMs used and the basin value differs "
                       f"by more than {PA_MIN_CHANGE:.0%}; sd_max and numerical settings are never changed"},
                      open(os.path.join(pa_dir, "adopted_parameters.json"), "w"), indent=2)
    elif pa_mode != "off":
        log(f"  parameter analysis skipped: {n_hwm} HWMs near the network (< {PA_MIN_HWM}); French Broad defaults kept")

    # Variogram
    vfile = ""
    if vmode == "borrow" or (vmode == "auto" and n_hwm < MIN_HWM_TO_FIT):
        vfile = BORROW_MODEL
        log(f"  variogram: BORROWED from the French Broad calibration ({n_hwm} HWMs here; "
            f"{MIN_HWM_TO_FIT} needed to fit a basin's own)")
    elif vmode not in ("auto", "fit"):
        vfile = os.path.abspath(vmode)
        log(f"  variogram: loaded from {vfile}")
    else:
        log("  variogram: fitted from this basin's HWMs")

    base = dict(stream=inp["streams"], xs=inp["xs"], hwm=inp["hwm"], structures=inp["structures"], dems=dem_layers,
                template="$segname_$objectid", variogram_file=vfile, drainage_area=da,
                fallback_variogram_file=BORROW_MODEL)
    base.update(adopted)
    base.update(sets)                    # explicit settings always win
    tiers =[t.strip() for t in a.tiers.split(",") if t.strip()]
    run_dir = os.path.join(work, f"{name}_withKriging_v5")
    lc_dir = os.path.join(work, f"{name}_withKriging_v5_LowConfidence")
    if a.profiles_only:
        run_v5(base, run_dir + "_profiles", "standard", True)
        log(f"Profiles-only run done: {run_dir}_profiles")
        return
    for t in tiers:
        run_v5(base, run_dir if t == "standard" else lc_dir, t, False)

    # Product
    product = f"{name}_HeleneWSE_v5_{datetime.date.today():%Y%m%d}"
    bj = os.path.join(work, f"{name}_product.json")
    json.dump({"basin": name, "version": "v5", "run_dir": run_dir,
               "lowconf_run_dir": lc_dir if "lowconf" in tiers else "", "kriging_script": KRIGING,
               "stream_source": inp["streams"].source(), "stream_gpkg": f"{name}_Stream_Centerlines.gpkg",
               "scripts": [os.path.abspath(__file__), MANAGER, os.path.join(PY, "Helene_Doc_Print.py")],
               "results_root": a.results_root, "product_name": product,
               "report_dir": pa_dir if os.path.isdir(pa_dir) else "",
               "label": f"{name} (v5, {datetime.date.today():%Y-%m-%d})",
               "carry_files": [da, os.path.join(work, "FlowAccumulation_100ft_cells.tif")],
               "method_docs": METHOD_DOCS}, open(bj, "w"), indent=2)
    env = dict(os.environ, HELENE_BASIN_JSON=bj)
    log("  organising the product ...")
    r = subprocess.run([sys.executable, MANAGER], env=env, capture_output=True, text=True)
    print(r.stdout[-3000:])
    if r.returncode not in (0, None) and "Done." not in r.stdout:
        print(r.stderr[-3000:])
    for d_ in DOCS:
        if os.path.isfile(d_):
            import shutil
            dst = os.path.join(a.results_root, product, "07_Documentation", os.path.basename(d_))
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(d_, dst)
    log(f"Done: {os.path.join(a.results_root, product)}")


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
