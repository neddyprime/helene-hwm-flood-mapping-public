r"""
Helene_Results_Manager.py

Organises one finished Helene_WSE_Kriging_v4 run into a product folder you can
follow, and loads it into QGIS with groups and styling.

WHAT IT DOES
  1. ORGANISE (copy; the run folder is never changed or deleted)
       <RESULTS_ROOT>\<PRODUCT_NAME>\
         README.md                   what is where, method, settings, key numbers
         01_Depth\                   Depth_<run>.tif + Depth_all_runs.vrt (seamless mosaic)
         02_WSE\                     WSE_<run>.tif   + WSE_all_runs.vrt
         03_Kriging_SD\              SD_<run>.tif    + SD_all_runs.vrt
         04_HWMs_and_Flags\          HWM_Residuals.gpkg, Profile_Flags.gpkg, HWM_beyond_margin.gpkg
         05_Tables\                  Path_Summary, Profiles, Structures, XS / structure assignment,
                                     variogram and run-settings files
         06_Long_Profiles\           one PNG per flow path (FIS 1%, Helene WSE +/- 2 SD, HWMs, flags)
         07_Documentation\           parameter-analysis report (figures, tables) + the scripts used
         08_QGIS\                    <PRODUCT_NAME>.qgz (standalone project) + .qml styles
         10_Input_Data\              FBR_Stream_Centerlines.gpkg (the network the run used)
         09_LowConfidence\           the same surface in HWM-sparse gaps (SD above the cutoff, between
                                     HWMs): 01_Depth / 02_WSE / 03_Kriging_SD, files *_LowConfidence_*
     Re-running is safe: files already copied (same size) are skipped.
     Overviews (.ovr) are built for every grid so the basin-wide mosaics draw fast.
  2. LOAD (in the QGIS console) into the CURRENT project as one group, placed
     directly above the 'DEM' group when there is one (below your vector layers):
         Helene WSE - <label>
           HWMs and flags         high-water marks (by how they were used) and profile flags
           Depth (ft)             seamless mosaic, standard depth ramp  [on]
              Depth by run        individual run grids                  [off]
           WSE (ft NAVD88)        seamless mosaic                       [off]
              WSE by run                                                [off]
           Kriging SD (ft)        seamless mosaic                       [off]
              SD by run                                                 [off]
     LowConfidence grids go in a SEPARATE group directly below it:
         Helene WSE LowConfidence - <label>
           Depth (ft) -- LowConfidence      [on, 75% opacity]  ... WSE, Kriging SD  [off]
     Re-running replaces those groups rather than adding second copies.

HOW TO RUN
  QGIS Python console:
     p = '<repository folder>/Helene_Results_Manager.py'
     exec(compile(Path(p).read_text(), p, 'exec'), {'__file__': p, '__name__': '__main__'})
  Headless (organise + project file only):
     <QGIS python> Helene_Results_Manager.py
"""
import os
import csv
import json
import math
import shutil
import datetime

from osgeo import gdal, ogr
from qgis.PyQt.QtGui import QColor
from qgis.core import (QgsApplication, QgsProject, QgsRasterLayer, QgsVectorLayer, QgsLayerTree,
                       QgsColorRampShader, QgsRasterShader, QgsSingleBandPseudoColorRenderer,
                       QgsMarkerSymbol, QgsRuleBasedRenderer, QgsCategorizedSymbolRenderer,
                       QgsRendererCategory, QgsLineSymbol, QgsSingleSymbolRenderer,
                       QgsCoordinateTransform, QgsReferencedRectangle)
from qgis.gui import QgsMapCanvas

gdal.UseExceptions()
ogr.UseExceptions()

# =============================================================================
# CONFIG
# =============================================================================
# Which product to build. Edit VERSION (or set the environment variable HELENE_VERSION) to
# switch between products; everything below follows from it.
VERSION = os.environ.get("HELENE_VERSION", "v4d")          # French Broad: "v4b", "v4c" or "v4d"; other basins: run Helene_WSE_Run_Basin.py
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals()
                else os.environ.get("HELENE_CODE_DIR", os.getcwd()))
import helene_paths as HP          # data folder, results folder, code folder (helene_settings.json)
_CODE = HP.CODE_DIR
# The French Broad run folders were archived on 2026-11-14 (generation A4). A re-run writes a new run folder; set
# HELENE_RUN_ROOT to choose where.
_RUNS = os.environ.get("HELENE_RUN_ROOT", os.path.join(HP.CATALOG, "Archive", "A4_Kriging_v1-v4d_2026-11"))
RUN_DIR = os.path.join(_RUNS, f"FBR_withKriging_{VERSION}")
# Optional second tier: the same surface in HWM-sparse gaps (SD above the cutoff), from a run made
# with tier = "lowconf". Its files are named *_LowConfidence_* and kept in their own folder and group.
LOWCONF_RUN_DIR = os.path.join(_RUNS, f"FBR_withKriging_{VERSION}_LowConfidence")
_HIST_A4 = os.path.join(HP.HISTORY_DIR, "A4_Kriging_v1-v4d_2026-11")   # v4 scripts (only for rebuilding v4 products)
KRIGING_SCRIPT = os.path.join(_HIST_A4, {"v4c": "Helene_WSE_Kriging_v4c.py",
                                         "v4d": "Helene_WSE_Kriging_v4d.py"}.get(VERSION, "Helene_WSE_Kriging_v4.py"))
# v4d: the medium-stream test report that justified it (copied to 07_Documentation/MediumStreams_Test).
MEDIUM_TEST_DIR = os.path.join(HP.DOCS_DIR, "MediumStreams_Test_20261112")
LOWCONF_DIR = "09_LowConfidence"
# Input data carried into the product (converted to single-file GeoPackages).
STREAM_SOURCE = HP.data("Inputs", "FrenchBroad", "FBR_V_E_Streamcntrlines_Network_Merge.shp")
INPUT_DIR = "10_Input_Data"
STREAM_GPKG = "FBR_Stream_Centerlines.gpkg"
REPORT_DIR = os.path.join(HP.DOCS_DIR, "Parameter_Analysis_FrenchBroad_20261112")
DOCS = [os.path.join(HP.DOCS_DIR, "Kriging_Concepts.md"),
        os.path.join(HP.DOCS_DIR, "Kriging_Concepts.pdf")]
SCRIPTS = [os.path.join(_CODE, "Helene_Doc_Print.py"),
           KRIGING_SCRIPT,
           os.path.join(_CODE, "Helene_Parameter_Analysis.py"),
           os.path.join(_HIST_A4, "Helene_DrainageArea_Test.py"),
           os.path.join(_CODE, "Helene_Results_Manager.py")] + (
          [os.path.join(_HIST_A4, "Helene_MediumStreams_Test.py")] if VERSION == "v4d" else [])
RESULTS_ROOT = HP.RESULTS_ROOT
# The v4d product folder was renamed _v5 on 2026-11-14 (v5 reproduces v4d exactly on the French Broad).
PRODUCT_NAME = f"FrenchBroad_HeleneWSE_{'v5' if VERSION == 'v4d' else VERSION}_20261112"
LABEL = f"French Broad ({VERSION}, 2026-11-12)"
# Carried over from the v4b product when building another version (drainage-area rasters and the
# drainage-area test that motivated v4c).
V4B_PRODUCT = os.path.join(HP.RESULTS_ROOT, "draft", "FrenchBroad_HeleneWSE_v4b_20261112")
# v4b and v4c were moved to Results\draft on 2026-11-14; rebuild them there.
if VERSION in ("v4b", "v4c"):
    RESULTS_ROOT = os.path.join(RESULTS_ROOT, "draft")
CARRY_OVER = [(os.path.join("10_Input_Data", "DrainageArea_100ft_sqmi.tif"), None),
              (os.path.join("10_Input_Data", "FlowAccumulation_100ft_cells.tif"), None),
              (os.path.join("07_Documentation", "DrainageArea_Test"), None)]
DEM_GROUP_NAME = "DEM"
BUILD_OVERVIEWS = True
LOAD_INTO_PROJECT = True       # in the QGIS console: add the group to the open project
NODATA = -9999.0

GRID_TYPES = [("Depth", "01_Depth", "Depth (ft)"),
              ("WSE", "02_WSE", "WSE (ft NAVD88)"),
              ("SD", "03_Kriging_SD", "Kriging SD (ft)")]
VECTORS = [("HWM_Residuals.gpkg", RUN_DIR), ("Profile_Flags.gpkg", RUN_DIR),
           ("HWM_beyond_margin.gpkg", REPORT_DIR), ("HWM_beyond_margin.csv", REPORT_DIR)]
TABLES = ["Path_Summary.csv", "Profiles.csv", "Structures.csv", "Structure_Assignment.csv", "XS_Assignment.csv",
          "Run_Grids.csv", "Variogram.csv", "Variogram_Model.json", "Nugget_Selection.csv",
          "Lateral_Selection.csv", "run_signature.json", "RUN_COMPLETE.json", "Variogram_Classes.csv",
          "Variogram_Class_Bins.json"]

CARRY_FILES = []        # extra input files copied to 10_Input_Data (basin mode: the drainage-area raster)
METHOD_DOCS = []        # folders copied to 07_Documentation (basin mode: the French Broad method tests)
BASIN = "French Broad"

# ---- Basin mode (Helene_WSE_Run_Basin.py) --------------------------------------------------
# The wrapper writes a small JSON and points HELENE_BASIN_JSON at it; every French Broad-specific
# path above is then replaced by the basin's own.
if os.environ.get("HELENE_BASIN_JSON"):
    _b = json.load(open(os.environ["HELENE_BASIN_JSON"], encoding="utf-8"))
    BASIN = _b["basin"]
    VERSION = _b.get("version", "v5")
    RUN_DIR, LOWCONF_RUN_DIR = _b["run_dir"], _b.get("lowconf_run_dir", "")
    KRIGING_SCRIPT = _b["kriging_script"]
    STREAM_SOURCE = _b.get("stream_source", "")
    STREAM_GPKG = _b.get("stream_gpkg", "Stream_Centerlines.gpkg")
    REPORT_DIR = _b.get("report_dir", "")
    SCRIPTS = [s for s in _b.get("scripts", []) if s] + [KRIGING_SCRIPT]
    RESULTS_ROOT = _b["results_root"]
    PRODUCT_NAME = _b["product_name"]
    LABEL = _b.get("label", f"{BASIN} ({VERSION})")
    CARRY_OVER = []
    CARRY_FILES = _b.get("carry_files", [])
    METHOD_DOCS = _b.get("method_docs", [])
    VECTORS = [("HWM_Residuals.gpkg", RUN_DIR), ("Profile_Flags.gpkg", RUN_DIR)]
    # No-FIS prototype (Helene_NoFIS_Run.py): a third tier on DEM-derived streams with no FIS study, extra
    # input layers (the DEM-derived streams) and documents [(source, path in the product)].
    MODELED_RUN_DIR = _b.get("modeled_run_dir", "")
    EXTRA_INPUT_LAYERS = _b.get("extra_input_layers", [])
    EXTRA_DOCS = _b.get("extra_docs", [])
    NOFIS = _b.get("nofis", {})

MODELED_RUN_DIR = globals().get("MODELED_RUN_DIR", "")
EXTRA_INPUT_LAYERS = globals().get("EXTRA_INPUT_LAYERS", [])
EXTRA_DOCS = globals().get("EXTRA_DOCS", [])
NOFIS = globals().get("NOFIS", {})
MODELED_DIR = "11_Modeled"
# Tiers after the main one: (file tag, run folder, product sub-folder, group label)
EXTRA_TIERS = [("_LowConfidence", LOWCONF_RUN_DIR, LOWCONF_DIR, "LowConfidence"),
               ("_Modeled", MODELED_RUN_DIR, MODELED_DIR, "Modeled (no FIS study)")]
TIER_DIRS = {t: d for t, _, d, _ in EXTRA_TIERS}

PRODUCT_DIR = os.path.join(RESULTS_ROOT, PRODUCT_NAME)


def _in_gui():
    try:
        from qgis.utils import iface as _if
        return _if is not None and _if.mainWindow() is not None
    except Exception:
        return False


# =============================================================================
# 1. ORGANISE
# =============================================================================
def _copy(src, dst):
    """Copy unless an identical-size copy is already there. Returns True if copied."""
    if os.path.isfile(dst) and os.path.getsize(dst) == os.path.getsize(src):
        return False
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copy2(src, dst)
    return True


def _grid_folder(sub, tag):
    """tag: '' (main tier), '_LowConfidence' or '_Modeled'."""
    return os.path.join(PRODUCT_DIR, TIER_DIRS[tag], sub) if tag else os.path.join(PRODUCT_DIR, sub)


def _organise_grids(src_dir, tag):
    """Copy one tier's run grids; returns ({prefix: [paths]}, number copied)."""
    grids, n_new = {}, 0
    for prefix, sub, _ in GRID_TYPES:
        files = sorted(f for f in os.listdir(src_dir) if f.lower().endswith(".tif") and f.startswith(prefix + tag + "_")
                       and (tag or not any(f"_{t}_" in f for t in ("LowConfidence", "Modeled"))))
        dst_dir = _grid_folder(sub, tag)
        for f in files:
            n_new += _copy(os.path.join(src_dir, f), os.path.join(dst_dir, f))
        grids[prefix] = [os.path.join(dst_dir, f) for f in files]
        print(f"  {os.path.relpath(dst_dir, PRODUCT_DIR):<32} {len(files)} grids")
    return grids, n_new


def _build_vrts(grids, tag):
    """Seamless mosaics (relative paths, so the product folder can be moved as a whole)."""
    vrts = {}
    for prefix, sub, _ in GRID_TYPES:
        if not grids.get(prefix):
            continue
        d_ = _grid_folder(sub, tag)
        vrt = os.path.join(d_, f"{prefix}{tag}_all_runs.vrt")
        cwd = os.getcwd()
        os.chdir(d_)
        try:
            ds = gdal.BuildVRT(os.path.basename(vrt), [os.path.basename(g) for g in grids[prefix]],
                               options=gdal.BuildVRTOptions(srcNodata=NODATA, VRTNodata=NODATA))
            ds = None
        finally:
            os.chdir(cwd)
        vrts[prefix] = vrt
    return vrts


def organise():
    if not os.path.isfile(os.path.join(RUN_DIR, "RUN_COMPLETE.json")):
        raise RuntimeError(f"{RUN_DIR} is not a completed run (no RUN_COMPLETE.json).")
    print(f"Organising {RUN_DIR}\n        -> {PRODUCT_DIR}")
    grids, n_new = _organise_grids(RUN_DIR, "")
    extra_grids = {}
    for tag, src_run, sub_dir, _ in EXTRA_TIERS:
        if src_run and os.path.isfile(os.path.join(src_run, "RUN_COMPLETE.json")):
            extra_grids[tag], n_ = _organise_grids(src_run, tag)
            n_new += n_
            for fn in (f"Run_Grids{tag}.csv", "run_signature.json"):
                src = os.path.join(src_run, fn)
                if os.path.isfile(src):
                    n_new += _copy(src, os.path.join(PRODUCT_DIR, sub_dir, fn))
        elif src_run:
            print(f"  (no completed run in {src_run}; the {tag[1:]} tier is skipped)")
    for src, rel in EXTRA_DOCS:
        if os.path.isfile(src):
            n_new += _copy(src, os.path.join(PRODUCT_DIR, rel))
    for fn, src_dir in VECTORS:
        src = os.path.join(src_dir, fn)
        if os.path.isfile(src):
            n_new += _copy(src, os.path.join(PRODUCT_DIR, "04_HWMs_and_Flags", fn))
    for fn in TABLES:
        src = os.path.join(RUN_DIR, fn)
        if os.path.isfile(src):
            n_new += _copy(src, os.path.join(PRODUCT_DIR, "05_Tables", fn))
    prof_src = os.path.join(RUN_DIR, "profiles")
    if os.path.isdir(prof_src):
        for f in os.listdir(prof_src):
            n_new += _copy(os.path.join(prof_src, f), os.path.join(PRODUCT_DIR, "06_Long_Profiles", f))
    for cf in CARRY_FILES:
        if os.path.isfile(cf):
            n_new += _copy(cf, os.path.join(PRODUCT_DIR, INPUT_DIR, os.path.basename(cf)))
    for md in METHOD_DOCS:
        if os.path.isdir(md):
            for root_, dirs_, files_ in os.walk(md):
                for fn_ in files_:
                    p_ = os.path.join(root_, fn_)
                    n_new += _copy(p_, os.path.join(PRODUCT_DIR, "07_Documentation", "Method_Tests_FrenchBroad",
                                                    os.path.basename(md), os.path.relpath(p_, md)))
    if REPORT_DIR and os.path.isdir(REPORT_DIR):
        dst_rep = os.path.join(PRODUCT_DIR, "07_Documentation", "Parameter_Analysis")
        for root, dirs, files in os.walk(REPORT_DIR):
            dirs[:] = [d for d in dirs if d != "_sweeps"]          # scratch runs, not documentation
            for f in files:
                if f.startswith("HWM_beyond_margin"):
                    continue
                rel = os.path.relpath(os.path.join(root, f), REPORT_DIR)
                n_new += _copy(os.path.join(root, f), os.path.join(dst_rep, rel))
    if CARRY_OVER and os.path.normcase(PRODUCT_DIR) != os.path.normcase(V4B_PRODUCT):
        for rel, _ in CARRY_OVER:
            src = os.path.join(V4B_PRODUCT, rel)
            if os.path.isfile(src):
                n_new += _copy(src, os.path.join(PRODUCT_DIR, rel))
            elif os.path.isdir(src):
                for root_, dirs_, files_ in os.walk(src):
                    dirs_[:] = [d for d in dirs_ if d != "_work"]
                    for fn_ in files_:
                        p_ = os.path.join(root_, fn_)
                        n_new += _copy(p_, os.path.join(PRODUCT_DIR, rel, os.path.relpath(p_, src)))
    if VERSION == "v4d" and os.path.isdir(MEDIUM_TEST_DIR):
        for root_, dirs_, files_ in os.walk(MEDIUM_TEST_DIR):
            for fn_ in files_:
                p_ = os.path.join(root_, fn_)
                n_new += _copy(p_, os.path.join(PRODUCT_DIR, "07_Documentation", "MediumStreams_Test",
                                                os.path.relpath(p_, MEDIUM_TEST_DIR)))
    for d_ in DOCS:
        if os.path.isfile(d_):
            n_new += _copy(d_, os.path.join(PRODUCT_DIR, "07_Documentation", os.path.basename(d_)))
    for s in SCRIPTS:
        if os.path.isfile(s):
            n_new += _copy(s, os.path.join(PRODUCT_DIR, "07_Documentation", "scripts", os.path.basename(s)))
    if STREAM_SOURCE and os.path.isfile(STREAM_SOURCE.split("|")[0]):
        dst = os.path.join(PRODUCT_DIR, INPUT_DIR, STREAM_GPKG)
        if not os.path.isfile(dst):
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            _lyr = [p_.split("=", 1)[1] for p_ in STREAM_SOURCE.split("|")[1:] if p_.startswith("layername=")]
            out = gdal.VectorTranslate(dst, STREAM_SOURCE.split("|")[0], options=gdal.VectorTranslateOptions(
                format="GPKG", layerName="stream_centerlines", layers=_lyr or None))
            out = None
            n_new += 1
            print(f"  {INPUT_DIR}\\{STREAM_GPKG} written from {STREAM_SOURCE}")
            for src_l, lname in EXTRA_INPUT_LAYERS:      # further layers into the same GeoPackage
                p_, l_ = src_l.split("|layername=")
                out = gdal.VectorTranslate(dst, p_, options=gdal.VectorTranslateOptions(
                    format="GPKG", accessMode="update", layerName=lname, layers=[l_]))
                out = None
                print(f"    + layer {lname} from {src_l}")
    print(f"  {n_new} file(s) copied (others already present). The run folders were not changed.")

    vrts = _build_vrts(grids, "")
    extra = {tag: (g_, _build_vrts(g_, tag)) for tag, g_ in extra_grids.items()}
    if BUILD_OVERVIEWS:
        gdal.SetConfigOption("COMPRESS_OVERVIEW", "LZW")
        n_ov = 0
        for prefix, _, _ in GRID_TYPES:
            for g in grids[prefix] + [p_ for g_, _ in extra.values() for p_ in g_.get(prefix, [])]:
                if os.path.isfile(g + ".ovr"):
                    continue
                ds = gdal.Open(g, gdal.GA_ReadOnly)            # read-only: overviews go to a .ovr file
                n = min(ds.RasterXSize, ds.RasterYSize)
                levels = [2 ** k for k in range(1, 8) if n // (2 ** k) >= 64]
                if levels:
                    ds.BuildOverviews("AVERAGE", levels)
                    n_ov += 1
                ds = None
        print(f"  overviews built for {n_ov} grid(s)")
    write_readme(grids, {t: g_ for t, (g_, _) in extra.items()})
    return grids, vrts, extra


def _hwm_stats(gpkg):
    ds = ogr.Open(gpkg)
    lyr = ds.GetLayer(0)
    errs, n, used, alth, far, alth_bad = [], 0, 0, 0, 0, 0
    for f in lyr:
        n += 1
        fl = f.GetField("flag") or ""
        if f.GetField("assoc") == "TOO_FAR":
            far += 1
        if fl.startswith("ALTH"):
            alth += 1
            alth_bad += fl.startswith("ALTH_ABOVE_SURFACE")
        if f.GetField("used"):
            used += 1
            e = f.GetField("loo_err")
            if e is not None:
                errs.append(float(e))
    ds = None
    rmse = math.sqrt(sum(e * e for e in errs) / len(errs)) if errs else float("nan")
    med = sorted(abs(e) for e in errs)[len(errs) // 2] if errs else float("nan")
    return dict(n=n, used=used, alth=alth, alth_bad=alth_bad, far=far, n_cv=len(errs), rmse=rmse, med=med)


def _acres(paths):
    acres = 0.0
    for g in paths:
        d = gdal.Open(g)
        a = d.GetRasterBand(1).ReadAsArray()
        acres += float((a > -9000).sum()) * abs(d.GetGeoTransform()[1] * d.GetGeoTransform()[5]) / 43560.0
        d = None
    return acres


def _sd_range(paths):
    lo, hi = math.inf, -math.inf
    for g in paths:
        d = gdal.Open(g)
        a = d.GetRasterBand(1).ReadAsArray()
        v = a[a > -9000]
        if v.size:
            lo, hi = min(lo, float(v.min())), max(hi, float(v.max()))
        d = None
    return lo, hi


def write_readme(grids, extra_grids=None):
    extra_grids = extra_grids or {}
    grids_lc = extra_grids.get("_LowConfidence")
    grids_md = extra_grids.get("_Modeled")
    sig = json.load(open(os.path.join(RUN_DIR, "run_signature.json"), encoding="utf-8"))
    vg = json.load(open(os.path.join(RUN_DIR, "Variogram_Model.json"), encoding="utf-8"))
    hs = _hwm_stats(os.path.join(RUN_DIR, "HWM_Residuals.gpkg"))
    flags = {}
    ds = ogr.Open(os.path.join(RUN_DIR, "Profile_Flags.gpkg"))
    for f in ds.GetLayer(0):
        flags[f.GetField("type")] = flags.get(f.GetField("type"), 0) + 1
    ds = None
    acres = _acres(grids.get("Depth", []))
    p = sig["params"]
    lc_lines = []
    if grids_lc and grids_lc.get("Depth"):
        lo, hi = _sd_range(grids_lc.get("SD", []))
        lc_lines = [
            "",
            "## LowConfidence tier (`09_LowConfidence`)",
            f"The main product maps only where the kriging SD is at most {p['sd_max']:g} ft. Long stretches between "
            "HWMs (on long rivers, gaps of several miles) exceed that in the middle and are blank there. "
            "The LowConfidence grids fill those gaps with the SAME surface -- FIS 1% profile + kriged residual, which "
            "relaxes toward the neighbouring HWMs' level -- only:",
            "* on paths with an FIS profile, BETWEEN the first and last HWM used on that path (never extrapolated "
            "past the outermost marks);",
            f"* where the SD exceeds {p['sd_max']:g} ft, so the two tiers tile without overlap.",
            f"* Area: **{_acres(grids_lc['Depth']):,.0f} acres** in {len(grids_lc['Depth'])} run grids; kriging SD "
            f"{lo:.1f}-{hi:.1f} ft. Read every LowConfidence cell together with its SD.",
            "Files are named `*_LowConfidence_*`; mosaics `*_LowConfidence_all_runs.vrt`. In QGIS they are a separate "
            "group, directly below the main one.",
        ]
    md_lines = []
    if grids_md and grids_md.get("Depth"):
        lo, hi = _sd_range(grids_md.get("SD", []))
        nf = NOFIS
        md_lines = [
            "",
            f"## Modeled tier: streams with no FIS study (`{MODELED_DIR}`) -- PROTOTYPE",
            "Streams draining at least " + f"{nf.get('min_da_sqmi', 1):g}" + " sq mi that have no FIS study were "
            "traced from the DEM and snapped to the 3 ft channel (`10_Input_Data`, layer `nofis_streams`). Their "
            "reference profile replaces the FIS 1% profile:",
            "* **channel**: DEM thalweg along the stream, median-filtered over 300 ft and then forced to rise "
            "upstream (least-squares isotonic fit), so one road fill or culvert does not lift the profile above it;",
            "* **+ expected Helene height above the channel** from drainage area, "
            "stage = bias * exp(a + b ln DA), fitted to every basin's HWMs (`07_Documentation/NoFIS_Prototype`);",
            "* the HWM residual is kriged along the stream exactly as on FIS streams, with the published variogram.",
            "Where a stream has no HWMs nearby the map is that reference profile alone, and the SD is the stage "
            "model's leave-basin-out RMSE for its drainage-area class (" + ", ".join(
                f"{k}: {v:.1f} ft" for k, v in nf.get("lbo_rmse_by_class", {}).items()) + "; classes 0/1/2 = "
            "< 22, 22-87, > 87 sq mi).",
            "* Floodplain reach on these streams is clip(200 * DA^0.2, 150, 600) ft from the channel, and no cell "
            "lower than 5 ft below the smoothed channel is mapped (stops spill into the next valley).",
            f"* Area: **{_acres(grids_md['Depth']):,.0f} acres** in {len(grids_md['Depth'])} run grids; SD "
            f"{lo:.1f}-{hi:.1f} ft. It covers only cells the main tier does not map, so the tiers do not overlap.",
        ] + ([
            f"* Test with the FIS profile hidden (Pigeon, leave-one-out RMSE at the same HWMs): small streams "
            f"{nf['hidden']['small_dem']:.2f} ft vs {nf['hidden']['small_fis']:.2f} ft with FIS; all streams "
            f"{nf['hidden']['all_dem']:.2f} vs {nf['hidden']['all_fis']:.2f} ft."] if nf.get("hidden") else []) + ([
            f"* HWMs on the new streams: {nf['hwm_dem']['n']}, leave-one-out RMSE {nf['hwm_dem']['loo_rmse_ft']:.2f} ft "
            f"(median |error| {nf['hwm_dem']['median_abs_ft']:.2f} ft); by stream: "
            + ", ".join(f"{k} {v}" for k, v in sorted(nf.get("hwm_dem_streams", {}).items(), key=lambda kv: -kv[1]))
            + "."] if nf.get("hwm_dem") else []) + [
            "* Caveats: the stage model is fitted where HWMs were surveyed, which leans toward the hardest-hit "
            "places, so modeled areas far from any HWM may run high; DEM-derived lines can miss the channel in "
            "culverted or braided reaches; reservoirs (e.g. Waterville Lake) show their pool as depth.",
            "Files are named `*_Modeled_*`; mosaics `*_Modeled_all_runs.vrt`; separate QGIS group below the others.",
        ]
    lines = [
        f"# Helene peak water surface -- {LABEL}",
        "",
        f"Organised {datetime.datetime.now():%Y-%m-%d %H:%M} from run folder `{RUN_DIR}` "
        f"(run signature `{sig.get('hash')}`). The run folder itself was not changed.",
        "",
        "## Method in one line",
        "Helene WSE(s) = FIS 1%-annual-chance profile(s) + a residual kriged along the stream from surveyed "
        "high-water marks; mapped where the DEM lies below that surface, hydraulically connected to the channel, "
        f"and the kriging SD is at most {p['sd_max']:g} ft. Depth = WSE - DEM. Full description: the docstring of "
        f"`07_Documentation/scripts/{os.path.basename(KRIGING_SCRIPT)}`"
        + ("; parameter justification: `07_Documentation/Parameter_Analysis/Parameter_Analysis.md`."
           if REPORT_DIR and os.path.isdir(REPORT_DIR) else "."),
        "",
    ] + ([
        f"## Method version 5 (calibrated on the French Broad, applied to {BASIN})",
        "v5 is the French Broad v4d method: one variogram per drainage-area class (< 22, 22-87, > 87 sq mi) and "
        "HWMs stationed with the same FIS cross-section field the map uses. The tests behind it are in "
        "`07_Documentation/Method_Tests_FrenchBroad`.",
        f"* Variogram for this basin: {vg.get('source', '?')}.",
        "* Drainage area: `10_Input_Data/" + (os.path.basename(CARRY_FILES[0]) if CARRY_FILES else "(none)")
        + "` (GRASS r.watershed on the basin DEMs at 100 ft; negative values mark cells whose catchment runs "
        "past the DEM edge, so their area is a lower bound).",
        "",
    ] if VERSION == "v5" else []) + ([
        "## Version 4c: one variogram per drainage-area class",
        "The drainage-area test (`07_Documentation/DrainageArea_Test`) found that Helene's offset above the 1% "
        "level grows with watershed size but varies more slowly along large rivers, so one pooled variogram "
        "overstated the SD on large rivers and understated it on small ones. v4c fits a variogram per class "
        "(drainage area < 22, 22-87, > 87 sq mi, from `10_Input_Data/DrainageArea_100ft_sqmi.tif`); every "
        "prediction uses the variogram of the class where it is made. Per-class models and their leave-one-out "
        "calibration: `05_Tables/Variogram_Classes.csv`. Everything else is identical to v4b.",
        "",
    ] if VERSION in ("v4c", "v4d") else []) + ([
        "## Version 4d: HWM stations consistent with the map",
        "v4d keeps v4c's variogram per drainage-area class and changes how HWMs are placed along the stream. "
        "v4c stationed each HWM by projecting it onto the centerline, while the map stations every floodplain "
        "cell from the FIS cross-sections (dog-legs included). v4d stations HWMs with the same cross-section field "
        "the map uses, and a mark at a confluence is used only on the river named on the mark. No new transects "
        "are generated. The medium-stream nugget fell from 1.70 to 0.25 ft², and at the stations the map uses "
        "the profile fits the HWMs better in every class. Tests and the rejected alternatives: "
        "`07_Documentation/MediumStreams_Test`.",
        "",
    ] if VERSION == "v4d" else []) + [
        "## Key numbers",
        f"* Wet area mapped: **{acres:,.0f} acres** in {len(grids.get('Depth', []))} run grids.",
        f"* HWMs in the input file: {hs['n']}; {hs['far']} lie in other basins or on unmapped streams and are ignored.",
        f"* HWMs used in the surface: {hs['used']}. Leave-one-out accuracy (each predicted from the others, "
        f"{hs['n_cv']} marks): RMSE **{hs['rmse']:.2f} ft**, median |error| {hs['med']:.2f} ft.",
        f"* 'At Least This High' marks, used as lower bounds: {hs['alth']} ({hs['alth_bad']} with the surface "
        f"clearly below them -- flagged ALTH_ABOVE_SURFACE).",
        f"* Variogram: gamma(h) = {vg['c0']:.3f} + {vg['b']:.4f} * h^{vg['a']:.2f} (ft^2, h in ft).",
        "* Profile flags: " + ", ".join(f"{k} {v}" for k, v in sorted(flags.items())) + ".",
        "",
        "## Folders",
        "| Folder | Contents |", "|---|---|",
        "| `01_Depth` | Depth (ft) per run grid; `Depth_all_runs.vrt` = seamless basin mosaic |",
        "| `02_WSE` | Water-surface elevation (ft NAVD88) per run grid + `WSE_all_runs.vrt` |",
        "| `03_Kriging_SD` | Kriging standard deviation (ft) of the WSE + `SD_all_runs.vrt` |",
        "| `04_HWMs_and_Flags` | `HWM_Residuals.gpkg` (every HWM: how it was used, residual, leave-one-out "
        "error, flag); `Profile_Flags.gpkg` (structure tests, discontinuities, outliers, backwater, ALTH checks)"
        + ("; `HWM_beyond_margin` (marks far outside their segment's floodplain, for review)"
           if any(f.startswith("HWM_beyond_margin") for f, _ in VECTORS
                  if os.path.isfile(os.path.join(_, f))) else "") + " |",
        "| `05_Tables` | Path_Summary, Profiles (station-by-station profile), Structures (every structure and its "
        "Helene test), XS / structure assignment, variogram and run settings |",
        "| `06_Long_Profiles` | One plot per flow path |",
        "| `07_Documentation` | `Kriging_Concepts.md/.pdf` (the method in two pages); "
        + ("`Parameter_Analysis/Parameter_Analysis.md/.pdf` (every parameter's justification; PDF is US Letter "
           "landscape); " if REPORT_DIR and os.path.isdir(REPORT_DIR) else "")
        + ("`NoFIS_Prototype` (stage model and tests for streams with no FIS study); " if EXTRA_DOCS else "")
        + "and the scripts that made this |",
        "| `08_QGIS` | Standalone QGIS project and layer styles (.qml) |",
        "| `09_LowConfidence` | The same surface in HWM-sparse gaps (SD above the cutoff): Depth / WSE / "
        "Kriging_SD grids named `*_LowConfidence_*` (see below) |",
    ] + ([f"| `{MODELED_DIR}` | PROTOTYPE: streams with no FIS study, DEM channel + stage model (see below) |"]
         if md_lines else []) + [
        f"| `{INPUT_DIR}` | `{STREAM_GPKG}`: the stream-centerline network the run used (copied from "
        f"`{STREAM_SOURCE}`); `DrainageArea_100ft_sqmi.tif` and `FlowAccumulation_100ft_cells.tif` (from the "
        "county DEMs, GRASS r.watershed; negative = lower bound at the DEM edge) |",
    ] + lc_lines + md_lines + [
        "",
        "## Run settings",
        "| Parameter | Value |", "|---|---|",
    ] + [f"| `{k}` | {v:g} |" if isinstance(v, (int, float)) else f"| `{k}` | `{v}` |" for k, v in p.items()] + [
        "",
        "## Inputs",
        f"* Streams: `{sig['stream']}`",
        f"* FIS cross-sections: `{sig['xs']}`",
        f"* High-water marks: `{sig['hwm']}`",
        "* Structures: " + (", ".join(f"`{s}`" for s in sig.get("structures", [])) or "none"),
        "* DEMs: " + ", ".join(f"`{d}`" for d in sig["dems"]),
    ]
    with open(os.path.join(PRODUCT_DIR, "README.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# =============================================================================
# 2. STYLES
# =============================================================================
def _ramp(items):
    fnc = QgsColorRampShader()
    fnc.setColorRampType(QgsColorRampShader.Interpolated)
    fnc.setColorRampItemList([QgsColorRampShader.ColorRampItem(v, QColor(*c), lab) for v, c, lab in items])
    sh = QgsRasterShader()
    sh.setRasterShaderFunction(fnc)
    return sh


def style_depth(layer):
    # Same fixed scale as Colorize_DepthLayers.py.
    sh = _ramp([(0.0, (247, 251, 255, 0), "0.0 ft (Dry)"), (0.5, (222, 235, 247, 255), "0.5 ft"),
                (2.0, (198, 219, 239, 255), "2.0 ft"), (5.0, (107, 174, 214, 255), "5.0 ft"),
                (10.0, (33, 113, 181, 255), "10.0 ft"), (15.0, (8, 48, 107, 255), "15.0+ ft")])
    layer.setRenderer(QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, sh))


def style_wse(layer, vmin, vmax):
    cols = [(68, 1, 84), (59, 82, 139), (33, 145, 140), (94, 201, 98), (253, 231, 37)]
    items = [(vmin + (vmax - vmin) * i / 4.0, c + (255,), f"{vmin + (vmax - vmin) * i / 4.0:,.0f} ft")
             for i, c in enumerate(cols)]
    layer.setRenderer(QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, _ramp(items)))
    layer.renderer().setOpacity(0.85)


def style_sd(layer, sd_max):
    sh = _ramp([(0.0, (26, 152, 80, 255), "0 ft"), (0.5 * sd_max, (217, 239, 139, 255), f"{0.5 * sd_max:g} ft"),
                (0.8 * sd_max, (254, 224, 139, 255), f"{0.8 * sd_max:g} ft"),
                (sd_max, (215, 48, 39, 255), f"{sd_max:g} ft (map cutoff)")])
    layer.setRenderer(QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, sh))


def _marker(shape, fill, size, outline="35,35,35", width="0.3"):
    return QgsMarkerSymbol.createSimple({"name": shape, "color": fill, "size": str(size),
                                         "outline_color": outline, "outline_width": width})


def style_hwms(layer):
    root = QgsRuleBasedRenderer.Rule(None)
    rules = [
        ("Used -- predicted within 2 ft", '"used" AND abs("loo_err") <= 2', _marker("circle", "26,150,65", 2.6), True),
        ("Used -- predicted off by > 2 ft", '"used" AND (abs("loo_err") > 2 OR "loo_err" IS NULL)',
         _marker("circle", "253,174,97", 2.8), True),
        ("Left out (outlier or review decision)", '"flag" LIKE \'HWM_OUTLIER (excluded)%\' OR "flag" LIKE \'LEFT_OUT_BY_REVIEW%\'', _marker("cross2", "215,25,28", 3.2,
                                                                             "215,25,28", "0.6"), True),
        ("ALTH -- surface clearly below the mark", '"flag" LIKE \'%ALTH_ABOVE_SURFACE%\'',
         _marker("triangle", "152,78,163", 3.6, "215,25,28", "0.6"), True),
        ("ALTH (At Least This High) -- lower bound", '"flag" LIKE \'ALTH (lower bound)%\'',
         _marker("triangle", "255,255,255,0", 3.0, "152,78,163", "0.5"), True),
        ("Not used (outside FIS reach, no profile)", 'NOT "used" AND "assoc" <> \'TOO_FAR\' '
         'AND "flag" NOT LIKE \'%ALTH%\' AND "flag" NOT LIKE \'HWM_OUTLIER (excluded)%\' AND "flag" NOT LIKE \'LEFT_OUT_BY_REVIEW%\'',
         _marker("circle", "150,150,150", 2.0), True),
        ("Other basins / unmapped streams (ignored)", '"assoc" = \'TOO_FAR\'',
         _marker("circle", "200,200,200", 1.4, "160,160,160", "0.2"), False),
    ]
    for label, expr, sym, active in rules:
        r = QgsRuleBasedRenderer.Rule(sym, 0, 0, expr, label)
        r.setActive(active)
        root.appendChild(r)
    layer.setRenderer(QgsRuleBasedRenderer(root))


FLAG_STYLE = {
    "STRUCTURE_STEP_HELENE": ("Structure: Helene step differs from the 1% model", "square", "215,25,28", 3.4),
    "STRUCTURE_STEP_FIS": ("Structure: Helene consistent with the 1% model", "square", "170,170,170", 2.2),
    "DISCONTINUITY_NO_STRUCTURE": ("Discontinuity with no structure", "diamond", "253,141,60", 3.4),
    "HWM_OUTLIER": ("HWM outlier", "cross2", "215,25,28", 3.0),
    "BACKWATER_FROM_RECEIVING": ("Backwater from receiving stream (upstream end)", "triangle", "49,130,189", 3.0),
    "ALTH_ABOVE_SURFACE": ("ALTH mark above the surface", "triangle", "152,78,163", 3.4),
    "PROFILE_REVERSAL": ("Profile reversal", "star", "231,41,138", 3.6),
    "ORIENTATION_SUSPECT": ("Orientation suspect", "star", "0,0,0", 3.6),
}


def style_streams(layer):
    sym = QgsLineSymbol.createSimple({"color": "31,120,180", "width": "0.5", "capstyle": "round",
                                      "joinstyle": "round"})
    layer.setRenderer(QgsSingleSymbolRenderer(sym))


def style_flags(layer):
    cats = []
    present = {f["type"] for f in layer.getFeatures()}
    for typ in [t for t in FLAG_STYLE if t in present] + sorted(present - set(FLAG_STYLE)):
        label, shape, fill, size = FLAG_STYLE.get(typ, (typ, "circle", "0,0,0", 2.5))
        cats.append(QgsRendererCategory(typ, _marker(shape, fill, size), label))
    layer.setRenderer(QgsCategorizedSymbolRenderer("type", cats))


# =============================================================================
# 3. LAYER TREE
# =============================================================================
def _slot(root):
    """Directly above the DEM group (below the vector layers above it); else the top."""
    dem = root.findGroup(DEM_GROUP_NAME)
    if dem is not None and dem.parent() is not None and QgsLayerTree.isGroup(dem.parent()):
        parent = dem.parent()
        for i, c in enumerate(parent.children()):
            if QgsLayerTree.isGroup(c) and c.name() == DEM_GROUP_NAME:
                return parent, i
    return root, 0


def _stats(path):
    ds = gdal.Open(path)
    mn, mx = ds.GetRasterBand(1).ComputeRasterMinMax(True)
    ds = None
    return mn, mx


def style_sd_lowconf(layer, sd_max, sd_hi):
    hi = max(sd_hi, sd_max + 0.5)
    sh = _ramp([(sd_max, (254, 224, 139, 255), f"{sd_max:g} ft (main-product cutoff)"),
                (sd_max + 0.5 * (hi - sd_max), (244, 109, 67, 255), f"{sd_max + 0.5 * (hi - sd_max):.1f} ft"),
                (hi, (165, 0, 38, 255), f"{hi:.1f} ft")])
    layer.setRenderer(QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, sh))


def _remove_group(project, name):
    root = project.layerTreeRoot()
    old = root.findGroup(name)
    if old is not None:
        for lyr in old.findLayers():
            project.removeMapLayer(lyr.layerId())
        (old.parent() or root).removeChildNode(old)


def _add_rasters(project, grp, grids, vrts, tag, wse_rng, sd_max, sd_hi, styles_dir):
    """tag: '' (main tier), '_LowConfidence' or '_Modeled'."""
    for prefix, sub, title in GRID_TYPES:
        if prefix not in vrts:
            continue
        g = grp.addGroup(title + (f" -- {tag[1:]}" if tag else ""))

        def styler(l, p=prefix):
            if p == "Depth":
                style_depth(l)
                if tag:
                    l.renderer().setOpacity(0.75 if tag == "_LowConfidence" else 0.6)
            elif p == "WSE":
                style_wse(l, *wse_rng)
            elif tag:
                style_sd_lowconf(l, sd_max, sd_hi)
            else:
                style_sd(l, sd_max)
        mos = QgsRasterLayer(vrts[prefix], f"{prefix}{tag} - all runs (mosaic)")
        styler(mos)
        mos.saveNamedStyle(os.path.join(styles_dir, f"{prefix}{tag}.qml"))
        project.addMapLayer(mos, False)
        g.addLayer(mos)
        g_by = g.addGroup(f"{prefix}{tag} by run")
        for path in grids[prefix]:
            l = QgsRasterLayer(path, os.path.splitext(os.path.basename(path))[0])
            styler(l)
            project.addMapLayer(l, False)
            g_by.addLayer(l)
        g_by.setItemVisibilityChecked(False)
        g_by.setExpanded(False)
        g.setItemVisibilityChecked(prefix == "Depth")
        g.setExpanded(prefix == "Depth")


def style_nofis_streams(layer):
    sym = QgsLineSymbol.createSimple({"color": "230,85,13", "width": "0.5", "penstyle": "dash",
                                      "capstyle": "round", "joinstyle": "round"})
    layer.setRenderer(QgsSingleSymbolRenderer(sym))


def build_group(project, grids, vrts, extra=None, place_above_dem=True):
    """extra: {tag: (grids, vrts)} for the LowConfidence / Modeled tiers present."""
    extra = extra or {}
    root = project.layerTreeRoot()
    name = f"Helene WSE - {LABEL}"
    tier_names = {t: f"Helene WSE {lab} - {LABEL}" for t, _, _, lab in EXTRA_TIERS}
    _remove_group(project, name)
    for n_ in tier_names.values():
        _remove_group(project, n_)
    parent, idx = _slot(root) if place_above_dem else (root, 0)
    grp = parent.insertGroup(idx, name)
    sd_max = json.load(open(os.path.join(RUN_DIR, "run_signature.json"), encoding="utf-8"))["params"]["sd_max"]
    styles_dir = os.path.join(PRODUCT_DIR, "08_QGIS")
    os.makedirs(styles_dir, exist_ok=True)
    wse_rng = _stats(vrts["WSE"]) if "WSE" in vrts else (0.0, 1.0)
    for _, v_ in extra.values():
        if "WSE" in v_:
            lo_, hi_ = _stats(v_["WSE"])
            wse_rng = (min(wse_rng[0], lo_), max(wse_rng[1], hi_))
    pos = idx + 1
    for tag, _, _, _ in EXTRA_TIERS:
        if tag not in extra:
            continue
        # Separate groups, directly BELOW the main one (still above the DEM group).
        g_x, v_x = extra[tag]
        g_t = parent.insertGroup(pos, tier_names[tag])
        pos += 1
        sd_hi = _stats(v_x["SD"])[1] if "SD" in v_x else sd_max + 2.0
        _add_rasters(project, g_t, g_x, v_x, tag, wse_rng, sd_max, sd_hi, styles_dir)

    g_vec = grp.addGroup("Streams, HWMs and flags")
    for fn, ln, title, styler, folder in (
            ("HWM_Residuals.gpkg", "HWM_Residuals", "High-water marks", style_hwms, "04_HWMs_and_Flags"),
            ("Profile_Flags.gpkg", "Profile_Flags", "Profile flags", style_flags, "04_HWMs_and_Flags"),
            (STREAM_GPKG, "nofis_streams", "Streams with no FIS study (from the DEM)", style_nofis_streams, INPUT_DIR),
            (STREAM_GPKG, "stream_centerlines", f"{BASIN} stream centerlines", style_streams, INPUT_DIR)):
        if ln == "nofis_streams" and not any(l_ == ln for _, l_ in EXTRA_INPUT_LAYERS):
            continue
        lyr = QgsVectorLayer(f"{os.path.join(PRODUCT_DIR, folder, fn)}|layername={ln}", title, "ogr")
        if lyr.isValid():
            styler(lyr)
            lyr.saveNamedStyle(os.path.join(styles_dir, f"{ln}.qml"))
            project.addMapLayer(lyr, False)
            g_vec.addLayer(lyr)
    _add_rasters(project, grp, grids, vrts, "", wse_rng, sd_max, sd_max, styles_dir)
    return grp


def stream_extent(crs, project):
    """Extent of the stream network in `crs`, with a 3% margin (None if the layer is missing)."""
    lyr = QgsVectorLayer(f"{os.path.join(PRODUCT_DIR, INPUT_DIR, STREAM_GPKG)}|layername=stream_centerlines",
                         "streams", "ogr")
    if not lyr.isValid():
        return None
    ext = lyr.extent()
    if lyr.crs() != crs:
        ext = QgsCoordinateTransform(lyr.crs(), crs, project).transformBoundingBox(ext)
    ext.scale(1.03)
    return ext


def write_project(grids, vrts, extra=None):
    """A standalone .qgz that opens straight onto this product (relative paths), zoomed to the
    stream network."""
    proj = QgsProject()
    crs = QgsRasterLayer(vrts["Depth"], "ref").crs()
    proj.setCrs(crs)
    proj.writeEntryBool("Paths", "/Absolute", False)
    build_group(proj, grids, vrts, extra, place_above_dem=False)
    ext = stream_extent(crs, proj)
    canvas = None
    if ext is not None:
        # (1) the project's default view extent ...
        proj.viewSettings().setDefaultViewExtent(QgsReferencedRectangle(ext, crs))
        # (2) ... and the saved map-canvas extent, which is what QGIS restores on open. A canvas
        # writes its <mapcanvas> element when the project it listens to is written.
        canvas = QgsMapCanvas()
        canvas.resize(1600, 1000)
        canvas.setDestinationCrs(crs)
        canvas.setExtent(ext)
        proj.writeProject.connect(canvas.writeProject)
    out = os.path.join(PRODUCT_DIR, "08_QGIS", f"{PRODUCT_NAME}.qgz")
    ok = proj.write(out)
    print(f"  QGIS project: {out}" + ("" if ok else "  (WRITE FAILED)")
          + (f"; opens zoomed to the stream network" if ext is not None else ""))
    if canvas is not None:
        proj.writeProject.disconnect(canvas.writeProject)
        canvas.deleteLater()
    proj.clear()


# =============================================================================
# RUN
# =============================================================================
def main():
    grids, vrts, extra = organise()
    write_project(grids, vrts, extra)
    if LOAD_INTO_PROJECT and _in_gui():
        build_group(QgsProject.instance(), grids, vrts, extra)
        print("  Loaded into the current project (above the 'DEM' group when present"
              + ("; " + " and ".join(t[1:] for t in extra) + " as separate groups just below" if extra else "") + ").")
        from qgis.utils import iface as _if
        cv = _if.mapCanvas()
        ext = stream_extent(cv.mapSettings().destinationCrs(), QgsProject.instance())
        if ext is not None:
            cv.setExtent(ext)
            cv.refresh()
    print(f"Done. Start with {os.path.join(PRODUCT_DIR, 'README.md')}")


if __name__ == "__main__" and QgsApplication.instance() is None:     # headless
    _APP = QgsApplication([], True)
    _APP.initQgis()
    main()
    import sys
    sys.stdout.flush()
    os._exit(0)
else:
    main()
