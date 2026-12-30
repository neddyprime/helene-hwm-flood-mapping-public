"""
Helene_WSE_Kriging_v5.py  (label "v5"; the French Broad v4d method, finalised for any basin)

Run it from the QGIS Python console (dialog), or -- for any basin -- with the wrapper
Helene_WSE_Run_Basin.py, which reads the inputs from a basin .qgz (see BASIN_QGZ_GUIDE.md).

WHAT v5 IS (history of the method on the French Broad, 2026-11-12):
  v4   FIS 1% profile + residual kriged along the stream from HWMs; spatial XS assignment,
       orientation checks, backwater bounded by the thalweg, surveyed structures, ALTH lower
       bounds, a LowConfidence tier for HWM-sparse gaps.
  v4c  ONE VARIOGRAM PER DRAINAGE-AREA CLASS (< 22, 22-87, > 87 sq mi): every kriging step uses
       the variogram of the class where it is made (docs: DrainageArea_Test).
  v4d  XS-CONSISTENT HWM STATIONS: HWMs are stationed with the same FIS cross-section field the
       map uses (dog-legs included, linear between XS; no new transects), falling back to the
       centerline projection where the field is undefined or disagrees by > XS_STATION_MAX_SHIFT.
       CONFLUENCE MARKS ON ONE RIVER: a mark whose stream name matches a nearby path is used on
       that river only, so no residual is ever compared across rivers (docs: MediumStreams_Test).
  v5   = v4d, cleaned up: the rejected test options are removed, and a saved model
       (Variogram_Model.json with "classes") can be LOADED, so a basin with few HWMs can
       borrow the variograms calibrated on a well-surveyed basin (the wrapper does this
       automatically when a basin has too few HWMs to fit its own).

SAME METHOD as v1. v2 only changes how the work is organised, so that it
runs on watersheds much larger than the Swannanoa without exhausting memory
or losing hours of work:

  * LOCAL KRIGING. Each prediction uses the K HWMs nearest along the stream
    (default 50) instead of every HWM on the path, solved in batches; the
    leave-one-out cross-validation does the same. Cost grows linearly with
    the number of HWMs instead of with its cube. With a power variogram,
    distant HWMs carry almost no weight, so results are practically
    identical where K covers the local data.
  * VARIOGRAM: FIT ONCE, REUSE. Every run writes the model it used to
    Variogram_Model.json. A later run can LOAD that file instead of
    refitting, so surfaces are reproducible and comparable across runs and
    watersheds and don't shift when HWMs are added. The console and
    Path_Summary.csv record which model was used.
  * NUGGET BY CROSS-VALIDATION. The robust variogram fit keeps its slope and
    exponent, but the microscale nugget (variance between neighbouring HWMs
    beyond their quality-rated error) is chosen from a candidate list by the
    leave-one-out log score (mean negative log predictive density), after
    screening out HWMs with |z| > 4. The candidates and scores are written to
    Nugget_Selection.csv and Variogram_Model.json.
  * MEMORY-BUDGET WINDOWS. A segment is mapped in one window (its bounding
    box + floodplain reach on all sides) unless that window would exceed
    the cell budget (default 60 M cells, ~3-4 GB peak); then it is split
    into equal pieces along the channel until each piece fits. Narrow
    valleys keep long pieces; wide valleys get shorter ones. Splitting
    doesn't change the hydraulics: the WSE comes from the whole-path
    profile and each window still extends a full floodplain reach.
  * RESUMABLE. Each piece's grids are written as soon as they are done,
    with a .done marker. Re-running into the SAME output folder with the
    same inputs and parameters skips finished pieces; a folder holding a run
    with different inputs is refused rather than mixed.
  * TILED RUN GRIDS. A connected run whose grid would exceed the run-size
    limit (default 400 M cells) is written as tiles <run>_Txx_yy.tif
    (only tiles that contain data).

Builds the Hurricane Helene peak water surface (WSE), depth, and prediction
uncertainty for a stream network from first principles, with ONE rule that
can be stated and defended:

    Helene WSE(s) = FIS 1% WSE(s) + r(s)

  s     station along a continuous flow path (ft upstream of its mouth),
        measured on the network's own centerlines -- not FIS STREAM_STN,
        which restarts between separate studies (DTL / LOMR / redelineation).
  FIS   the effective-FIS 1%-annual-chance profile (WSEL1PCT at the FIS
        cross-sections). It supplies the SHAPE: slope, and the steps at
        bridges and culverts that the HEC-RAS model already resolves.
  r(s)  the Helene-minus-FIS residual, estimated from the surveyed HWMs by
        ordinary kriging along the stream (1-D, along-channel distance),
        with each HWM's measurement error set from its quality rating.
        Kriging minimises prediction error; it does not force the surface
        through every HWM, so a Poor HWM pulls less than an Excellent one.

WHAT IS DONE, IN ORDER

 1. Flow paths. Network segments sharing a stream name (normalised:
    'dtl_reems_crk_upper_cl.shp' = 'Reems1' = 'Reems Creek') are merged
    into continuous paths. FIS cross-sections are tied to the path their
    line CROSSES (names only break ties between several crossed paths;
    every assignment is listed in XS_Assignment.csv). Each path is
    oriented downstream by its FIS profile (least-squares slope of the 1%
    WSE), else by the DEM (lower end = mouth), else by which end meets
    another path. A path whose HWMs fall going upstream is flagged
    ORIENTATION_SUSPECT.
 2. HWM association. Same rules as Segment_Best_WSE_Selector.py: the
    nearest centerline, within a per-segment distance derived from the FIS
    cross-sections (1.5 x widest XS reach). A mark whose Stream name
    matches a nearby segment (within 1.5 x the nearest distance) moves to
    it and also counts for the nearest one (confluences).
 3. Residuals. r_i = HWM_i - FIS(s_i) for every HWM inside the path's FIS
    reach. Measurement error sigma_i from HWM quality (USGS ratings):
    Excellent 0.05, Good 0.10, Fair 0.20, Poor 1.36 (raised from 0.40 by
    maximum likelihood on the French Broad), Very Poor 0.80 ft; anything
    else 0.40 ft. 'At Least This High' (ALTH) marks are lower bounds, not
    measurements: they stay out of the variogram and kriging and are checked
    against the finished surface (ALTH_ABOVE_SURFACE when the surface falls
    below one by more than z_flag x its uncertainty). HWMs beyond every
    segment's matching distance (other basins, unmapped streams) are ignored.
 4. Variogram. Fitted once from all same-path residual pairs (robust
    Cressie-Hawkins estimator): gamma(h) = c0 + b * h^a. The part of c0
    beyond the HWMs' own error is microscale variation.
 5. Structures. Inferred from the FIS profile: adjacent cross-sections
    closer than 300 ft whose 1% WSE rises by more than 5x the path's
    typical slope (and at least 0.5 ft) -- the HEC-RAS signature of a
    bridge, culvert or weir. The FIS step is always kept (it is in FIS(s)).
    Then each structure with HWMs on both sides is TESTED: the residual
    just downstream (kriged from downstream HWMs only) is compared with the
    residual just upstream (upstream HWMs only):
        z = (r_up - r_dn) / sqrt(var_up + var_dn)
      |z| <= 3  STRUCTURE_STEP_FIS     Helene behaved like the 1% model.
      |z| >  3  STRUCTURE_STEP_HELENE  a real-world effect the steady 1%
                                       model lacks (debris blockage,
                                       overtopping, failure). The residual
                                       field is SPLIT there.
 6. Kriging per domain (between splits), leave-one-out cross-validation:
    each HWM predicted from the others, z = error / predicted SD.
      |z| > 3   HWM_OUTLIER (|z| > 4 with >= 3 HWMs: excluded and re-kriged)
    Consecutive HWMs whose residuals jump beyond their combined uncertainty
    with NO structure between them -> DISCONTINUITY_NO_STRUCTURE
    (landslide / debris dam, avulsion, or HWM error). Flagged for review,
    never split automatically.
    A modelled surface that rises going downstream outside a structure
    -> PROFILE_REVERSAL.
 7. Confluences. A tributary's surface may not fall below the receiving
    stream's surface at the junction: that backwater level is carried up
    the tributary until it meets the tributary's own profile (or, where the
    tributary has no prediction, until its FIS bed rises above it), and
    never past the point where the tributary's DEM thalweg reaches it.
 8. Paths with HWMs but no FIS profile: the same kriging on HWM - DEM
    thalweg (thalweg made monotone downstream). Labelled LOW_CONFIDENCE.
    Paths with neither FIS nor HWMs are not mapped.
 9. Mapping. Station is carried across the floodplain along the FIS
    cross-section orientation (linear between cross-sections; nearest
    centerline point beyond their ends). WSE and SD follow the station.
    Cells are wet where DEM < WSE AND hydraulically connected to the
    channel, kept only where kriging SD <= 2.0 ft (about the method's own
    cross-validated RMSE), and only where the cell's
    nearest centerline belongs to this segment. Depth = WSE - DEM (county
    DEMs mosaicked). Adjacent mapped segments are joined into one grid per
    connected run, named after the run's most downstream segment.

OUTPUTS (new output folder; nothing existing is touched)
  WSE_<run>.tif, Depth_<run>.tif, SD_<run>.tif   per connected run
  HWM_Residuals.gpkg      every HWM: path, station, FIS, residual, LOO
                          prediction / error / z, sigma, used, flag
  Profile_Flags.gpkg      every structure test and anomaly, as points
  Profiles.csv            path x station: FIS, residual, SD, WSE, domain
  Path_Summary.csv        per path: data, structures, LOO accuracy, flags
  Variogram.csv           fitted model and empirical bins
  profiles/<path>.png     long-profile plot per path (FIS, Helene +/- 2 SD,
                          HWMs, structures, flags)

Written for QGIS 3.44 (Python 3.12, GDAL 3.12, NumPy 2.4, SciPy 1.17).
"""
import os
import re
import csv
import json
import math
import hashlib
import datetime
from collections import defaultdict

import numpy as np
from osgeo import gdal
from scipy.spatial import cKDTree
from scipy.interpolate import LinearNDInterpolator
from scipy import ndimage

from qgis.PyQt.QtCore import Qt, QVariant, QCoreApplication
from qgis.PyQt.QtGui import QColor
from qgis.PyQt.QtWidgets import (QDialog, QVBoxLayout, QFormLayout, QComboBox, QLineEdit,
                                 QDialogButtonBox, QPushButton, QFileDialog, QHBoxLayout,
                                 QLabel, QCheckBox, QListWidget, QListWidgetItem,
                                 QProgressDialog, QMessageBox, QGroupBox, QScrollArea, QWidget)
from qgis.core import (QgsProject, QgsVectorLayer, QgsRasterLayer, QgsWkbTypes, QgsGeometry,
                       QgsPointXY, QgsRectangle, QgsCoordinateTransform, QgsFeature, QgsField,
                       QgsFields, QgsVectorFileWriter, QgsColorRampShader, QgsRasterShader,
                       QgsSingleBandPseudoColorRenderer, QgsUnitTypes, QgsLayerTree)
from qgis.utils import iface

gdal.UseExceptions()

# =============================================================================
# CONFIGURATION (numeric values are also editable in the dialog)
# =============================================================================
DEFAULT_STREAM_SOURCE = ""        # paths first shown in the dialog; empty: choose the layers there
DEFAULT_XS_SOURCE = ""
DEFAULT_HWM_SOURCE = ""
DEFAULT_NAME_TEMPLATE = "$segname_$objectid"
DEM_GROUP_NAME = "DEM"            # layer-tree group whose rasters are pre-ticked as DEMs

# USGS survey ratings; 'poor' raised to 1.36 ft by maximum likelihood on the French Broad
# leave-one-out errors (90% interval 1.0-2.2 ft lies above the 0.40 rating; see
# docs/Parameter_Analysis_FrenchBroad_20261112). 'ALTH' (At Least This High) marks are
# LOWER BOUNDS, not measurements: they are kept out of the kriging and checked against the
# surface instead (ALTH_QUALITY below).
QUALITY_SIGMA = {"excellent": 0.05, "good": 0.10, "fair": 0.20, "poor": 1.36, "very poor": 0.80}
DEFAULT_QUALITY_SIGMA = 0.40
# v5.1: the stated accuracy (0.05, 0.10, 0.20 ft) is read as a 95% confidence interval, so SD = accuracy / 1.96. 'Very poor'
# has no stated upper limit and 'poor' marks scatter more than their rating, so both share one SD estimated from the data.
QUALITY_SIGMA_SETS = {"v5": QUALITY_SIGMA,
                      "v5.1": {"excellent": 0.026, "good": 0.051, "fair": 0.102, "poor": 1.0, "very poor": 1.0}}
ALTH_QUALITY = ("alth", "at least this high")

# Defaults set by Helene_Parameter_Analysis.py on the French Broad basin (2026-11-12; report in
# docs/Parameter_Analysis_FrenchBroad_20261112). Each value's rule is in that report.
DEFAULTS = {
    "sd_max": 2.0,            # ft: map only where kriging SD <= this (= leave-one-out RMSE rounded to 0.5 ft:
                              # 2.02 ft on the French Broad with these defaults and ALTH marks as lower bounds)
    "z_flag": 3.0,            # |z| beyond this is flagged (~1 false flag per dataset)
    "z_exclude": 4.0,         # |LOO z| beyond this excludes an HWM (domains with >= 3 HWMs)
    "struct_gap": 300.0,      # ft: max XS spacing for an inferred structure
    "struct_ratio": 3.0,      # x typical path slope (F1 vs surveyed structures flat from 2 to 3)
    "struct_min_drop": 0.5,   # ft
    "struct_test_dist": 5000.0,  # ft: HWMs this close on each side test a structure (z stays calibrated)
    "reversal_tol": 1.7,      # ft: 1.96 * sqrt(2) * sqrt(nugget)
    "junction_snap": 180.0,   # ft: tributary mouth to receiving centerline (2 x largest real mouth gap)
    "xs_match_margin": 1.5,   # HWM scoring distance = this x widest XS reach of the segment (rule: 1.25)
    "xs_cap_margin": 2.0,     # floodplain cap = this x widest XS reach
    "name_ratio": 1.2,        # name-aware HWM move: same-named segment within this x nearest
    "profile_step": 25.0,     # ft between profile prediction stations (99th pct error < 0.01 ft)
    "max_lag": 5000.0,        # ft: residual pairs used to fit the variogram
    "krige_k": 15,            # HWMs per local kriging neighbourhood (along the stream)
    "max_window_mcells": 100.0,  # million cells per mapping window (10% of 68 GB RAM at ~65 B/cell)
    "max_run_mcells": 400.0,  # million cells per run grid before it is tiled
    "min_piece_ft": 1400.0,   # never split a segment into pieces shorter than this (~ median cap)
    "nugget_cv": 1,           # 1 = choose the microscale nugget by leave-one-out log score (see below)
    "borrow_calibrate": 1,    # 1 = a LOADED (borrowed) variogram is scaled to this basin's HWMs by LOO log score
    "lateral": 0,             # 1 = fit the cross-valley uncertainty term (c * distance) by LOO log score. Off since v5.1: it gained almost nothing
                              # and left cells far from the channel out of both map levels (v5 maps: always zero).
    "xs_station": 1,          # station HWMs with the map's XS field (0 = centerline projection, as v4c)
    "confluence_both": 0,     # 0 = a name-matched mark is used on its own river only (1 = as v4c)
    "unmapped_stream_ft": 1000.0,  # ft: a mark named for a stream that is NOT in the network (no centerline or XS
                              # of that name) and farther than this from every centerline is on an unmapped side
                              # creek and is not used (0 = off). Added 2026-11-14 after a Bearwallow Branch mark
                              # (+83 ft, 1640 ft from Little Crabtree Creek) raised a Nolichucky surface by 85 ft.
    # Streams with no FIS study (prototype, 2026-11-14; Helene_Stage_Calibration.py). Both off by default.
    "trend_mode": "fis",      # "fis" = FIS 1% profile where there is one (v5); "dem" = ignore FIS WSE and use the
                              # DEM trend on every path (the hidden-FIS test)
    "stage_model": "",        # JSON {a, b, bias}: the DEM trend becomes thalweg + bias*exp(a + b*ln DA) instead of
                              # the bare thalweg -- the Helene stage expected from drainage area, fitted to the HWMs
                              # of the other basins
    "thalweg_smooth_ft": 0.0,  # ft: > 0 = the DEM trend's thalweg is median-filtered over this window and then
                              # made monotone by least squares (isotonic) instead of a running maximum, so a road
                              # fill over a culvert no longer lifts the whole profile upstream (0 = running max, v5)
    "dem_floor_ft": 0.0,      # ft: > 0 = on DEM-trend paths, ground more than this below the smoothed channel is
                              # never wet (stops spill from a steep channel into a lower, neighbouring valley)
    # v5.1 (2026-12-29). Off by default, so a run without them reproduces v5.
    "sigma_set": "v5",        # HWM error SDs by survey rating: "v5" or "v5.1" (QUALITY_SIGMA_SETS)
    "auto_exclude": 1,        # 1 = v5: the worst mark of a section with |z| > z_exclude is left out; 0 = such marks are only
                              # flagged, and only a person's decision (decisions_file) leaves a mark out
    "hwm_rule": None,         # creeks with no flood study: {hwm id: "fis" = keep on a studied stream | "drop" = hold out}
    "n_fis_segments": 0,      # creeks with no flood study: stream lines with a feature id above this are not in the FIS
    "fill_strips": 0,         # 1 = the lower-confidence tier also covers the profile step where it meets the standard tier
                              # (v5 left that step, up to 25 ft of river, unmapped in both)
    "pool_marks": 1,          # 1 = v5.2: marks inside a confluence backwater pool are also kriged with the marks of the receiving
                              # stream, at the junction, because the pool shows that stream's level; 0 = as in v5.1
    "holdout_file": "",       # text file of HWM ids, one per line, withheld for a test: they shape neither the variogram nor the surface
                              # and are compared with the finished surface (release_v52/holdout_test.py). "" = off
    "decisions_file": "",     # CSV of a person's decisions: cross-sections and HWMs to keep or leave out, with reasons
    "xs_screen_ft": 0.0,      # ft: > 0 = flag cross-sections that look attached to the wrong stream (screen_xs). Flags are
                              # written to XS_Review.csv and the run finishes; only decisions_file leaves one out (v5.1: 1000)
    "nofis_reach": "",        # "" = off; [c, e, min, max]: a segment with no cross-section gets reach
                              # clip(c * DA^e, min, max) ft (FIS small-stream half-widths: ~200 * DA^0.2)
}
# Microscale nugget candidates (ft^2), added on top of each HWM's own error
# variance. Chosen by leave-one-out log score: the proper scoring rule that
# rewards both accuracy and honest uncertainty. On the Swannanoa the robust
# variogram fit drove the nugget to 0 (the thinnest short-lag bin dominates
# the fit), which made the SD dip sharply to ~0.4 ft at every HWM station --
# narrower than the ~0.8 ft scatter actually seen between neighbouring marks.
NUGGET_CANDIDATES = (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0)
BORROW_SCALE_CANDIDATES = (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0)
NODATA = -9999.0
XS_CENTRAL_FRACTION = 0.25   # an XS crossing only paths with other names is kept if the crossing is within
                             # this fraction of the XS length from its middle (an XS describes the channel
                             # near its centre; a crossing out at its end is another stream in its floodplain)
ORIENT_END_FT = 300.0        # ft of channel at each end whose median DEM thalweg orients a path without FIS
ORIENT_MIN_RELIEF = 2.0      # ft: ends must differ by at least this for the DEM to decide
POOL_MARGIN = 1.8          # ft: see the backwater step
THALWEG_STEP = 25.0          # ft between DEM thalweg samples (trend and backwater limit)

# Mapped hydraulic structures (optional input; e.g. FIRM database V_E_STRUC / S_STRUCT).
STRUCT_ID_FIELDS = ("struc_id", "struct_id", "v_struc_id")
STRUCT_TYPE_FIELDS = ("struct_lid", "struct_typ", "struct_type")
STRUCT_TEXT_FIELDS = ("comments", "struc_desc", "struct_nm", "roadnm")
STRUCT_TYPE_CODES = {"1040": "Bridge", "1120": "Culvert", "1150": "Dam", "1250": "Footbridge"}
# Drainage-area classes for the variogram (sq mi). Breaks = the terciles of the French Broad
# HWMs' drainage areas (docs: DrainageArea_Test): small < 22, medium 22-87, large > 87 sq mi.
DA_CLASS_BREAKS = (22.0, 87.0)
DA_SNAP_FT = 250.0          # a station's drainage area = largest accumulation within this distance (the channel)
DA_STEP_FT = 200.0          # ft between drainage-area samples along each path
DA_MIN_PAIRS = 150          # a class needs this many HWM pairs (<= max_lag) for its own variogram
DEFAULT_DRAINAGE_AREA = ""  # no default: give the basin's raster (the wrapper makes one from the DEMs)
XS_STATION_WINDOW = 3000.0   # ft: XS within this many ft (centerline station) build an HWM's station field
XS_STATION_MAX_SHIFT = 1500.0  # ft: larger XS-vs-centerline disagreement -> keep the centerline station
NEAR_CHANNEL_FT = 150.0     # ft: 'near-channel' HWMs, reported separately in the class calibration
STRUCT_SNAP_FT = 50.0      # a structure that does not cross a centerline counts if its middle is this close
STRUCT_HALF_WIDTH = 50.0     # ft each side of a structure when no bracketing FIS XS pair is close by
OWNERSHIP_SAMPLE_STEP = 10.0
NODE_SNAP_TOLERANCE = 2.0
GTIFF_OPTIONS = ["COMPRESS=LZW", "PREDICTOR=3", "TILED=YES", "BLOCKXSIZE=256", "BLOCKYSIZE=256",
                 "SPARSE_OK=TRUE", "BIGTIFF=IF_SAFER"]

SEG_NAME_FIELDS = ("segname", "wtr_nm", "stream", "name")
XS_NAME_FIELDS = ("wtr_nm", "segname", "stream")
XS_WSE_FIELDS = ("wsel1pct", "wsel_reg", "wsel")
XS_BED_FIELDS = ("bed_elev", "strmbed_el")
HWM_ELEV_FIELDS = ("hwm_elevat", "hwm_elevation__ft_", "hwm_elevation", "elev_ft", "elevation")
HWM_STREAM_FIELDS = ("stream", "stream_nam", "streamname")
HWM_QUALITY_FIELDS = ("hwm_qualit", "hwm_quality", "quality")
HWM_ID_FIELDS = ("hwm_id", "id")

# Name normalisation (v4). Centerline names in merged county networks are often
# file-derived ('dtl_reems_crk_upper_cl.shp', 'Reems1', 'FBR_LMR', 'French Broad
# Redelineation') while FIS cross-sections carry the clean water name ('Reems
# Creek'). Names are reduced to a core: study/file qualifiers dropped,
# abbreviations expanded, generic water-body words dropped, digits dropped
# (except a tributary number). Both of those examples reduce to 'reems' /
# 'frenchbroad'. Names only label and break ties; cross-sections are tied to
# centerlines by geometry.
NAME_QUALIFIER_WORDS = {"dtl", "lds", "rdl", "redel", "redelineation", "redelin", "lomr", "lmr", "upper", "lower",
                        "reach", "segment", "sec", "section", "cl", "shp", "study", "the", "of", "to", "and"}
NAME_ABBREVIATIONS = {"crk": "creek", "ck": "creek", "rvr": "river", "riv": "river", "br": "branch",
                      "bch": "branch", "brnch": "branch", "fk": "fork", "frk": "fork", "mtn": "mountain",
                      "fr": "french", "fbr": "french broad river", "trb": "trib"}
DIRECTION_LETTERS = {"n": "north", "s": "south", "e": "east", "w": "west"}
GENERIC_WATER_WORDS = {"creek", "river", "branch", "brook", "run", "stream"}
STREAM_NAME_ALIASES = {"tom": "tomahawk", "fc": "flat", "beeree": "beetree"}


import time as _time
TIMING = {}           # step -> [seconds, cells]; printed after mapping
CONTEXT = {}          # filled after the profile stage, for Helene_Parameter_Analysis.py


def _clock():
    return _time.perf_counter()


def _tick(step, t0, cells=0):
    rec = TIMING.setdefault(step, [0.0, 0])
    rec[0] += _time.perf_counter() - t0
    rec[1] += int(cells)


# =============================================================================
# NAMES
# =============================================================================
def sanitize_name(text):
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text))
    text = re.sub(r"_?-_?", "-", text)
    return re.sub(r"_+", "_", text).strip("_.-") or "unnamed"


def _field_value_text(feat, field_name):
    if field_name is None:
        return str(feat.id())
    val = feat.attribute(field_name)
    if val is None or str(val).upper() == "NULL" or str(val).strip() == "":
        return "NA"
    if isinstance(val, float) and val.is_integer():
        val = int(val)
    return str(val).strip()


def expand_name_template(template, feat, field_names):
    by_lower = {n.lower(): n for n in field_names}
    longest = sorted(field_names, key=len, reverse=True)
    out, unknown, i = [], [], 0
    while i < len(template):
        ch = template[i]
        if ch == "{":
            j = template.find("}", i)
            if j > i:
                k = template[i + 1:j].strip()
                if k.lower() in by_lower:
                    out.append(_field_value_text(feat, by_lower[k.lower()]))
                elif k.lower() == "fid":
                    out.append(_field_value_text(feat, None))
                else:
                    unknown.append(k)
                    out.append(k)
                i = j + 1
                continue
        if ch == "$":
            rest = template[i + 1:].lower()
            m = next((n for n in longest if rest.startswith(n.lower())), None)
            if m:
                out.append(_field_value_text(feat, m))
                i += 1 + len(m)
                continue
            if rest.startswith("fid"):
                out.append(_field_value_text(feat, None))
                i += 4
                continue
            mm = re.match(r"[A-Za-z0-9_]+", template[i + 1:])
            if mm:
                unknown.append(mm.group(0))
            i += 1
            continue
        out.append(ch)
        i += 1
    return sanitize_name("".join(out)), unknown


def _name_tokens(name):
    if name is None or str(name).strip() == "" or str(name).upper() == "NULL":
        return []
    s = re.sub(r"\(.*?\)", " ", str(name).lower())
    raw = re.findall(r"[a-z]+|\d+", s)
    toks = []
    for i, t in enumerate(raw):
        if t.startswith("tributar"):
            t = "trib"
        elif t in DIRECTION_LETTERS and i + 1 < len(raw) and raw[i + 1] in ("fork", "fk", "frk", "prong"):
            t = DIRECTION_LETTERS[t]
        toks.extend(NAME_ABBREVIATIONS.get(t, t).split())
    return [t for t in toks if t not in NAME_QUALIFIER_WORDS]


def _name_core(name):
    """(core letters, has 'trib', trib number) -- see NAME_* above."""
    toks = _name_tokens(name)
    num = next((toks[i + 1] for i, t in enumerate(toks[:-1]) if t == "trib" and toks[i + 1].isdigit()), "")
    core = "".join(t for t in toks if not t.isdigit() and t != "trib" and t not in GENERIC_WATER_WORDS)
    return STREAM_NAME_ALIASES.get(core, core), ("trib" in toks), num


def stream_key(name):
    """Stream identity for HWM <-> segment and XS <-> path names:
    'dtl_reems_crk_upper_cl.shp' == 'Reems1' == 'Reems Creek' -> 'reems'."""
    core, trib, _ = _name_core(name)
    return (core + ("trib" if trib else "")) or None


def path_key(name):
    """Stream identity for building flow paths: like stream_key, but a
    tributary NUMBER is kept, so 'Swannanoa River Trib 33' and '... Trib 24'
    are different paths. Other digits ('Tom1', 'Reems1') are version
    suffixes and are dropped."""
    core, trib, num = _name_core(name)
    return (core + ("trib" + num if trib else "")) or None


def find_field(names, wanted):
    lower = {n.lower(): n for n in names}
    return next((lower[w] for w in wanted if w in lower), None)


def natural_key(name):
    return [(1, int(t)) if t.isdigit() else (0, t.lower()) for t in re.split(r"(\d+)", name) if t]


def quality_sigma(q, sigma_set="v5"):
    if q is None:
        return DEFAULT_QUALITY_SIGMA
    return QUALITY_SIGMA_SETS[sigma_set].get(str(q).strip().lower(), DEFAULT_QUALITY_SIGMA)


# =============================================================================
# REVIEW DECISIONS (v5.1)
# =============================================================================
DECISION_WORDS = {"xs": ("keep", "leave out"), "hwm": ("keep", "leave out", "other creek", "assign to")}
# "assign to <path>" gives a mark to a named stream path (e.g. "assign to lakejunaluska") when the name or distance rule picks the wrong one


def read_decisions(path):
    """A person's decisions, one row each: kind (xs | hwm), layer, id, name, value_ft, decision, reason, decided_by, date.
    'layer' is the file name of the cross-section layer the id belongs to (blank for HWMs). name and value_ft (the 1% level
    or the HWM elevation) are checked against the data, so a decision is never applied to a different feature.
    Returns {(kind, layer, id): row}. A missing reason or an unknown decision is an error, not a default."""
    out = {}
    if not path:
        return out
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for n, r in enumerate(csv.DictReader(fh), 2):
            r = {k: (v or "").strip() for k, v in r.items() if k}
            if not r.get("id"):
                continue
            kind, dec = r["kind"].lower(), r["decision"].lower()
            if kind not in DECISION_WORDS or ("assign to" if dec.startswith("assign to ") else dec) not in DECISION_WORDS[kind] or not r.get("reason") or not r.get("decided_by"):
                raise ValueError(f"{path}, line {n}: needs kind, decision ({' / '.join(DECISION_WORDS.get(kind, ('?',)))}), "
                                 f"reason and decided_by")
            key = (kind, r.get("layer", "").lower() if kind == "xs" else "", r["id"])
            if key in out:
                raise ValueError(f"{path}, line {n}: {key} is listed twice")
            r["decision"] = dec
            out[key] = r
    return out


def check_decision(row, name, value):
    """Stop when a decision's name or level does not match the feature it points to."""
    if row.get("value_ft") and abs(float(row["value_ft"]) - value) > 0.06:
        raise ValueError(f"Decision for {row['kind']} {row['id']} is for {row.get('name')} at {row['value_ft']} ft, but the "
                         f"data have {name} at {value:.2f} ft. Check the id.")


def screen_xs(paths, max_dist):
    """Cross-sections that look attached to the wrong stream. All three must hold: (1) the cross-section is named for a
    different path in the network that lies within max_dist of it; (2) that name is not the usual one among the
    cross-sections of the path it is attached to; (3) its 1% level is out of order, below the next cross-section downstream
    or above the next one upstream (0.1 ft tolerance). Condition 1 alone is common where centerline names are abbreviated.
    Only flags: a person decides."""
    hits = []
    for P in paths:
        if len(P["xs"]) < 3:
            continue
        keys = [g["skey"] for g, _ in P["xs"]]
        n_by = defaultdict(int)
        for k in keys:
            n_by[k] += 1
        usual, n_usual = max(n_by.items(), key=lambda kv: kv[1])
        if n_usual < 3:
            continue
        for g, s in P["xs"]:
            if not g["skey"] or g["skey"] == usual or g["skey"] == P["skey"] or g["pkey"] == P["key"]:
                continue
            best = None
            for Q in paths:
                if Q is P or not (Q["skey"] == g["skey"] or Q["key"] == g["pkey"]):
                    continue
                if not g["geom"].boundingBox().buffered(max_dist).intersects(Q["bbox"]):
                    continue
                d = Q["line"].distance(g["geom"])
                if d <= max_dist and (best is None or d < best[0]):
                    best = (d, Q)
            if best is None:
                continue
            own = [(s_, x["wse"]) for x, s_ in P["xs"] if x["skey"] != g["skey"]]
            dn = [w for s_, w in own if s_ < s]
            up = [w for s_, w in own if s_ > s]
            if (dn and g["wse"] < dn[-1] - 0.1) or (up and g["wse"] > up[0] + 0.1):
                hits.append({"xs_fid": g["fid"], "xs_name": g["name"], "attached_to": P["id"], "station": float(s),
                             "wse_1pct": g["wse"], "next_downstream_1pct": dn[-1] if dn else None,
                             "next_upstream_1pct": up[0] if up else None, "named_stream_nearby": best[1]["id"],
                             "distance_ft": float(best[0]), "geom": g["geom"]})
    return hits


# =============================================================================
# RASTER HELPERS
# =============================================================================
def layer_file_path(layer):
    return layer.source().split("|")[0]


def snap_bounds(rect, x0, y0, rx, ry):
    xmin = x0 + math.floor((rect.xMinimum() - x0) / rx) * rx
    xmax = x0 + math.ceil((rect.xMaximum() - x0) / rx) * rx
    ymax = y0 - math.floor((y0 - rect.yMaximum()) / ry) * ry
    ymin = y0 - math.ceil((y0 - rect.yMinimum()) / ry) * ry
    return xmin, ymin, xmax, ymax


def warp_to_window(sources, bounds, rx, ry, dst_wkt, resample="bilinear"):
    opts = gdal.WarpOptions(format="MEM", outputBounds=bounds, xRes=rx, yRes=ry, dstSRS=dst_wkt,
                            resampleAlg=resample, dstNodata=NODATA, outputType=gdal.GDT_Float32,
                            multithread=True)
    ds = gdal.Warp("", sources, options=opts)
    arr = ds.GetRasterBand(1).ReadAsArray().astype(np.float32)
    ds = None
    arr[(arr <= -9000.0) | (arr >= 1.0e9) | ~np.isfinite(arr)] = np.nan
    return arr


def write_gtiff(path, array, gt, wkt):
    rows, cols = array.shape
    ds = gdal.GetDriverByName("GTiff").Create(path, cols, rows, 1, gdal.GDT_Float32, options=GTIFF_OPTIONS)
    ds.SetGeoTransform(gt)
    ds.SetProjection(wkt)
    b = ds.GetRasterBand(1)
    b.SetNoDataValue(NODATA)
    b.WriteArray(np.nan_to_num(array, nan=NODATA, posinf=NODATA, neginf=NODATA).astype(np.float32))
    b.FlushCache()
    ds.FlushCache()
    del b, ds


def interp_nan(x, xp, fp):
    """Linear interpolation that returns NaN wherever either neighbour is
    NaN (np.interp would smear values across unmapped gaps)."""
    x = np.asarray(x, dtype=np.float64)
    out = np.full(x.shape, np.nan)
    if len(xp) == 0:
        return out
    j = np.clip(np.searchsorted(xp, x), 1, len(xp) - 1)
    x0_, x1_ = xp[j - 1], xp[j]
    f0, f1 = fp[j - 1], fp[j]
    with np.errstate(invalid="ignore"):
        t = np.where(x1_ > x0_, (x - x0_) / np.where(x1_ > x0_, x1_ - x0_, 1.0), 0.0)
        v = f0 + t * (f1 - f0)
    inside = (x >= xp[0]) & (x <= xp[-1]) & np.isfinite(f0) & np.isfinite(f1)
    out[inside] = v[inside]
    return out


# =============================================================================
# VARIOGRAM + KRIGING (1-D, along-stream distance)
# =============================================================================
class PowerVariogram:
    """gamma_Y(h) = c_micro + b * h^a for h > 0; 0 at h = 0. HWM measurement
    error (sigma_i^2 from quality) is handled separately, per observation."""
    def __init__(self, c0, b, a, mean_err_var, model="power"):
        self.model = model                           # "power", or "exponential": b = partial sill (ft^2), a = practical range (ft)
        self.c0, self.b, self.a = float(c0), float(b), float(a)
        self.c_micro = max(0.0, self.c0 - float(mean_err_var))

    def gy(self, h):
        h = np.asarray(h, dtype=np.float64)
        if self.model == "exponential":
            return np.where(h > 0, self.c_micro + self.b * (1.0 - np.exp(-3.0 * h / self.a)), 0.0)
        return np.where(h > 0, self.c_micro + self.b * np.power(np.maximum(h, 1e-9), self.a), 0.0)

    def describe(self):
        if self.model == "exponential":
            return (f"gamma(h) = {self.c0:.3f} + {self.b:.3g} * (1 - exp(-3h/{self.a:.0f}))  "
                    f"(nugget {self.c0:.3f} ft^2, of which microscale {self.c_micro:.3f})")
        return (f"gamma(h) = {self.c0:.3f} + {self.b:.3g} * h^{self.a:.2f}  "
                f"(nugget {self.c0:.3f} ft^2, of which microscale {self.c_micro:.3f})")


def isotonic_increasing(y):
    """Least-squares non-decreasing fit (pool-adjacent-violators); NaNs are carried by interpolation first."""
    y = np.asarray(y, dtype=float)
    vals, wts, lens = [], [], []
    for v in y:
        vals.append(v); wts.append(1.0); lens.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            w = wts[-2] + wts[-1]
            vals[-2] = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / w
            wts[-2] = w
            lens[-2] += lens[-1]
            vals.pop(); wts.pop(); lens.pop()
    return np.repeat(vals, lens)


def fit_power_variogram(lags, diffs, max_lag):
    """Robust Cressie-Hawkins estimator on geometric lag bins, then weighted
    least squares for gamma(h) = c0 + b h^a (a in (0, 2))."""
    lags, diffs = np.asarray(lags), np.asarray(diffs)
    keep = (lags > 0) & (lags <= max_lag)
    lags, diffs = lags[keep], diffs[keep]
    edges = [0, 100, 200, 400, 800, 1600, 3200, 6400, 12800, max(25600, max_lag) + 1]
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (lags >= lo) & (lags < hi)
        n = int(m.sum())
        if n >= 8:
            ch = (np.mean(np.sqrt(np.abs(diffs[m])))) ** 4 / (0.457 + 0.494 / n) / 2.0
            bins.append((float(lags[m].mean()), float(ch), n))
    if len(bins) < 3:
        return None, bins
    h = np.array([b[0] for b in bins])
    g = np.array([b[1] for b in bins])
    w = np.array([b[2] for b in bins]) / np.maximum(g, 1e-6) ** 2
    best = None
    for a in np.linspace(0.1, 1.9, 37):
        X = np.column_stack([np.ones_like(h), h ** a])
        W = np.sqrt(w)[:, None]
        coef, *_ = np.linalg.lstsq(X * W, g * W[:, 0], rcond=None)
        c0, b = coef
        if c0 < 0:
            c0 = 0.0
            b = float(np.sum(w * g * h ** a) / np.sum(w * h ** (2 * a)))
        if b <= 0:
            continue
        err = float(np.sum(w * (g - (c0 + b * h ** a)) ** 2))
        if best is None or err < best[0]:
            best = (err, c0, b, a)
    if best is None:
        return None, bins
    return best[1:], bins


def positions(O):
    """Places of observations for kriging. A mark used from a tributary's backwater pool lies on a side branch: its place
    is complex, the junction station on the receiving stream + 1j * its own distance up the tributary."""
    s = np.array([complex(o["s"], o.get("branch", 0.0)) for o in O])
    return s if s.size and (s.imag != 0).any() else s.real


def stream_distance(a, b):
    """Distance along the streams. Marks on one branch: difference of their distances up it; otherwise by way of the junction."""
    d = np.abs(a.real - b.real)
    if not (np.iscomplexobj(a) or np.iscomplexobj(b)):
        return d
    return np.where(d < 1e-6, np.abs(a.imag - b.imag), d + a.imag + b.imag)


def krige(s_obs, r_obs, e_obs, s_pred, vg):
    """Ordinary kriging with per-observation measurement error variance e.
    Predicts the TRUE residual at s_pred (not forced through the data).
    Returns (prediction, kriging variance)."""
    s_obs = np.asarray(s_obs) if np.iscomplexobj(s_obs) else np.asarray(s_obs, dtype=np.float64)
    s_pred = np.atleast_1d(np.asarray(s_pred) if np.iscomplexobj(s_pred) else np.asarray(s_pred, dtype=np.float64))
    n, m = s_obs.size, s_pred.size
    if n == 0:
        return np.full(m, np.nan), np.full(m, np.inf)
    e = np.asarray(e_obs, dtype=np.float64)
    G = vg.gy(stream_distance(s_obs[:, None], s_obs[None, :])) + 0.5 * (e[:, None] + e[None, :])
    np.fill_diagonal(G, 0.0)
    A = np.zeros((n + 1, n + 1))
    A[:n, :n] = G
    A[:n, n] = 1.0
    A[n, :n] = 1.0
    B = np.ones((n + 1, m))
    B[:n] = vg.gy(stream_distance(s_obs[:, None], s_pred[None, :])) + 0.5 * e[:, None]
    try:
        X = np.linalg.solve(A, B)
    except np.linalg.LinAlgError:
        X = np.linalg.lstsq(A, B, rcond=None)[0]
    lam, mu = X[:n], X[n]
    pred = lam.T @ np.asarray(r_obs, dtype=np.float64)
    var = np.maximum((lam * B[:n]).sum(axis=0) + mu, 0.0)
    return pred, var


def krige_local(s_obs, r_obs, e_obs, s_pred, vg, k):
    """Ordinary kriging using, for each prediction point, the k observations
    nearest along the stream. Prediction points sharing the same
    neighbourhood are solved together (one matrix, many right-hand sides),
    so cost ~ (#distinct neighbourhoods) x k^3, not n^3, and memory ~ k x m.
    With n <= k this is exactly global kriging."""
    s_obs = np.asarray(s_obs) if np.iscomplexobj(s_obs) else np.asarray(s_obs, dtype=np.float64)
    r_obs = np.asarray(r_obs, dtype=np.float64)
    e_obs = np.asarray(e_obs, dtype=np.float64)
    s_pred = np.atleast_1d(np.asarray(s_pred, dtype=np.float64))
    n, m = s_obs.size, s_pred.size
    k = int(k)
    if n == 0 or m == 0:
        return np.full(m, np.nan), np.full(m, np.inf)
    if n <= k:
        return krige(s_obs, r_obs, e_obs, s_pred, vg)
    o = np.argsort(s_obs)
    s, r, e = s_obs[o], r_obs[o], e_obs[o]
    op = np.argsort(s_pred)
    sp = s_pred[op]
    lo_arr = np.empty(m, dtype=np.int64)
    lo = 0
    for j, x in enumerate(sp):            # window of k nearest slides monotonically
        while lo + k < n and abs(x - s[lo + k].real) < abs(x - s[lo].real):
            lo += 1
        lo_arr[j] = lo
    pred, var = np.empty(m), np.empty(m)
    starts = np.concatenate([[0], np.nonzero(np.diff(lo_arr))[0] + 1])
    ends = np.concatenate([starts[1:], [m]])
    for a, b in zip(starts, ends):
        sl = slice(lo_arr[a], lo_arr[a] + k)
        p_, v_ = krige(s[sl], r[sl], e[sl], sp[a:b], vg)
        pred[op[a:b]], var[op[a:b]] = p_, v_
    return pred, var


def loo(s_obs, r_obs, e_obs, vg, k=None):
    """Leave-one-out: (prediction, variance) of each observation from the
    others (its k nearest along the stream when k is given); z uses the
    observation's own error too."""
    r_obs, e_obs = (np.asarray(a, dtype=np.float64) for a in (r_obs, e_obs))
    s_obs = np.asarray(s_obs) if np.iscomplexobj(s_obs) else np.asarray(s_obs, dtype=np.float64)
    n = len(s_obs)
    p, v = np.full(n, np.nan), np.full(n, np.inf)
    if n < 2:
        return p, v
    idx = np.arange(n)
    for i in range(n):
        o = idx[idx != i]
        if k is not None and o.size > k:
            o = o[np.argsort(np.abs(s_obs[o].real - s_obs[i].real), kind="stable")[:int(k)]]
        pi, vi = krige(s_obs[o], r_obs[o], e_obs[o], [s_obs[i]], vg)
        p[i], v[i] = pi[0], vi[0] + e_obs[i]
    return p, v


def loo_scores(groups, vg, k):
    """Leave-one-out over every group (path) of observations. Returns arrays
    (error, z) for all observations; z uses each observation's own error."""
    err, z = [], []
    for s, r, e in groups:
        if len(s) < 2:
            continue
        p, v = loo(s, r, e, vg, k)
        ok = np.isfinite(p) & np.isfinite(v) & (v > 0)
        err.append(r[ok] - p[ok])
        z.append((r[ok] - p[ok]) / np.sqrt(v[ok]))
    return (np.concatenate(err) if err else np.array([])), (np.concatenate(z) if z else np.array([]))


LATERAL_CANDIDATES = (0.0, 2.5e-5, 5e-5, 1e-4, 2e-4, 3e-4, 5e-4, 7.5e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 5e-3)


def fit_lateral(err, var_loo, dist, z_screen):
    """Cross-valley uncertainty. The 1-D method holds WSE level along each
    cross-section, so a cell far from the channel may carry error the
    along-stream kriging cannot see. Model: extra variance = c * d (ft^2 per
    ft of distance from the path centerline), c >= 0, chosen by maximum
    likelihood (minimum mean negative log predictive density) on the
    leave-one-out errors. HWMs with |z| > z_screen are screened out first.
    Returns (c, table rows, d_support) where d_support = the 95th
    percentile of HWM distances -- beyond it the term is extrapolated."""
    err, var_loo, dist = (np.asarray(a, dtype=np.float64) for a in (err, var_loo, dist))
    ok = np.isfinite(err) & np.isfinite(var_loo) & (var_loo > 0) & np.isfinite(dist)
    err, var_loo, dist = err[ok], var_loo[ok], dist[ok]
    keep = np.abs(err / np.sqrt(var_loo)) <= z_screen
    err, var_loo, dist = err[keep], var_loo[keep], dist[keep]
    rows, best = [], None
    for c in LATERAL_CANDIDATES:
        v = var_loo + c * dist
        nlpd = float(np.mean(0.5 * np.log(2 * np.pi * v) + 0.5 * err ** 2 / v))
        rows.append({"c_ft2_per_ft": c, "log_score": nlpd, "sd_add_at_500ft": math.sqrt(c * 500.0),
                     "mean_z2": float(np.mean(err ** 2 / v))})
        if best is None or nlpd < best[0]:
            best = (nlpd, c)
    for r in rows:
        r["chosen"] = r["c_ft2_per_ft"] == best[1]
    d_support = float(np.percentile(dist, 95)) if dist.size else 0.0
    return best[1], rows, d_support


def select_nugget(groups, base, mean_err_var, k, z_screen, candidates=NUGGET_CANDIDATES):
    """Keeps the robust fit's slope b and exponent a and chooses the MICROSCALE
    nugget (added above the HWMs' own error variance) that minimises the mean
    leave-one-out negative log predictive density -- a proper scoring rule
    that penalises both inaccurate predictions and dishonest uncertainty.
    HWMs with |z| > z_screen under the base model are screened out first so
    a few real-world anomalies cannot inflate the nugget.
    Returns (chosen PowerVariogram, table rows, n_screened)."""
    keep_groups, n_scr = [], 0
    for s, r, e in groups:          # screen per observation, using a fresh per-group LOO
        if len(s) < 2:
            keep_groups.append((s, r, e))
            continue
        p, v = loo(s, r, e, base, k)
        zz = np.where(np.isfinite(v) & (v > 0), (r - p) / np.sqrt(np.where(v > 0, v, 1.0)), 0.0)
        m = np.abs(zz) <= z_screen
        n_scr += int((~m).sum())
        keep_groups.append((s[m], r[m], e[m]))
    rows, best = [], None
    for cm in candidates:
        vg = PowerVariogram(mean_err_var + cm, base.b, base.a, mean_err_var, base.model)
        err, z = loo_scores(keep_groups, vg, k)
        if not z.size:
            continue
        var = (err / np.where(z != 0, z, np.nan)) ** 2
        var = np.where(np.isfinite(var), var, np.nanmedian(var))
        nlpd = float(np.mean(0.5 * np.log(2 * np.pi * var) + 0.5 * z ** 2))
        row = {"microscale_ft2": cm, "loo_rmse_ft": float(np.sqrt(np.mean(err ** 2))),
               "median_abs_z": float(np.median(np.abs(z))), "mean_z2": float(np.mean(z ** 2)),
               "within_1_96sd": float(np.mean(np.abs(z) < 1.96)), "log_score": nlpd}
        rows.append(row)
        if best is None or nlpd < best[0]:
            best = (nlpd, vg, cm)
    if best is None:
        return base, rows, n_scr
    for row in rows:
        row["chosen"] = row["microscale_ft2"] == best[2]
    return best[1], rows, n_scr


# =============================================================================
# STRUCTURES (from the FIS profile)
# =============================================================================
def detect_structures(st, w, gap, ratio, min_drop):
    """Adjacent XS closer than `gap` whose 1% WSE rises (going upstream) by
    more than ratio x the path's typical slope -- the HEC-RAS signature of a
    bridge / culvert / weir. Returns [(s_dn, s_up, rise)]."""
    if len(st) < 3:
        return []
    ds, dw = np.diff(st), np.diff(w)
    ok = ds > 0
    slopes = np.where(ok, dw / np.where(ok, ds, 1.0), np.nan)
    typical = np.nanmedian(np.where(slopes > 0, slopes, np.nan))
    if not np.isfinite(typical) or typical <= 0:
        typical = 1e-4
    out = []
    for i in np.nonzero(ok)[0]:
        if ds[i] <= gap and dw[i] >= max(min_drop, ratio * typical * ds[i]):
            out.append((float(st[i]), float(st[i + 1]), float(dw[i])))
    return out


# =============================================================================
# GEOMETRY HELPERS
# =============================================================================
def line_parts(geom):
    return geom.asMultiPolyline() if geom.isMultipart() else [geom.asPolyline()]


def line_endpoints(geom):
    pts = []
    for p in line_parts(geom):
        if p:
            pts.extend([p[0], p[-1]])
    return pts


def build_ownership_index(items, step, key="fid"):
    pts, owners = [], []
    for it in items:
        dense = it["geom"].densifyByDistance(step)   # keep a reference while iterating
        for v in dense.vertices():
            pts.append((v.x(), v.y()))
            owners.append(it[key])
    return cKDTree(np.array(pts)), np.array(owners)


def xs_reach_by_segment(xs_feats, segments):
    """Widest distance from a centerline crossing to an XS end, per segment."""
    boxes = [(s, s["geom"].boundingBox()) for s in segments]
    reach, sides = {}, []
    for x in xs_feats:
        g = x["geom"]
        verts = list(g.vertices())
        if len(verts) < 2:
            continue
        ends = [QgsGeometry.fromPointXY(QgsPointXY(verts[0].x(), verts[0].y())),
                QgsGeometry.fromPointXY(QgsPointXY(verts[-1].x(), verts[-1].y()))]
        gb = g.boundingBox()
        for s, sb in boxes:
            if not gb.intersects(sb):
                continue
            ix = g.intersection(s["geom"])
            if ix is None or ix.isEmpty():
                continue
            best = None
            for v in ix.vertices():
                c = QgsGeometry.fromPointXY(QgsPointXY(v.x(), v.y()))
                d = [c.distance(e) for e in ends]
                if best is None or max(d) < max(best):
                    best = d
            if best is None:
                continue
            sides.extend(best)
            r, n = reach.get(s["fid"], (0.0, 0))
            reach[s["fid"]] = (max(r, max(best)), n + 1)
    return reach, sides


def output_group_slot(root):
    """(parent group, index) for this run's output group. When the project has a
    '<DEM_GROUP_NAME>' group, the outputs go DIRECTLY ABOVE it, in the same parent:
    above the DEMs, and below the vector layers (streams, HWMs, cross-sections)
    that sit above the DEMs. Without a DEM group: the top of the layer tree."""
    dem = root.findGroup(DEM_GROUP_NAME)
    if dem is None:
        return root, 0
    parent = dem.parent()
    if parent is None or not QgsLayerTree.isGroup(parent):
        return root, 0
    for i, c in enumerate(parent.children()):
        if QgsLayerTree.isGroup(c) and c.name() == DEM_GROUP_NAME:
            return parent, i
    return root, 0


def connected_runs(fids, seg_by_fid, tol=NODE_SNAP_TOLERANCE):
    fids = list(fids)
    parent = {f: f for f in fids}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    geoms = {f: seg_by_fid[f]["geom"] for f in fids}
    boxes = {f: geoms[f].boundingBox().buffered(tol) for f in fids}
    ends = {f: [QgsGeometry.fromPointXY(p) for p in line_endpoints(geoms[f])] for f in fids}
    for i, a in enumerate(fids):
        for b in fids[i + 1:]:
            if find(a) == find(b) or not boxes[a].intersects(boxes[b]):
                continue
            if any(e.distance(geoms[b]) <= tol for e in ends[a]) or any(e.distance(geoms[a]) <= tol for e in ends[b]):
                parent[find(a)] = find(b)
    runs = {}
    for f in fids:
        runs.setdefault(find(f), []).append(f)
    return list(runs.values())


# =============================================================================
# DIALOG
# =============================================================================
class KrigingDialog(QDialog):
    PATH = "__path__"

    def __init__(self, parent=None):
        super().__init__(parent or iface.mainWindow())
        self.setWindowTitle("Helene WSE v5: FIS 1% profile + kriged HWM residual")
        self.resize(760, 860)
        self._cache = {}
        prj = QgsProject.instance()
        vectors = [l for l in prj.mapLayers().values() if isinstance(l, QgsVectorLayer)]
        rasters = [l for l in prj.mapLayers().values() if isinstance(l, QgsRasterLayer)]
        inner = QWidget()
        root = QVBoxLayout(inner)

        def layer_combo(geom_type, default_src, hint):
            cb = QComboBox()
            cb.addItem("(load from the path below)", self.PATH)
            pre = 0
            for l in vectors:
                if l.geometryType() == geom_type:
                    cb.addItem(l.name(), l.id())
                    if hint in l.name().lower() and pre == 0:
                        pre = cb.count() - 1
                    if l.source().split("|")[0].replace("\\", "/").lower() == default_src.split("|")[0].lower():
                        pre = cb.count() - 1
            cb.setCurrentIndex(pre)
            return cb, QLineEdit(default_src)

        b1 = QGroupBox("Inputs")
        f1 = QFormLayout()
        self.stream_cb, self.stream_path = layer_combo(QgsWkbTypes.LineGeometry, DEFAULT_STREAM_SOURCE, "streamcntrline")
        self.xs_cb, self.xs_path = layer_combo(QgsWkbTypes.LineGeometry, DEFAULT_XS_SOURCE, "xs")
        self.hwm_cb, self.hwm_path = layer_combo(QgsWkbTypes.PointGeometry, DEFAULT_HWM_SOURCE, "hwm")
        self.template = QLineEdit(DEFAULT_NAME_TEMPLATE)
        f1.addRow("Stream network:", self.stream_cb)
        f1.addRow("   path:", self.stream_path)
        f1.addRow("FIS cross-sections (1% WSE):", self.xs_cb)
        f1.addRow("   path:", self.xs_path)
        f1.addRow("High-water marks:", self.hwm_cb)
        f1.addRow("   path:", self.hwm_path)
        f1.addRow("Output name template:", self.template)
        b1.setLayout(f1)
        root.addWidget(b1)

        bs = QGroupBox("Mapped structures (optional) -- e.g. each county FIRM database's V_E_STRUC; tick all")
        fs = QVBoxLayout()
        self.struct_list = QListWidget()
        self.struct_list.setMaximumHeight(100)
        for l in sorted([l for l in vectors if l.geometryType() == QgsWkbTypes.LineGeometry],
                        key=lambda l: ("struc" not in l.name().lower(), l.name().lower())):
            it = QListWidgetItem(l.name())
            it.setData(Qt.UserRole, l.id())
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if "struc" in l.name().lower() else Qt.Unchecked)
            self.struct_list.addItem(it)
        fs.addWidget(self.struct_list)
        fs.addWidget(QLabel("Bridges, culverts and dams from these layers are used as known structures; "
                            "steps the FIS profile shows elsewhere are still inferred from it."))
        bs.setLayout(fs)
        root.addWidget(bs)

        bd = QGroupBox("Drainage-area raster (sq mi) -- one variogram per drainage-area class")
        fd = QHBoxLayout()
        self.da_path = QLineEdit(DEFAULT_DRAINAGE_AREA)
        bdb = QPushButton("Browse...")
        bdb.clicked.connect(lambda: self.da_path.setText(
            QFileDialog.getOpenFileName(self, "Drainage-area raster", self.da_path.text(), "GeoTIFF (*.tif)")[0]
            or self.da_path.text()))
        fd.addWidget(self.da_path)
        fd.addWidget(bdb)
        bd.setLayout(fd)
        root.addWidget(bd)

        b2 = QGroupBox(f"DEM(s) -- rasters in the '{DEM_GROUP_NAME}' group are pre-ticked; tick every county DEM")
        f2 = QVBoxLayout()
        self.dem_list = QListWidget()
        self.dem_list.setMaximumHeight(120)
        dem_group = prj.layerTreeRoot().findGroup(DEM_GROUP_NAME)
        in_group = {n.layerId() for n in dem_group.findLayers()} if dem_group else set()
        ordered = sorted(rasters, key=lambda l: (l.id() not in in_group, l.name().lower()))
        for l in ordered:
            it = QListWidgetItem(l.name() + ("   [DEM group]" if l.id() in in_group else ""))
            it.setData(Qt.UserRole, l.id())
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            pre = (l.id() in in_group) if in_group else ("dem" in l.name().lower())
            it.setCheckState(Qt.Checked if pre else Qt.Unchecked)
            self.dem_list.addItem(it)
        f2.addWidget(self.dem_list)
        f2.addWidget(QLabel("The FIRST ticked DEM sets cell size, alignment and CRS."))
        b2.setLayout(f2)
        root.addWidget(b2)

        b3 = QGroupBox("Method parameters (defaults are the agreed specification)")
        f3 = QFormLayout()
        self.p = {}
        labels = [("sd_max", "Map only where kriging SD <= (ft)"),
                  ("z_flag", "Flag when |z| >"),
                  ("z_exclude", "Exclude an HWM when |LOO z| >"),
                  ("struct_gap", "Structure: max XS spacing (ft)"),
                  ("struct_ratio", "Structure: rise > this x typical slope"),
                  ("struct_min_drop", "Structure: and at least (ft)"),
                  ("struct_test_dist", "Structure test: HWMs within (ft) each side"),
                  ("reversal_tol", "Profile reversal tolerance (ft)"),
                  ("junction_snap", "Tributary mouth to receiving stream (ft)"),
                  ("xs_match_margin", "HWM scoring distance = XS reach x"),
                  ("xs_cap_margin", "Floodplain cap = XS reach x"),
                  ("name_ratio", "Name-aware HWM move within x nearest distance"),
                  ("profile_step", "Profile station spacing (ft)"),
                  ("krige_k", "Kriging neighbourhood: nearest HWMs along stream"),
                  ("max_window_mcells", "Max mapping window (million cells; ~60 B/cell peak)"),
                  ("max_run_mcells", "Tile a run grid above (million cells)")]
        for k, lab in labels:
            self.p[k] = QLineEdit(str(DEFAULTS[k]))
            f3.addRow(lab + ":", self.p[k])
        self.vg_mode = QComboBox()
        self.vg_mode.addItem("Fit from this run's HWMs (saved as Variogram_Model.json)", "fit")
        self.vg_mode.addItem("Load a saved model (Variogram_Model.json)", "load")
        vrow = QHBoxLayout()
        self.vg_path = QLineEdit("")
        self.vg_path.setPlaceholderText("path to a Variogram_Model.json from an earlier run")
        vb = QPushButton("Browse...")
        vb.clicked.connect(lambda: self.vg_path.setText(
            QFileDialog.getOpenFileName(self, "Variogram model", self.vg_path.text(), "JSON (*.json)")[0]
            or self.vg_path.text()))
        vrow.addWidget(self.vg_path)
        vrow.addWidget(vb)
        f3.addRow("Variogram:", self.vg_mode)
        f3.addRow("", vrow)
        self.nugget_cv = QCheckBox("Choose the nugget by leave-one-out log score (recommended; ignored "
                                   "when a saved model is loaded)")
        self.nugget_cv.setChecked(bool(DEFAULTS["nugget_cv"]))
        f3.addRow("", self.nugget_cv)
        self.lateral = QCheckBox("Fit a cross-valley uncertainty term (SD grows with distance from the "
                                 "channel only if the HWMs show it)")
        self.lateral.setChecked(bool(DEFAULTS["lateral"]))
        f3.addRow("", self.lateral)
        b3.setLayout(f3)
        root.addWidget(b3)

        b4 = QGroupBox("Output")
        f4 = QFormLayout()
        row = QHBoxLayout()
        stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M")
        self.out_dir = QLineEdit(os.path.join(QgsProject.instance().homePath() or os.path.expanduser("~"),
                                              f"Helene_WSE_Kriging_v5_{stamp}"))
        bb_ = QPushButton("Browse...")
        bb_.clicked.connect(self._browse)
        row.addWidget(self.out_dir)
        row.addWidget(bb_)
        self.profiles_only = QCheckBox("Profiles, flags and cross-validation only (no grids) -- fast review")
        resume_note = QLabel("To RESUME an interrupted run, choose its existing output folder: finished "
                             "pieces are skipped. A folder holding a run with different inputs is refused.")
        resume_note.setWordWrap(True)
        self.plots = QCheckBox("Write a long-profile plot (PNG) per path")
        self.plots.setChecked(True)
        self.lowconf = QCheckBox("LOW-CONFIDENCE tier instead: map only the HWM-sparse gaps between HWMs "
                                 "(SD above the cutoff, FIS reach); files named *_LowConfidence_*. Use its own folder.")
        f4.addRow("Output folder:", row)
        f4.addRow("", resume_note)
        f4.addRow("", self.profiles_only)
        f4.addRow("", self.lowconf)
        f4.addRow("", self.plots)
        b4.setLayout(f4)
        root.addWidget(b4)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(inner)
        outer = QVBoxLayout(self)
        outer.addWidget(scroll)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.button(QDialogButtonBox.Ok).setText("Run")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        outer.addWidget(bb)

    def _browse(self):
        d = QFileDialog.getExistingDirectory(self, "Output folder", self.out_dir.text())
        if d:
            self.out_dir.setText(d)

    def _layer(self, cb, edit):
        data = cb.currentData()
        if data != self.PATH:
            return QgsProject.instance().mapLayer(data)
        src = edit.text().strip()
        if src not in self._cache:
            name = src.split("layername=")[-1] if "layername=" in src else os.path.basename(src)
            self._cache[src] = QgsVectorLayer(src, name, "ogr")
        lyr = self._cache[src]
        return lyr if lyr.isValid() else None

    def inputs(self):
        cfg = dict(DEFAULTS)          # every parameter, including ones not shown in the dialog
        for k, e in self.p.items():
            try:
                cfg[k] = float(e.text())
            except ValueError:
                cfg[k] = DEFAULTS[k]
        dems = []
        for i in range(self.dem_list.count()):
            it = self.dem_list.item(i)
            if it.checkState() == Qt.Checked:
                lyr = QgsProject.instance().mapLayer(it.data(Qt.UserRole))
                if lyr:
                    dems.append(lyr)
        structs = []
        for i in range(self.struct_list.count()):
            it = self.struct_list.item(i)
            if it.checkState() == Qt.Checked:
                lyr = QgsProject.instance().mapLayer(it.data(Qt.UserRole))
                if lyr:
                    structs.append(lyr)
        cfg["structures"] = structs
        cfg["drainage_area"] = self.da_path.text().strip()
        cfg.update(stream=self._layer(self.stream_cb, self.stream_path),
                   xs=self._layer(self.xs_cb, self.xs_path),
                   hwm=self._layer(self.hwm_cb, self.hwm_path),
                   template=self.template.text().strip() or DEFAULT_NAME_TEMPLATE,
                   dems=dems, out_dir=self.out_dir.text().strip(),
                   profiles_only=self.profiles_only.isChecked(), plots=self.plots.isChecked(),
                   variogram_file=(self.vg_path.text().strip() if self.vg_mode.currentData() == "load" else ""))
        cfg["tier"] = "lowconf" if self.lowconf.isChecked() else "standard"
        cfg["nugget_cv"] = 1 if self.nugget_cv.isChecked() else 0
        cfg["lateral"] = 1 if self.lateral.isChecked() else 0
        return cfg


# =============================================================================
# LAYER LOADING + WRITERS
# =============================================================================
def apply_depth_symbology(lyr):
    """Identical to Colorize_DepthLayers.py (fixed absolute ramp, ft)."""
    fn = QgsColorRampShader()
    fn.setColorRampType(QgsColorRampShader.Interpolated)
    fn.setColorRampItemList([
        QgsColorRampShader.ColorRampItem(0.0, QColor(247, 251, 255, 0), "0.0 ft (Dry)"),
        QgsColorRampShader.ColorRampItem(0.5, QColor(222, 235, 247, 255), "0.5 ft"),
        QgsColorRampShader.ColorRampItem(2.0, QColor(198, 219, 239, 255), "2.0 ft"),
        QgsColorRampShader.ColorRampItem(5.0, QColor(107, 174, 214, 255), "5.0 ft"),
        QgsColorRampShader.ColorRampItem(10.0, QColor(33, 113, 181, 255), "10.0 ft"),
        QgsColorRampShader.ColorRampItem(15.0, QColor(8, 48, 107, 255), "15.0+ ft")])
    sh = QgsRasterShader()
    sh.setRasterShaderFunction(fn)
    lyr.setRenderer(QgsSingleBandPseudoColorRenderer(lyr.dataProvider(), 1, sh))


def apply_sd_symbology(lyr, sd_max):
    fn = QgsColorRampShader()
    fn.setColorRampType(QgsColorRampShader.Interpolated)
    fn.setColorRampItemList([
        QgsColorRampShader.ColorRampItem(0.0, QColor(26, 152, 80), "0 ft"),
        QgsColorRampShader.ColorRampItem(sd_max * 0.5, QColor(254, 224, 139), f"{sd_max * 0.5:.2f} ft"),
        QgsColorRampShader.ColorRampItem(sd_max, QColor(215, 48, 39), f"{sd_max:.2f} ft")])
    sh = QgsRasterShader()
    sh.setRasterShaderFunction(fn)
    lyr.setRenderer(QgsSingleBandPseudoColorRenderer(lyr.dataProvider(), 1, sh))


def load_raster(path, group, style=None, sd_max=1.0):
    if not os.path.isfile(path):
        print(f"   ⚠️ Not loaded (file missing): {path}")
        return None
    lyr = QgsRasterLayer(path, os.path.splitext(os.path.basename(path))[0])
    if not lyr.isValid():
        print(f"   ⚠️ Not loaded (invalid raster): {path}")
        return None
    if style == "depth":
        apply_depth_symbology(lyr)
    elif style == "sd":
        apply_sd_symbology(lyr, sd_max)
    QgsProject.instance().addMapLayer(lyr, False)
    node = group.addLayer(lyr)
    node.setItemVisibilityChecked(True)
    node.setExpanded(False)
    return lyr


def write_points_gpkg(rows, fields, crs, path, layer_name):
    flds = QgsFields()
    for n, t in fields:
        flds.append(QgsField(n, t))
    mem = QgsVectorLayer("Point", layer_name, "memory")
    mem.setCrs(crs)
    mem.dataProvider().addAttributes(flds.toList())
    mem.updateFields()
    feats = []
    for r in rows:
        f = QgsFeature(mem.fields())
        f.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(r["x"], r["y"])))
        f.setAttributes([r.get(n) for n, _ in fields])
        feats.append(f)
    mem.dataProvider().addFeatures(feats)
    o = QgsVectorFileWriter.SaveVectorOptions()
    o.driverName = "GPKG"
    o.layerName = layer_name
    err = QgsVectorFileWriter.writeAsVectorFormatV3(mem, path, QgsProject.instance().transformContext(), o)
    return err[0] == QgsVectorFileWriter.NoError


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else (float(f"{r[k]:.6g}") if isinstance(r.get(k), float) else r[k]))
                        for k in fieldnames})


def plot_profile(path_rec, flags, png):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return False
    P = path_rec
    fig, ax = plt.subplots(figsize=(14, 6), dpi=110)
    st = P["pred_st"]
    if P.get("fis_st") is not None and len(P["fis_st"]):
        ax.plot(P["fis_st"], P["fis_w"], color="0.55", lw=1, label="FIS 1% WSE")
    w, sd = P["pred_w"], P["pred_sd"]
    ok = np.isfinite(w)
    ax.fill_between(st, np.where(ok, w - 2 * sd, np.nan), np.where(ok, w + 2 * sd, np.nan),
                    color="tab:blue", alpha=0.18, lw=0, label="Helene +/- 2 SD")
    ax.plot(st, w, color="tab:blue", lw=1.4, label="Helene WSE (FIS + kriged residual)")
    for s_dn, s_up, rise, kind in P.get("structures_plot", []):
        ax.axvspan(s_dn, s_up, color=("tab:red" if kind == "STRUCTURE_STEP_HELENE" else "0.8"), alpha=0.5, lw=0)
    for h in P["hwms"]:
        if h.get("alth"):      # lower bound: an upward triangle (the surface may lie anywhere above it)
            ax.plot(h["station"], h["elev"], "^", ms=6, mfc="none", color="tab:purple")
            continue
        c = "tab:green" if h["used"] else "tab:red"
        ax.errorbar(h["station"], h["elev"], yerr=2 * h["sigma"], fmt="o", ms=4, color=c, ecolor=c, lw=0.8)
    for fl in flags:
        if fl["type"] in ("DISCONTINUITY_NO_STRUCTURE", "PROFILE_REVERSAL"):
            ax.axvline(fl["station"], color="tab:orange", ls="--", lw=0.8)
    ax.set_xlabel("Station, ft upstream of path mouth")
    ax.set_ylabel("Elevation, ft")
    ax.set_title(f"{P['id']}  --  green = HWM used, red = excluded, purple ^ = At Least This High; grey bands = FIS structures, "
                 f"red bands = Helene-specific steps; orange = flagged discontinuity / reversal", fontsize=9)
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(png)
    plt.close(fig)
    return True


# =============================================================================
# MAIN
# =============================================================================
def run_helene_wse_kriging(cfg=None):
    if cfg is None:
        dlg = KrigingDialog()
        run = getattr(dlg, "exec", None) or getattr(dlg, "exec_")
        if not run():
            print("Cancelled.")
            return
        cfg = dlg.inputs()
    print("=" * 78)
    print("HELENE WSE v5 =  FIS 1% profile  +  kriged HWM residual  (scale-safe)")
    print("=" * 78)
    cfg.setdefault("drainage_area", DEFAULT_DRAINAGE_AREA)
    for k_, v_ in DEFAULTS.items():           # switches not in the dialog
        cfg.setdefault(k_, v_)
    print(f"-> XS-consistent HWM stations {'ON' if cfg['xs_station'] else 'off'}; confluence marks on "
          f"{'both rivers' if cfg['confluence_both'] else 'their named river only'}.")
    stream, xs_layer, hwm_layer = cfg["stream"], cfg["xs"], cfg["hwm"]
    if not (stream and xs_layer and hwm_layer):
        QMessageBox.critical(None, "Helene WSE", "Stream network, cross-sections and HWMs are all required.")
        return
    if not cfg["dems"] and not cfg["profiles_only"]:
        QMessageBox.critical(None, "Helene WSE", "Tick at least one DEM (or choose profiles-only).")
        return
    prj = QgsProject.instance()
    if cfg["dems"]:
        ref = cfg["dems"][0]
        ds = gdal.Open(layer_file_path(ref))
        gt0 = ds.GetGeoTransform()
        ds = None
        work_crs = ref.crs()
        x0, y0, rx, ry = gt0[0], gt0[3], abs(gt0[1]), abs(gt0[5])
        dem_sources = [layer_file_path(l) for l in cfg["dems"]]
        print(f"-> Grid from DEM '{ref.name()}' ({rx:.3f} ft, {work_crs.authid()}); {len(dem_sources)} DEM(s).")
    else:
        work_crs = stream.crs()
        x0 = y0 = 0.0
        rx = ry = 3.125
        dem_sources = []
    work_wkt = work_crs.toWkt()
    units = QgsUnitTypes.toString(work_crs.mapUnits())
    out_dir = cfg["out_dir"]
    os.makedirs(out_dir, exist_ok=True)
    # Run signature: inputs + every method parameter. A folder may only be
    # resumed by the SAME run; anything else is refused, never mixed.
    sig = {"stream": stream.source(), "xs": xs_layer.source(), "hwm": hwm_layer.source(),
           "n_stream": stream.featureCount(), "n_xs": xs_layer.featureCount(), "n_hwm": hwm_layer.featureCount(),
           "dems": [layer_file_path(l) for l in cfg["dems"]], "template": cfg["template"],
           "variogram_file": cfg.get("variogram_file") or "",
           "structures": [l.source() for l in (cfg.get("structures") or [])],
           "tier": cfg.get("tier", "standard"),
           "drainage_area": cfg.get("drainage_area") or "", "da_class_breaks": list(DA_CLASS_BREAKS), "version": "5",
           # Text settings (trend_mode, stage_model) are recorded only when not the default, so runs made with
           # the defaults keep the signature hash they had before these options existed.
           "params": {k: (float(cfg[k]) if isinstance(DEFAULTS[k], (int, float)) else cfg[k]) for k in DEFAULTS
                      if isinstance(DEFAULTS[k], (int, float)) or cfg[k] != DEFAULTS[k]}}
    decisions = read_decisions(cfg.get("decisions_file"))
    xs_layer_name = os.path.basename(xs_layer.source().split("|")[0]).lower()
    if decisions:
        sig["decisions"] = sorted([list(k) + [r["decision"]] for k, r in decisions.items()])
    sig["hash"] = hashlib.sha256(json.dumps(sig, sort_keys=True).encode()).hexdigest()[:16]
    sig_path = os.path.join(out_dir, "run_signature.json")
    if os.path.isfile(os.path.join(out_dir, "RUN_COMPLETE.json")):
        QMessageBox.warning(None, "Helene WSE", f"{out_dir} already holds a COMPLETED run. Choose a new folder.")
        return
    if os.path.isfile(sig_path):
        try:
            with open(sig_path, encoding="utf-8") as fh:
                old = json.load(fh)
        except (OSError, ValueError):
            old = {}
        if old.get("hash") != sig["hash"]:
            QMessageBox.critical(None, "Helene WSE",
                                 f"{out_dir} holds a run with DIFFERENT inputs or parameters "
                                 f"(signature {old.get('hash')} vs {sig['hash']}). Choose a new folder "
                                 f"so the two are never mixed.")
            return
        print(f"-> RESUMING the run in {out_dir} (signature {sig['hash']}).")
    else:
        with open(sig_path, "w", encoding="utf-8") as fh:
            json.dump(sig, fh, indent=2)

    def xf_for(layer):
        if not layer.crs().isValid():
            # e.g. an HWM table exported without a projection. Assumed to be in
            # the DEM's CRS -- check that it overlays correctly in QGIS.
            print(f"   ⚠️ '{layer.name()}' has NO CRS; assuming it is in {work_crs.authid() or 'the DEM CRS'}. "
                  f"Set its CRS in Layer Properties if that is wrong.")
            return None
        return None if layer.crs() == work_crs else QgsCoordinateTransform(layer.crs(), work_crs, prj)

    # ---- Segments --------------------------------------------------------------
    sfields = [f.name() for f in stream.fields()]
    seg_name_f = find_field(sfields, SEG_NAME_FIELDS)
    xf = xf_for(stream)
    segments, used_names = [], set()
    for f in stream.getFeatures():
        g = QgsGeometry(f.geometry())
        if g.isEmpty() or g.length() <= 0:
            continue
        if xf:
            g.transform(xf)
        nm, _ = expand_name_template(cfg["template"], f, sfields)
        if nm in used_names:
            nm = f"{nm}_fid{f.id()}"
        used_names.add(nm)
        sname = f[seg_name_f] if seg_name_f else None
        segments.append({"fid": f.id(), "geom": g, "name": nm, "sname": sname,
                         "skey": stream_key(sname), "pkey": path_key(sname)})
    seg_by_fid = {s["fid"]: s for s in segments}
    seg_tree, seg_owner = build_ownership_index(segments, OWNERSHIP_SAMPLE_STEP)
    print(f"-> {len(segments)} segments (name field '{seg_name_f}').")

    # ---- FIS cross-sections ------------------------------------------------------
    xfields = [f.name() for f in xs_layer.fields()]
    xs_name_f, xs_w_f, xs_bed_f = (find_field(xfields, XS_NAME_FIELDS), find_field(xfields, XS_WSE_FIELDS),
                                   find_field(xfields, XS_BED_FIELDS))
    if not xs_w_f:
        QMessageBox.critical(None, "Helene WSE", f"No 1% WSE field ({', '.join(XS_WSE_FIELDS)}) on the XS layer.")
        return
    xf = xf_for(xs_layer)
    xs_feats, xs_review, xs_seen = [], [], set()
    for f in xs_layer.getFeatures():
        w = f[xs_w_f]
        try:
            w = float(w)
        except (TypeError, ValueError):
            continue
        if not np.isfinite(w) or w <= 0:
            continue
        g = QgsGeometry(f.geometry())
        if g.isEmpty():
            continue
        if xf:
            g.transform(xf)
        bed = f[xs_bed_f] if xs_bed_f else None
        try:
            bed = float(bed)
        except (TypeError, ValueError):
            bed = np.nan
        if not np.isfinite(bed) or bed <= -900:      # -8888 = 'not populated' in FIRM databases
            bed = np.nan
        nm = f[xs_name_f] if xs_name_f else None
        dc = decisions.get(("xs", xs_layer_name, str(f.id())))
        if dc:
            check_decision(dc, nm, w)
            xs_seen.add(str(f.id()))
            if dc["decision"] == "leave out":
                xs_review.append({"xs_fid": f.id(), "xs_name": nm, "wse_1pct": w, "attached_to": "(left out)",
                                  "decision": dc["decision"], "reason": dc["reason"], "decided_by": dc["decided_by"],
                                  "date": dc.get("date")})
                continue
        xs_feats.append({"fid": f.id(), "geom": g, "wse": w, "bed": bed, "name": None if nm is None else str(nm),
                         "pkey": path_key(nm), "skey": stream_key(nm)})
    print(f"-> {len(xs_feats)} FIS cross-sections with a 1% WSE ('{xs_w_f}').")
    lost = [k[2] for k in decisions if k[0] == "xs" and k[1] == xs_layer_name and k[2] not in xs_seen]
    if lost:
        raise ValueError(f"Decisions for cross-sections that are not in {xs_layer_name}: {', '.join(lost)}")

    # Per-segment distances from the cross-sections (as in the selector).
    reach, sides = xs_reach_by_segment(xs_feats, segments)
    fb = float(np.percentile(sides, 95)) if sides else 1000.0
    # No-FIS prototype: a segment with no cross-section gets a reach scaled to its drainage area (FIS half-widths
    # of small streams: median ~200 * DA^0.2 ft) instead of the basin's 95th percentile, which is a big-river width.
    nr_ = cfg.get("nofis_reach") or None
    da_seg = None
    if nr_ and cfg.get("drainage_area") and os.path.isfile(cfg["drainage_area"]):
        _d0 = gdal.Open(cfg["drainage_area"])
        _a0 = np.abs(_d0.GetRasterBand(1).ReadAsArray().astype(np.float64))
        _n0 = _d0.GetRasterBand(1).GetNoDataValue()
        if _n0 is not None:
            _a0[_a0 == abs(_n0)] = np.nan
        _g0 = _d0.GetGeoTransform()
        _d0 = None

        def da_seg(g):
            q_ = g.interpolate(g.length() / 2)
            if q_.isNull() or q_.isEmpty():
                q_ = g.centroid()
            p_ = q_.asPoint()
            c_, r_ = int((p_.x() - _g0[0]) / _g0[1]), int((p_.y() - _g0[3]) / _g0[5])
            w_ = _a0[max(r_ - 3, 0):r_ + 4, max(c_ - 3, 0):c_ + 4]
            return float(np.nanmax(w_)) if w_.size and np.isfinite(w_).any() else np.nan
    n_nr = 0
    for s in segments:
        r = reach.get(s["fid"], (None, 0))[0]
        if not r and da_seg:
            a_ = da_seg(s["geom"])
            if np.isfinite(a_):
                r = float(np.clip(nr_[0] * max(a_, 0.05) ** nr_[1], nr_[2], nr_[3]))
                n_nr += 1
        r = r or fb
        s["lim_match"] = cfg["xs_match_margin"] * r
        s["lim_cap"] = max(cfg["xs_cap_margin"], cfg["xs_match_margin"]) * r
    lim_match = {s["fid"]: s["lim_match"] for s in segments}
    if n_nr:
        print(f"-> {n_nr} segment(s) with no cross-section: reach = {nr_[0]:g} * DA^{nr_[1]:g} ft, "
              f"clipped to {nr_[2]:g}-{nr_[3]:g} ft (nofis_reach)")

    def thalweg_at(pts, win=7):
        """DEM channel bottom (minimum of a win x win cell neighbourhood) at
        each point. Read in chunks of consecutive points, so a long path never
        needs one huge window (v3 warped a path's whole bounding box)."""
        z = np.full(len(pts), np.nan)
        if not dem_sources or not pts:
            return z
        px_all = np.array([p.x() for p in pts])
        py_all = np.array([p.y() for p in pts])
        pad = (win + 2) * max(rx, ry)
        for a in range(0, len(pts), 200):
            px, py = px_all[a:a + 200], py_all[a:a + 200]
            rect = QgsRectangle(px.min() - pad, py.min() - pad, px.max() + pad, py.max() + pad)
            b = snap_bounds(rect, x0, y0, rx, ry)
            try:
                dem = warp_to_window(dem_sources, b, rx, ry, work_wkt)
            except RuntimeError:
                continue
            mn = ndimage.minimum_filter(np.where(np.isfinite(dem), dem, np.inf), size=win)
            cc = np.clip(((px - b[0]) / rx).astype(int), 0, dem.shape[1] - 1)
            rr = np.clip(((b[3] - py) / ry).astype(int), 0, dem.shape[0] - 1)
            v = mn[rr, cc]
            z[a:a + 200] = np.where(np.isfinite(v), v, np.nan)
        return z

    # ---- Flow paths ----------------------------------------------------------------
    by_key = defaultdict(list)
    for s in segments:
        by_key[s["pkey"] or f"unnamed{s['fid']}"].append(s)
    paths = []
    for k, segs in by_key.items():
        merged = QgsGeometry.unaryUnion([s["geom"] for s in segs]).mergeLines()
        parts = [p for p in line_parts(merged) if len(p) >= 2]
        for j, p in enumerate(sorted(parts, key=lambda p: -QgsGeometry.fromPolylineXY(p).length())):
            line = QgsGeometry.fromPolylineXY(p)
            pid = k if len(parts) == 1 else f"{k}#{j + 1}"
            paths.append({"id": pid, "key": k, "line": line, "L": line.length(), "segs": [],
                          "sname": segs[0]["sname"]})
    for s in segments:
        mid = s["geom"].interpolate(s["geom"].length() / 2.0)
        cand = [p for p in paths if p["key"] == (s["pkey"] or f"unnamed{s['fid']}")]
        best = min(cand, key=lambda p: p["line"].distance(mid))
        best["segs"].append(s["fid"])
        s["path"] = best["id"]
    path_by_id = {p["id"]: p for p in paths}
    print(f"-> {len(paths)} flow paths from {len(by_key)} stream names.")

    # FIS cross-sections -> paths BY GEOMETRY (v4). An XS belongs to the path
    # its line crosses. When it crosses several (near a confluence, or a wide
    # XS spanning a tributary), the path whose name matches the XS's water
    # name wins; otherwise the crossing nearest the XS's middle, provided it
    # is reasonably central. Names never exclude a single, central crossing,
    # so file-derived centerline names ('dtl_reems_crk_upper_cl.shp') cannot
    # cost a path its FIS profile.
    for P in paths:
        P["skey"] = stream_key(P["sname"])
        P["bbox"] = P["line"].boundingBox()
        P["_xs"] = []
    xs_rows, n_how = [], defaultdict(int)
    for x in xs_feats:
        g = x["geom"]
        gb, gl = g.boundingBox(), g.length()
        mid = g.interpolate(gl / 2.0)
        cands = []
        for P in paths:
            if not gb.intersects(P["bbox"]):
                continue
            ix = g.intersection(P["line"])
            if ix is None or ix.isEmpty():
                continue
            pts = [QgsGeometry.fromPointXY(QgsPointXY(v.x(), v.y())) for v in ix.vertices()]
            if not pts:
                continue
            pt = min(pts, key=lambda q: q.distance(mid))
            name_ok = bool(x["skey"]) and (x["pkey"] == P["key"] or x["skey"] == P["skey"])
            cands.append((pt.distance(mid), P, pt, name_ok))
        if not cands:
            n_how["NO_CROSSING"] += 1
            continue
        named = [c for c in cands if c[3]]
        if named:
            c, how = min(named, key=lambda c: c[0]), "NAME+GEOMETRY"
        else:
            c = min(cands, key=lambda c: c[0])
            how = "GEOMETRY" if (len(cands) == 1 or c[0] <= XS_CENTRAL_FRACTION * gl) else None
            if how and x["skey"] and c[1]["skey"]:
                how = "GEOMETRY (names differ)"
        if how is None:
            n_how["REJECTED (off-centre, names differ)"] += 1
            xs_rows.append({"xs_fid": x["fid"], "xs_name": x["name"], "path": c[1]["id"],
                            "path_name": c[1]["sname"], "how": "REJECTED", "offset_from_mid_ft": c[0]})
            continue
        n_how[how] += 1
        P = c[1]
        P["_xs"].append((P["line"].lineLocatePoint(c[2]), x))
        xs_rows.append({"xs_fid": x["fid"], "xs_name": x["name"], "path": P["id"], "path_name": P["sname"],
                        "how": how, "offset_from_mid_ft": c[0]})
    write_csv(os.path.join(out_dir, "XS_Assignment.csv"), xs_rows,
              ["xs_fid", "xs_name", "path", "path_name", "how", "offset_from_mid_ft"])
    print("-> FIS cross-sections tied to paths: " + ", ".join(f"{k} {v}" for k, v in sorted(n_how.items())))

    # Orientation: (1) the FIS profile (1% WSE falls downstream: sign of a
    # least-squares slope, robust to a single odd XS); (2) the DEM -- the
    # lower end is the mouth; (3) the end that meets another path;
    # (4) digitising direction. v3 went straight to (3), which reversed
    # Reems Creek: both its ends touch another path.
    for P in paths:
        P["xs"] = []
        if len(P["_xs"]) >= 2:
            raw = np.array([t[0] for t in P["_xs"]])
            gx = [t[1] for t in P["_xs"]]
            w = np.array([x["wse"] for x in gx])
            bed = np.array([x["bed"] for x in gx])
            o = np.argsort(raw)
            raw, w, bed, gx = raw[o], w[o], bed[o], [gx[i] for i in o]
            slope = np.polyfit(raw, w, 1)[0] if np.ptp(raw) > 0 else 0.0
            P["flip"] = bool(slope < 0) if slope != 0 else bool(w[0] > w[-1])
            P["orient"] = "FIS"
        else:
            raw, w, bed, gx = [], [], [], []
            P["flip"], P["orient"] = None, None
        P["_raw"] = (raw, w, bed, gx)
        del P["_xs"]
    for P in paths:
        if P["flip"] is not None:
            continue
        if dem_sources:
            n_end = max(2, int(min(ORIENT_END_FT, P["L"] / 4.0) / 25.0))
            d_ = np.linspace(0.0, min(ORIENT_END_FT, P["L"] / 4.0), n_end)
            z0 = thalweg_at([P["line"].interpolate(d).asPoint() for d in d_])
            z1 = thalweg_at([P["line"].interpolate(P["L"] - d).asPoint() for d in d_])
            if np.isfinite(z0).any() and np.isfinite(z1).any():
                m0, m1 = float(np.nanmedian(z0)), float(np.nanmedian(z1))
                if abs(m1 - m0) >= ORIENT_MIN_RELIEF:
                    P["flip"], P["orient"] = bool(m0 > m1), "DEM"
                    P["end_z"] = (m0, m1)
                    continue
        p0 = QgsGeometry.fromPointXY(QgsPointXY(P["line"].vertexAt(0)))
        p1 = QgsGeometry.fromPointXY(QgsPointXY(P["line"].vertexAt(P["line"].constGet().nCoordinates() - 1)))
        d0 = min((Q["line"].distance(p0) for Q in paths if Q is not P), default=1e9)
        d1 = min((Q["line"].distance(p1) for Q in paths if Q is not P), default=1e9)
        if min(d0, d1) <= cfg["junction_snap"]:
            P["flip"], P["orient"] = (d1 < d0), "JUNCTION"
        else:
            P["flip"], P["orient"] = False, "DIGITIZED (unverified)"
    n_or = defaultdict(int)
    for P in paths:
        n_or[P["orient"]] += 1
    print("-> Orientation: " + ", ".join(f"{k} {v}" for k, v in sorted(n_or.items())))

    def station(P, geom_point):
        s = P["line"].lineLocatePoint(geom_point)
        return P["L"] - s if P["flip"] else s

    def point_at(P, s):
        d = P["L"] - s if P["flip"] else s
        return P["line"].interpolate(min(max(d, 0.0), P["L"])).asPoint()

    def hwm_station(P, x, y, s_cl):
        """v4d: the station the MAP gives the point (x, y) -- the FIS XS lines
        (dog-legs included) carry their stations, the centerline its own, and
        the field is linear between them (as the mapping's station field). Only
        XS within XS_STATION_WINDOW of the centerline station are used. Falls
        back to the centerline projection s_cl where the field is undefined or
        disagrees by more than XS_STATION_MAX_SHIFT."""
        near = [(g, s_) for g, s_ in P.get("xs", []) if abs(s_ - s_cl) <= XS_STATION_WINDOW]
        if len(near) < 2:
            return s_cl
        seeds, vals = [], []
        for g, s_ in near:
            dense_ = g["geom"].densifyByDistance(25.0)     # keep a reference: vertices() reads it lazily
            for v in dense_.vertices():
                seeds.append((v.x(), v.y()))
                vals.append(s_)
        lo_, hi_ = min(s_ for _, s_ in near), max(s_ for _, s_ in near)
        for s_ in np.arange(max(lo_, 0.0), min(hi_, P["L"]) + 0.1, 10.0):
            q_ = point_at(P, s_)
            seeds.append((q_.x(), q_.y()))
            vals.append(s_)
        try:
            v_ = float(LinearNDInterpolator(np.array(seeds), np.array(vals))(x, y))
        except Exception:
            return s_cl
        if not np.isfinite(v_) or abs(v_ - s_cl) > XS_STATION_MAX_SHIFT:
            return s_cl
        return v_

    for P in paths:
        raw, w, bed, gx = P.pop("_raw")
        if len(gx) >= 2:
            st = (P["L"] - raw) if P["flip"] else raw
            o = np.argsort(st)
            st, w, bed, gx = st[o], w[o], bed[o], [gx[i] for i in o]
            keep = np.concatenate([[True], np.diff(st) > 0.01])
            P["fis_st"], P["fis_w"], P["fis_bed"] = st[keep], w[keep], bed[keep]
            P["xs"] = [(g, s_) for g, s_, k_ in zip(gx, st, keep) if k_]
        else:
            P["fis_st"] = P["fis_w"] = P["fis_bed"] = np.array([])

    # v5.1: cross-sections that look attached to the wrong stream are listed, and a person decides.
    if cfg.get("xs_screen_ft", 0) > 0:
        open_ = 0
        for r_ in screen_xs(paths, float(cfg["xs_screen_ft"])):
            r_.pop("geom")
            dc = decisions.get(("xs", xs_layer_name, str(r_["xs_fid"])))
            r_.update({k_: (dc or {}).get(k_, "") for k_ in ("decision", "reason", "decided_by", "date")})
            open_ += dc is None
            xs_review.append(r_)
        write_csv(os.path.join(out_dir, "XS_Review.csv"), xs_review,
                  ["xs_fid", "xs_name", "attached_to", "station", "wse_1pct", "next_downstream_1pct", "next_upstream_1pct",
                   "named_stream_nearby", "distance_ft", "decision", "reason", "decided_by", "date"])
        n_out = sum(1 for r_ in xs_review if r_.get("decision") == "leave out")
        print(f"-> Cross-section screening: {n_out} left out by decision, {len(xs_review) - n_out - open_} kept by decision, "
              f"{open_} waiting for a decision (XS_Review.csv).")
        if open_:
            print(f"   {open_} flagged cross-section(s) have no decision and are KEPT in this run. To change that, add a row for each "
                  f"to the decisions file (keep / leave out, reason, name) and run again: {os.path.join(out_dir, 'XS_Review.csv')}")

    # Junctions: which path does each path's mouth (station 0) flow into?
    for P in paths:
        mouth = QgsGeometry.fromPointXY(point_at(P, 0.0))
        best = None
        for Q in paths:
            if Q is P:
                continue
            d = Q["line"].distance(mouth)
            if d <= cfg["junction_snap"] and (best is None or d < best[0]):
                best = (d, Q)
        if best:
            P["receiving"] = best[1]["id"]
            P["recv_station"] = station(best[1], mouth)
        else:
            P["receiving"], P["recv_station"] = None, None

    # ---- Mapped structures (optional) ---------------------------------------------
    # Each structure is tied to the path its line crosses (nearest crossing to
    # the structure's middle), and stationed on it. Pieces of one structure
    # split across map tiles or counties share an ID and are merged.
    for P in paths:
        P["known_struct"] = []
    struct_rows = []
    s_layers = [l for l in (cfg.get("structures") or []) if l is not None and l.isValid()]
    if s_layers:
        merged_s = {}
        for lyr in s_layers:
            flds = [f.name() for f in lyr.fields()]
            id_f, ty_f = find_field(flds, STRUCT_ID_FIELDS), find_field(flds, STRUCT_TYPE_FIELDS)
            tx_f = [n for n in (find_field(flds, (k,)) for k in STRUCT_TEXT_FIELDS) if n]
            xf_s = xf_for(lyr)
            for f in lyr.getFeatures():
                g = QgsGeometry(f.geometry())
                if g.isEmpty():
                    continue
                if xf_s:
                    g.transform(xf_s)
                sid = f[id_f] if id_f else None
                key = str(sid) if sid not in (None, "") and str(sid).upper() != "NULL" else f"{lyr.id()}:{f.id()}"
                if key in merged_s:
                    merged_s[key]["geom"] = merged_s[key]["geom"].combine(g)
                    continue
                code = str(f[ty_f]) if ty_f and f[ty_f] is not None else ""
                text = " | ".join(str(f[n]) for n in tx_f if f[n] not in (None, "") and str(f[n]).upper() != "NULL")
                typ = STRUCT_TYPE_CODES.get(code)
                if typ is None:
                    tl = text.lower()
                    typ = next((t for k_, t in (("dam", "Dam"), ("culvert", "Culvert"), ("weir", "Weir"),
                                                ("footbridge", "Footbridge"), ("bridge", "Bridge")) if k_ in tl),
                               code or "Structure")
                merged_s[key] = {"geom": g, "id": key, "type": typ, "text": text[:120], "layer": lyr.name()}
        n_s = defaultdict(int)
        for S in merged_s.values():
            g = S["geom"]
            gb = g.boundingBox()
            mid = g.centroid()
            cands = []
            for P in paths:
                if not gb.buffered(STRUCT_SNAP_FT).intersects(P["bbox"]):
                    continue
                ix = g.intersection(P["line"])
                if ix is not None and not ix.isEmpty():
                    pts = [QgsGeometry.fromPointXY(QgsPointXY(v.x(), v.y())) for v in ix.vertices()]
                    if pts:
                        pt = min(pts, key=lambda q: q.distance(mid))
                        cands.append((pt.distance(mid), 0, P, pt))
                        continue
                d_ = P["line"].distance(mid)
                if d_ <= STRUCT_SNAP_FT:
                    cands.append((d_, 1, P, P["line"].nearestPoint(mid)))
            row = {"struct_id": S["id"], "type": S["type"], "text": S["text"], "layer": S["layer"],
                   "path": "", "station": None, "how": "NO_PATH"}
            if cands:
                d_, nc, P, pt = min(cands, key=lambda c: (c[1], c[0]))
                s_ = station(P, pt)
                P["known_struct"].append({"s": s_, "type": S["type"], "id": S["id"]})
                row.update(path=P["id"], station=s_, how="CROSSES" if nc == 0 else "NEAR")
            n_s[row["how"]] += 1
            struct_rows.append(row)
        print(f"-> {len(merged_s)} mapped structures from {len(s_layers)} layer(s): "
              + ", ".join(f"{k} {v}" for k, v in sorted(n_s.items())))
    depth_of = {}

    def tree_depth(pid, seen=()):
        if pid in depth_of:
            return depth_of[pid]
        r = path_by_id[pid]["receiving"]
        depth_of[pid] = 0 if (r is None or r in seen) else tree_depth(r, seen + (pid,)) + 1
        return depth_of[pid]
    for P in paths:
        tree_depth(P["id"])

    # ---- HWMs: association (nearest centerline + name-aware + dual) ---------------
    hfields = [f.name() for f in hwm_layer.fields()]
    he_f = find_field(hfields, HWM_ELEV_FIELDS)
    hs_f, hq_f, hid_f = (find_field(hfields, HWM_STREAM_FIELDS), find_field(hfields, HWM_QUALITY_FIELDS),
                         find_field(hfields, HWM_ID_FIELDS))
    if not he_f:
        QMessageBox.critical(None, "Helene WSE", f"No HWM elevation field ({', '.join(HWM_ELEV_FIELDS)}).")
        return
    xf = xf_for(hwm_layer)
    seg_key_index = defaultdict(list)
    for s in segments:
        if s["skey"]:
            seg_key_index[s["skey"]].append(s)
    # every stream name the network knows: centerline names AND the cross-sections' water names (county
    # centerline names are often file- or code-like, while the XS carry the real name)
    known_keys = set(seg_key_index) | {x["skey"] for x in xs_feats if x.get("skey")}
    hwms = []
    for f in hwm_layer.getFeatures():
        try:
            e = float(f[he_f])
        except (TypeError, ValueError):
            continue
        if not np.isfinite(e) or e <= -900:
            continue
        pt = f.geometry().centroid().asPoint()
        if xf:
            pt = xf.transform(pt)
        q = f[hq_f] if hq_f else None
        hwms.append({"hwm_fid": f.id(), "hwm_id": str(f[hid_f]) if hid_f else str(f.id()), "elev": e,
                     "x": pt.x(), "y": pt.y(), "stream": str(f[hs_f]) if hs_f else None,
                     "quality": None if q is None else str(q), "sigma": quality_sigma(q, cfg["sigma_set"]), "flag": "",
                     "alth": q is not None and str(q).strip().lower() in ALTH_QUALITY})
    by_hid = defaultdict(list)
    for h in hwms:
        by_hid[h["hwm_id"]].append(h)
    for (kind_, _, id_), r_ in decisions.items():
        if kind_ != "hwm":
            continue
        if len(by_hid[id_]) != 1:
            raise ValueError(f"Decision for HWM {id_}: {len(by_hid[id_])} marks have that id")
        check_decision(r_, by_hid[id_][0]["stream"], by_hid[id_][0]["elev"])
        by_hid[id_][0].update(decision=r_["decision"], reason=r_["reason"])
    for h in hwms:
        p = QgsGeometry.fromPointXY(QgsPointXY(h["x"], h["y"]))
        _, i = seg_tree.query([h["x"], h["y"]])
        near = seg_by_fid[int(seg_owner[i])]
        d_near = p.distance(near["geom"])
        rule_ = (cfg.get("hwm_rule") or {}).get(h["hwm_id"])
        if rule_ == "drop":
            h.update(assoc="HELD_OUT", paths=[], seg_name=near["name"], dist_cl=d_near)
            continue
        if rule_ == "fis" and near["fid"] > cfg["n_fis_segments"]:
            near = min((s for s in segments if s["fid"] <= cfg["n_fis_segments"]), key=lambda s: p.distance(s["geom"]))
            d_near = p.distance(near["geom"])
        segs_for = []
        hk = stream_key(h["stream"])
        same = None
        if hk and near["skey"] and hk != near["skey"] and seg_key_index.get(hk):
            same = min(seg_key_index[hk], key=lambda s: p.distance(s["geom"]))
            d_same = p.distance(same["geom"])
            h["same_name_dist"] = d_same      # recorded for Helene_Parameter_Analysis.py (name_ratio)
            if not (d_same <= lim_match[same["fid"]] and d_same <= cfg["name_ratio"] * d_near):
                same = None
        if rule_ == "fis" and same is not None and same["fid"] > cfg["n_fis_segments"]:
            same = None
        if (same is None and hk and hk not in known_keys and cfg.get("unmapped_stream_ft", 0) > 0
                and cfg["unmapped_stream_ft"] < d_near <= lim_match[near["fid"]]):
            h["assoc"] = "UNMAPPED_STREAM"          # on a side creek the network does not map
        elif same is not None:
            segs_for.append(same)
            if cfg["confluence_both"] and d_near <= lim_match[near["fid"]]:
                segs_for.append(near)       # v4c: confluence counts for both (v4d: own river only)
            h["assoc"] = "STREAM_NAME"
        elif d_near <= lim_match[near["fid"]]:
            segs_for.append(near)
            h["assoc"] = "NEAREST"
        else:
            h["assoc"] = "TOO_FAR"
        h["paths"] = []
        for s in segs_for:
            P = path_by_id[s["path"]]
            if P["id"] not in [q_[0] for q_ in h["paths"]]:
                s_cl = station(P, p)
                s_h = hwm_station(P, h["x"], h["y"], s_cl) if cfg["xs_station"] else s_cl
                h["paths"].append((P["id"], s_h))
                h.setdefault("st_shift", []).append(s_h - s_cl)
        if (h.get("decision") or "").startswith("assign to ") and (h["paths"] or (path_by_id.get(h["decision"][10:].partition(" at ")[0]) or {"line": QgsGeometry()})["line"].distance(p) <= 5000.0 and h["decision"][10:].partition(" at ")[0] in path_by_id):   # not a mark of another basin, where a path can have the same name
            tgt, _, at_ = h["decision"][10:].partition(" at ")      # "assign to <path>" or "assign to <path> at <station, ft>"
            if tgt not in path_by_id:
                raise ValueError(f"Decision for HWM {h['hwm_id']}: there is no stream path {tgt}")
            P = path_by_id[tgt]; s_cl = station(P, p)
            s_h = float(at_) if at_ else hwm_station(P, h["x"], h["y"], s_cl) if cfg["xs_station"] else s_cl
            segs_for = [min((s for s in segments if s.get("path") == tgt), key=lambda s: p.distance(s["geom"]))]
            h["assoc"] = "REVIEW"; h["paths"] = [(tgt, s_h)]; h["st_shift"] = [s_h - s_cl]
        h["seg_name"] = segs_for[0]["name"] if segs_for else near["name"]
        h["dist_cl"] = d_near

    # ---- Residual data per path ------------------------------------------------------
    obs = defaultdict(list)     # path id -> list of dicts
    alth_obs = defaultdict(list)   # path id -> ALTH (lower-bound) marks, checked after prediction
    pair_lags, pair_diffs = [], []
    reviewed_out = []           # v5.1: (path id, observation) of marks a person left out
    n_dem_trend = 0
    for P in paths:
        P["trend"] = "FIS" if len(P["fis_st"]) >= 2 and cfg.get("trend_mode", "fis") == "fis" else None
        if P["trend"] == "FIS" and cfg.get("n_fis_segments") and all(s["fid"] > cfg["n_fis_segments"] for s in segments if s.get("path") == P["id"]):
            P["trend"] = None                        # a creek with no flood study keeps the lidar trend even where a few cross-sections cross it
    # DEM thalweg trend for paths with HWMs but no FIS.
    need_dem = [P for P in paths if P["trend"] is None and any(P["id"] == q[0] for h in hwms for q in h["paths"])]
    stage_m = json.load(open(cfg["stage_model"])) if cfg.get("stage_model") else None
    if stage_m:
        # With a stage model every path without FIS gets a trend, HWMs or not: paths with no HWMs are mapped
        # only in the 'modeled' tier (trend alone, SD = the stage model's leave-basin-out RMSE).
        need_dem = [P for P in paths if P["trend"] is None]
    da_s = None
    if stage_m and cfg.get("drainage_area") and os.path.isfile(cfg["drainage_area"]):
        _d = gdal.Open(cfg["drainage_area"])
        _raw = _d.GetRasterBand(1).ReadAsArray().astype(np.float64)
        _nd = _d.GetRasterBand(1).GetNoDataValue()
        _arr = np.abs(_raw)
        if _nd is not None:
            _arr[_raw == _nd] = np.nan
        _gt = _d.GetGeoTransform()
        _d = None
        _rad = int(math.ceil(DA_SNAP_FT / abs(_gt[1])))

        def da_s(x, y):
            c_ = int((x - _gt[0]) / _gt[1])
            r_ = int((y - _gt[3]) / _gt[5])
            w_ = _arr[max(r_ - _rad, 0):r_ + _rad + 1, max(c_ - _rad, 0):c_ + _rad + 1]
            return float(np.nanmax(w_)) if w_.size and np.isfinite(w_).any() else np.nan
    if stage_m:
        print(f"-> DEM trend = thalweg + stage(DA): {stage_m.get('bias', 1.0):.3f} * exp({stage_m['a']:.3f} + "
              f"{stage_m['b']:.3f} ln DA)" + ("" if da_s else "  (NO drainage-area raster: bare thalweg)"))
    for P in need_dem:
        if not dem_sources:
            continue
        st = np.arange(0.0, P["L"] + 0.1, THALWEG_STEP)
        z = thalweg_at([point_at(P, s) for s in st])
        P["thalweg"] = (st, z.copy())
        if np.isnan(z).all():
            continue
        i0 = int(np.argmax(np.isfinite(z)))
        z[:i0] = z[i0]                                                 # no -inf at a DEM-less mouth
        if cfg.get("thalweg_smooth_ft", 0) > 0:
            z = interp_nan(st, st[np.isfinite(z)], z[np.isfinite(z)]) if np.isfinite(z).sum() >= 2 else z
            w_ = max(1, int(round(cfg["thalweg_smooth_ft"] / THALWEG_STEP)) | 1)
            z = ndimage.median_filter(z, size=w_, mode="nearest")
            z = isotonic_increasing(z)                                 # least-squares monotone fit
        else:
            z = np.maximum.accumulate(np.where(np.isnan(z), -np.inf, z))   # monotone: never lower upstream
        bed_ = z.copy()
        if stage_m and da_s:
            sd_ = np.arange(0.0, P["L"] + 0.1, DA_STEP_FT)
            a_ = np.array([da_s(q_.x(), q_.y()) for q_ in (point_at(P, s_) for s_ in sd_)])
            if np.isfinite(a_).any():
                a_ = np.interp(sd_, sd_[np.isfinite(a_)], a_[np.isfinite(a_)])
                a_ = np.maximum.accumulate(a_[::-1])[::-1]               # never larger upstream
                stg = stage_m.get("bias", 1.0) * np.exp(stage_m["a"] + stage_m["b"] * np.log(np.maximum(a_, 0.05)))
                z = z + np.interp(st, sd_, stg)
                z = np.maximum.accumulate(z)                             # trend never falls going upstream
        P["fis_st"], P["fis_w"], P["fis_bed"] = st, z, bed_
        P["trend"] = "DEM_STAGE" if stage_m and da_s else "DEM_THALWEG"
        n_dem_trend += 1
    withheld = {l.strip() for l in open(cfg["holdout_file"], encoding="utf-8") if l.strip()} if cfg.get("holdout_file") else set()
    for h in hwms:
        h["obs"] = []
        for ip_, (pid, s) in enumerate(h["paths"]):
            s_cl_ = s - (h.get("st_shift") or [0.0] * (ip_ + 1))[ip_]   # centerline-projection station
            P = path_by_id[pid]
            if P["trend"] is None or len(P["fis_st"]) < 2:
                h["flag"] = h["flag"] or "PATH_HAS_NO_FIS_OR_DEM_TREND"
                continue
            if s < P["fis_st"][0] - 50 or s > P["fis_st"][-1] + 50:
                h["flag"] = h["flag"] or "OUTSIDE_FIS_REACH"
                continue
            F = float(np.interp(s, P["fis_st"], P["fis_w"]))
            o = {"h": h, "s": float(s), "F": F, "r": h["elev"] - F, "e": h["sigma"] ** 2, "used": True,
                 "e0": h["sigma"] ** 2,          # quality-only error variance
                 "s_cl": float(s_cl_),
                 "poor": str(h["quality"] or "").strip().lower() == "poor",
                 "d": P["line"].distance(QgsGeometry.fromPointXY(QgsPointXY(h["x"], h["y"])))}
            if h.get("decision") in ("leave out", "other creek"):
                o["used"] = False
                h["flag"] = ("LEFT_OUT_BY_REVIEW: " if h["decision"] == "leave out" else "OTHER_CREEK_BY_REVIEW: ") + h["reason"]
                h["obs"].append((pid, o))
                reviewed_out.append((pid, o))
                continue
            if h["hwm_id"] in withheld:
                o["used"] = False
                h["flag"] = "WITHHELD"
                h["obs"].append((pid, o))
                reviewed_out.append((pid, o))
                continue
            if h["alth"]:
                # Lower bound: kept out of the variogram and kriging; checked against
                # the finished surface instead.
                alth_obs[pid].append(o)
                continue
            obs[pid].append(o)
            h["obs"].append((pid, o))
    for pid, L_ in obs.items():
        L_.sort(key=lambda o: o["s"])
        for i in range(len(L_)):
            for j in range(i + 1, len(L_)):
                pair_lags.append(abs(L_[j]["s"] - L_[i]["s"]))
                pair_diffs.append(L_[j]["r"] - L_[i]["r"])
    n_obs = sum(len(v) for v in obs.values())
    n_far = sum(1 for h in hwms if h["assoc"] == "TOO_FAR")
    n_unm = sum(1 for h in hwms if h["assoc"] == "UNMAPPED_STREAM")
    print(f"-> {len(hwms)} HWMs: {n_far} too far from every segment (other basins / unmapped streams) "
          f"ignored; {n_unm} named for an unmapped stream > {cfg.get('unmapped_stream_ft', 0):g} ft from the network "
          f"ignored ({', '.join(h['hwm_id'] + ' ' + str(h['stream']) for h in hwms if h['assoc'] == 'UNMAPPED_STREAM')[:400]}); {n_obs} residual observations on {len(obs)} paths "
          f"({n_dem_trend} path(s) use a DEM-thalweg trend -- LOW_CONFIDENCE); "
          f"{sum(len(v) for v in alth_obs.values())} 'At Least This High' marks kept as lower bounds.")
    if n_obs < 3:
        QMessageBox.warning(None, "Helene WSE", "Fewer than 3 HWMs fall on paths with an FIS profile.")
        return

    # ---- Variogram ------------------------------------------------------------------
    # Either FIT from this run's residuals (and save), or LOAD a saved model so
    # that surfaces are reproducible and comparable across runs / watersheds.
    mean_e = float(np.mean([o["e"] for v in obs.values() for o in v]))
    fit, vbins = fit_power_variogram(pair_lags, pair_diffs, cfg["max_lag"])
    vg_source = "fitted from this run's HWM residuals"
    vg_model_loaded = {}
    # A basin whose HWMs cannot support a fit (too few pairs on any one path) borrows the fallback
    # model (the wrapper passes the French Broad calibration) instead of a crude linear default;
    # the borrowed model is then scaled to this basin's HWMs (borrow_calibrate).
    if (not cfg.get("variogram_file") and fit is None and cfg.get("fallback_variogram_file")
            and os.path.isfile(cfg["fallback_variogram_file"])):
        print(f"   ⚠️ Too few residual pairs to fit a variogram; borrowing {cfg['fallback_variogram_file']}.")
        cfg["variogram_file"] = cfg["fallback_variogram_file"]
    if cfg.get("variogram_file"):
        try:
            with open(cfg["variogram_file"], encoding="utf-8") as fh:
                vm = json.load(fh)
            vg_model_loaded = vm
            if vm.get("model") not in ("power", "exponential"):
                raise ValueError(f"unsupported model '{vm.get('model')}'")
            vg = PowerVariogram(vm["c0"], vm["b"], vm["a"], vm["mean_err_var"], vm["model"])
            vg_err = float(vm["mean_err_var"])
            vg_source = f"LOADED from {cfg['variogram_file']} (fitted {vm.get('fitted_on', '?')}, " \
                        f"{vm.get('n_pairs', '?')} pairs)"
        except (OSError, ValueError, KeyError) as e_:
            QMessageBox.critical(None, "Helene WSE", f"Could not load the variogram file:\n{e_}")
            return
    else:
        if fit is None:
            fit = (mean_e, 1e-3, 1.0)
            vg_source = "DEFAULT linear model (too few residual pairs to fit)"
            print("   ⚠️ Too few residual pairs to fit a variogram; using a linear default.")
        vg = PowerVariogram(fit[0], fit[1], fit[2], mean_e)
        vg_err = mean_e
        nugget_rows = []
        if int(cfg.get("nugget_cv", 1)):
            groups = []
            for L_ in obs.values():
                groups.append((np.array([o["s"] for o in L_]), np.array([o["r"] for o in L_]),
                               np.array([o["e"] for o in L_])))
            vg, nugget_rows, n_scr = select_nugget(groups, vg, mean_e, int(cfg["krige_k"]), cfg["z_exclude"])
            ch = next((r_ for r_ in nugget_rows if r_["chosen"]), None)
            if ch:
                vg_source += (f"; microscale nugget {ch['microscale_ft2']:g} ft^2 chosen by leave-one-out log score "
                              f"({n_scr} HWM(s) with |z| > {cfg['z_exclude']:g} screened out)")
                print(f"-> Nugget by cross-validation: microscale {ch['microscale_ft2']:g} ft^2 "
                      f"(LOO RMSE {ch['loo_rmse_ft']:.2f} ft, median |z| {ch['median_abs_z']:.2f} vs 0.67 ideal, "
                      f"{ch['within_1_96sd']:.0%} within +/-1.96 SD).")
            write_csv(os.path.join(out_dir, "Nugget_Selection.csv"), nugget_rows,
                      ["microscale_ft2", "log_score", "loo_rmse_ft", "median_abs_z", "mean_z2", "within_1_96sd", "chosen"])
    print(f"-> Variogram {vg_source}: {vg.describe()}; this run's mean HWM error variance {mean_e:.3f} ft^2.")
    vg_model = {"model": vg.model, "formula": "gamma(h) = c0 + b * h^a (h in ft, gamma in ft^2)" if vg.model == "power"
                else "gamma(h) = c0 + b * (1 - exp(-3h/a)) (h in ft, gamma in ft^2)",
                "c0": vg.c0, "b": vg.b, "a": vg.a, "mean_err_var": vg_err,
                "microscale_nugget_ft2": vg.c_micro,
                "nugget_selection": [] if cfg.get("variogram_file") else nugget_rows,
                "source": vg_source, "n_pairs": len(pair_lags), "max_lag_ft": cfg["max_lag"],
                "fitted_on": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                "hwm_layer": hwm_layer.source(), "xs_layer": xs_layer.source(), "stream_layer": stream.source()}
    with open(os.path.join(out_dir, "Variogram_Model.json"), "w", encoding="utf-8") as fh:
        json.dump(vg_model, fh, indent=2)
    write_csv(os.path.join(out_dir, "Variogram.csv"),
              [{"lag_ft": b[0], "gamma_CH": b[1], "n_pairs": b[2],
                "gamma_model": float(vg.gy(b[0]) + vg.c0 - vg.c_micro)} for b in vbins],
              ["lag_ft", "gamma_CH", "n_pairs", "gamma_model"])
    K = int(cfg["krige_k"])

    # ---- One variogram per DRAINAGE-AREA class ---------------------------------------
    # Helene's offset above the 1% surface grows with watershed size but varies more
    # slowly along large rivers (docs: DrainageArea_Test). A single pooled variogram
    # therefore overstates the SD on large rivers and understates it on small ones.
    # Each class gets its own power variogram (pairs on the same path, both in the
    # class) and microscale nugget (LOO log score); every kriging step uses the
    # variogram of the class at the location being predicted. Classes with too few
    # pairs fall back to the pooled model. With a LOADED model that holds "classes",
    # those class variograms are used as they are (e.g. borrowed from another basin).
    vg_pooled = vg
    VGC = {}
    CLASS_BINS = {}
    P_DA = {}
    da_rows = []
    loaded_classes = vg_model_loaded.get("classes") or {}

    def da_class(a):
        return int(np.digitize([a], DA_CLASS_BREAKS)[0]) if np.isfinite(a) else -1

    if cfg.get("drainage_area") and os.path.isfile(cfg["drainage_area"]):
        dds = gdal.Open(cfg["drainage_area"])
        raw = dds.GetRasterBand(1).ReadAsArray().astype(np.float64)
        ndv = dds.GetRasterBand(1).GetNoDataValue()
        da_arr = np.abs(raw)
        if ndv is not None:
            da_arr[raw == ndv] = np.nan
        dgt = dds.GetGeoTransform()
        dds = None
        rad = int(math.ceil(DA_SNAP_FT / abs(dgt[1])))

        def da_xy(x, y):
            c_ = int((x - dgt[0]) / dgt[1])
            r_ = int((y - dgt[3]) / dgt[5])
            w_ = da_arr[max(r_ - rad, 0):r_ + rad + 1, max(c_ - rad, 0):c_ + rad + 1]
            return float(np.nanmax(w_)) if w_.size and np.isfinite(w_).any() else np.nan

        for P in paths:
            st_ = np.arange(0.0, P["L"] + 0.1, DA_STEP_FT)
            v_ = np.array([da_xy(q_.x(), q_.y()) for q_ in (point_at(P, s_) for s_ in st_)])
            ok_ = np.isfinite(v_)
            if ok_.any():
                v_ = np.interp(st_, st_[ok_], v_[ok_])
                v_ = np.maximum.accumulate(v_[::-1])[::-1]     # never larger upstream than downstream
                P_DA[P["id"]] = (st_, v_)

        def da_at(P, s):
            t_ = P_DA.get(P["id"])
            return float(np.interp(s, t_[0], t_[1])) if t_ is not None else np.nan

        for pid_, L_ in obs.items():
            for o in L_:
                o["cls"] = da_class(da_at(path_by_id[pid_], o["s"]))
        n_cls = len(DA_CLASS_BREAKS) + 1
        for k_ in range(n_cls):
            lags_, diffs_, G_k = [], [], []
            for L_ in obs.values():
                Lk = sorted([o for o in L_ if o["cls"] == k_], key=lambda o: o["s"])
                for i_ in range(len(Lk)):
                    for j_ in range(i_ + 1, len(Lk)):
                        lags_.append(abs(Lk[j_]["s"] - Lk[i_]["s"]))
                        diffs_.append(Lk[j_]["r"] - Lk[i_]["r"])
                if len(Lk) >= 2:
                    G_k.append((np.array([o["s"] for o in Lk]), np.array([o["r"] for o in Lk]),
                                np.array([o["e"] for o in Lk])))
            n_pairs_k = int(np.sum(np.array(lags_) <= cfg["max_lag"])) if lags_ else 0
            row = {"class": k_, "da_from_sqmi": ([0.0] + list(DA_CLASS_BREAKS))[k_],
                   "da_to_sqmi": (list(DA_CLASS_BREAKS) + [np.inf])[k_], "n_hwm": sum(len(g[0]) for g in G_k),
                   "n_pairs": n_pairs_k}
            lc_ = loaded_classes.get(str(k_))
            if lc_:
                VGC[k_] = PowerVariogram(lc_["c0"], lc_["b"], lc_["a"], lc_["mean_err_var"], vg.model)
                row.update(model="LOADED", c0=VGC[k_].c0, b=VGC[k_].b, a=VGC[k_].a, microscale=VGC[k_].c_micro)
                da_rows.append(row)
                continue
            fit_k, bins_k = fit_power_variogram(lags_, diffs_, cfg["max_lag"]) if n_pairs_k >= DA_MIN_PAIRS \
                else (None, [])
            CLASS_BINS[k_] = bins_k
            if fit_k is None:
                row.update(model="POOLED (too few pairs)")
                da_rows.append(row)
                continue
            base_k = PowerVariogram(fit_k[0], fit_k[1], fit_k[2], mean_e)
            vg_k, _, _ = select_nugget(G_k, base_k, mean_e, K, cfg["z_exclude"])
            VGC[k_] = vg_k
            row.update(model="own", c0=vg_k.c0, b=vg_k.b, a=vg_k.a, microscale=vg_k.c_micro)
            da_rows.append(row)
        with open(os.path.join(out_dir, "Variogram_Class_Bins.json"), "w", encoding="utf-8") as fh:
            json.dump({str(k): [list(map(float, b_)) for b_ in v] for k, v in CLASS_BINS.items()}, fh, indent=1)
        # The class models travel with Variogram_Model.json, so another basin can load them.
        vg_model["classes"] = {str(k): {"c0": v.c0, "b": v.b, "a": v.a, "mean_err_var": v.c0 - v.c_micro,
                                        "da_from_sqmi": ([0.0] + list(DA_CLASS_BREAKS))[k],
                                        "da_to_sqmi": (list(DA_CLASS_BREAKS) + [None])[k]}
                               for k, v in VGC.items()}
        vg_model["da_class_breaks"] = list(DA_CLASS_BREAKS)
        print("-> Drainage-area classes (sq mi breaks " + ", ".join(f"{b:g}" for b in DA_CLASS_BREAKS) + "): "
              + "; ".join(f"class {r['class']}: {r['n_hwm']} HWMs, {r['n_pairs']} pairs, "
                          + (f"{r['model']} {VGC[r['class']].describe()}" if r["class"] in VGC else r["model"])
                          for r in da_rows))
    else:
        print("   ⚠️ No drainage-area raster given; using the pooled variogram everywhere.")

    # ---- Borrowed variograms: calibrate their SCALE on this basin's own HWMs --------------
    # A loaded (borrowed) model carries another basin's variability. Scaling a variogram's
    # spatial part (microscale nugget + b h^a) by s leaves the kriging weights almost unchanged
    # (only the HWMs' own error is not scaled) but scales the uncertainty. s is chosen by the
    # leave-one-out log score over this basin's HWMs, as the nugget is for a fitted model, so the
    # SD matches how well this basin's marks predict each other. With few HWMs s is uncertain;
    # it is reported with the calibration before and after.
    if vg_model_loaded and int(cfg.get("borrow_calibrate", 1)):
        def _scaled(v, s):
            me_ = v.c0 - v.c_micro
            return PowerVariogram(me_ + s * v.c_micro, s * v.b, v.a, me_, v.model)

        def _loo_all(s, screened=()):
            err, var = [], []
            for pid_, L_ in obs.items():
                U = [o for o in L_ if o["used"] and id(o) not in screened]
                if len(U) < 2:
                    continue
                sU = np.array([o["s"] for o in U]); rU = np.array([o["r"] for o in U])
                eU = np.array([o["e"] for o in U]); cU = np.array([o.get("cls", -1) for o in U])
                for k_ in sorted(set(cU)):
                    p_, v_ = loo(sU, rU, eU, _scaled(VGC.get(int(k_), vg_pooled), s), K)
                    m_ = (cU == k_) & np.isfinite(p_) & np.isfinite(v_) & (v_ > 0)
                    err += list(rU[m_] - p_[m_]); var += list(v_[m_])
            err, var = np.array(err), np.array(var)
            if not err.size:
                return None
            z_ = err / np.sqrt(var)
            return {"scale": s, "n": int(err.size), "log_score": float(np.mean(0.5 * np.log(2 * np.pi * var) + 0.5 * z_ ** 2)),
                    "median_abs_z": float(np.median(np.abs(z_))), "within_1_96": float(np.mean(np.abs(z_) <= 1.96)),
                    "loo_rmse_ft": float(np.sqrt(np.mean(err ** 2)))}
        # Screen gross outliers first (|z| > z_exclude under the model as loaded), as the nugget selection
        # does for a fitted model: a few anomalous marks would otherwise inflate the scale for all.
        screened = set()
        for pid_, L_ in obs.items():
            U = [o for o in L_ if o["used"]]
            if len(U) < 2:
                continue
            sU = np.array([o["s"] for o in U]); rU = np.array([o["r"] for o in U])
            eU = np.array([o["e"] for o in U]); cU = [o.get("cls", -1) for o in U]
            for i_, o in enumerate(U):
                p_, v_ = loo(sU, rU, eU, VGC.get(int(cU[i_]), vg_pooled), K)
                if np.isfinite(p_[i_]) and v_[i_] > 0 and abs((rU[i_] - p_[i_]) / math.sqrt(v_[i_])) > cfg["z_exclude"]:
                    screened.add(id(o))
        cal_rows = [r_ for r_ in (_loo_all(s_, screened) for s_ in BORROW_SCALE_CANDIDATES) if r_]
        for r_ in cal_rows:
            r_["n_screened"] = len(screened)
        if cal_rows and cal_rows[0]["n"] >= 3:
            best_ = min(cal_rows, key=lambda r_: r_["log_score"])
            s_best = best_["scale"]
            for r_ in cal_rows:
                r_["chosen"] = r_["scale"] == s_best
            write_csv(os.path.join(out_dir, "Borrowed_Variogram_Calibration.csv"), cal_rows,
                      ["scale", "n", "n_screened", "log_score", "median_abs_z", "within_1_96", "loo_rmse_ft", "chosen"])
            b1 = next(r_ for r_ in cal_rows if r_["scale"] == 1.0)
            print(f"-> Borrowed variogram calibrated on this basin's {best_['n']} HWMs ({len(screened)} with |z| > {cfg['z_exclude']:g} screened out): scale x{s_best:g} "
                  f"(median |z| {b1['median_abs_z']:.2f} -> {best_['median_abs_z']:.2f}, 0.67 ideal; within +/-1.96 "
                  f"{b1['within_1_96']:.0%} -> {best_['within_1_96']:.0%}; SD x{math.sqrt(s_best):.2f} away from HWMs).")
            if s_best != 1.0:
                vg_pooled = _scaled(vg_pooled, s_best)
                VGC = {k_: _scaled(v_, s_best) for k_, v_ in VGC.items()}
                vg = vg_pooled
            vg_model["borrow_scale"] = s_best
            vg_model["borrow_calibration"] = cal_rows
            vg_model["classes"] = {str(k): {"c0": v.c0, "b": v.b, "a": v.a, "mean_err_var": v.c0 - v.c_micro}
                                   for k, v in VGC.items()}
            vg_model["source"] = vg_model.get("source", "") + f"; scaled x{s_best:g} to calibrate on this basin's HWMs"
        else:
            print("   ⚠️ Too few HWMs to calibrate the borrowed variogram; used as loaded.")

    def vg_for(k):
        return VGC.get(k, vg_pooled)

    def vg_at(P, s):
        return vg_for(da_class(da_at(P, s))) if P_DA else vg_pooled

    def loo_cls(P, sU, rU, eU, clsU):
        """LOO where each target uses the variogram of its own drainage-area class."""
        lp = np.full(len(sU), np.nan)
        lv = np.full(len(sU), np.nan)
        for k_ in sorted(set(clsU)):
            p_, v_ = loo(sU, rU, eU, vg_for(k_), K)
            m_ = np.asarray(clsU) == k_
            lp[m_], lv[m_] = p_[m_], v_[m_]
        return lp, lv

    # ---- Per path: structures, tests, domains, kriging, flags -------------------------
    flags = []

    def add_flag(P, s, typ, **kw):
        pt = point_at(P, s)
        flags.append({"x": pt.x(), "y": pt.y(), "path": P["id"], "station": float(s), "type": typ,
                      **{k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in kw.items()}})

    ordered_paths = sorted(paths, key=lambda P: depth_of[P["id"]])
    pool_copies = []            # v5.2: (tributary path id, its observation, the copy on the receiving path)

    def path_passes():
        """Every path, receiving streams first. Then, if marks lie inside backwater pools, all paths again with those marks
        added to the receiving stream at the junction; repeated until the same marks lie inside the pools."""
        flag0 = [(h, h["flag"]) for h in hwms]
        used0 = [(o, o["used"]) for L_ in obs.values() for o in L_]
        had_thalweg = {P["id"] for P in paths if "thalweg" in P}
        before = set()
        for n_pass in range(1, 7):
            yield from ordered_paths
            if not int(cfg.get("pool_marks", 0)):
                return
            inside = [(P, o) for P in ordered_paths if P["trend"] == "FIS" and P["backwater_ft"] > 0 and P["receiving"]
                      and path_by_id[P["receiving"]]["trend"] == "FIS"
                      for o in obs.get(P["id"], []) if not o.get("pool_of") and o["used"] and (o["s"] <= P["backwater_ft"] or o.get("in_pool"))]
            now = {(P["id"], o["h"]["hwm_id"]) for P, o in inside}
            if now == before:
                return
            if n_pass == 6:
                print("   ⚠️ The marks inside the pools still change after 6 passes; the last set is used.")
                return
            before = now
            for h, f_ in flag0:
                h["flag"] = f_
            for o, u_ in used0:
                o["used"] = u_
                for k_ in ("in_pool", "loo_pred", "loo_sd", "loo_z"):
                    o.pop(k_, None)
            flags.clear()
            pool_copies.clear()
            for P in paths:
                P.pop("pred_w", None)
                if P["id"] not in had_thalweg:
                    P.pop("thalweg", None)
            for pid in list(obs):
                obs[pid] = [o for o in obs[pid] if not o.get("pool_of")]
            for P, o in inside:
                R, s_j = path_by_id[P["receiving"]], float(P["recv_station"])
                F_ = float(np.interp(s_j, R["fis_st"], R["fis_w"]))
                c = {**o, "s": s_j, "branch": max(float(o["s"]), 0.0), "F": F_, "r": o["h"]["elev"] - F_, "pool_of": P["id"],
                     "cls": da_class(da_at(R, s_j)) if P_DA else -1}
                o["in_pool"] = True
                pool_copies.append((P["id"], o, c))
                obs[R["id"]].append(c)
                obs[R["id"]].sort(key=lambda q_: q_["s"])
            print(f"-> Pass {n_pass + 1}: {len(inside)} marks inside backwater pools are also used on the receiving stream "
                  f"({', '.join(sorted(i_ for _, i_ in now))}).")

    for P in path_passes():
        O = obs.get(P["id"], [])
        P["hwms"] = []
        st_f, w_f = P["fis_st"], P["fis_w"]
        # Structures: SURVEYED (mapped layer) first -- each spans the FIS
        # cross-section pair that brackets it, whatever the FIS rise there (a
        # bridge with no 1% step can still have jammed in Helene) -- then
        # INFERRED steps from the FIS profile that no surveyed structure explains.
        inferred = detect_structures(st_f, w_f, cfg["struct_gap"], cfg["struct_ratio"],
                                     cfg["struct_min_drop"]) if P["trend"] == "FIS" else []
        zones, meta = [], []
        fis_ok = P["trend"] == "FIS" and len(st_f) >= 2
        for ks in sorted(P["known_struct"], key=lambda k: k["s"]):
            j = int(np.searchsorted(st_f, ks["s"])) if fis_ok else 0
            if fis_ok and 0 < j < len(st_f) and st_f[j] - st_f[j - 1] <= 2 * cfg["struct_gap"]:
                z_ = (float(st_f[j - 1]), float(st_f[j]), float(w_f[j] - w_f[j - 1]))
            else:
                z_ = (ks["s"] - STRUCT_HALF_WIDTH, ks["s"] + STRUCT_HALF_WIDTH, 0.0)
            if zones and abs(zones[-1][0] - z_[0]) < 1e-6 and abs(zones[-1][1] - z_[1]) < 1e-6:
                meta[-1]["id"] += ";" + ks["id"]            # two structures in one XS interval
                continue
            zones.append(z_)
            meta.append({"source": "SURVEYED", "struct_type": ks["type"], "id": ks["id"], "confirmed": False})
        n_known_zones = len(zones)
        for a_, b_, r_ in inferred:
            hit = [i for i in range(n_known_zones) if a_ < zones[i][1] and b_ > zones[i][0]]
            if hit:
                for i in hit:
                    meta[i]["confirmed"] = True             # the profile rule found this surveyed structure
                continue
            zones.append((a_, b_, r_))
            meta.append({"source": "INFERRED", "struct_type": "", "id": "", "confirmed": False})
        o_ = np.argsort([z_[0] for z_ in zones]) if zones else []
        P["structures"] = [zones[i] for i in o_]
        P["struct_meta"] = [meta[i] for i in o_]
        P["n_struct_surveyed"] = n_known_zones
        P["n_struct_inferred"] = len(zones) - n_known_zones
        P["n_struct_confirmed"] = sum(1 for m in meta if m["confirmed"])
        P["structures_plot"] = []
        splits = []
        for (s_dn, s_up, rise), sm in zip(P["structures"], P["struct_meta"]):
            dn = [o for o in O if s_dn - cfg["struct_test_dist"] <= o["s"] < s_dn]
            up = [o for o in O if s_up < o["s"] <= s_up + cfg["struct_test_dist"]]
            if dn and up:
                pd, vd = krige_local(positions(dn), [o["r"] for o in dn], [o["e"] for o in dn], [s_dn],
                                     vg_at(P, s_dn), K)
                pu, vu = krige_local(positions(up), [o["r"] for o in up], [o["e"] for o in up], [s_up],
                                     vg_at(P, s_up), K)
                z = float((pu[0] - pd[0]) / math.sqrt(max(vd[0] + vu[0], 1e-9)))
                kind = "STRUCTURE_STEP_HELENE" if abs(z) > cfg["z_flag"] else "STRUCTURE_STEP_FIS"
                if kind == "STRUCTURE_STEP_HELENE":
                    splits.append(0.5 * (s_dn + s_up))
                add_flag(P, 0.5 * (s_dn + s_up), kind, fis_rise=rise, resid_jump=float(pu[0] - pd[0]), z=z,
                         n_dn=len(dn), n_up=len(up), source=sm["source"], struct_type=sm["struct_type"],
                         struct_id=sm["id"])
                P["structures_plot"].append((s_dn, s_up, rise, kind))
                sm.update(test=kind, z=z, resid_jump=float(pu[0] - pd[0]))
            else:
                P["structures_plot"].append((s_dn, s_up, rise, "STRUCTURE_FIS_UNTESTED"))
                sm.update(test="UNTESTED", z=None, resid_jump=None)
            sm.update(s_dn=s_dn, s_up=s_up, fis_rise=rise)
        P["n_struct_tested"] = sum(1 for x in P["structures_plot"] if x[3] != "STRUCTURE_FIS_UNTESTED")
        P["n_helene_steps"] = len(splits)
        bounds_ = [-np.inf] + sorted(splits) + [np.inf]
        domains = [(bounds_[i], bounds_[i + 1]) for i in range(len(bounds_) - 1)]

        # Prediction stations: the FIS reach (plus the reach down to the mouth
        # for backwater), every profile_step, plus XS and structure stations.
        if len(st_f) >= 2:
            pred_st = np.unique(np.concatenate([np.arange(0.0, st_f[-1], cfg["profile_step"]), st_f, [st_f[-1]]]))
        else:
            pred_st = np.arange(0.0, P["L"] + 0.1, cfg["profile_step"])
        F_pred = np.interp(pred_st, st_f, w_f) if len(st_f) >= 2 else np.full(pred_st.size, np.nan)
        in_fis = (pred_st >= st_f[0]) & (pred_st <= st_f[-1]) if len(st_f) >= 2 else np.zeros(pred_st.size, bool)
        r_pred = np.full(pred_st.size, np.nan)
        v_pred = np.full(pred_st.size, np.inf)
        dom_id = np.full(pred_st.size, -1)
        loo_rows = []
        if P["id"] in P_DA:                      # v4c: drainage-area class of every prediction station
            cls_p = np.digitize(np.interp(pred_st, P_DA[P["id"]][0], P_DA[P["id"]][1]), DA_CLASS_BREAKS)
        else:
            cls_p = np.full(pred_st.size, -1)
        P["da_cls"] = cls_p
        for di, (a, b) in enumerate(domains):
            D = [o for o in O if a < o["s"] <= b]
            if not D:
                continue
            for rnd in range(2):
                U = [o for o in D if o["used"]]
                sU = positions(U)
                rU = np.array([o["r"] for o in U])
                eU = np.array([o["e"] for o in U])
                lp, lv = loo_cls(P, sU, rU, eU, [o.get("cls", -1) for o in U])
                for o, p_, v_ in zip(U, lp, lv):
                    o["loo_pred"], o["loo_sd"] = float(p_), float(math.sqrt(v_)) if np.isfinite(v_) else None
                    o["loo_z"] = float((o["r"] - p_) / math.sqrt(v_)) if np.isfinite(v_) and v_ > 0 else None
                worst = max(U, key=lambda o: abs(o.get("loo_z") or 0.0)) if U else None
                if int(cfg["auto_exclude"]) and rnd == 0 and worst is not None and len(U) >= 3 and abs(worst.get("loo_z") or 0) > cfg["z_exclude"]:
                    worst["used"] = False
                    continue
                break
            for o in D:
                z = o.get("loo_z")
                if z is not None and abs(z) > cfg["z_flag"] and not o.get("in_pool"):   # in a pool: judged on the receiving stream
                    o["h"]["flag"] = "HWM_OUTLIER" + ("" if o["used"] else " (excluded)")
                    add_flag(P, o["s"], "HWM_OUTLIER", z=z, hwm_id=o["h"]["hwm_id"], excluded=not o["used"],
                             resid=o["r"])
            U = [o for o in D if o["used"]]
            # Discontinuities between consecutive HWMs with no structure between.
            for o1, o2 in zip(U[:-1], U[1:]):
                if any(s_dn >= o1["s"] and s_up <= o2["s"] for s_dn, s_up, _ in P["structures"]):
                    continue
                var = 2 * float(vg_at(P, 0.5 * (o1["s"] + o2["s"])).gy(stream_distance(*positions([o1, o2]))[()])) + o1["e"] + o2["e"]
                z = (o2["r"] - o1["r"]) / math.sqrt(max(var, 1e-9))
                if abs(z) > cfg["z_flag"]:
                    add_flag(P, 0.5 * (o1["s"] + o2["s"]), "DISCONTINUITY_NO_STRUCTURE", z=z,
                             resid_jump=o2["r"] - o1["r"], hwm_dn=o1["h"]["hwm_id"], hwm_up=o2["h"]["hwm_id"])
            m = (pred_st > a) & (pred_st <= b)
            if P["trend"] == "FIS":
                m &= in_fis
            # v4c: each prediction station uses the variogram of its drainage-area class.
            for k_ in sorted(set(cls_p[m])):
                mk = m & (cls_p == k_)
                p_, v_ = krige_local(positions(U), [o["r"] for o in U], [o["e"] for o in U], pred_st[mk],
                                     vg_for(k_), K)
                r_pred[mk], v_pred[mk] = p_, v_
            dom_id[m] = di
        # v4 orientation check: surveyed Helene marks must rise going upstream.
        # A strong fall means the path is reversed (or its HWMs belong elsewhere).
        Uo = [o for o in O if o["used"]]
        if len(Uo) >= 3:
            s_o = np.array([o["s"] for o in Uo])
            e_o = np.array([o["h"]["elev"] for o in Uo])
            if np.ptp(s_o) > 0 and np.std(e_o) > 0:
                sl = float(np.polyfit(s_o, e_o, 1)[0])
                rr_ = float(np.corrcoef(s_o, e_o)[0, 1])
                if sl < 0 and rr_ < -0.5 and -sl * np.ptp(s_o) > ORIENT_MIN_RELIEF:
                    add_flag(P, float(np.median(s_o)), "ORIENTATION_SUSPECT", hwm_slope=sl, corr=rr_,
                             orientation=P["orient"])
                    print(f"   ⚠️ {P['id']}: HWM elevations FALL going upstream (r = {rr_:.2f}); "
                          f"orientation '{P['orient']}' is suspect.")
        W = F_pred + r_pred
        SD = np.sqrt(v_pred)
        mapped = np.isfinite(W) & (SD <= cfg["sd_max"])
        if cfg.get("tier") == "modeled" and P["trend"] == "DEM_STAGE":
            # Stations with no kriged residual (no HWMs on this path or domain): the trend alone, with the stage
            # model's leave-basin-out RMSE for the station's drainage-area class as its SD.
            rm = stage_m.get("lbo_rmse_by_class", {})
            sd_m = np.array([float(rm.get(str(int(c)), max(rm.values()) if rm else 10.0)) for c in cls_p])
            no_r = ~np.isfinite(r_pred)
            W = np.where(no_r, F_pred, W)
            SD = np.where(no_r, sd_m, SD)
        P["backwater_ft"] = 0.0
        # Confluence backwater from the receiving path (already processed).
        if P["receiving"] and path_by_id[P["receiving"]].get("pred_w") is not None:
            R = path_by_id[P["receiving"]]
            wm = interp_nan([P["recv_station"]], R["pred_st"], np.where(R["mapped"], R["pred_w"], np.nan))[0]
            sm = interp_nan([P["recv_station"]], R["pred_st"], R["pred_sd"])[0]
            if np.isfinite(wm):
                bed = np.interp(pred_st, st_f, P["fis_bed"]) if len(st_f) >= 2 and np.isfinite(P["fis_bed"]).any() \
                    else np.full(pred_st.size, -np.inf)
                n_bw = 0
                s_pool = max([o["s"] for o in O if o.get("in_pool")], default=-1.0)      # v5.2: the pool reaches at least to the marks used for it
                for k in range(pred_st.size):
                    if mapped[k] and W[k] >= wm and pred_st[k] > s_pool:
                        break
                    if not mapped[k] and np.isfinite(bed[k]) and bed[k] >= wm:
                        break
                    n_bw = k + 1
                # v4: backwater can never climb above the ground. Stop where the
                # tributary's own DEM thalweg (raw, not made monotone) first
                # reaches the receiving level. In v3 a path with no FIS bed had no
                # such limit, so the level ran its whole length.
                if n_bw and dem_sources:
                    if "thalweg" not in P:
                        st_t = np.arange(0.0, P["L"] + 0.1, THALWEG_STEP)
                        st_t = st_t[st_t <= pred_st[n_bw - 1] + THALWEG_STEP]
                        P["thalweg"] = (st_t, thalweg_at([point_at(P, s) for s in st_t]))
                    st_t, z_t = P["thalweg"]
                    zt = interp_nan(pred_st[:n_bw], st_t, z_t)
                    hit = np.nonzero(np.isfinite(zt) & (zt >= wm))[0]
                    if hit.size:
                        n_bw = int(hit[0])
                # Revision of 2026-12-29: a level pool holds only while the tributary's own flood
                # profile lies below it. Own profile = published 1% level + POOL_MARGIN (median height of
                # Helene marks above the 1% level on tributaries, upstream of the pools). Next to the
                # mouth, where the 1% level is itself level with the receiving stream, the pool stays.
                if n_bw and P["trend"] == "FIS" and np.isfinite(F_pred[:n_bw]).any():
                    F_ = F_pred[:n_bw] + min(0.0, wm - F_pred[0])
                    above = F_ > max(wm - POOL_MARGIN, F_[0]) + 0.5
                    # Where the tributary has its own kriged surface below the pool, the pool goes on:
                    # that surface, not the 1% level, says where the two meet.
                    own = np.nonzero(mapped[:n_bw])[0]
                    if own.size:
                        above[:own[-1] + 1] = False
                    above = np.nonzero(above)[0]
                    if above.size:
                        n_old, n_bw = n_bw, int(above[0])
                        add_flag(P, float(pred_st[max(n_bw - 1, 0)]), "BACKWATER_ENDS_AT_OWN_PROFILE", level=float(wm),
                                 receiving=P["receiving"], length_ft=float(pred_st[n_old - 1] - pred_st[max(n_bw - 1, 0)]))
                for k in range(n_bw):
                    W[k], SD[k], mapped[k] = wm, (min(SD[k], sm) if np.isfinite(SD[k]) else sm), True
                    dom_id[k] = -2
                bw = pred_st[dom_id == -2]
                if bw.size:
                    P["backwater_ft"] = float(bw.max())
                    add_flag(P, float(bw.max()), "BACKWATER_FROM_RECEIVING", level=float(wm),
                             receiving=P["receiving"], length_ft=float(bw.max()))
        # Reversals (outside structures), on the mapped profile.
        rev_at = []
        for k in range(1, pred_st.size):
            if mapped[k] and mapped[k - 1] and W[k] < W[k - 1] - cfg["reversal_tol"]:
                if not any(s_dn <= pred_st[k] <= s_up + cfg["profile_step"] for s_dn, s_up, _ in P["structures"]):
                    rev_at.append(k)
        if rev_at:
            groups_ = np.split(np.array(rev_at), np.nonzero(np.diff(rev_at) > 1)[0] + 1)
            for g_ in groups_:
                add_flag(P, float(pred_st[g_[0]]), "PROFILE_REVERSAL", drop=float(W[g_[0] - 1] - W[g_[-1]]))
        P.update(pred_st=pred_st, pred_w=W, pred_sd=SD, mapped=mapped, pred_F=F_pred, pred_r=r_pred, dom=dom_id)
        O = [o for o in O if not o.get("pool_of")]      # marks of a tributary's pool are listed on the tributary only
        for o in O:
            P["hwms"].append({"station": o["s"], "elev": o["h"]["elev"], "sigma": o["h"]["sigma"], "used": o["used"]})
        # 'At Least This High' marks: the surface may sit anywhere ABOVE them, so only a
        # surface clearly BELOW one is a finding: shortfall > z_flag x combined SD.
        for o in alth_obs.get(P["id"], []):
            h = o["h"]
            wp = float(interp_nan([o["s"]], pred_st, W)[0])
            sp = float(interp_nan([o["s"]], pred_st, SD)[0])
            if not np.isfinite(wp):
                status = "ALTH (lower bound): no surface here"
            else:
                tol = cfg["z_flag"] * math.sqrt((sp if np.isfinite(sp) else 0.0) ** 2 + DEFAULT_QUALITY_SIGMA ** 2)
                short = h["elev"] - wp
                if short > tol:
                    status = f"ALTH_ABOVE_SURFACE (surface {short:.1f} ft below the mark)"
                    add_flag(P, o["s"], "ALTH_ABOVE_SURFACE", hwm_id=h["hwm_id"], resid_jump=short, z=short / (tol / cfg["z_flag"]))
                else:
                    status = "ALTH (lower bound): satisfied" if short <= 0 else \
                        f"ALTH (lower bound): within tolerance ({short:.1f} ft below)"
            h["flag"] = status if not h["flag"] else h["flag"] + "; " + status
            P["hwms"].append({"station": o["s"], "elev": h["elev"], "sigma": h["sigma"], "used": False, "alth": True})
        used_ = [o for o in O if o["used"] and o.get("loo_pred") is not None and np.isfinite(o["loo_pred"])]
        err = np.array([o["r"] - o["loo_pred"] for o in used_])
        P["loo_rmse"] = float(np.sqrt(np.mean(err ** 2))) if err.size else None
        P["loo_mae"] = float(np.mean(np.abs(err))) if err.size else None
        P["n_obs"], P["n_used"] = len(O), sum(1 for o in O if o["used"])
        P["mapped_ft"] = float(mapped.sum() * cfg["profile_step"])

    # v5.2: the map shows the pool level at these marks, so their error is the one found on the receiving stream.
    for pid, o, c in pool_copies:
        ok_ = c.get("loo_pred") is not None and np.isfinite(c["loo_pred"])
        o.update(used=c["used"], loo_pred=o["r"] - (c["r"] - c["loo_pred"]) if ok_ else None,
                 loo_sd=c.get("loo_sd") if ok_ else None, loo_z=c.get("loo_z") if ok_ else None)
        o["h"]["pool_path"] = path_by_id[pid]["receiving"]
    for pid in list(obs):
        obs[pid] = [o for o in obs[pid] if not o.get("pool_of")]
    for pid in {q_[0] for q_ in pool_copies}:
        er_ = np.array([o["r"] - o["loo_pred"] for o in obs[pid] if o["used"] and o.get("loo_pred") is not None and np.isfinite(o["loo_pred"])])
        path_by_id[pid].update(loo_rmse=float(np.sqrt(np.mean(er_ ** 2))) if er_.size else None,
                               loo_mae=float(np.mean(np.abs(er_))) if er_.size else None)

    # v5.1: marks left out by a person are still compared with the finished surface and drawn on the profiles.
    for pid, o in reviewed_out:
        P, h = path_by_id[pid], o["h"]
        wp = float(interp_nan([o["s"]], P["pred_st"], P["pred_w"])[0])
        sp = float(interp_nan([o["s"]], P["pred_st"], P["pred_sd"])[0])
        if np.isfinite(wp) and np.isfinite(sp):
            o["loo_pred"], o["loo_sd"] = wp - o["F"], math.sqrt(sp ** 2 + o["e"])
            o["loo_z"] = (o["r"] - o["loo_pred"]) / o["loo_sd"]
        o["dist_path"] = o["d"]
        P["hwms"].append({"station": o["s"], "elev": h["elev"], "sigma": h["sigma"], "used": False})
        add_flag(P, o["s"], "HWM_LEFT_OUT_BY_REVIEW", hwm_id=h["hwm_id"], z=o.get("loo_z") or 0.0, resid_jump=o["r"])

    # ---- Cross-valley (lateral) uncertainty -----------------------------------------
    lat_err, lat_var, lat_d = [], [], []
    for pid, L_ in obs.items():
        line_ = path_by_id[pid]["line"]
        for o in L_:
            o["dist_path"] = line_.distance(QgsGeometry.fromPointXY(QgsPointXY(o["h"]["x"], o["h"]["y"])))
            if o["used"] and o.get("loo_pred") is not None and np.isfinite(o["loo_pred"]) and o.get("loo_sd"):
                lat_err.append(o["r"] - o["loo_pred"])
                lat_var.append(o["loo_sd"] ** 2)
                lat_d.append(o["dist_path"])
    if cfg.get("variogram_file") and "lateral_c" in vg_model_loaded:
        lat_c, lat_rows, d_sup = float(vg_model_loaded["lateral_c"]), [], float(vg_model_loaded.get("lateral_d_support", 0))
        print(f"-> Cross-valley term LOADED: +{lat_c:g} ft^2 per ft from the channel.")
    elif int(cfg.get("lateral", 0)):
        lat_c, lat_rows, d_sup = fit_lateral(lat_err, lat_var, lat_d, cfg["z_exclude"])
        write_csv(os.path.join(out_dir, "Lateral_Selection.csv"), lat_rows,
                  ["c_ft2_per_ft", "log_score", "mean_z2", "sd_add_at_500ft", "chosen"])
        print(f"-> Cross-valley term by leave-one-out log score: +{lat_c:g} ft^2 per ft from the channel "
              f"(adds {math.sqrt(lat_c * 500):.2f} ft SD at 500 ft); HWMs support it out to "
              f"{d_sup:.0f} ft (95th pct of their distance), beyond which it is extrapolated.")
    else:
        lat_c, lat_rows, d_sup = 0.0, [], 0.0
    lat_model = {"lateral_c": lat_c, "lateral_d_support": d_sup, "lateral_selection": lat_rows}
    vg_model.update(lat_model)
    with open(os.path.join(out_dir, "Variogram_Model.json"), "w", encoding="utf-8") as fh:
        json.dump(vg_model, fh, indent=2)

    # ---- Reports: HWMs, flags, profiles, paths -------------------------------------
    hwm_rows = []
    for h in hwms:
        o = h["obs"][0][1] if h["obs"] else None
        hwm_rows.append({"x": h["x"], "y": h["y"], "hwm_fid": h["hwm_fid"], "hwm_id": h["hwm_id"], "elev": h["elev"],
                         "stream": h["stream"], "quality": h["quality"], "sigma": h["sigma"], "assoc": h["assoc"],
                         "seg_name": h["seg_name"], "dist_cl": h["dist_cl"],
                         "path": h["obs"][0][0] if h["obs"] else (h["paths"][0][0] if h["paths"] else None),
                         "station": o["s"] if o else None, "fis_wse": o["F"] if o else None,
                         "residual": o["r"] if o else None, "used": bool(o and o["used"]),
                         "loo_pred_wse": (o["F"] + o["loo_pred"]) if o and o.get("loo_pred") is not None else None,
                         "loo_err": (o["r"] - o["loo_pred"]) if o and o.get("loo_pred") is not None else None,
                         "loo_sd": o.get("loo_sd") if o else None, "loo_z": o.get("loo_z") if o else None,
                         "pool_path": h.get("pool_path"),
                         "n_paths": len(h["obs"]), "dist_path": o.get("dist_path") if o else None,
                         "flag": h["flag"] or ("OK" if o else "NOT_USED")})
    write_points_gpkg(hwm_rows, [("hwm_fid", QVariant.LongLong), ("hwm_id", QVariant.String), ("elev", QVariant.Double),
                                 ("stream", QVariant.String), ("quality", QVariant.String), ("sigma", QVariant.Double),
                                 ("assoc", QVariant.String), ("seg_name", QVariant.String), ("dist_cl", QVariant.Double),
                                 ("path", QVariant.String), ("station", QVariant.Double), ("fis_wse", QVariant.Double),
                                 ("residual", QVariant.Double), ("used", QVariant.Bool), ("loo_pred_wse", QVariant.Double),
                                 ("loo_err", QVariant.Double), ("loo_sd", QVariant.Double), ("loo_z", QVariant.Double),
                                 ("pool_path", QVariant.String), ("n_paths", QVariant.Int), ("dist_path", QVariant.Double), ("flag", QVariant.String)],
                      work_crs, os.path.join(out_dir, "HWM_Residuals.gpkg"), "HWM_Residuals")
    flag_fields = [("type", QVariant.String), ("path", QVariant.String), ("station", QVariant.Double),
                   ("z", QVariant.Double), ("fis_rise", QVariant.Double), ("resid_jump", QVariant.Double),
                   ("drop", QVariant.Double), ("level", QVariant.Double), ("length_ft", QVariant.Double),
                   ("hwm_id", QVariant.String), ("hwm_dn", QVariant.String), ("hwm_up", QVariant.String),
                   ("receiving", QVariant.String), ("n_dn", QVariant.Int), ("n_up", QVariant.Int),
                   ("orientation", QVariant.String), ("hwm_slope", QVariant.Double), ("corr", QVariant.Double),
                   ("source", QVariant.String), ("struct_type", QVariant.String), ("struct_id", QVariant.String)]
    write_points_gpkg(flags, flag_fields, work_crs, os.path.join(out_dir, "Profile_Flags.gpkg"), "Profile_Flags")
    # Every structure zone (surveyed and inferred), with its test result.
    st_rows = []
    for P in paths:
        for sm in P.get("struct_meta", []):
            st_rows.append({"path": P["id"], "source": sm["source"], "struct_type": sm["struct_type"],
                            "struct_id": sm["id"], "s_dn": sm.get("s_dn"), "s_up": sm.get("s_up"),
                            "fis_rise": sm.get("fis_rise"), "found_by_profile_rule": sm["confirmed"],
                            "test": sm.get("test"), "z": sm.get("z"), "resid_jump": sm.get("resid_jump")})
    write_csv(os.path.join(out_dir, "Structures.csv"), st_rows,
              ["path", "source", "struct_type", "struct_id", "s_dn", "s_up", "fis_rise", "found_by_profile_rule",
               "test", "z", "resid_jump"])
    if struct_rows:
        write_csv(os.path.join(out_dir, "Structure_Assignment.csv"), struct_rows,
                  ["struct_id", "type", "text", "layer", "path", "station", "how"])
        n_sv = sum(P.get("n_struct_surveyed", 0) for P in paths)
        n_cf = sum(P.get("n_struct_confirmed", 0) for P in paths)
        n_inf_sv = sum(P.get("n_struct_inferred", 0) for P in paths if P.get("n_struct_surveyed", 0))
        print(f"-> Structures: {n_sv} surveyed zones on paths ({n_cf} also found by the FIS-profile rule); "
              f"{sum(P.get('n_struct_inferred', 0) for P in paths)} inferred-only zones "
              f"({n_inf_sv} of them on paths that HAVE surveyed structures).")
    prof_rows = []
    for P in paths:
        for k in range(P["pred_st"].size):
            if np.isfinite(P["pred_w"][k]) or P["pred_st"][k] in P["fis_st"]:
                prof_rows.append({"path": P["id"], "station": float(P["pred_st"][k]), "fis_wse": float(P["pred_F"][k]),
                                  "residual": float(P["pred_r"][k]), "sd": float(P["pred_sd"][k]),
                                  "wse": float(P["pred_w"][k]), "mapped": bool(P["mapped"][k]), "domain": int(P["dom"][k])})
    write_csv(os.path.join(out_dir, "Profiles.csv"), prof_rows,
              ["path", "station", "fis_wse", "residual", "sd", "wse", "mapped", "domain"])
    fc = defaultdict(lambda: defaultdict(int))
    for fl in flags:
        fc[fl["path"]][fl["type"]] += 1
    path_rows = [{"path": P["id"], "stream_name": P["sname"], "length_ft": P["L"], "n_segments": len(P["segs"]),
                  "trend": P["trend"] or "NONE", "orientation": P["orient"], "receiving": P["receiving"],
                  "n_xs": len(P["xs"]), "n_structures": len(P["structures"]),
                  "n_struct_surveyed": P.get("n_struct_surveyed", 0), "n_struct_tested": P["n_struct_tested"],
                  "n_helene_steps": P["n_helene_steps"], "n_hwm": P["n_obs"], "n_hwm_used": P["n_used"],
                  "loo_rmse": P["loo_rmse"], "loo_mae": P["loo_mae"], "mapped_ft": P["mapped_ft"],
                  "backwater_ft": P["backwater_ft"],
                  "flags": "; ".join(f"{k} {v}" for k, v in sorted(fc[P["id"]].items()))} for P in paths]
    write_csv(os.path.join(out_dir, "Path_Summary.csv"), path_rows,
              ["path", "stream_name", "length_ft", "n_segments", "trend", "orientation", "receiving", "n_xs",
               "n_structures", "n_struct_surveyed", "n_struct_tested", "n_helene_steps", "n_hwm", "n_hwm_used", "loo_rmse", "loo_mae",
               "mapped_ft", "backwater_ft", "flags"])
    if cfg.get("plots", True):
        pdir = os.path.join(out_dir, "profiles")
        os.makedirs(pdir, exist_ok=True)
        n_png = 0
        for P in paths:
            if P["n_obs"] or P["backwater_ft"]:
                n_png += plot_profile(P, [f for f in flags if f["path"] == P["id"]],
                                      os.path.join(pdir, sanitize_name(P["id"]) + ".png"))
        print(f"-> {n_png} long-profile plots in {pdir}")

    # Console summary of the profile stage.
    allz = np.array([r["loo_z"] for r in hwm_rows if r["loo_z"] is not None and np.isfinite(r["loo_z"])])
    alle = np.array([r["loo_err"] for r in hwm_rows
                     if r["loo_err"] is not None and np.isfinite(r["loo_err"]) and r["used"]])
    print("\nCROSS-VALIDATION (each HWM predicted from the others)")
    if alle.size:
        print(f"  {alle.size} HWMs: RMSE {np.sqrt(np.mean(alle ** 2)):.2f} ft, MAE {np.mean(np.abs(alle)):.2f} ft, "
              f"median |err| {np.median(np.abs(alle)):.2f} ft; |z| > {cfg['z_flag']:g}: {int((np.abs(allz) > cfg['z_flag']).sum())}")
    # v4c: calibration per drainage-area class (is each class's SD honest? median |z| ~ 0.674,
    # ~95% within +/-1.96). Written to Variogram_Classes.csv with each class's model.
    if da_rows:
        for row in da_rows:
            k_ = row["class"]
            oo = [o for L_ in obs.values() for o in L_ if o.get("cls") == k_ and o["used"]
                  and o.get("loo_z") is not None and np.isfinite(o["loo_z"])]
            z_ = np.array([o["loo_z"] for o in oo])
            e_ = np.array([o["r"] - o["loo_pred"] for o in oo])
            row.update(n_loo=len(oo), loo_rmse_ft=float(np.sqrt(np.mean(e_ ** 2))) if oo else None,
                       median_abs_z=float(np.median(np.abs(z_))) if oo else None,
                       within_1_96=float(np.mean(np.abs(z_) <= 1.96)) if oo else None,
                       sd_reach_ft=None)
            # the same for marks near the channel (what the map's channel stations see)
            nn_ = [o for o in oo if o.get("d", np.inf) <= NEAR_CHANNEL_FT]
            en_ = np.array([o["r"] - o["loo_pred"] for o in nn_])
            row.update(n_near=len(nn_), near_rmse_ft=float(np.sqrt(np.mean(en_ ** 2))) if nn_ else None,
                       log_score=float(np.mean([0.5 * math.log(2 * math.pi * o["loo_sd"] ** 2)
                                                + 0.5 * o["loo_z"] ** 2 for o in oo])) if oo else None)
            if k_ in VGC:                          # how far one 'Good' HWM supports the mapping cutoff
                for h_ in range(50, 60001, 50):
                    _, v1 = krige([0.0], [0.0], [0.01], [float(h_)], VGC[k_])
                    if math.sqrt(v1[0]) > cfg["sd_max"]:
                        row["sd_reach_ft"] = h_
                        break
            print(f"  class {k_} ({row['da_from_sqmi']:g}-{row['da_to_sqmi']:g} sq mi, {row['model']}): "
                  f"{row['n_loo']} HWMs, RMSE {row['loo_rmse_ft'] or float('nan'):.2f} ft, "
                  f"median |z| {row['median_abs_z'] or float('nan'):.2f} (0.67 ideal), "
                  f"{(row['within_1_96'] or 0):.0%} within +/-1.96; one HWM supports SD <= {cfg['sd_max']:g} ft "
                  f"to {row['sd_reach_ft'] or '-'} ft; log score {row['log_score'] or float('nan'):.3f}; "
                  f"near-channel (<= {NEAR_CHANNEL_FT:g} ft) RMSE {row['near_rmse_ft'] or float('nan'):.2f} ft "
                  f"({row['n_near']})")
        write_csv(os.path.join(out_dir, "Variogram_Classes.csv"), da_rows,
                  ["class", "da_from_sqmi", "da_to_sqmi", "model", "n_hwm", "n_pairs", "c0", "b", "a", "microscale",
                   "lateral_c", "poor_sigma", "n_loo", "loo_rmse_ft", "median_abs_z", "within_1_96", "log_score",
                   "n_near", "near_rmse_ft", "sd_reach_ft"])
        sh_ = np.array([v for h in hwms for v in h.get("st_shift", [])])
        if sh_.size:
            print(f"  HWM stations: XS field vs centerline projection differ by median "
                  f"{np.median(np.abs(sh_)):.0f} ft, 90th pct {np.percentile(np.abs(sh_), 90):.0f} ft, "
                  f"max {np.max(np.abs(sh_)):.0f} ft ({sh_.size} HWM-path stations)")
    cnt = defaultdict(int)
    for fl in flags:
        cnt[fl["type"]] += 1
    print("FLAGS: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())))
    print(f"  untested FIS structures (no HWMs on both sides): "
          f"{sum(len(P['structures']) - P['n_struct_tested'] for P in paths)}")

    no_layers = bool(cfg.get("no_layers"))      # analysis sweeps: don't touch the QGIS project
    if not no_layers:
        root = prj.layerTreeRoot()
        parent_, slot_ = output_group_slot(root)
        grp = parent_.insertGroup(slot_, f"Helene WSE kriging v5 ({os.path.basename(out_dir)})")
        for fn, ln in (("Profile_Flags.gpkg", "Profile_Flags"), ("HWM_Residuals.gpkg", "HWM_Residuals")):
            lyr = QgsVectorLayer(f"{os.path.join(out_dir, fn)}|layername={ln}", ln, "ogr")
            if lyr.isValid():
                prj.addMapLayer(lyr, False)
                grp.addLayer(lyr)
    # Everything the parameter analysis (Helene_Parameter_Analysis.py) needs,
    # so it reuses this exact pipeline instead of re-implementing it.
    CONTEXT.clear()
    CONTEXT.update(paths=paths, hwms=hwms, obs=obs, vg=vg, segments=segments, xs_feats=xs_feats,
                   flags=flags, cfg=cfg, pair_lags=np.array(pair_lags), pair_diffs=np.array(pair_diffs),
                   mean_err_var=mean_e, vbins=vbins, xs_sides=np.array(sides), units=units,
                   lat_model=lat_model, rx=rx, out_dir=out_dir, work_crs=work_crs)
    if cfg["profiles_only"]:
        print(f"\nProfiles-only run. Outputs in {out_dir}")
        return CONTEXT

    # ---- Tier ------------------------------------------------------------------------
    # 'standard'  : stations with kriging SD <= sd_max (the HWM-supported product).
    # 'lowconf'   : the COMPLEMENT inside HWM-sparse gaps -- stations on a path with an
    #               FIS profile, BETWEEN its first and last used HWM, whose SD exceeds
    #               sd_max. Same surface (FIS 1% + kriged residual, which relaxes toward
    #               the neighbouring HWMs' level), same SD grid; the two tiers tile
    #               without overlap. Never extrapolated beyond the outermost HWMs.
    # 'modeled'   : (prototype 2026-11-14, needs stage_model) streams with NO FIS study, wherever the standard
    #               tier does not map them: thalweg + stage(DA) + kriged residual where the path has HWMs,
    #               the trend alone (SD = the stage model's leave-basin-out RMSE) where it has none.
    tier = cfg.get("tier", "standard")
    lowconf = tier == "lowconf"
    modeled = tier == "modeled"
    not_std = lowconf or modeled          # no cell-level SD cutoff (the tier is defined by station)
    tag = "_LowConfidence" if lowconf else ("_Modeled" if modeled else "")
    if modeled:
        n_st = 0
        for P in paths:
            P["mapped_std"] = P["mapped"]
            if P["trend"] != "DEM_STAGE" or P.get("pred_w") is None:
                P["mapped"] = np.zeros_like(P["mapped"])
                continue
            P["mapped"] = np.isfinite(P["pred_w"]) & ~P["mapped_std"]
            n_st += int(P["mapped"].sum())
        print(f"-> MODELED tier: {n_st * cfg['profile_step'] / 5280:,.1f} mi of profile on streams with no FIS study "
              f"(DEM thalweg + stage model); outputs named *{tag}_*.")
    if lowconf:
        n_st = 0
        for P in paths:
            P["mapped_std"] = P["mapped"]
            us = [h["station"] for h in P.get("hwms", []) if h["used"] and not h.get("alth")]
            if P["trend"] != "FIS" or len(us) < 2 or P.get("pred_w") is None:
                P["mapped"] = np.zeros_like(P["mapped"])
                continue
            st_ = P["pred_st"]
            P["mapped"] = (np.isfinite(P["pred_w"]) & ~P["mapped_std"] & (st_ >= min(us)) & (st_ <= max(us))
                           & (st_ >= P["fis_st"][0]) & (st_ <= P["fis_st"][-1]))
            n_st += int(P["mapped"].sum())
            if cfg.get("fill_strips"):
                # Interpolation needs both ends of a step. Give the lower-confidence tier the standard stations next to
                # it as end points; lc_step marks the steps it owns (at least one end is lower-confidence), so the
                # steps between two standard stations stay with the standard tier and the tiers never overlap.
                lc_ = P["mapped"].copy()
                P["lc_step"] = lc_[:-1] | lc_[1:]
                nb_ = np.zeros_like(lc_)
                nb_[1:] |= lc_[:-1]
                nb_[:-1] |= lc_[1:]
                P["mapped"] = lc_ | (nb_ & P["mapped_std"])
        print(f"-> LOW-CONFIDENCE tier: {n_st * cfg['profile_step'] / 5280:,.1f} mi of profile in HWM-sparse gaps "
              f"(SD > {cfg['sd_max']:g} ft, between HWMs, FIS reach); outputs named *{tag}_*.")

    # ---- Mapping: memory-budget pieces, resumable, joined per connected run ----------
    seg_dir = os.path.join(out_dir, "segments")
    os.makedirs(seg_dir, exist_ok=True)
    budget = cfg["max_window_mcells"] * 1e6
    to_map = [s for s in segments if path_by_id[s["path"]]["mapped"].any()]
    if cfg.get("only_segments"):            # debugging aid only (not in the dialog)
        to_map = [s for s in to_map if s["name"] in cfg["only_segments"]]

    path_cap = defaultdict(float)
    for s_ in segments:
        path_cap[s_["path"]] = max(path_cap[s_["path"]], s_["lim_cap"])

    def seg_cap(seg):
        # Window/ownership reach: this path's widest floodplain, and -- where
        # the path carries the receiving stream's backwater -- that stream's
        # too, so a backwater pool is never cut off by a small tributary window.
        P_ = path_by_id[seg["path"]]
        c = path_cap[P_["id"]]
        if P_["backwater_ft"] > 0 and P_["receiving"]:
            c = max(c, path_cap[P_["receiving"]])
        return c

    def window_cells(g, c):
        bb = g.boundingBox()
        return ((bb.width() + 2 * c) / rx) * ((bb.height() + 2 * c) / ry)

    pieces, n_split, over_budget = [], 0, []
    for seg in to_map:
        cap = seg_cap(seg)
        parts = [QgsGeometry.fromPolylineXY(p) for p in line_parts(seg["geom"].mergeLines()) if len(p) >= 2]
        seg_pieces = []
        for part in parts:
            L_ = part.length()
            k_ = 1
            while True:
                subs = [part] if k_ == 1 else [QgsGeometry(part.constGet().curveSubstring(i * L_ / k_, (i + 1) * L_ / k_))
                                               for i in range(k_)]
                worst = max(window_cells(g, cap) for g in subs)
                if worst <= budget or L_ / (k_ + 1) < cfg["min_piece_ft"]:
                    break
                k_ += 1
            if worst > budget:
                over_budget.append((seg["name"], worst))
            seg_pieces += subs
        if len(seg_pieces) > 1:
            n_split += 1
        for j, g in enumerate(seg_pieces):
            pieces.append({"seg": seg, "geom": g, "cap": cap, "j": j, "n": len(seg_pieces),
                           "name": seg["name"] + (f"_p{j + 1:02d}" if len(seg_pieces) > 1 else ""),
                           "siblings": seg_pieces})
    print(f"\n-> Mapping {len(to_map)} segments as {len(pieces)} pieces "
          f"(window budget {cfg['max_window_mcells']:g} M cells; {n_split} segment(s) split).")
    for nm_, c_ in over_budget:
        print(f"   ⚠️ {nm_}: floodplain reach alone makes a {c_ / 1e6:.0f} M-cell window even at the "
              f"minimum piece length; mapped anyway (raise the budget or check the XS reach).")

    seg_files, seg_minw = defaultdict(list), {}
    n_resumed = 0
    progress = QProgressDialog("Mapping...", "Cancel", 0, max(1, len(pieces)), iface.mainWindow())
    progress.setWindowModality(Qt.WindowModal)
    progress.setMinimumDuration(0)
    for k, pc in enumerate(pieces):
        progress.setValue(k)
        progress.setLabelText(f"Mapping {k + 1}/{len(pieces)}: {pc['name']}")
        QCoreApplication.processEvents()
        if progress.wasCanceled():
            print("   ⚠️ Cancelled -- finished pieces are kept; re-run into this folder to resume.")
            return
        seg = pc["seg"]
        done_path = os.path.join(seg_dir, pc["name"] + ".done")
        if os.path.isfile(done_path):
            try:
                with open(done_path, encoding="utf-8") as fh:
                    rec_ = json.load(fh)
                if rec_.get("files") is None or all(os.path.isfile(p_) for p_ in rec_["files"].values()):
                    if rec_.get("files"):
                        seg_files[seg["fid"]].append(rec_["files"])
                        seg_minw[seg["fid"]] = min(seg_minw.get(seg["fid"], np.inf), rec_["min_wse"])
                    n_resumed += 1
                    continue
            except (OSError, ValueError, KeyError):
                pass

        def mark_done(files=None, min_wse=None):
            with open(done_path, "w", encoding="utf-8") as fh:
                json.dump({"files": files, "min_wse": min_wse}, fh)

        P = path_by_id[seg["path"]]
        cap = pc["cap"]
        win = pc["geom"].boundingBox().buffered(cap)
        b = snap_bounds(win, x0, y0, rx, ry)
        nr, nc = int(round((b[3] - b[1]) / ry)), int(round((b[2] - b[0]) / rx))
        _t = _clock()
        dem = warp_to_window(dem_sources, b, rx, ry, work_wkt)
        _tick("dem_read", _t)
        # Local pre-filter: only ground below the highest mapped WSE of the
        # stretch of river this window can see (its centerline stations and
        # XS stations, widened by the window's reach) can possibly be wet.
        # Using the whole path's maximum made almost every window cell a
        # candidate (94 M cells for one 11-piece segment).
        _t = _clock()
        if "_cl" not in P:                      # path centerline samples, computed once per path
            cs_ = np.arange(0.0, P["L"] + 0.1, 10.0)
            P["_cl"] = (cs_, np.array([[q.x(), q.y()] for q in (point_at(P, s_) for s_ in cs_)]))
        cl_s, cl_pts = P["_cl"]
        inwin = (cl_pts[:, 0] >= win.xMinimum()) & (cl_pts[:, 0] <= win.xMaximum()) & \
                (cl_pts[:, 1] >= win.yMinimum()) & (cl_pts[:, 1] <= win.yMaximum())
        xs_in = [(x, s_) for x, s_ in P["xs"] if x["geom"].boundingBox().intersects(win)]
        s_seen = np.concatenate([cl_s[inwin], np.array([s_ for _, s_ in xs_in])])
        if s_seen.size:
            lo_, hi_ = s_seen.min() - cap, s_seen.max() + cap
            loc = P["mapped"] & (P["pred_st"] >= lo_) & (P["pred_st"] <= hi_)
            wmax = float(np.max(P["pred_w"][loc])) if loc.any() else np.nan
        else:
            wmax = np.nan
        if not np.isfinite(wmax):
            mark_done()
            continue
        cand = np.isfinite(dem) & (dem < wmax)
        r_i, c_i = np.nonzero(cand)
        del cand
        _tick("candidates", _t, r_i.size)
        if r_i.size == 0:
            mark_done()
            continue
        px = b[0] + (c_i + 0.5) * rx
        py = b[3] - (r_i + 0.5) * ry
        # station field: along XS orientation (linear between XS), else nearest centerline
        _t = _clock()
        seeds, svals = [], []
        for x, s_ in xs_in:
            dense = x["geom"].densifyByDistance(max(3 * rx, 10.0))
            for v in dense.vertices():
                seeds.append((v.x(), v.y()))
                svals.append(s_)
        seeds += [tuple(p_) for p_ in cl_pts[inwin]]
        svals += list(cl_s[inwin])
        s_cell = np.full(r_i.size, np.nan)
        if len(seeds) >= 4:
            try:
                s_cell = LinearNDInterpolator(np.array(seeds), np.array(svals))(px, py)
            except Exception:
                pass
        miss = ~np.isfinite(s_cell)
        if miss.any():
            _, j = cKDTree(cl_pts).query(np.column_stack((px[miss], py[miss])), workers=-1)
            s_cell[miss] = cl_s[j]
        _tick("station_field", _t, r_i.size)
        _t = _clock()
        w_cell = interp_nan(s_cell, P["pred_st"], np.where(P["mapped"], P["pred_w"], np.nan))
        sd_cell = interp_nan(s_cell, P["pred_st"], np.where(P["mapped"], P["pred_sd"], np.nan))
        if "lc_step" in P:                      # fill_strips: only the steps the lower-confidence tier owns
            j_ = np.clip(np.searchsorted(P["pred_st"], s_cell), 1, len(P["pred_st"]) - 1)
            w_cell[~P["lc_step"][j_ - 1]] = np.nan
        wet_v = np.isfinite(w_cell) & (dem[r_i, c_i] < w_cell)
        if cfg.get("dem_floor_ft", 0) > 0 and P["trend"] in ("DEM_STAGE", "DEM_THALWEG") and len(P["fis_st"]) >= 2:
            # No FIS: ground more than dem_floor_ft below the stream's own (smoothed) channel is another valley
            # reached by spilling downhill from a steep channel, not this stream's floodplain.
            bed_c = np.interp(s_cell, P["fis_st"], P["fis_bed"])
            wet_v &= dem[r_i, c_i] >= bed_c - cfg["dem_floor_ft"]
        _tick("wse_lookup", _t)
        _t = _clock()
        WS = np.full((nr, nc), np.nan, dtype=np.float32)
        SDg = np.full((nr, nc), np.nan, dtype=np.float32)
        WS[r_i[wet_v], c_i[wet_v]] = w_cell[wet_v]
        SDg[r_i[wet_v], c_i[wet_v]] = sd_cell[wet_v]
        wet = np.isfinite(WS)
        # Hydraulic connectivity: connected, through ANY wet ground in the
        # window, to this river's channel (the path centerline in the window,
        # which includes this piece's own channel).
        lab, nlab = ndimage.label(wet, structure=np.ones((3, 3), int))
        dense = pc["geom"].densifyByDistance(rx)
        sc = np.vstack([np.array([[v.x(), v.y()] for v in dense.vertices()]), cl_pts[inwin]])
        cc_ = ((sc[:, 0] - b[0]) / rx).astype(int)
        rr_ = ((b[3] - sc[:, 1]) / ry).astype(int)
        okp = (cc_ >= 0) & (cc_ < nc) & (rr_ >= 0) & (rr_ < nr)
        seed_labels = np.unique(lab[rr_[okp], cc_[okp]])
        seed_labels = seed_labels[seed_labels > 0]
        keep = np.isin(lab, seed_labels)
        _tick("connectivity", _t)
        # Ownership, applied AFTER connectivity and only to the wet, connected
        # cells (water reaches a cell through any wet ground, not only ground
        # owned by the same segment; and only these cells need deciding).
        _t = _clock()
        kr, kc = np.nonzero(keep)
        kx, ky = b[0] + (kc + 0.5) * rx, b[3] - (kr + 0.5) * ry
        _, nn = seg_tree.query(np.column_stack((kx, ky)), distance_upper_bound=cap, workers=-1)
        own_k = nn < len(seg_owner)
        own_k[own_k] = seg_owner[nn[own_k]] == seg["fid"]
        if pc["n"] > 1 and own_k.any():         # ... and nearest to THIS piece of a split segment
            pp, po = [], []
            for jj, g in enumerate(pc["siblings"]):
                dense_p = g.densifyByDistance(OWNERSHIP_SAMPLE_STEP)
                for v in dense_p.vertices():
                    pp.append((v.x(), v.y()))
                    po.append(jj)
            oi = np.nonzero(own_k)[0]
            _, jn = cKDTree(np.array(pp)).query(np.column_stack((kx[oi], ky[oi])), workers=-1)
            own_k[oi[np.array(po)[jn] != pc["j"]]] = False
        keep[kr[~own_k], kc[~own_k]] = False
        _tick("ownership", _t, kr.size)
        # Cross-valley term: SD_total = sqrt(SD_kriging^2 + c * distance from
        # the channel); the SD cutoff applies to the total.
        if lat_c > 0 and keep.any() and not not_std:
            kr, kc = np.nonzero(keep)
            dch, _ = cKDTree(cl_pts).query(np.column_stack((b[0] + (kc + 0.5) * rx, b[3] - (kr + 0.5) * ry)),
                                           workers=-1)
            sd_tot = np.sqrt(SDg[kr, kc].astype(np.float64) ** 2 + lat_c * dch)
            SDg[kr, kc] = sd_tot
            over = sd_tot > cfg["sd_max"]
            keep[kr[over], kc[over]] = False
        if not keep.any():
            mark_done()
            continue
        WS[~keep] = np.nan
        SDg[~keep] = np.nan
        DEP = np.where(keep, WS - dem, np.nan).astype(np.float32)
        rows_ = np.nonzero(keep.any(axis=1))[0]
        cols_ = np.nonzero(keep.any(axis=0))[0]
        r0, r1, c0, c1 = rows_[0], rows_[-1] + 1, cols_[0], cols_[-1] + 1
        gt = (b[0] + c0 * rx, rx, 0.0, b[3] - r0 * ry, 0.0, -ry)
        files = {}
        _t = _clock()
        for kind, arr in (("WSE", WS), ("Depth", DEP), ("SD", SDg)):
            pth = os.path.join(seg_dir, f"{kind}{tag}_{pc['name']}.tif")
            write_gtiff(pth, arr[r0:r1, c0:c1], gt, work_wkt)
            files[kind] = pth
        _tick("write", _t)
        mw = float(np.nanmin(WS))
        seg_files[seg["fid"]].append(files)
        seg_minw[seg["fid"]] = min(seg_minw.get(seg["fid"], np.inf), mw)
        mark_done(files, mw)                     # written LAST: a piece counts as done only once its grids exist
        del dem, WS, SDg, DEP, lab, keep, wet
    progress.setValue(max(1, len(pieces)))
    if TIMING:
        tot = sum(v[0] for v in TIMING.values())
        print("-> Mapping time by step: " + ", ".join(
            f"{k} {v[0]:.1f}s ({v[0] / max(tot, 1e-9):.0%}{', %.1f M cells' % (v[1] / 1e6) if v[1] else ''})"
            for k, v in TIMING.items()))
    if n_resumed:
        print(f"-> Resumed: {n_resumed} piece(s) already finished in this folder were skipped.")

    # ---- Run grids (tiled past the size limit) ------------------------------------------
    runs = connected_runs(list(seg_files), seg_by_fid)
    vrt_opts = gdal.BuildVRTOptions(srcNodata=NODATA, VRTNodata=NODATA)
    tile_cells = cfg["max_run_mcells"] * 1e6
    run_outputs, run_rows = [], []
    for run in sorted(runs, key=len, reverse=True):
        ds_fid = min(run, key=lambda f: seg_minw[f])
        rname = seg_by_fid[ds_fid]["name"]
        n_tiles = 1
        for kind in ("WSE", "Depth", "SD"):
            srcs = [fl[kind] for f in sorted(run) for fl in seg_files[f]]
            vrt = os.path.join(out_dir, f"_tmp_{kind}{tag}_{rname}.vrt")
            gdal.BuildVRT(vrt, srcs, options=vrt_opts)
            vds = gdal.Open(vrt)
            X, Y, vgt = vds.RasterXSize, vds.RasterYSize, vds.GetGeoTransform()
            vds = None
            topt = gdal.TranslateOptions(format="GTiff", creationOptions=GTIFF_OPTIONS, noData=NODATA)
            if X * Y <= tile_cells:
                tif = os.path.join(out_dir, f"{kind}{tag}_{rname}.tif")
                gdal.Translate(tif, vrt, options=topt)
                run_outputs.append((kind, tif))
            else:
                ext = []
                for p_ in srcs:
                    d_ = gdal.Open(p_)
                    g_ = d_.GetGeoTransform()
                    ext.append((g_[0], g_[3] + d_.RasterYSize * g_[5], g_[0] + d_.RasterXSize * g_[1], g_[3]))
                    d_ = None
                T = int(math.sqrt(tile_cells))
                n_tiles = 0
                for ty in range(math.ceil(Y / T)):
                    for tx in range(math.ceil(X / T)):
                        w_, h_ = min(T, X - tx * T), min(T, Y - ty * T)
                        tx0 = vgt[0] + tx * T * vgt[1]
                        ty1 = vgt[3] + ty * T * vgt[5]
                        tb = (tx0, ty1 + h_ * vgt[5], tx0 + w_ * vgt[1], ty1)
                        if not any(e[0] < tb[2] and e[2] > tb[0] and e[1] < tb[3] and e[3] > tb[1] for e in ext):
                            continue
                        tif = os.path.join(out_dir, f"{kind}{tag}_{rname}_T{ty + 1:02d}_{tx + 1:02d}.tif")
                        gdal.Translate(tif, vrt, options=gdal.TranslateOptions(
                            format="GTiff", creationOptions=GTIFF_OPTIONS, noData=NODATA,
                            srcWin=[tx * T, ty * T, w_, h_]))
                        run_outputs.append((kind, tif))
                        n_tiles += 1
            os.remove(vrt)
        run_rows.append({"run_name": rname, "n_segments": len(run), "n_tiles": n_tiles,
                         "segments": ";".join(seg_by_fid[f]["name"] for f in sorted(run))})
    write_csv(os.path.join(out_dir, f"Run_Grids{tag}.csv"), run_rows, ["run_name", "n_segments", "n_tiles", "segments"])
    # Run grids written: the per-piece working files and markers are no longer needed.
    for fl_list in seg_files.values():
        for fl in fl_list:
            for p_ in fl.values():
                try:
                    os.remove(p_)
                except OSError:
                    pass
    for fn in os.listdir(seg_dir):
        if fn.endswith(".done"):
            try:
                os.remove(os.path.join(seg_dir, fn))
            except OSError:
                pass
    try:
        os.rmdir(seg_dir)
    except OSError:
        pass
    with open(os.path.join(out_dir, "RUN_COMPLETE.json"), "w", encoding="utf-8") as fh:
        json.dump({"finished": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "runs": len(runs),
                   "grids": len(run_outputs)}, fh, indent=2)

    if no_layers:
        print(f"\nMAPPING: {len(seg_files)} segments mapped, {len(runs)} run grids. Outputs in {out_dir}")
        return CONTEXT
    lc_ = " -- LowConfidence" if lowconf else ""
    g_dep = grp.addGroup(f"Depth (all runs){lc_}")
    g_wse = grp.addGroup(f"WSE (all runs){lc_}")
    g_sd = grp.addGroup(f"Kriging SD (all runs){lc_}")
    for kind, tif in sorted(run_outputs, key=lambda t: natural_key(os.path.basename(t[1]))):
        load_raster(tif, {"Depth": g_dep, "WSE": g_wse, "SD": g_sd}[kind],
                    {"Depth": "depth", "SD": "sd"}.get(kind), cfg["sd_max"])
    g_dep.setItemVisibilityChecked(True)
    g_wse.setItemVisibilityChecked(False)
    g_sd.setItemVisibilityChecked(False)
    for g_ in (g_dep, g_wse, g_sd):
        g_.setExpanded(False)
    n_tiled = sum(1 for r in run_rows if r["n_tiles"] > 1)
    print(f"\nMAPPING: {len(seg_files)} segments mapped, joined into {len(runs)} run grids "
          f"(WSE / Depth / Kriging SD; {n_tiled} run(s) tiled), loaded as one-click groups.")
    print(f"Outputs in {out_dir}")
    return CONTEXT


if __name__ in ("__main__", "__console__"):
    run_helene_wse_kriging()
