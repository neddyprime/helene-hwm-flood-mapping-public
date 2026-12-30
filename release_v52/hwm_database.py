"""
hwm_database.py -- one GeoPackage for querying the Helene high-water marks (HWMs) against all the flood
information (2026-11-16).

  Results\\v5.2\\HWM_Tables\\Helene_HWM.gpkg
    hwm              points  every raw HWM attribute (unchanged) + FIS station, carried gauge datum, stages, v5.2 kriging
                             results, lidar low-water check                                       (key: HWM_ID)
    gauges           points  stream gauges: datum, NWS categories, Helene crest, FIS station and 1% stage
    historical_hwm   points  historical high-water marks from the county FIRM databases (1916-2004)
    xs               lines   FIS cross-sections with STREAM_STN, WSEL1PCT, bed and carried datum
    station_lines    lines   station lines built through the cross-sections (one per stream, county and stationing)
    dictionary       table   every column: layer, meaning, units, source
    provenance       table   source files, SHA-256, build date, script
    v_hwm_near_historical, v_hwm_near_gauges, v_hwm_stage_summary   (saved queries; open in QGIS or any SQLite tool)

The raw survey (Raw\\HWM\\HWM_StatePlane.shp) is not changed; this GeoPackage is rebuilt from it and from the derived
tables written by hwm_stations.py and gauges.py. Re-run after any of those change.

Run:  <QGIS python> hwm_database.py
"""
import release_config as C51
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))) if _os.path.basename(_os.path.dirname(_os.path.abspath(__file__))) == "qgis_tools" else _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, C51.REPO)
_sys.path.insert(0, C51.CODE)
import helene_paths as HP          # data, results and QGIS locations (helene_settings.json)
import csv, datetime, glob, os, sqlite3, sys

import numpy as np
import shapely.geometry as SG
from osgeo import gdal, ogr, osr

gdal.UseExceptions(); ogr.UseExceptions()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gauges as GS                                          # noqa: E402
import hwm_stations as HS                                          # noqa: E402

H = HP.DATA_ROOT
D = os.path.join(H, "Results/" + C51.REL + "/HWM_Tables")
GPKG = os.path.join(D, "Helene_HWM.gpkg")
SP = osr.SpatialReference(); SP.ImportFromEPSG(6543); SP.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
RUNS = C51.V5RUNS
# terrain per product for the low-water check (lidar sees the water surface on the flight day, not the bed)
DEMS = {
    'French Broad': ([C51.TERRAIN + r"\Buncombe_2025.tif", C51.TERRAIN + r"\Henderson_2025.tif", C51.TERRAIN + r"\Madison_2025.tif", C51.TERRAIN + r"\Transylvania_2025.tif", C51.W + r"\dem\Buncombe_2025_pit_patch.tif", C51.V5RUNS + r"\Haywood_FrenchBroadTribs\_dem\dem03_tiles\dem03_gaps.vrt"], "2025 post-Helene lidar"),
    'French Broad (Haywood tributaries)': ([C51.TERRAIN + r"\Buncombe_2025.tif", C51.TERRAIN + r"\Henderson_2025.tif", C51.TERRAIN + r"\Madison_2025.tif", C51.TERRAIN + r"\Transylvania_2025.tif", C51.W + r"\dem\Buncombe_2025_pit_patch.tif", C51.V5RUNS + r"\Haywood_FrenchBroadTribs\_dem\dem03_tiles\dem03_gaps.vrt"], "2025 post-Helene lidar"),
    'Little Tennessee (Franklin)': ([C51.TERRAIN + r"\Macon_2025_Franklin.tif"], "2025 post-Helene lidar"),
    'Nolichucky': ([C51.RAW + r"\DEM\County_3ft\Watauga_QL1_2025_03ft_CountywideRaster.tif", C51.V5RUNS + r"\NorthernMountains\_dem\dem03_tiles\dem03_gaps.vrt"], "2025 post-Helene lidar"),
    'Pigeon': ([C51.V5RUNS + r"\Pigeon\_dem\dem03_tiles\dem03_gaps.vrt"], "2025 post-Helene lidar"),
    'Tuckasegee/Oconaluftee': ([C51.TERRAIN + r"\Swain_2025_with_Jackson_2025.vrt"], "2025 post-Helene lidar"),
    'Watauga/Elk': ([C51.RAW + r"\DEM\County_3ft\Watauga_QL1_2025_03ft_CountywideRaster.tif", C51.V5RUNS + r"\NorthernMountains\_dem\dem03_tiles\dem03_gaps.vrt", C51.SRC + r"\watauga_gap" + r"\terrain_gap.vrt"], "2025 post-Helene lidar"),
}
LOWWATER_R_FT = 150.0


def read_csv(p, key=None):
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    return {r[key]: r for r in rows} if key else rows


TEXT_COLS = ("gauge", "usgs", "lid", "system", "xs_", "name", "status", "note", "check", "flag", "product", "path",
             "assoc", "stream", "source", "codes", "county", "database", "date", "storm", "location", "id", "tier",
             "carried", "disagree", "quality", "dem")


def typed(v, col=""):
    if v is None or v == "":
        return None
    c = col.lower()
    if any(t in c for t in TEXT_COLS) and not c.endswith(("_ft", "_mi", "_n", "_yr")):
        return v
    try:
        f = float(v)
        return int(f) if f.is_integer() and "." not in str(v) and "e" not in str(v).lower() else f
    except (TypeError, ValueError):
        return v


class Writer:
    """Create a layer from a list of dict rows (field types from the first non-null value)."""

    def __init__(self, ds, name, geom_type, fields):
        self.L = ds.CreateLayer(name, SP if geom_type != ogr.wkbNone else None, geom_type, options=["FID=fid"])
        self.fields = fields
        for f, sample in fields:
            t = ogr.OFTInteger64 if isinstance(sample, int) else ogr.OFTReal if isinstance(sample, float) else ogr.OFTString
            self.L.CreateField(ogr.FieldDefn(f, t))

    def add(self, row, geom=None):
        ft = ogr.Feature(self.L.GetLayerDefn())
        for f, _ in self.fields:
            v = row.get(f)
            if v is not None and v != "":
                try:
                    ft.SetField(f, v)
                except Exception:                                        # noqa: BLE001
                    ft.SetField(f, str(v))
        if geom is not None:
            ft.SetGeometry(geom)
        self.L.CreateFeature(ft)


def field_spec(rows, order=None):
    keys = order or list(dict.fromkeys(k for r in rows for k in r))
    spec = []
    for k in keys:
        vals = [r[k] for r in rows if r.get(k) not in (None, "")]
        sample = vals[0] if vals else ""
        if any(isinstance(v, float) for v in vals):          # a column with any decimal value is real, not integer
            sample = 0.0
        elif any(isinstance(v, str) for v in vals):
            sample = ""
        spec.append((k, sample))
    return spec


def pt(x, y):
    g = ogr.Geometry(ogr.wkbPoint); g.AddPoint_2D(x, y); return g


class Terrain:
    def __init__(self, paths):
        self.ds = [gdal.Open(p) for p in paths if os.path.exists(p)]

    def low(self, x, y, r=LOWWATER_R_FT):
        best = None
        for ds in self.ds:
            gt = ds.GetGeoTransform(); n = int(r / gt[1]) + 1
            c, rr = int((x - gt[0]) / gt[1]), int((y - gt[3]) / gt[5])
            c0, r0 = max(c - n, 0), max(rr - n, 0)
            w, h = min(2 * n, ds.RasterXSize - c0), min(2 * n, ds.RasterYSize - r0)
            if w <= 0 or h <= 0:
                continue
            a = ds.GetRasterBand(1).ReadAsArray(c0, r0, w, h).astype(float)
            a[(a < 500) | (a > 1e4)] = np.nan          # no-data and fill values (study area is 1,200-6,700 ft)
            if np.isfinite(a).any():
                v = float(np.nanmin(a))
                best = v if best is None else min(best, v)
        return best


def main():
    os.makedirs(D, exist_ok=True)
    st = read_csv(os.path.join(D, "HWM_FIS_Stations.csv"), "HWM_ID")
    dt = read_csv(os.path.join(D, "EXPERIMENTAL_HWM_Carried_Datum_Stages.csv"), "HWM_ID")
    # v5.2 kriging results (from the product that used the mark; else any product listing it)
    v5 = {}
    for label, folder, s_, x_ in GS.PRODUCTS:
        p = os.path.join(GS.R, folder, "04_HWMs_and_Flags/HWM_Residuals.gpkg")
        if not os.path.isfile(p):
            continue
        ds = ogr.Open(p)
        for f in ds.GetLayer(0):
            hid = str(f.GetField("hwm_id"))
            rec = {"v52_product": label, "v52_used": 1 if f.GetField("used") else 0, "v52_assoc": f.GetField("assoc"),
                   "v52_path": f.GetField("path"), "v52_station_ft": f.GetField("station"), "v52_fis_wse_ft": f.GetField("fis_wse"),
                   "v52_residual_ft": f.GetField("residual"), "v52_sigma_ft": f.GetField("sigma"),
                   "v52_loo_pred_wse_ft": f.GetField("loo_pred_wse"), "v52_loo_err_ft": f.GetField("loo_err"),
                   "v52_loo_sd_ft": f.GetField("loo_sd"), "v52_loo_z": f.GetField("loo_z"), "v52_flag": f.GetField("flag")}
            if hid not in v5 or (rec["v52_used"] and not v5[hid]["v52_used"]):
                v5[hid] = rec
        ds = None

    # chains for the projection point (low-water check) and the station_lines layer
    xs_all = []
    for label, folder, s_, x_ in GS.PRODUCTS:
        xs_all += HS.load_xs(label, s_, x_)
    chains = HS.build_chains(xs_all)
    by_key = {c.system.key: [] for c in chains}
    for c in chains:
        by_key[c.system.key].append(c)
    terrains = {k: Terrain(v[0]) for k, v in DEMS.items()}

    if os.path.exists(GPKG):
        os.remove(GPKG)
    ds = ogr.GetDriverByName("GPKG").CreateDataSource(GPKG)

    # ---- hwm
    src = ogr.Open(HS.HWM_SHP); L = src.GetLayer(0)
    raw_names = [L.GetLayerDefn().GetFieldDefn(k).GetName() for k in range(L.GetLayerDefn().GetFieldCount())]
    s = L.GetSpatialRef().Clone(); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ct = None if s.IsSame(SP) else osr.CoordinateTransformation(s, SP)
    st_cols = [c for c in next(iter(st.values())).keys() if c not in ("HWM_ID", "HWM_Name", "HWM_Elevat", "HWM_Stream")
               and not c.startswith("v52_")]
    dt_cols = [c for c in next(iter(dt.values())).keys() if c not in ("HWM_ID", "HWM_Name", "HWM_Elevat", "stream_stn_ft",
                                                                       "station_system")]
    rows, geoms = [], []
    for f in L:
        g = f.GetGeometryRef().Clone()
        if ct:
            g.Transform(ct)
        g.FlattenTo2D()                                       # elevation is in HWM_Elevat; the shapefile Z is redundant
        hid = str(f.GetField("HWM_ID"))
        r = {n: f.GetField(n) for n in raw_names}
        a, b = st.get(hid, {}), dt.get(hid, {})
        for c in st_cols:
            r[c] = typed(a.get(c), c)
        for c in dt_cols:
            if c in ("model_wse_ft", "model_minus_hwm_ft", "fis_1pct_wse_ft"):
                continue
            r["exp_" + c] = typed(b.get(c), c)
        r.update(v5.get(hid, {}))
        # low-water check: lidar channel minimum near the mark's station on the station line
        r["lowwater_lidar_ft"] = r["exp_datum_above_lowwater_ft"] = None
        r["lowwater_dem"] = ""
        sysk, stn = a.get("station_system"), typed(a.get("stream_stn_ft"))
        if sysk and stn is not None and sysk in by_key:
            p0 = SG.Point(g.GetX(), g.GetY())
            c = min(by_key[sysk], key=lambda c: c.line.distance(p0))
            q = c.line.interpolate(c.line.project(p0))
            ter = terrains.get(c.product)
            lw = ter.low(q.x, q.y) if ter else None
            r["lowwater_lidar_ft"] = lw
            r["lowwater_dem"] = DEMS[c.product][1] if ter else ""
            if lw is not None and r.get("exp_datum_navd88_ft") is not None:
                r["exp_datum_above_lowwater_ft"] = r["exp_datum_navd88_ft"] - lw
        r["exp_datum_check"] = ("" if r["exp_datum_above_lowwater_ft"] is None else
                                "FAIL: carried datum above lidar low water" if r["exp_datum_above_lowwater_ft"] > 0.5 else "not detected")
        rows.append(r); geoms.append(g)
    # the experiment lives in its own table so the hwm layer holds only reportable data
    exp_rows = []
    for r in rows:
        e = {k: r.pop(k) for k in [k for k in r if k.startswith("exp_")]}
        if e.get("exp_datum_navd88_ft") is not None:
            exp_rows.append({"HWM_ID": r["HWM_ID"], "HWM_Name": r["HWM_Name"], "HWM_Elevat": r["HWM_Elevat"],
                             "station_system": r.get("station_system"), "stream_stn_mi": r.get("stream_stn_mi"),
                             "lowwater_lidar_ft": r.get("lowwater_lidar_ft"), **e})
    W = Writer(ds, "hwm", ogr.wkbPoint, field_spec(rows))
    for r, g in zip(rows, geoms):
        W.add(r, g)
    print("hwm:", len(rows))
    We = Writer(ds, "exp_carried_datum", ogr.wkbNone, field_spec(exp_rows))
    for r in exp_rows:
        We.add(r)
    print("exp_carried_datum:", len(exp_rows))

    # ---- documented site datums (historical gauge zeros etc.), from the editable Inputs\HWM\site_datums.csv
    srows, sgeo = site_datums(chains)
    Ws = Writer(ds, "site_datums", ogr.wkbPoint, field_spec(srows))
    for r, g in zip(srows, sgeo):
        Ws.add(r, g)
    print("site_datums:", len(srows))

    # ---- gauges
    gst = read_csv(os.path.join(GS.OUT, "Gauge_Stages.csv"))
    gfis = {r["usgs_site"] or r["nws_lid"]: r for r in read_csv(os.path.join(D, "Gauge_FIS_Stations.csv"))}
    grows, ggeo = [], []
    for r in gst:
        rr = {k: typed(v, k) for k, v in r.items()}
        rr["usgs_site"] = r["usgs_site"]; rr["nws_lid"] = r["nws_lid"]
        fx = gfis.get(r["usgs_site"] or r["nws_lid"], {})
        rr.update({"station_system": fx.get("station_system", ""), "stream_stn_ft": typed(fx.get("stream_stn_ft")),
                   "fis_stn_1pct_stage_ft": typed(fx.get("fis_1pct_stage_ft")), "datum_carried": fx.get("carried", ""),
                   "datum_carry_note": fx.get("note", "")})
        grows.append(rr); ggeo.append(pt(*GS.to_sp(float(r["lon"]), float(r["lat"]))))
    W = Writer(ds, "gauges", ogr.wkbPoint, field_spec(grows))
    for r, g in zip(grows, ggeo):
        W.add(r, g)
    print("gauges:", len(grows))

    # ---- historical HWMs (geometry from the FIRM databases)
    hist = read_csv(os.path.join(D, "Historical_FIRM_HWM_Stages.csv"))
    geo = {}
    for gdb in HS.FIRM_GDBS:
        g_ds = ogr.Open(gdb)
        for ln in ("V_E_HWM", "V_P_HWM"):
            Lh = g_ds.GetLayerByName(ln)
            if Lh is None:
                continue
            cth = GS.FIRM._ct(Lh)
            for f in Lh:
                g = f.GetGeometryRef()
                if g is not None and f.GetField("HWM_ID") not in geo:
                    g = g.Clone()
                    if cth:
                        g.Transform(cth)
                    geo[f.GetField("HWM_ID")] = pt(g.GetX(), g.GetY())
        g_ds = None
    EXP_H = ("datum_navd88_ft", "stage_ft", "helene_model_stage_ft", "gauges_used")
    hrows = [{("exp_" + k if k in EXP_H else k): typed(v, k) for k, v in r.items()} for r in hist]
    W = Writer(ds, "historical_hwm", ogr.wkbPoint, field_spec(hrows))
    for r in hrows:
        W.add(r, geo.get(r["firm_hwm_id"]))
    print("historical_hwm:", len(hrows))

    # ---- cross-sections (lines) with the carried datum
    prof = {}
    for r in read_csv(os.path.join(D, "EXPERIMENTAL_XS_Carried_Datum_Profile.csv")):
        prof[(r["product"], r["fis_stream"], round(float(r["stream_stn_ft"]), 1))] = r
    xrows, xgeo = [], []
    for label, folder, s_, xspec in GS.PRODUCTS:
        x_ds, XL = GS.open_layer(xspec)
        cxt = GS.FIRM._ct(XL)
        names = [XL.GetLayerDefn().GetFieldDefn(k).GetName() for k in range(XL.GetLayerDefn().GetFieldCount())]
        for f in XL:
            g = f.GetGeometryRef()
            stn = GS.fnum(f.GetField("STREAM_STN"))
            if g is None or stn is None:
                continue
            g = g.Clone()
            if cxt:
                g.Transform(cxt)
            nm = (f.GetField("WTR_NM") or "").strip()
            p = prof.get((label, nm, round(stn, 1)), {})
            xrows.append({"product": label, "WTR_NM": nm, "XSNAME": f.GetField("XSNAME"),
                          "XSECTID": f.GetField("XSECTID") if "XSECTID" in names else None,
                          "county": f.GetField("county") if "county" in names else f.GetField("CO_FIPS1") if "CO_FIPS1" in names else None,
                          "study": f.GetField("study") if "study" in names else None,
                          "STREAM_STN": stn, "stream_stn_mi": stn / 5280.0, "WSEL1PCT": GS.fnum(f.GetField("WSEL1PCT")),
                          "BED_ELEV": GS.fnum(f.GetField("BED_ELEV")), "station_system": p.get("station_system", ""),
                          "exp_datum_navd88_ft": typed(p.get("datum_navd88_ft")), "exp_fis_1pct_stage_ft": typed(p.get("fis_1pct_stage_ft")),
                          "exp_gauges_used": p.get("gauges_used", ""), "exp_distance_to_gauge_ft": typed(p.get("distance_to_gauge_ft"))})
            xgeo.append(g)
        x_ds = None
    W = Writer(ds, "xs", ogr.wkbMultiLineString, field_spec(xrows))
    for r, g in zip(xrows, xgeo):
        W.add(r, ogr.ForceToMultiLineString(g))
    print("xs:", len(xrows))

    # ---- station lines
    W = Writer(ds, "station_lines", ogr.wkbLineString,
               [("product", ""), ("fis_stream", ""), ("county", ""), ("station_system", ""), ("stn_min_ft", 0.0),
                ("stn_max_ft", 0.0), ("n_xs", 0), ("system_n_xs", 0)])
    for c in chains:
        W.add({"product": c.product, "fis_stream": c.name, "county": c.county, "station_system": c.system.key,
               "stn_min_ft": float(c.xs[0][0]), "stn_max_ft": float(c.xs[-1][0]), "n_xs": len(c.xs),
               "system_n_xs": int(c.system_n)}, ogr.CreateGeometryFromWkb(c.line.wkb))
    print("station_lines:", len(chains))

    # ---- dictionary and provenance
    dic = dictionary(rows, grows, hrows, xrows, exp_rows, srows)
    Wd = Writer(ds, "dictionary", ogr.wkbNone, [("layer", ""), ("column", ""), ("description", ""), ("units", ""), ("source", "")])
    for r in dic:
        Wd.add(r)
    Wp = Writer(ds, "provenance", ogr.wkbNone, [("item", ""), ("path", ""), ("sha256", ""), ("note", "")])
    for item, p, note in (("raw HWM survey", HS.HWM_SHP, "unchanged source; key HWM_ID"),
                          ("raw HWM attributes", HS.HWM_SHP[:-4] + ".dbf", ""),
                          ("HWM stations", os.path.join(D, "HWM_FIS_Stations.csv"), "hwm_stations.py"),
                          ("HWM carried datum (experimental)", os.path.join(D, "EXPERIMENTAL_HWM_Carried_Datum_Stages.csv"), "not for reporting"),
                          ("gauge comparison", os.path.join(GS.OUT, "Gauge_Stages.csv"), "gauges.py"),
                          ("site datums", SITE_CSV, "editable; one row per documented datum")):
        Wp.add({"item": item, "path": p, "sha256": HS.sha256(p), "note": note})
    Wp.add({"item": "build", "path": os.path.abspath(__file__), "sha256": HS.sha256(os.path.abspath(__file__)),
            "note": f"built {datetime.datetime.now():%Y-%m-%d %H:%M}"})
    ds = None
    add_views()
    print("wrote", GPKG)


SITE_CSV = os.path.join(D, "site_datums.csv")
SITE_FIELDS = ["site_id", "source", "page", "location", "stream", "river_mile_stated", "lat", "lon",
               "stated_datum_ft", "stated_vertical_datum", "applies_within_ft", "notes"]
SITE_SEED = [{
    "site_id": "TVA1960_Marshall",
    "source": "TVA (1960). Floods on French Broad River, Vicinity of Marshall, North Carolina. Tennessee Valley Authority.",
    "page": "23", "location": "Marshall, NC (placed at HWM 231 / FB-72-R until the report's river mile or gauge site is set)",
    "stream": "French Broad River", "river_mile_stated": "", "lat": "35.79676024", "lon": "-82.68242021",
    "stated_datum_ft": "1624.47", "stated_vertical_datum": "NGVD29", "applies_within_ft": "1000",
    "notes": "Vertical datum assumed NGVD29 (mean sea level 1929) [verify in report]; "
             "river mile / gauge site [verify]. Lies ~2.2 ft below lidar low water at HWM 231, as a gauge zero should."}]


def site_datums(chains):
    """Documented datums from site_datums.csv (created with the TVA Marshall row if missing): NAVD88 value
    (NOAA VDatum for NGVD29 entries, cached), FIS station system and station of the site."""
    if not os.path.isfile(SITE_CSV):
        with open(SITE_CSV, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=SITE_FIELDS, lineterminator="\n"); w.writeheader(); w.writerows(SITE_SEED)
    tree = HS.STRtree([c.line for c in chains])
    rows, geo = [], []
    for s in read_csv(SITE_CSV):
        lat, lon, z = float(s["lat"]), float(s["lon"]), float(s["stated_datum_ft"])
        vd = (s.get("stated_vertical_datum") or "").upper().replace(" ", "")
        navd, off, unc, how = None, None, None, ""
        if vd in ("NAVD88", "NAVD-88"):
            navd, off, how = z, 0.0, "stated in NAVD88"
        elif vd in ("NGVD29", "NGVD-29", "MSL1929"):
            v = GS.fetch("https://vdatum.noaa.gov/vdatumweb/api/convert?s_x={:.6f}&s_y={:.6f}&s_z={:.3f}&s_h_frame=NAD27"
                         "&s_v_frame=NGVD29&t_h_frame=NAD27&t_v_frame=NAVD88&s_v_unit=us_ft&t_v_unit=us_ft".format(lon, lat, z),
                         f"vdatum_site_{s['site_id']}.json", as_json=True) or {}
            if GS.fnum(v.get("t_z")) is not None:
                navd = GS.fnum(v["t_z"]); off = navd - z; unc = GS.fnum(v.get("uncertainty")); how = "NOAA VDatum NGVD29 -> NAVD88"
        x, y = GS.to_sp(lon, lat)
        c, loc, nm = HS.locate(SG.Point(x, y), chains, tree, s.get("stream", ""), HS.HWM_SEARCH_FT, HS.OTHER_STREAM_FT)
        r = {**{k: s.get(k, "") for k in SITE_FIELDS}, "datum_navd88_ft": navd, "conversion_ft": off,
             "conversion_uncertainty_ft": unc, "conversion_method": how,
             "station_system": c.system.key if c else "", "stream_stn_ft": loc[0] if c else None,
             "stream_stn_mi": loc[0] / 5280.0 if c else None, "fis_1pct_wse_ft": loc[1] if c else None}
        r["applies_within_ft"] = float(s.get("applies_within_ft") or 1000)
        rows.append(r); geo.append(pt(x, y))
    return rows, geo


def dictionary(rows, grows, hrows, xrows, exp_rows=(), srows=()):
    known = {
        "HWM_ID": ("Unique HWM identifier (key)", "", "raw survey"), "HWM_Elevat": ("Surveyed HWM elevation", "ft NAVD88", "raw survey"),
        "Surveyed_H": ("Elevation of the surveyed point the mark was measured from (= ground when Measured_H > 0)", "ft NAVD88", "raw survey"),
        "Measured_H": ("Height of the mark above the surveyed point", "ft", "raw survey"),
        "stream_stn_ft": ("FIS stream station (STREAM_STN), interpolated between bracketing cross-sections", "ft from the station origin", "FIRM cross-sections"),
        "stream_stn_mi": ("stream_stn_ft in miles", "mi", "derived"),
        "station_system": ("Continuous FIS stationing the station belongs to; compare stations only within one system", "", "derived"),
        "alt_station_system": ("Other study's stationing where two cross-section sets overlap", "", "derived"),
        "alt_stream_stn_ft": ("Station in the other study's stationing", "ft", "FIRM cross-sections"),
        "wsel1pct_ft": ("FIS 1% WSE at the mark's station", "ft NAVD88", "FIRM WSEL1PCT"),
        "hwm_minus_fis_1pct_ft": ("HWM elevation minus FIS 1% WSE at the mark's station", "ft", "derived"),
        "model_minus_fis_1pct_ft": ("Helene map WSE minus FIS 1% WSE at the mark's station", "ft", "derived"),
        "model_minus_hwm_ft": ("Helene map WSE minus HWM elevation (goodness of fit: the marks built the map)", "ft", "derived"),
        "model_wse_ft": ("Helene map (v5.2 product) WSE at the mark", "ft NAVD88", "v5.2 products"),
        "lowwater_lidar_ft": ("Lowest lidar ground within 150 ft of the mark's station point (water surface on the flight day)", "ft NAVD88", "DEM"),
        "exp_datum_navd88_ft": ("EXPERIMENTAL, NOT FOR REPORTING: gauge datum carried along the FIS 1% profile; fails across dams and steps (see README)", "ft NAVD88", "gauges + FIS"),
        "exp_hwm_stage_ft": ("EXPERIMENTAL, NOT FOR REPORTING: HWM elevation minus carried datum", "ft", "derived"),
        "exp_model_stage_ft": ("EXPERIMENTAL, NOT FOR REPORTING: map WSE minus carried datum", "ft", "derived"),
        "exp_fis_1pct_stage_ft": ("EXPERIMENTAL, NOT FOR REPORTING: FIS 1% WSE minus carried datum", "ft", "derived"),
        "exp_datum_above_lowwater_ft": ("EXPERIMENTAL: carried datum minus lidar low water; > 0.5 ft means the carried datum is impossible", "ft", "derived"),
        "exp_datum_check": ("EXPERIMENTAL: FAIL where the carried datum is above lidar low water; 'not detected' does not validate it", "", "derived"),
        "v52_residual_ft": ("HWM minus FIS 1% WSE on the v5.2 path", "ft", "v5.2 HWM_Residuals"),
        "v52_loo_err_ft": ("Leave-one-out error: kriged prediction without this mark minus the mark", "ft", "v5.2 HWM_Residuals"),
    }
    known.update({
        "stated_datum_ft": ("Datum as published (gauge zero / reference elevation)", "ft, stated vertical datum", "site_datums.csv"),
        "stated_vertical_datum": ("Vertical datum of the published value (NGVD29, NAVD88, ...)", "", "site_datums.csv"),
        "applies_within_ft": ("Marks on the same station system within this station distance get a stage on this datum", "ft", "site_datums.csv"),
        "datum_navd88_ft": ("Site datum in NAVD88 (gauges layer: published gauge datum; site_datums: converted)", "ft NAVD88", "NWS / USGS / VDatum"),
        "conversion_ft": ("NAVD88 minus stated value at the site", "ft", "NOAA VDatum"),
    })
    out = []
    for layer, rs in (("hwm", rows), ("gauges", grows), ("historical_hwm", hrows), ("xs", xrows),
                      ("exp_carried_datum", list(exp_rows)), ("site_datums", list(srows))):
        for col in dict.fromkeys(k for r in rs[:50] for k in r):
            d, u, s = known.get(col, ("", "ft" if col.endswith("_ft") else "", ""))
            out.append({"layer": layer, "column": col, "description": d, "units": u, "source": s})
    return out


def add_views():
    con = sqlite3.connect(GPKG)
    views = {
        "v_hwm_summary": """
            SELECT HWM_ID, HWM_Name, Stream, County, HWM_Type, HWM_Qualit, Date_Colle, HWM_Elevat, fis_stream,
                   station_system, stream_stn_ft, stream_stn_mi, wsel1pct_ft, hwm_minus_fis_1pct_ft, model_wse_ft,
                   model_minus_hwm_ft, model_minus_fis_1pct_ft, alt_station_system, alt_stream_stn_ft, alt_wsel1pct_ft,
                   v52_used, v52_residual_ft, v52_loo_err_ft, v52_flag, stn_status
            FROM hwm""",
        "v_hwm_site_stage": """
            SELECT s.site_id, s.source, s.page, s.stated_datum_ft, s.stated_vertical_datum, s.datum_navd88_ft,
                   s.conversion_uncertainty_ft, h.HWM_ID, h.HWM_Name, h.HWM_Elevat, h.model_wse_ft, h.wsel1pct_ft,
                   (h.stream_stn_ft - s.stream_stn_ft) AS station_offset_ft,
                   (h.HWM_Elevat - s.datum_navd88_ft) AS hwm_stage_ft,
                   (h.model_wse_ft - s.datum_navd88_ft) AS model_stage_ft,
                   (h.wsel1pct_ft - s.datum_navd88_ft) AS fis_1pct_stage_ft,
                   (h.lowwater_lidar_ft - s.datum_navd88_ft) AS lidar_lowwater_above_datum_ft
            FROM site_datums s JOIN hwm h
              ON h.station_system = s.station_system
             AND abs(h.stream_stn_ft - s.stream_stn_ft) <= s.applies_within_ft
            WHERE s.datum_navd88_ft IS NOT NULL""",
        "v_hwm_near_historical": """
            SELECT h.HWM_ID, h.HWM_Name, h.HWM_Elevat, k.name AS historical_mark, k.event_date, k.storm,
                   k.approx_recurrence_yr, k.elev_ft AS historical_elev_ft, h.station_system,
                   h.stream_stn_ft, k.stream_stn_ft AS historical_stn_ft,
                   (h.stream_stn_ft - k.stream_stn_ft) AS station_offset_ft,
                   (h.HWM_Elevat - k.elev_ft) AS helene_minus_historical_ft,
                   h.wsel1pct_ft, k.fis_1pct_wse_ft AS historical_fis_1pct_wse_ft
            FROM hwm h JOIN historical_hwm k
              ON h.station_system = k.station_system AND abs(h.stream_stn_ft - k.stream_stn_ft) <= 2000""",
        "v_hwm_near_gauges": """
            SELECT h.HWM_ID, h.HWM_Name, h.HWM_Elevat, g.nws_lid, g.usgs_site, g.name AS gauge, g.datum_navd88_ft AS gauge_datum_ft,
                   g.obs_crest_elev_ft AS gauge_crest_elev_ft, (h.HWM_Elevat - g.obs_crest_elev_ft) AS hwm_minus_crest_ft,
                   h.station_system, h.stream_stn_ft, g.stream_stn_ft AS gauge_stn_ft,
                   (h.stream_stn_ft - g.stream_stn_ft) AS station_offset_ft
            FROM hwm h JOIN gauges g
              ON h.station_system = g.station_system AND abs(h.stream_stn_ft - g.stream_stn_ft) <= 2000""",
    }
    for name, sql in views.items():
        con.execute(f"DROP VIEW IF EXISTS {name}")
        con.execute(f"CREATE VIEW {name} AS {sql}")
        con.execute("DELETE FROM gpkg_contents WHERE table_name = ?", (name,))
        con.execute("INSERT INTO gpkg_contents (table_name, data_type, identifier, description, last_change) "
                    "VALUES (?, 'attributes', ?, ?, strftime('%Y-%m-%dT%H:%M:%fZ','now'))", (name, name, "saved query"))
    con.commit(); con.close()


if __name__ == "__main__":
    main()
