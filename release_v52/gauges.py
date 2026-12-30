"""
gauges.py -- Helene peak WSE, NWS flood stages and the FIS 1% (0.01 AEP) elevation at every stream gauge
inside the v5.2 maps.

For each USGS stream site / NWS forecast gauge that falls on a mapped stream:
  datum      gauge zero in ft NAVD88: NWS (NWPS) NAVD88 value, else USGS alt_va (NGVD29 converted with NOAA VDatum)
  model WSE  Helene WSE from the product grid (nearest mapped cell within SNAP_FT; standard tier first, then
             lower-confidence, then the Pigeon no-FIS prototype)
  observed   Helene crest stage: NWS historic crest dated 2024-09-25..10-02, else the USGS WY2024 annual peak
  NWS        action / minor (= flood stage) / moderate / major stages, converted to elevations
  FIS 1%     1%-annual-chance WSE at the gauge, interpolated along the stream between the nearest FIS cross-sections
             upstream and downstream (from the same FIRM inputs the product used)

Writes to <results folder>\\Gauge_Stages_<date>\\: Gauge_Stages.csv, Gauge_Stages.gpkg, Gauge_Stages.md.
Downloads are kept in Inputs\\v5.1_Sources\\gauge_downloads (delete a file there to fetch it again).

Run:  <QGIS python> gauges.py
"""
import release_config as C51
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))) if _os.path.basename(_os.path.dirname(_os.path.abspath(__file__))) == "qgis_tools" else _os.path.dirname(_os.path.abspath(__file__)))
sys_path = _sys.path.insert(0, C51.REPO)
import helene_paths as HP          # data, results and QGIS locations (helene_settings.json)
import csv, datetime, json, math, os, re, statistics, time, urllib.request

import numpy as np
from osgeo import gdal, ogr, osr

gdal.UseExceptions()
ogr.UseExceptions()

H = HP.DATA_ROOT
R = os.path.join(H, "Results")
OUT = os.path.join(R, C51.REL, "Gauges")
DL = os.path.join(C51.SRC, "gauge_downloads")
BBOX = (-83.50, 35.12, -81.73, 36.34)              # lon/lat box around all current products
SNAP_FT = 200.0                                    # search radius for a mapped cell around the gauge
XS_SEARCH_FT = 15000.0                             # XS considered for the 1% interpolation
STREAM_SNAP_FT = 300.0
HELENE = ("2024-09-25", "2024-10-02")
UA = {"User-Agent": "helene-gauge-check (python urllib)"}
RUNS = C51.V5RUNS

# product, folder, FIRM stream and XS layers (current locations; run_signature.json records the pre-move paths)
PRODUCTS = [
    ("French Broad", C51.REL + "/FrenchBroad",
     os.path.join(H, "Inputs/FrenchBroad/FBR_V_E_Streamcntrlines_Network_Merge.shp"), os.path.join(H, "Inputs/FrenchBroad/FBR_S_XS.shp")),
    ("French Broad (Haywood tributaries)", C51.REL + "/FrenchBroad",
     os.path.join(RUNS, "Haywood_FrenchBroadTribs/inputs/Haywood_FrenchBroadTribs_FIRM.gpkg|streams"),
     os.path.join(RUNS, "Haywood_FrenchBroadTribs/inputs/Haywood_FrenchBroadTribs_FIRM.gpkg|xs")),
    ("Little Tennessee (Franklin)", C51.REL + "/LittleTennessee",
     os.path.join(H, "Inputs/LittleTennessee/LTR_Str.gpkg"), os.path.join(H, "Inputs/LittleTennessee/LTR_XS.gpkg")),
    ("Nolichucky", C51.REL + "/Nolichucky",
     os.path.join(RUNS, "Nolichucky/inputs/Nolichucky_FIRM.gpkg|streams"), os.path.join(RUNS, "Nolichucky/inputs/Nolichucky_FIRM.gpkg|xs")),
    ("Pigeon", C51.REL + "/Pigeon",
     os.path.join(RUNS, "Pigeon/inputs/Pigeon_FIRM.gpkg|streams"), os.path.join(RUNS, "Pigeon/inputs/Pigeon_FIRM.gpkg|xs")),
    ("Tuckasegee/Oconaluftee", C51.REL + "/TuckasegeeOconaluftee",
     os.path.join(RUNS, "TuckasegeeOconaluftee/inputs/TuckasegeeOconaluftee_FIRM.gpkg|streams"),
     os.path.join(RUNS, "TuckasegeeOconaluftee/inputs/TuckasegeeOconaluftee_FIRM.gpkg|xs")),
    ("Watauga/Elk", C51.REL + "/WataugaElk",
     os.path.join(RUNS, "WataugaElk/inputs/WataugaElk_FIRM.gpkg|streams"), os.path.join(RUNS, "WataugaElk/inputs/WataugaElk_FIRM.gpkg|xs")),
]
PROTOTYPE = ("Pigeon no-FIS prototype", "Pigeon_HeleneWSE_v5_NoFIS_20261114/11_Modeled/02_WSE/WSE_Modeled_all_runs.vrt")
WSEL_FIELDS = ("WSEL1PCT", "WSEL_REG", "WSEL_1PCT", "WSEL")
NAME_FIELDS = ("WTR_NM", "WTR_NM_LID", "STREAM_NM")


# ----------------------------------------------------------------------------- downloads
def fetch(url, name, as_json=False):
    p = os.path.join(DL, name)
    if not os.path.isfile(p):
        print("  not in the v5 downloads, skipped:", name); return None
        for attempt in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
                    data = r.read().decode("utf-8")
                break
            except Exception as e:                       # noqa: BLE001
                if attempt == 2:
                    print("  download failed:", url, e)
                    return None
                time.sleep(3)
        open(p, "w", encoding="utf-8", newline="\n").write(data)
    t = open(p, encoding="utf-8").read()
    return json.loads(t) if as_json else t


def rdb(text):
    rows = [l.split("\t") for l in text.splitlines() if l and not l.startswith("#")]
    if len(rows) < 2:
        return []
    hdr = rows[0]
    return [dict(zip(hdr, r)) for r in rows[2:]]


def fnum(v):
    try:
        x = float(str(v).replace(",", ""))
        return None if x in (-9999.0, -999.0) else x
    except (TypeError, ValueError):
        return None


# ----------------------------------------------------------------------------- geometry helpers
WGS = osr.SpatialReference(); WGS.ImportFromEPSG(4326); WGS.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
SP = osr.SpatialReference(); SP.ImportFromEPSG(6543); SP.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
TO_SP = osr.CoordinateTransformation(WGS, SP)


def to_sp(lon, lat):
    x, y, _ = TO_SP.TransformPoint(lon, lat)
    return x, y


class Grid:
    def __init__(self, path):
        self.path = path
        self.ds = gdal.Open(path)
        self.gt = self.ds.GetGeoTransform()
        self.b = self.ds.GetRasterBand(1)
        self.nd = self.b.GetNoDataValue()
        self.nx, self.ny = self.ds.RasterXSize, self.ds.RasterYSize

    def nearest(self, x, y, radius):
        """(value, distance_ft) of the nearest valid cell within radius, else None."""
        gt = self.gt
        c, r = (x - gt[0]) / gt[1], (y - gt[3]) / gt[5]
        n = int(math.ceil(radius / gt[1]))
        c0, r0 = int(c) - n, int(r) - n
        c1, r1 = int(c) + n + 1, int(r) + n + 1
        if c1 < 0 or r1 < 0 or c0 >= self.nx or r0 >= self.ny:
            return None
        cc0, rr0, cc1, rr1 = max(c0, 0), max(r0, 0), min(c1, self.nx), min(r1, self.ny)
        a = self.b.ReadAsArray(cc0, rr0, cc1 - cc0, rr1 - rr0).astype(float)
        ok = np.isfinite(a) & (a != self.nd) & (a > -1000)
        if not ok.any():
            return None
        rr, cc = np.nonzero(ok)
        px = gt[0] + (cc + cc0 + 0.5) * gt[1]
        py = gt[3] + (rr + rr0 + 0.5) * gt[5]
        d = np.hypot(px - x, py - y)
        i = int(np.argmin(d))
        return (float(a[rr[i], cc[i]]), float(d[i])) if d[i] <= radius else None


def open_layer(spec):
    path, _, lyr = spec.partition("|")
    ds = ogr.Open(path)
    L = ds.GetLayerByName(lyr) if lyr else ds.GetLayer(0)
    return ds, L


class FIRM:
    """Stream centerlines and FIS cross-sections of one product, in EPSG:6543."""

    def __init__(self, stream_spec, xs_spec):
        self.streams, self.xs = [], []
        ds, L = open_layer(stream_spec)
        ct = self._ct(L)
        names = [L.GetLayerDefn().GetFieldDefn(k).GetName() for k in range(L.GetLayerDefn().GetFieldCount())]
        nf = next((f for f in NAME_FIELDS if f in names), None)
        for f in L:
            g = f.GetGeometryRef()
            if g is None:
                continue
            g = g.Clone()
            if ct:
                g.Transform(ct)
            self.streams.append(((f.GetField(nf) or "").strip() if nf else "", g))
        ds = None
        ds, L = open_layer(xs_spec)
        ct = self._ct(L)
        names = [L.GetLayerDefn().GetFieldDefn(k).GetName() for k in range(L.GetLayerDefn().GetFieldCount())]
        wf = next((f for f in WSEL_FIELDS if f in names), None)
        if wf is None:
            raise RuntimeError(f"no 1% WSE field in {xs_spec}: {names}")
        for f in L:
            g, w = f.GetGeometryRef(), fnum(f.GetField(wf))
            if g is None or w is None or w <= 0:
                continue
            g = g.Clone()
            if ct:
                g.Transform(ct)
            self.xs.append((w, g))
        ds = None

    @staticmethod
    def _ct(L):
        s = L.GetSpatialRef()
        if s is None:
            return None
        s = s.Clone(); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        return None if s.IsSame(SP) else osr.CoordinateTransformation(s, SP)

    def one_pct(self, x, y):
        """(1% WSE, note) interpolated along the stream between the bracketing cross-sections."""
        pt = ogr.Geometry(ogr.wkbPoint); pt.AddPoint_2D(x, y)
        near = min(self.streams, key=lambda s: s[1].Distance(pt), default=None)
        if near is None or near[1].Distance(pt) > STREAM_SNAP_FT:
            return None, "no FIRM stream within 300 ft"
        name = near[0]
        box = pt.Buffer(XS_SEARCH_FT)
        parts = [g for n, g in self.streams if (n == name if name else g is near[1]) and g.Intersects(box)]
        if not name:      # unnamed: the nearest line plus the lines touching it
            parts += [g for n, g in self.streams if g is not near[1] and g.Intersects(box) and g.Distance(near[1]) < 1.0]
        # merge connected pieces, then use the single part closest to the gauge
        import shapely.geometry, shapely.ops, shapely.wkb               # shapely ships with QGIS
        sh = shapely.ops.linemerge(shapely.ops.unary_union(
            [shapely.wkb.loads(bytes(g.ExportToWkb())) for g in parts]))
        geoms = list(sh.geoms) if hasattr(sh, "geoms") else [sh]
        sp = shapely.geometry.Point(x, y)
        main = min(geoms, key=lambda g: g.distance(sp))
        m0 = main.project(sp)
        hits = []
        for w, g in self.xs:
            if not g.Intersects(box):
                continue
            sg = shapely.wkb.loads(bytes(g.ExportToWkb()))
            if not sg.intersects(main):
                continue
            ip = sg.intersection(main)
            ip = ip if ip.geom_type == "Point" else ip.centroid if not ip.is_empty else None
            if ip is not None:
                hits.append((main.project(ip) - m0, w))
        up = [h for h in hits if h[0] >= 0]
        dn = [h for h in hits if h[0] < 0]
        a = min(up, key=lambda h: h[0], default=None)
        b = max(dn, key=lambda h: h[0], default=None)
        if a and b:
            d = a[0] - b[0]
            val = b[1] + (a[1] - b[1]) * (-b[0] / d) if d > 0 else (a[1] + b[1]) / 2
            return val, f"between XS {abs(b[0]):.0f} ft and {a[0]:.0f} ft away along '{name or 'stream'}'"
        one = a or b
        if one and abs(one[0]) <= 1500:
            return one[1], f"nearest XS only ({abs(one[0]):.0f} ft away; gauge beyond the studied reach end)"
        return None, "no FIS cross-section brackets the gauge"


# Reviews of the gauges where the map and the gauge crest differ by more than 2 ft (2026-11-15; see Gauge_Stages.md)
REVIEW = {
    "0345577330": "Map agrees with 5 Good/Excellent HWMs 80-280 ft from the gauge (2846.0-2848.0 ft, map within 0.3 ft); "
                  "the gauge crest (2853.0 ft) is 5-7 ft above all of them. Gauge crest or datum suspect, not the map.",
    "03455500": "Steep reach: map varies 2984.5-2988.5 ft within 100 ft of the gauge. HWMs 94 and 272 ft away are 0.1-0.7 ft "
                "from the crest and the map matches them; the gauge point is 73 ft from the nearest mapped cell. "
                "Difference is location on a steep reach, not a map error.",
    "03453000": "Map likely 4-5 ft low here. Gauge crest (1728.4 ft) and an unused ALTH mark 75 ft away (1730.9 ft; already "
                "flagged ALTH_ABOVE_SURFACE, 7 ft above the map) both sit above the map (about 1724 ft). The nearest used HWMs "
                "are Poor/Very Poor and 740-860 ft upstream, so the residual here (+3.4 ft over FIS) is not pinned locally; "
                "Helene was about +7.6 ft over FIS at the gauge.",
}
_HWM = {}


def hwm_near(gpkg, x, y, radius=300.0):
    """(count, median elevation, qualities) of the used HWMs within radius of the gauge."""
    if gpkg not in _HWM:
        pts = []
        if os.path.isfile(gpkg):
            ds = ogr.Open(gpkg)
            for f in ds.GetLayer(0):
                g = f.GetGeometryRef()
                if g is not None and f.GetField("used") and f.GetField("elev") is not None:
                    pts.append((g.GetX(), g.GetY(), float(f.GetField("elev")), f.GetField("quality") or ""))
            ds = None
        _HWM[gpkg] = pts
    near = [p for p in _HWM[gpkg] if (p[0] - x) ** 2 + (p[1] - y) ** 2 <= radius ** 2]
    if not near:
        return 0, None, ""
    return len(near), statistics.median(p[2] for p in near), ";".join(sorted({p[3] for p in near}))


# ----------------------------------------------------------------------------- main
def main():
    os.makedirs(DL, exist_ok=True)
    w, s, e, n = BBOX
    usgs = rdb(fetch(f"https://waterservices.usgs.gov/nwis/site/?format=rdb&bBox={w},{s},{e},{n}"
                     f"&siteType=ST&siteOutput=expanded&siteStatus=all", "usgs_sites_expanded.rdb"))
    nwps = fetch(f"https://api.water.noaa.gov/nwps/v1/gauges?bbox.xmin={w}&bbox.ymin={s}&bbox.xmax={e}&bbox.ymax={n}"
                 f"&srid=EPSG_4326", "nwps_gauges.json", as_json=True)["gauges"]
    print(f"USGS stream sites: {len(usgs)}   NWS gauges: {len(nwps)}")

    # grids: per product the standard and lower-confidence WSE mosaics (+ SD), then the prototype
    tiers = []
    for label, folder, st, xs in PRODUCTS:
        base = os.path.join(R, folder)
        for tier, sub, fn, sdfn in (("standard", "02_WSE", "WSE_all_runs.vrt", "03_Kriging_SD/SD_all_runs.vrt"),
                                    ("lower confidence", "09_LowConfidence/02_WSE", "WSE_LowConfidence_all_runs.vrt",
                                     "09_LowConfidence/03_Kriging_SD/SD_LowConfidence_all_runs.vrt")):
            p = os.path.join(base, sub, fn)
            if os.path.isfile(p):
                sd = os.path.join(base, sdfn)
                tiers.append((label, tier, Grid(p), Grid(sd) if os.path.isfile(sd) else None, (st, xs),
                              os.path.join(base, "04_HWMs_and_Flags/HWM_Residuals.gpkg")))
    tiers.append((PROTOTYPE[0], "prototype (no FIS)", Grid(os.path.join(C51.V5PRODUCTS, PROTOTYPE[1])), None, None,
                  os.path.join(C51.V5PRODUCTS, "Pigeon_HeleneWSE_v5_NoFIS_20261114/04_HWMs_and_Flags/HWM_Residuals.gpkg")))

    # candidate gauges: NWS gauges, then USGS sites not already linked to an NWS gauge
    # (the NWS list does not carry the USGS id; the gauge detail does, so fetch every detail first)
    cand, details = {}, {}
    for g in nwps:
        d = fetch(f"https://api.water.noaa.gov/nwps/v1/gauges/{g['lid']}", f"nwps_{g['lid']}.json", as_json=True) or {}
        details[g["lid"]] = d
        uid = (d.get("usgsId") or g.get("usgsId") or "").strip()
        key = uid or g["lid"]
        cand[key] = {"lid": g["lid"], "usgs": uid, "name": g["name"], "lat": g["latitude"], "lon": g["longitude"]}
    for u in usgs:
        if u.get("site_no") in cand:
            cand[u["site_no"]]["usgs_row"] = u
            continue
        lat, lon = fnum(u.get("dec_lat_va")), fnum(u.get("dec_long_va"))
        if lat is None or lon is None:
            continue
        cand[u["site_no"]] = {"lid": "", "usgs": u["site_no"], "name": u["station_nm"], "lat": lat, "lon": lon, "usgs_row": u}
    usgs_by = {u["site_no"]: u for u in usgs}

    # 1. which gauges sit on a mapped stream
    hits = []
    for key, c in cand.items():
        x, y = to_sp(c["lon"], c["lat"])
        best = None
        for t in tiers:
            v = t[2].nearest(x, y, SNAP_FT)
            if v is None:
                continue
            rank = ("standard", "lower confidence", "prototype (no FIS)").index(t[1])
            if best is None or (rank, v[1]) < (best[0], best[2]):
                best = (rank, v[0], v[1], t)
        if best:
            c.update(x=x, y=y, wse=best[1], snap=best[2], tier=best[3][1], product=best[3][0], _t=best[3])
            if best[3][3] is not None:
                sd = best[3][3].nearest(x, y, SNAP_FT)
                c["sd"] = sd[0] if sd else None
            c.setdefault("usgs_row", usgs_by.get(c["usgs"]))
            hits.append(c)
    print(f"gauges on a mapped stream: {len(hits)}")

    # 2. NWS details (flood categories, NAVD88 datum, Helene crest)
    for c in hits:
        if not c["lid"]:
            continue
        d = details.get(c["lid"]) or {}
        cats = ((d.get("flood") or {}).get("categories") or {})
        for k in ("action", "minor", "moderate", "major"):
            c[k] = fnum((cats.get(k) or {}).get("stage"))
        for v in ((d.get("datums") or {}).get("vertical") or {}).get("value") or []:
            if v.get("abbrev") == "NAVD88" and fnum(v.get("value")):
                c["datum_nws"] = fnum(v["value"])
            if v.get("abbrev") == "NGVD29" and fnum(v.get("value")):
                c["datum_nws29"] = fnum(v["value"])
        for cr in ((d.get("flood") or {}).get("crests") or {}).get("historic") or []:
            t = (cr.get("occurredTime") or "")[:10]
            if HELENE[0] <= t <= HELENE[1] and fnum(cr.get("stage")) is not None:
                c["crest_nws"], c["crest_nws_date"], c["crest_nws_flag"] = fnum(cr["stage"]), t, cr.get("preliminary", "")
    # 3. USGS WY2024 annual peaks (gage height) for every USGS site in the list
    sites = sorted({c["usgs"] for c in hits if c["usgs"]})
    peaks = []
    for i in range(0, len(sites), 40):
        part = sites[i:i + 40]
        t = fetch("https://nwis.waterdata.usgs.gov/nwis/peak?multiple_site_no=" + ",".join(part) + "&group_key=NONE&format=rdb",
                  f"usgs_peaks_{i // 40:02d}.rdb")
        peaks += rdb(t or "")
    for c in hits:
        for p in peaks:
            if p.get("site_no") == c["usgs"] and HELENE[0] <= p.get("peak_dt", "") <= HELENE[1]:
                c["peak_usgs_gh"], c["peak_usgs_q"] = fnum(p.get("gage_ht")), fnum(p.get("peak_va"))
                c["peak_usgs_codes"] = ";".join(x for x in (p.get("peak_cd", ""), p.get("gage_ht_cd", "")) if x)
                c["peak_usgs_date"] = p.get("peak_dt")
    # 4. datum in NAVD88
    for c in hits:
        u = c.get("usgs_row") or {}
        c["usgs_alt"], c["usgs_alt_datum"] = fnum(u.get("alt_va")), u.get("alt_datum_cd", "")
        c["usgs_alt_acy"], c["usgs_alt_meth"] = u.get("alt_acy_va", ""), u.get("alt_meth_cd", "")
        if c.get("datum_nws") is not None:
            c["datum"], c["datum_src"] = c["datum_nws"], "NWS (NAVD88)"
        elif c["usgs_alt"] is not None and c["usgs_alt_datum"] == "NAVD88":
            c["datum"], c["datum_src"] = c["usgs_alt"], "USGS (NAVD88)"
        elif c["usgs_alt"] is not None and c["usgs_alt_datum"] == "NGVD29":
            v = fetch("https://vdatum.noaa.gov/vdatumweb/api/convert?s_x={:.6f}&s_y={:.6f}&s_z=0&s_h_frame=NAD27&s_v_frame=NGVD29"
                      "&t_h_frame=NAD27&t_v_frame=NAVD88&s_v_unit=us_ft&t_v_unit=us_ft".format(c["lon"], c["lat"]),
                      f"vdatum_{c['usgs']}.json", as_json=True) or {}
            off = fnum(v.get("t_z"))
            if off is not None:
                c["datum"], c["datum_src"] = c["usgs_alt"] + off, f"USGS NGVD29 {off:+.2f} ft (VDatum)"
        # 5. FIS 1%
    firms = {}
    for c in hits:
        t = c["_t"]
        if t[4] is None:
            c["fis1"], c["fis_note"] = None, "no FIS study (prototype grid)"
            continue
        if t[0] not in firms:
            print("  loading FIRM layers:", t[0])
            firms[t[0]] = FIRM(*t[4])
        c["fis1"], c["fis_note"] = firms[t[0]].one_pct(c["x"], c["y"])

    # derived values
    def sub(a, b):
        return None if a is None or b is None else a - b

    rows = []
    for c in hits:
        dt = c.get("datum")
        # USGS annual peak first (reviewed record); the NWS crest list is the fallback
        crest = c.get("peak_usgs_gh") if c.get("peak_usgs_gh") is not None else c.get("crest_nws")
        csrc = "USGS peak" if c.get("peak_usgs_gh") is not None else ("NWS crest" if c.get("crest_nws") is not None else "")
        obs = None if crest is None or dt is None else dt + crest
        fs = c.get("minor")
        note = c.get("fis_note", "")
        if re.search(r"\b(lake|dam|reservoir)\b", c["name"], re.I):
            note = "reservoir/dam gauge: along-stream FIS interpolation not meaningful; " + note
        disagree = (c.get("peak_usgs_gh") is not None and c.get("crest_nws") is not None
                    and abs(c["peak_usgs_gh"] - c["crest_nws"]) > 1.0)
        hn, hmed, hq = hwm_near(c["_t"][5], c["x"], c["y"])
        rows.append({
            "basin_product": c["product"], "grid_tier": c["tier"], "nws_lid": c["lid"], "usgs_site": c["usgs"],
            "name": c["name"], "lat": round(c["lat"], 6), "lon": round(c["lon"], 6),
            "datum_navd88_ft": dt, "datum_source": c.get("datum_src", "none"),
            "usgs_alt_accuracy_ft": c.get("usgs_alt_acy"), "usgs_alt_method": c.get("usgs_alt_meth"),
            "model_wse_ft": c["wse"], "model_cell_dist_ft": c["snap"], "model_sd_ft": c.get("sd"),
            "model_stage_ft": sub(c["wse"], dt),
            "obs_crest_stage_ft": crest, "obs_crest_source": csrc,
            "obs_crest_date": c.get("crest_nws_date") or c.get("peak_usgs_date") or "",
            "usgs_peak_gh_ft": c.get("peak_usgs_gh"), "usgs_peak_codes": c.get("peak_usgs_codes", ""),
            "nws_crest_ft": c.get("crest_nws"), "nws_crest_flag": c.get("crest_nws_flag", ""),
            "crests_disagree": "YES" if disagree else "",
            "obs_crest_elev_ft": obs, "model_minus_obs_ft": sub(c["wse"], obs),
            "action_stage_ft": c.get("action"), "flood_stage_ft": fs, "moderate_stage_ft": c.get("moderate"),
            "major_stage_ft": c.get("major"),
            "flood_stage_elev_ft": None if fs is None or dt is None else dt + fs,
            "model_above_flood_stage_ft": None if fs is None or dt is None else c["wse"] - (dt + fs),
            "obs_above_flood_stage_ft": sub(crest, fs),
            "fis_1pct_wse_ft": c.get("fis1"), "fis_1pct_stage_ft": sub(c.get("fis1"), dt),
            "model_minus_fis_1pct_ft": sub(c["wse"], c.get("fis1")), "obs_minus_fis_1pct_ft": sub(obs, c.get("fis1")),
            "fis_1pct_note": note,
            "hwm_within_300ft_n": hn, "hwm_within_300ft_median_ft": hmed, "hwm_within_300ft_quality": hq,
            "obs_minus_hwm_ft": sub(obs, hmed), "model_minus_hwm_ft": sub(c["wse"], hmed),
            "review_note": REVIEW.get(c["usgs"], ""),
        })
    rows.sort(key=lambda r: (r["basin_product"], -(r["fis_1pct_wse_ft"] or r["model_wse_ft"] or 0)))
    write_outputs(rows)


def nice_name(n):
    """USGS names are upper case; make them read like the NWS names."""
    n = n.strip()
    if n.upper() != n:
        return n
    n = n.title()
    for a, b in ((" Nc", " NC"), (" N.C.", " NC"), (" Nr ", " nr "), (" At ", " at "), (" R ", " R. "), (" Bl ", " below "),
                 (" Near ", " near "), (" Above ", " above "), (" Us ", " US "), (" Fk ", " Fork ")):
        n = n.replace(a, b)
    return n


def fmt(v, nd=2):
    return "" if v is None else (f"{v:.{nd}f}" if isinstance(v, float) else str(v))


def stats(vals):
    v = [x for x in vals if x is not None]
    if not v:
        return "none"
    return (f"n = {len(v)}; mean {statistics.mean(v):+.2f} ft; median {statistics.median(v):+.2f} ft; "
            f"RMSE {math.sqrt(sum(x * x for x in v) / len(v)):.2f} ft; range {min(v):+.2f} to {max(v):+.2f} ft")


def write_outputs(rows):
    cols = list(rows[0].keys())
    with open(os.path.join(OUT, "Gauge_Stages.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r[c], 6 if c in ("lat", "lon") else 2) for c in cols])
    # GeoPackage of points (EPSG:6543) for QGIS
    gp = os.path.join(OUT, "Gauge_Stages.gpkg")
    # replace the layer in place, so this also works while the GeoPackage is open in QGIS
    ds = ogr.Open(gp, 1) if os.path.exists(gp) else ogr.GetDriverByName("GPKG").CreateDataSource(gp)
    for i in range(ds.GetLayerCount() - 1, -1, -1):
        if ds.GetLayer(i).GetName() == "gauge_stages":
            ds.DeleteLayer(i)
    L = ds.CreateLayer("gauge_stages", SP, ogr.wkbPoint)
    for c in cols:
        L.CreateField(ogr.FieldDefn(c, ogr.OFTReal if isinstance(next((r[c] for r in rows if r[c] is not None), ""), float) else ogr.OFTString))
    for r in rows:
        f = ogr.Feature(L.GetLayerDefn())
        for c in cols:
            if r[c] is not None and r[c] != "":
                f.SetField(c, r[c])
        x, y = to_sp(r["lon"], r["lat"])
        g = ogr.Geometry(ogr.wkbPoint); g.AddPoint_2D(x, y); f.SetGeometry(g)
        L.CreateFeature(f)
    ds = None

    good = [r for r in rows if r["datum_navd88_ft"] is not None]
    riv = [r for r in rows if not r["fis_1pct_note"].startswith("reservoir")]
    lev = [r for r in good if r["datum_source"].startswith("NWS") or (fnum(r["usgs_alt_accuracy_ft"]) or 99) <= 0.1]
    L = [f"# Helene peak stage at stream gauges ({datetime.date.today()})", "",
         "Helene peak water-surface elevation (WSE) from the v5.2 maps, compared with the gauges' observed Helene "
         "crests, NWS flood stages and the FIS 1%-annual-chance (0.01 AEP) elevation. All elevations ft NAVD88; stages ft above "
         "gauge datum. Made by `release_v52/gauges.py`; full table `Gauge_Stages.csv`, points `Gauge_Stages.gpkg`.", "",
         "## Summary", "",
         f"* Gauges on a mapped stream: **{len(rows)}** ({sum(r['nws_lid'] != '' for r in rows)} NWS forecast points); "
         f"with a NAVD88 datum: {len(good)}.",
         f"* **Model minus observed Helene crest** (all gauges with both): {stats([r['model_minus_obs_ft'] for r in rows])}",
         f"* Same, gauges with a leveled datum (NWS NAVD88 or USGS accuracy <= 0.1 ft): {stats([r['model_minus_obs_ft'] for r in lev])}",
         f"* Gauge crest minus the used HWMs within 300 ft (median per gauge): {stats([r['obs_minus_hwm_ft'] for r in rows])}",
         f"* Map minus the same HWMs: {stats([r['model_minus_hwm_ft'] for r in rows if r['obs_minus_hwm_ft'] is not None])}",
         f"* **Helene minus FIS 1%** (model; river gauges, reservoir gauges excluded): {stats([r['model_minus_fis_1pct_ft'] for r in riv])}",
         f"* Helene minus FIS 1% (observed crest): {stats([r['obs_minus_fis_1pct_ft'] for r in riv])}",
         f"* Gauges where Helene (model) exceeded the 1% elevation: "
         f"{sum(1 for r in riv if (r['model_minus_fis_1pct_ft'] or -1) > 0)} of {sum(1 for r in riv if r['model_minus_fis_1pct_ft'] is not None)}",
         f"* Helene (model) above NWS flood stage: {stats([r['model_above_flood_stage_ft'] for r in rows])}", "",
         "## Gauges", "",
         f"The {sum(r['datum_navd88_ft'] is not None for r in rows)} gauges with a NAVD88 datum; everything else "
         "(coordinates, IDs, flood stages, crest sources, HWM checks, all gauges) is in `Gauge_Stages.csv`. All values in ft: "
         "datum NAVD88, stages above the gauge datum. **Model - obs.** = model stage minus the observed Helene crest stage: "
         "<span style=\"color:#c00000\">red</span> where the map is higher than the gauge crest, "
         "<span style=\"color:#0047b3\">blue</span> where it is lower. The FIS 1% stage is the 1%-annual-chance "
         "elevation at the gauge, for reference.", "",
         "| Location | Datum source | Datum | Obs. stage | Model stage | Model - obs. | FIS 1% stage |",
         "|---|---|--:|--:|--:|--:|--:|"]
    dupes = {n for n in (r["name"] for r in rows) if sum(1 for q in rows if q["name"] == n and q["datum_navd88_ft"] is not None) > 1}
    basin = None
    for r in rows:
        if r["datum_navd88_ft"] is None:
            continue
        if r["basin_product"] != basin:
            basin = r["basin_product"]
            L.append(f"| **{basin}** | &nbsp; | &nbsp; | &nbsp; | &nbsp; | &nbsp; | &nbsp; |")
        src = "NWS" if r["datum_source"].startswith("NWS") else ("USGS, NGVD29 conv." if "NGVD29" in r["datum_source"] else "USGS")
        ms = fmt(r["model_stage_ft"], 1) + (" †" if (r["model_stage_ft"] or 0) < 0 else "")
        nm = nice_name(r["name"]) + (f" (USGS {r['usgs_site']})" if r["name"] in dupes else "")
        mo = r["model_minus_obs_ft"]
        mo_s = "" if mo is None else (f'<span style="color:#c00000">{mo:+.1f}</span>' if mo > 0.05 else
                                      f'<span style="color:#0047b3">{mo:+.1f}</span>' if mo < -0.05 else f"{mo:+.1f}")
        fs1 = fmt(r["fis_1pct_stage_ft"], 1) + (" \\*" if r["fis_1pct_note"].startswith("reservoir") and r["fis_1pct_stage_ft"] is not None else "")
        cells = [nm, src, fmt(r["datum_navd88_ft"], 2), fmt(r["obs_crest_stage_ft"], 1), ms, mo_s, fs1]
        L.append("| " + " | ".join(c if c else "–" for c in cells) + " |")   # a dash keeps Qt from shifting empty cells
    L += ["", "\\* Reservoir or dam gauge: interpolating the FIS 1% along the stream is not meaningful there.  ",
          "† The gauge datum is above the mapped water surface; the USGS datum there is probably wrong.  ",
          "– Obs. stage: no Helene crest on record (so no Model - obs.); FIS 1% stage: the gauge is not on a FIS-studied stream."]
    L += ["", "## Review of the large misses (map vs crest > 2 ft)", "",
          "Checked against the surveyed high-water marks (HWMs) and the DEM channel around each gauge "
          "(`hwm_within_300ft_*` columns give the used HWMs within 300 ft of every gauge):", ""]
    for r in rows:
        if r["review_note"]:
            L.append(f"* **{r['nws_lid'] or ''} {r['usgs_site']} {r['name']}** (map - crest {fmt(r['model_minus_obs_ft'], 1)} ft): "
                     f"{r['review_note']}")
    L += ["", "## How the numbers were made", "",
          "* **Gauges:** USGS stream sites (all statuses) and NWS forecast points inside the products' box; kept if a mapped WSE "
          f"cell lies within {SNAP_FT:.0f} ft. Grid priority: standard tier, then lower-confidence, then the Pigeon no-FIS prototype.",
          "* **Datum:** NWS (NWPS) NAVD88 gauge datum when published; else the USGS site altitude, converted from NGVD29 with "
          "NOAA VDatum where needed. USGS altitudes from maps can be off by 10 ft or more: check `usgs_alt_accuracy_ft`.",
          "* **Observed crest:** the USGS water-year 2024 annual peak gage height dated 2024-09-25 to 10-02 (USGS peak and "
          "gage-height qualification codes copied as published in `usgs_peak_codes`); where USGS has none, the NWS historic "
          "crest for the same dates (`nws_crest_flag` as published by NWS). `crests_disagree` marks gauges where the two differ "
          "by more than 1 ft.",
          "* **Flood stage** = NWS minor flood stage. Flood-stage elevation = datum + flood stage.",
          "* **FIS 1%:** the effective/preliminary FIRM 1% WSE (cross-section WSEL) interpolated linearly by distance along the "
          "stream between the nearest cross-sections upstream and downstream of the gauge; `fis_1pct_note` gives the spacing.",
          "* **Model - obs** compares the mapped surface with the gauge crest at the gauge. The maps were made from surveyed "
          "high-water marks, not gauge records, so this is largely an independent check (not fully, where a mark was "
          "surveyed at the gauge itself).",
          "* Reservoir and dam gauges are kept in the table but left out of the 1% statistics.", ""]
    open(os.path.join(OUT, "Gauge_Stages.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L))
    print("\n".join(L[:16]))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
