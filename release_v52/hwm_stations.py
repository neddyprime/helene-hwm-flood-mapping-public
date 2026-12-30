"""
hwm_stations.py -- FIS stream station (STREAM_STN) of every Helene high-water mark (HWM), and the stream-gauge
datum carried along the FIS stationing, so that stage (= WSE - datum) can be stated anywhere on a gauged stream
(2026-11-15).

The HWM shapefile is not changed. Results are separate tables keyed on HWM_ID (unique in
Raw\\HWM\\HWM_StatePlane.shp; HWM_Name and HWM_Elevat are repeated in each row as a check), in Results\\v5.2\\HWM_Tables\\:

  HWM_FIS_Stations.csv          one row per HWM: FIS stream, station, 1% WSE and bed at the mark
  EXPERIMENTAL_HWM_Carried_Datum_Stages.csv  (not for reporting) one row per HWM: carried gauge datum, FIS 1% WSE and stage, modelled WSE and stage,
                                HWM stage, NWS stage thresholds
  EXPERIMENTAL_XS_Carried_Datum_Profile.csv  (not for reporting) the carried datum at every FIS cross-section of a gauged stream
  Gauge_FIS_Stations.csv        the gauges, on the same stationing (which were used, and why not)
  Historical_FIRM_HWM_Stages.csv the historical high-water marks in the FIRM databases, on the same stationing
  README_HWM_Stations.md        the datum concept, how to join, column meanings, checks, source checksums

Stationing.  FIS cross-sections (the FIRM inputs each v5 product used) carry STREAM_STN (ft; LEN_LID 1010), WSEL1PCT
and BED_ELEV. For each stream (WTR_NM) and county the cross-sections are ordered by station into a "station line"
through their channel crossings. A point is projected onto the nearest station line of its stream; station and 1% WSE
are interpolated linearly between the two bracketing cross-sections. County lines of one stream are joined into one
"station system" where their stationing continues; boundary-river duplicates are dropped.

Gauge datum carried along the stream.  A gauge's datum (gauge zero, ft NAVD88) sits D = W1 - datum below the FIS 1%
WSE at the gauge (D is the FIS 1% stage at the gauge). At every cross-section of the same station system the carried
datum is W1(xs) - D, with D taken between the two gauges that bracket the cross-section (weighted by station) or, past
the last gauge, held for at most 10 mi. A mark's datum is interpolated linearly between its two cross-sections; its
stages are WSE - datum. Gauge datums are never interpolated directly from gauge to gauge: they follow the FIS profile.

Run:  <QGIS python> hwm_stations.py
"""
import release_config as C51
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))) if _os.path.basename(_os.path.dirname(_os.path.abspath(__file__))) == "qgis_tools" else _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, C51.REPO)
_sys.path.insert(0, C51.CODE)
import helene_paths as HP          # data, results and QGIS locations (helene_settings.json)
import csv, datetime, glob, hashlib, os, re, statistics, sys

import shapely.geometry as SG
import shapely.ops as SO
import shapely.wkb as SW
from shapely.strtree import STRtree
from osgeo import ogr, osr

ogr.UseExceptions()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gauges as GS                                          # noqa: E402  (product list, grids, coordinates)

H = HP.DATA_ROOT
HWM_SHP = os.path.join(H, "Raw/HWM/HWM_StatePlane.shp")
GAUGE_CSV = os.path.join(GS.OUT, "Gauge_Stages.csv")
FIRM_GDBS = sorted(glob.glob(os.path.join(H, "Raw/FIS_FIRM/*/*.gdb")))
OUT = os.path.join(H, "Results/" + C51.REL + "/HWM_Tables")
CHAIN_BREAK_FT = 3000.0          # split a station line where map distance and station difference disagree by this much
JOIN_GAP_FT = 5000.0             # join county station lines whose ends are this close (and whose stations agree)
HWM_SEARCH_FT = 2500.0           # an HWM is stationed on a line of its own stream within this distance
OTHER_STREAM_FT = 1000.0         # ...or on the nearest other line within this distance (flagged)
GAUGE_SEARCH_FT = 500.0
END_TOL_FT = 1000.0              # beyond the first/last XS: station clamped, values kept only within this distance
MAX_ONE_SIDED_FT = 52800.0       # datum carried past the last gauge for at most 10 mi (no limit between two gauges)
MODEL_SNAP_FT = 50.0             # modelled WSE: nearest mapped cell within this distance of the mark
MAX_DATUM_ACY_FT = 1.0           # USGS gauge altitudes less accurate than this are not carried
CATS = ("action", "flood", "moderate", "major")
LOO = []
ST_ROWS = []
OVERLAP_FT = 1000.0              # own-stream lines this close to the nearest count as overlapping studies
LAST_ALTS = []                   # alternate (other-study) stations found by the last locate()


def norm(s):
    s = (s or "").lower()
    s = re.sub(r"\(.*?\)|\b(river|creek|branch|fork|cr|ck|r|br|fk|the|of|nc)\b|[^a-z0-9 ]", " ", s)
    return " ".join(s.split())


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ----------------------------------------------------------------------------- station lines
class Chain:
    def __init__(self, product, name, county, xs):
        self.product, self.name, self.county = product, name, county
        self.xs = xs                                  # [(stn, wsel, bed, xsname, point)] ordered by stn
        self.line = SG.LineString([x[4] for x in xs])
        self.key = f"{product} | {name} | {county} | stn {xs[0][0]:.0f}"      # unique: one county line can hold two stationings
        self.system = self

    def locate(self, pt):
        """(stn, wsel, bed, lateral_ft, beyond_ft, xs_dn, xs_up) at the projection of pt."""
        m = self.line.project(pt)
        lat = self.line.distance(pt)
        acc = 0.0
        pts = [x[4] for x in self.xs]
        beyond = 0.0
        if m <= 0:
            beyond = SG.LineString([pts[0], pts[1]]).project(pt) * -1.0 if len(pts) > 1 else 0.0
            beyond = max(0.0, -beyond) if beyond < 0 else 0.0
            beyond = max(beyond, pt.distance(pts[0]) - lat)
        if m >= self.line.length:
            beyond = max(0.0, pt.distance(pts[-1]) - lat)
        for i in range(len(pts) - 1):
            seg = pts[i].distance(pts[i + 1])
            if m <= acc + seg or i == len(pts) - 2:
                t = 0.0 if seg == 0 else min(max((m - acc) / seg, 0.0), 1.0)
                a, b = self.xs[i], self.xs[i + 1]
                val = lambda k: (None if a[k] is None or b[k] is None else a[k] + t * (b[k] - a[k]))   # noqa: E731
                return val(0), val(1), val(2), lat, beyond, a[3], b[3], i, t
            acc += seg


def load_xs(label, st_spec, xs_spec):
    """Cross-sections of one product with their channel crossing points."""
    streams = []
    ds, L = GS.open_layer(st_spec)
    ct = GS.FIRM._ct(L)
    for f in L:
        g = f.GetGeometryRef()
        if g is None:
            continue
        g = g.Clone()
        if ct:
            g.Transform(ct)
        streams.append(SW.loads(bytes(g.ExportToWkb())))
    ds = None
    tree = STRtree(streams)
    out = []
    ds, L = GS.open_layer(xs_spec)
    ct = GS.FIRM._ct(L)
    names = [L.GetLayerDefn().GetFieldDefn(k).GetName() for k in range(L.GetLayerDefn().GetFieldCount())]
    cfield = "county" if "county" in names else ("CO_FIPS1" if "CO_FIPS1" in names else None)
    for f in L:
        g = f.GetGeometryRef()
        stn, w, b = GS.fnum(f.GetField("STREAM_STN")), GS.fnum(f.GetField("WSEL1PCT")), GS.fnum(f.GetField("BED_ELEV"))
        if g is None or stn is None or w is None or w <= 0:
            continue
        g = g.Clone()
        if ct:
            g.Transform(ct)
        sg = SW.loads(bytes(g.ExportToWkb()))
        mid = sg.interpolate(0.5, normalized=True)
        cross = None
        for j in tree.query(sg):
            ip = sg.intersection(streams[j])
            if ip.is_empty:
                continue
            ps = [ip] if ip.geom_type == "Point" else [p for p in getattr(ip, "geoms", []) if p.geom_type == "Point"]
            for p in ps:
                if cross is None or p.distance(mid) < cross.distance(mid):
                    cross = p
        out.append((label, (f.GetField("WTR_NM") or "").strip(), str(f.GetField(cfield) if cfield else ""),
                    stn, w, b if (b and b > 0) else None, f.GetField("XSNAME") or "", cross or mid, cross is not None))
    ds = None
    return out


def build_chains(xs_all):
    groups = {}
    for r in xs_all:
        groups.setdefault((r[0], r[1], r[2]), []).append(r)
    chains = []
    for (prod, name, county), rows in groups.items():
        # one cross-section can be stored as several pieces with the same station: keep the piece that crosses the channel
        best = {}
        for r in rows:
            k = round(r[3], 1)
            if k not in best or (r[8] and not best[k][8]):
                best[k] = r
        rows = sorted(best.values(), key=lambda r: r[3])
        cur = []
        for r in rows:
            if cur:
                p = cur[-1]
                if abs(r[3] - p[3]) < 1e-6:                     # same station twice: keep the first
                    continue
                gap, dstn = r[7].distance(p[7]), abs(r[3] - p[3])
                # break where map distance and station difference disagree (two stationings in one county database),
                # or where the 1% profile drops going upstream
                if gap > dstn * 3 + CHAIN_BREAK_FT or dstn > gap * 3 + CHAIN_BREAK_FT or r[4] < p[4] - 5.0:
                    if len(cur) >= 2:
                        chains.append(Chain(prod, name, county, [(c[3], c[4], c[5], c[6], c[7]) for c in cur]))
                    cur = []
            cur.append(r)
        if len(cur) >= 2:
            chains.append(Chain(prod, name, county, [(c[3], c[4], c[5], c[6], c[7]) for c in cur]))
    # boundary-river duplicates: same stream, >= 80 % of stations shared and close -> keep the longer
    drop = set()
    for i, a in enumerate(chains):
        for b in chains[i + 1:]:
            if id(a) in drop or id(b) in drop or a.product != b.product or a.name != b.name or a.county == b.county:
                continue
            sa, sb = {round(x[0]) for x in a.xs}, {round(x[0]) for x in b.xs}
            if len(sa & sb) >= 0.8 * min(len(sa), len(sb)) and a.line.distance(b.line) < 1500:
                drop.add(id(b) if len(b.xs) <= len(a.xs) else id(a))
    chains = [c for c in chains if id(c) not in drop]
    # systems: county lines of one stream whose stationing continues
    def find(c):
        while c.system is not c:
            c = c.system
        return c
    for i, a in enumerate(chains):
        for b in chains[i + 1:]:
            if a.product != b.product or a.name != b.name or a.line.distance(b.line) > JOIN_GAP_FT:
                continue
            # same stationing if, where the two lines come closest, their stations agree
            gap, sa, sb = min((p[4].distance(q[4]), p[0], q[0]) for p in a.xs for q in b.xs)
            if gap <= JOIN_GAP_FT and abs(sa - sb) <= 2 * gap + 3000:
                find(b).system = find(a)
    for c in chains:
        c.system = find(c)
    # size of each station system (cross-sections), used to prefer the continuous stationing where two studies overlap
    n = {}
    for c in chains:
        n[id(c.system)] = n.get(id(c.system), 0) + len(c.xs)
    for c in chains:
        c.system_n = n[id(c.system)]
    return chains


def locate(pt, chains, tree, want_name, search, other):
    """Best chain for a point: own stream (name match) within `search`, else nearest within `other`."""
    LAST_ALTS[:] = []
    cands = []
    for j in tree.query(pt.buffer(search)):
        c = chains[j]
        d = c.line.distance(pt)
        if d <= search:
            cands.append((d, c))
    if not cands:
        return None, None, False
    cands.sort(key=lambda t: t[0])
    wn = norm(want_name).replace(" ", "")                 # "Bee Tree" = "Beetree"
    own = [t for t in cands if wn and norm(t[1].name).replace(" ", "")
           and (wn in norm(t[1].name).replace(" ", "") or norm(t[1].name).replace(" ", "") in wn)]
    if own:
        # two studies can overlap on one reach (e.g. French Broad in Madison: stationing from the mouth and a local
        # stationing). Among the own-stream lines within OVERLAP_FT of the nearest, take the largest station system
        # (the continuous, mouth-referenced one); the others are reported as alternates.
        exact = [t for t in own if norm(t[1].name).replace(" ", "") == wn]       # "East Fork Pigeon" != "Pigeon"
        pool = exact or own
        base = pool[0]
        near = [t for t in pool if t[1].name == base[1].name and t[0] <= base[0] + OVERLAP_FT]
        best = max(near, key=lambda t: (t[1].system_n, -t[0]))[1]
        alts = []
        for d, c in near:
            if c.system is not best.system and all(c.system is not a.system for a in alts):
                alts.append(c)
        LAST_ALTS[:] = [(a, a.locate(pt)) for a in alts]
        return best, best.locate(pt), True
    LAST_ALTS[:] = []
    d, c = cands[0]
    if d <= other:
        return c, c.locate(pt), False
    return None, None, False


# ----------------------------------------------------------------------------- gauges and the carried datum
def load_gauges(chains, tree):
    """Every gauge with a NAVD88 datum, placed on the stationing and screened."""
    gauges = []
    for r in csv.DictReader(open(GAUGE_CSV, encoding="utf-8")):
        dt = GS.fnum(r["datum_navd88_ft"])
        if dt is None:
            continue
        stages = {k: GS.fnum(r[f"{k}_stage_ft"]) for k in CATS}
        x, y = GS.to_sp(float(r["lon"]), float(r["lat"]))
        c, loc, nm = locate(SG.Point(x, y), chains, tree, r["name"], GAUGE_SEARCH_FT, GAUGE_SEARCH_FT)
        acy = GS.fnum(r["usgs_alt_accuracy_ft"])
        g = {"nws_lid": r["nws_lid"], "usgs_site": r["usgs_site"], "name": r["name"], "datum": dt,
             "datum_source": r["datum_source"], "acy": acy, "stages": stages, "chain": c, "ok": False, "note": "",
             "id": r["nws_lid"] or r["usgs_site"], "model_stage": GS.fnum(r["model_stage_ft"])}
        if c is None:
            g["note"] = "no FIS station line within 500 ft"
        else:
            stn, w1, bed, lat, beyond = loc[:5]
            g.update(stn=stn, w1=w1, bed=bed, lat=lat, D=w1 - dt)
            fs = stages["flood"]
            if beyond > END_TOL_FT:
                g["note"] = f"{beyond:.0f} ft beyond the studied reach"
            elif re.search(r"\b(lake|dam|reservoir)\b", r["name"], re.I):
                g["note"] = "reservoir/dam gauge"
            elif not r["datum_source"].startswith("NWS") and acy is not None and acy > MAX_DATUM_ACY_FT:
                g["note"] = f"USGS datum accuracy {acy:g} ft (> {MAX_DATUM_ACY_FT:g} ft)"
            elif g["D"] <= 0.5:
                g["note"] = f"datum {-g['D']:+.1f} ft relative to the FIS 1% WSE (not below it): datum or location suspect"
            elif g["model_stage"] is not None and g["model_stage"] < 0:
                g["note"] = "datum above the mapped Helene water surface: datum suspect"
            elif fs is not None and fs >= g["D"]:
                g["note"] = (f"NWS flood stage ({fs:g} ft) at or above the FIS 1% stage ({g['D']:.1f} ft): "
                             "datum or location suspect")
            else:
                g["ok"] = True
        gauges.append(g)
    # two gauges at one place on one stationing (e.g. old and new USGS site numbers): keep the better datum
    rank = lambda g: (0 if g["datum_source"].startswith("NWS") else 1 if "NGVD29" not in g["datum_source"] else 2,  # noqa: E731
                      g["acy"] if g["acy"] is not None else 9)
    for a in gauges:
        for b in gauges:
            if a is b or not (a["ok"] and b["ok"]) or a["chain"].system is not b["chain"].system:
                continue
            if abs(a["stn"] - b["stn"]) < 500:
                worse = b if rank(b) > rank(a) or (rank(b) == rank(a) and b["id"] > a["id"]) else a
                worse["ok"] = False
                worse["note"] = f"same place as {(a if worse is b else b)['id']}, whose datum is used"
    return gauges


_DATUM = {}


def xs_datum(chain, gauges):
    """Carried datum at every cross-section of a station line: dict, status string, or None (no gauge)."""
    if id(chain) in _DATUM:
        return _DATUM[id(chain)]
    gs = sorted([g for g in gauges if g["ok"] and g["chain"].system is chain.system], key=lambda g: g["stn"])
    out = []
    for stn, w1, bed, name, _ in chain.xs:
        if not gs:
            out.append(None)
            continue
        below = [g for g in gs if g["stn"] <= stn]
        above = [g for g in gs if g["stn"] > stn]
        if below and above:
            a, b = below[-1], above[0]
            t = (stn - a["stn"]) / (b["stn"] - a["stn"]) if b["stn"] != a["stn"] else 0.5
            use, wts, dist = [a, b], [1 - t, t], min(stn - a["stn"], b["stn"] - stn)
        else:
            near = below[-1] if below else above[0]
            use, wts, dist = [near], [1.0], abs(stn - near["stn"])
        if len(use) == 1 and dist > MAX_ONE_SIDED_FT:
            out.append(f"nearest gauge more than {MAX_ONE_SIDED_FT / 5280:.0f} mi away (not carried)")
            continue
        D = sum(w * g["D"] for w, g in zip(wts, use))
        e = {"xs": name.strip() or f"stn {stn:.0f}", "stn": stn, "w1": w1, "D": D, "datum": w1 - D, "dist": dist,
             "gauges": " + ".join(g["id"] for g in use)}
        for k in CATS:   # NWS thresholds on the carried stage scale (weighted the same way; blank if a gauge has none)
            v = [g["stages"][k] for g in use]
            e[k] = None if any(s is None for s in v) else sum(w * s for w, s in zip(wts, v))
        out.append(e)
    _DATUM[id(chain)] = out
    return out


def at_point(c, loc, gauges):
    """Carried datum (and thresholds) at a located point: interpolated between its two cross-sections."""
    stn, w1, bed, lat, beyond, xd, xu, xi, xt = loc
    if beyond > END_TOL_FT:
        return None, "beyond studied reach"
    lv = xs_datum(c, gauges)
    a, b = lv[xi], lv[xi + 1]
    if isinstance(a, dict) and isinstance(b, dict):
        lerp = lambda u, v: None if u is None or v is None else u + xt * (v - u)   # noqa: E731
        e = {k: lerp(a[k], b[k]) for k in ("datum", "D", "dist") + CATS}
        e["gauges"] = a["gauges"] if a["gauges"] == b["gauges"] else f"{a['gauges']} / {b['gauges']}"
        e["xs"] = f"{a['xs']} / {b['xs']}"
        return e, "ok"
    if isinstance(a, dict) or isinstance(b, dict):
        return None, "datum carried to only one of the bracketing cross-sections"
    if isinstance(a, str) or isinstance(b, str):
        return None, a if isinstance(a, str) else b
    return None, "no gauge with a usable datum on this stream"


def model_grids():
    grids = {}
    for label, folder, st, xs in GS.PRODUCTS:
        base = os.path.join(GS.R, folder)
        grids[label] = [GS.Grid(p) for p in (os.path.join(base, "02_WSE/WSE_all_runs.vrt"),
                                             os.path.join(base, "09_LowConfidence/02_WSE/WSE_LowConfidence_all_runs.vrt"))
                        if os.path.isfile(p)]
    return grids


def model_wse(grids, products, x, y):
    for p in products:
        for g in grids.get(p, []):
            v = g.nearest(x, y, MODEL_SNAP_FT)
            if v:
                return v[0]
    return None


def sub(a, b):
    return None if a is None or b is None else a - b


# ----------------------------------------------------------------------------- main
def main():
    os.makedirs(OUT, exist_ok=True)
    xs_all = []
    for label, folder, st, xs in GS.PRODUCTS:
        print("cross-sections:", label)
        xs_all += load_xs(label, st, xs)
    chains = build_chains(xs_all)
    tree = STRtree([c.line for c in chains])
    nsys = len({id(c.system) for c in chains})
    ratios = [abs(c.xs[i + 1][0] - c.xs[i][0]) / c.xs[i][4].distance(c.xs[i + 1][4])
              for c in chains for i in range(len(c.xs) - 1) if c.xs[i][4].distance(c.xs[i + 1][4]) > 50]
    unit_ratio = statistics.median(ratios)
    print(f"{len(xs_all)} XS -> {len(chains)} station lines in {nsys} systems; median station/distance ratio {unit_ratio:.2f}")

    v5 = {}
    for label, folder, st, xs in GS.PRODUCTS:
        p = os.path.join(GS.R, folder, "04_HWMs_and_Flags/HWM_Residuals.gpkg")
        if os.path.isfile(p):
            ds = ogr.Open(p)
            for f in ds.GetLayer(0):
                if f.GetField("used") and f.GetField("path"):
                    v5.setdefault(str(f.GetField("hwm_id")), (label, f.GetField("path"), f.GetField("station")))
            ds = None

    gauges = load_gauges(chains, tree)
    print(f"gauges with a datum: {len(gauges)}; carried: {sum(g['ok'] for g in gauges)}")
    grids = model_grids()

    # ---- HWMs
    ds = ogr.Open(HWM_SHP)
    L = ds.GetLayer(0)
    s = L.GetSpatialRef().Clone(); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ct = None if s.IsSame(GS.SP) else osr.CoordinateTransformation(s, GS.SP)
    st_rows, dt_rows = [], []
    for f in L:
        g = f.GetGeometryRef().Clone()
        if ct:
            g.Transform(ct)
        x, y = g.GetX(), g.GetY()
        hid, hname, helev, hstream = (str(f.GetField("HWM_ID")), f.GetField("HWM_Name"), GS.fnum(f.GetField("HWM_Elevat")),
                                      f.GetField("Stream"))
        c, loc, nm = locate(SG.Point(x, y), chains, tree, hstream, HWM_SEARCH_FT, OTHER_STREAM_FT)
        v = v5.get(hid, ("", "", None))
        alts = list(LAST_ALTS)
        row = {"HWM_ID": hid, "HWM_Name": hname, "HWM_Elevat": helev, "HWM_Stream": hstream,
               "fis_stream": "", "fis_county": "", "fis_product": "", "station_system": "", "stream_stn_ft": None,
               "stream_stn_mi": None, "wsel1pct_ft": None, "bed_elev_ft": None, "lateral_dist_ft": None,
               "beyond_reach_end_ft": None, "xs_downstream": "", "xs_upstream": "", "stream_name_match": "",
               "stn_status": "", "hwm_minus_fis_1pct_ft": None, "model_wse_ft": None, "model_minus_fis_1pct_ft": None,
               "model_minus_hwm_ft": None,
               "alt_station_system": " ; ".join(a.system.key for a, l in alts),
               "alt_stream_stn_ft": " ; ".join(f"{l[0]:.1f}" for a, l in alts),
               "alt_wsel1pct_ft": " ; ".join(f"{l[1]:.3f}" for a, l in alts),
               "v52_product": v[0], "v52_path": v[1], "v52_station_ft": v[2]}
        prods = [p for p in (v[0], c.product if c else "") if p] or [p[0] for p in GS.PRODUCTS]
        mw = model_wse(grids, prods, x, y)
        row["model_wse_ft"], row["model_minus_hwm_ft"] = mw, sub(mw, helev)
        drow = {"HWM_ID": hid, "HWM_Name": hname, "HWM_Elevat": helev, "stream_stn_ft": None, "station_system": "",
                "datum_navd88_ft": None, "fis_1pct_wse_ft": None, "fis_1pct_stage_ft": None, "model_wse_ft": mw,
                "model_stage_ft": None, "hwm_stage_ft": None, "model_minus_hwm_ft": sub(mw, helev),
                "nws_action_stage_ft": None, "nws_flood_stage_ft": None, "nws_moderate_stage_ft": None,
                "nws_major_stage_ft": None, "model_stage_minus_flood_stage_ft": None,
                "gauges_used": "", "distance_to_gauge_ft": None, "status": ""}
        if c is None:
            row["stn_status"] = "no FIS station line within reach (stream not studied or mark far from it)"
            drow["status"] = "no FIS station"
        else:
            stn, w1, bed, lat, beyond, xd, xu, xi, xt = loc
            ok = beyond <= END_TOL_FT
            row.update(fis_stream=c.name, fis_county=c.county, fis_product=c.product, station_system=c.system.key,
                       stream_stn_ft=stn, stream_stn_mi=stn / 5280.0, wsel1pct_ft=w1 if ok else None, bed_elev_ft=bed if ok else None,
                       lateral_dist_ft=lat, beyond_reach_end_ft=beyond or None, xs_downstream=xd, xs_upstream=xu,
                       stream_name_match="yes" if nm else "NO",
                       stn_status="ok" if ok and nm else ("beyond studied reach: station clamped to the end XS" if not ok
                                                          else "nearest other stream (name differs)"))
            if ok:
                row["hwm_minus_fis_1pct_ft"], row["model_minus_fis_1pct_ft"] = sub(helev, w1), sub(mw, w1)
            drow.update(stream_stn_ft=stn, station_system=c.system.key, fis_1pct_wse_ft=w1 if ok else None)
            e, status = at_point(c, loc, gauges)
            drow["status"] = status
            if e:
                dat = e["datum"]
                drow.update(datum_navd88_ft=dat, fis_1pct_stage_ft=w1 - dat, model_stage_ft=sub(mw, dat),
                            hwm_stage_ft=sub(helev, dat), nws_action_stage_ft=e["action"], nws_flood_stage_ft=e["flood"],
                            nws_moderate_stage_ft=e["moderate"], nws_major_stage_ft=e["major"],
                            model_stage_minus_flood_stage_ft=sub(sub(mw, dat), e["flood"]),
                            gauges_used=e["gauges"], distance_to_gauge_ft=e["dist"],
                            status="ok" + (f"; CHECK: mark is {helev - w1:+.0f} ft from the FIS 1% WSE "
                                           "(dam/reservoir or other stream?)" if helev is not None and abs(helev - w1) > 30 else ""))
        st_rows.append(row)
        dt_rows.append(drow)
    ds = None
    key = lambda r: int(r["HWM_ID"]) if r["HWM_ID"].isdigit() else r["HWM_ID"]   # noqa: E731
    st_rows.sort(key=key); dt_rows.sort(key=key)
    ids = [r["HWM_ID"] for r in st_rows]
    assert len(ids) == len(set(ids)), "HWM_ID not unique"

    def write(name, rows):
        with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(list(rows[0].keys()))
            for r in rows:
                w.writerow([GS.fmt(v, 3) if isinstance(v, float) else ("" if v is None else v) for v in r.values()])
    write("HWM_FIS_Stations.csv", st_rows)
    write("EXPERIMENTAL_HWM_Carried_Datum_Stages.csv", dt_rows)

    # ---- gauges
    grows = []
    for g in gauges:
        grows.append({"gauge": g["id"], "nws_lid": g["nws_lid"], "usgs_site": g["usgs_site"], "name": g["name"],
                      "datum_navd88_ft": g["datum"], "datum_source": g["datum_source"], "usgs_alt_accuracy_ft": g["acy"],
                      "station_system": g["chain"].system.key if g["chain"] else "", "stream_stn_ft": g.get("stn"),
                      "fis_1pct_wse_ft": g.get("w1"), "fis_1pct_stage_ft": g.get("D"),
                      "nws_flood_stage_ft": g["stages"]["flood"], "lateral_dist_ft": g.get("lat"),
                      "carried": "yes" if g["ok"] else "no", "note": g["note"]})
    write("Gauge_FIS_Stations.csv", grows)

    # ---- the carried datum at every cross-section
    xrows = []
    for c in sorted(chains, key=lambda c: (c.product, c.name, c.county, c.xs[0][0])):
        for e, xx in zip(xs_datum(c, gauges), c.xs):
            if e is None:
                continue
            r = {"product": c.product, "station_system": c.system.key, "fis_stream": c.name, "fis_county": c.county,
                 "xs_name": xx[3].strip(), "stream_stn_ft": xx[0], "fis_1pct_wse_ft": xx[1], "bed_elev_ft": xx[2],
                 "datum_navd88_ft": None, "fis_1pct_stage_ft": None, "nws_flood_stage_ft": None,
                 "gauges_used": "", "distance_to_gauge_ft": None, "status": ""}
            if isinstance(e, str):
                r["status"] = e
            else:
                r.update(datum_navd88_ft=e["datum"], fis_1pct_stage_ft=e["D"], nws_flood_stage_ft=e["flood"],
                         gauges_used=e["gauges"], distance_to_gauge_ft=e["dist"], status="ok")
            xrows.append(r)
    write("EXPERIMENTAL_XS_Carried_Datum_Profile.csv", xrows)

    # ---- leave-one-out: each interior gauge's datum predicted from its two neighbours
    global LOO
    LOO = []
    by = {}
    for g in gauges:
        if g["ok"]:
            by.setdefault(id(g["chain"].system), []).append(g)
    for gs in by.values():
        gs.sort(key=lambda g: g["stn"])
        for i in range(1, len(gs) - 1):
            a, m, b = gs[i - 1], gs[i], gs[i + 1]
            t = (m["stn"] - a["stn"]) / (b["stn"] - a["stn"])
            Dp = a["D"] + t * (b["D"] - a["D"])
            LOO.append((m["id"], a["id"], b["id"], (m["stn"] - a["stn"]) / 5280, (b["stn"] - m["stn"]) / 5280, m["D"] - Dp))

    # ---- historical high-water marks in the FIRM databases
    hist, seen = [], set()
    for gdb in FIRM_GDBS:
        dsg = ogr.Open(gdb)
        for ln in ("V_E_HWM", "V_P_HWM"):
            Lh = dsg.GetLayerByName(ln)
            if Lh is None:
                continue
            cth = GS.FIRM._ct(Lh)
            for f in Lh:
                fid = f.GetField("HWM_ID")
                g = f.GetGeometryRef()
                if g is None or fid in seen:
                    continue
                seen.add(fid)
                g = g.Clone()
                if cth:
                    g.Transform(cth)
                x, y = g.GetX(), g.GetY()
                name = f"{f.GetField('HWMNM') or ''} {f.GetField('LOCATION') or ''}"
                c, loc, nm = locate(SG.Point(x, y), chains, tree, f.GetField("HWMNM") or "", GAUGE_SEARCH_FT * 2, GAUGE_SEARCH_FT * 2)
                elev = GS.fnum(f.GetField("ELEV"))
                fr = GS.fnum(f.GetField("APX_FREQ"))
                r = {"firm_hwm_id": fid, "database": os.path.basename(gdb).replace("NCFlood_", "").replace("_GDB.gdb", ""),
                     "name": (f.GetField("HWMNM") or "").strip(), "location": (f.GetField("LOCATION") or "").strip(),
                     "event_date": str(f.GetField("EVENTDT") or "")[:10], "storm": f.GetField("STORMNM") or "",
                     "approx_recurrence_yr": fr if fr and fr > 0 else None, "elev_ft": elev,
                     "firm_stream_stn_ft": GS.fnum(f.GetField("STREAM_STN")) if (GS.fnum(f.GetField("STREAM_STN")) or -1) >= 0 else None,
                     "stream_stn_ft": None, "station_system": "", "fis_1pct_wse_ft": None, "elev_minus_fis_1pct_ft": None,
                     "datum_navd88_ft": None, "stage_ft": None, "helene_model_wse_ft": None, "helene_model_stage_ft": None,
                     "helene_minus_historical_ft": None, "gauges_used": "", "status": ""}
                if c is None:
                    r["status"] = "no FIS station line within 1000 ft"
                else:
                    stn, w1 = loc[0], loc[1]
                    mw = model_wse(grids, [c.product], x, y)
                    r.update(stream_stn_ft=stn, station_system=c.system.key, fis_1pct_wse_ft=w1,
                             elev_minus_fis_1pct_ft=sub(elev, w1), helene_model_wse_ft=mw,
                             helene_minus_historical_ft=sub(mw, elev))
                    e, status = at_point(c, loc, gauges)
                    r["status"] = status
                    if e:
                        r.update(datum_navd88_ft=e["datum"], stage_ft=sub(elev, e["datum"]),
                                 helene_model_stage_ft=sub(mw, e["datum"]), gauges_used=e["gauges"])
                hist.append(r)
        dsg = None
    if hist:
        hist.sort(key=lambda r: (r["station_system"], r["stream_stn_ft"] or 0, r["event_date"]))
        write("Historical_FIRM_HWM_Stages.csv", hist)

    for old in ("HWM_Flood_Stage_Elevations.csv", "XS_Flood_Stage_Profile.csv", "HWM_Gauge_Datum_Stages.csv", "XS_Gauge_Datum_Profile.csv"):   # earlier outputs of this script
        p = os.path.join(OUT, old)
        if os.path.isfile(p):
            try:
                os.remove(p)
            except PermissionError:
                print(f"  could not remove {old} (open in another program); delete it by hand -- it is superseded")

    n_st = sum(1 for r in st_rows if r["stream_stn_ft"] is not None)
    n_ok = sum(1 for r in st_rows if r["stn_status"] == "ok")
    n_dt = sum(1 for r in dt_rows if r["datum_navd88_ft"] is not None)
    n_xs = sum(1 for r in xrows if r["datum_navd88_ft"] is not None)
    print(f"HWMs: {len(st_rows)}; with a FIS station: {n_st} ({n_ok} own stream, in reach); with a carried datum: {n_dt}; "
          f"cross-sections with a datum: {n_xs}; historical FIRM HWMs: {len(hist)}")
    global ST_ROWS
    ST_ROWS = st_rows
    write_readme(len(st_rows), n_st, n_ok, n_dt, n_xs, dt_rows, hist, unit_ratio, len(chains), nsys, gauges)


def write_readme(n, n_st, n_ok, n_dt, n_xs, dt_rows, hist, unit_ratio, nchains, nsys, gauges):
    def stat(vals):
        v = [x for x in vals if x is not None]
        return f"median {statistics.median(v):+.1f} ft, n = {len(v)}" if v else "none"
    hh = [r for r in hist if r["elev_minus_fis_1pct_ft"] is not None and r["approx_recurrence_yr"]]
    L = [f"# HWM stations and FIS comparison ({datetime.date.today()})", "",
         "Derived attributes for the Helene high-water marks (HWMs), kept **outside** the HWM database so the surveyed "
         "data stay unchanged. Made by `release_v52/hwm_stations.py`; all layers are also assembled, with the gauges, "
         "historical marks and cross-sections, in `Helene_HWM.gpkg` (`release_v52/hwm_database.py`).", "",
         "## What is reportable", "",
         "* Elevations, all ft NAVD88: surveyed HWM elevation, FIS 1% WSE at the mark's FIS station, the Helene map WSE "
         "(`HWM_FIS_Stations.csv`: `wsel1pct_ft`, `model_wse_ft`, `hwm_minus_fis_1pct_ft`, `model_minus_fis_1pct_ft`, "
         "`model_minus_hwm_ft`).",
         "* FIS stream stations and river miles (`stream_stn_ft`, `stream_stn_mi`, with `station_system`).",
         "* Comparisons with historical FIRM high-water marks, elevation against elevation.",
         "* Stage **at gauges only**, from each gauge's own published datum (`Results/v5.2/Gauges`). For a "
         "historical site, use that site's own historical gauge datum converted to NAVD88 (e.g. with NOAA VDatum).", "",
         "## Experimental, not for reporting: gauge datum carried along the stream", "",
         "Files `EXPERIMENTAL_HWM_Carried_Datum_Stages.csv` and `EXPERIMENTAL_XS_Carried_Datum_Profile.csv`; in the "
         "GeoPackage, columns prefixed `exp_`. Kept as a record of an approach that did not hold up.", "",
         "### What was tried", "",
         "* **Elevation** is height above a fixed national reference, here **NAVD88** (ft). The HWM elevations, the FIS 1% "
         "water surface (WSE) and the Helene map (modelled WSE) are all elevations.",
         "* A stream gauge reports **stage**: water height above the gauge's own zero. The elevation of that zero is the "
         "**gauge datum** (ft NAVD88), set near the low-water channel bed when the gauge was installed. So "
         "**stage = WSE - datum** and **WSE = datum + stage**. NWS flood categories (action, flood, moderate, major) are "
         "stages on this scale, so they only have meaning together with the datum.",
         "* Gauge datums come from NWS (published in NAVD88) or USGS (site altitude, converted from NGVD29 to NAVD88 with "
         "NOAA VDatum where needed). See `Results/v5.2/Gauges/Gauge_Stages.md` and `Gauge_FIS_Stations.csv`.",
         "* **Carrying the datum along the stream.** A datum is a single number at one place; away from the gauge the "
         "channel is higher or lower. To state a stage elsewhere on the same stream, the datum is moved along the FIS 1% "
         "profile: at the gauge the datum sits D = (FIS 1% WSE - datum) below the 1% WSE (D is the FIS 1% stage there), "
         "and at every FIS cross-section the carried datum is the cross-section's 1% WSE minus D "
         "(`XS_Gauge_Datum_Profile.csv`). A mark's datum is interpolated linearly between its two cross-sections. The "
         "carried datum therefore follows the FIS profile cross-section by cross-section, including steps at structures; "
         "it is never interpolated directly from gauge to gauge. Between two gauges on one stationing D is taken from both, "
         "weighted by station; past the last gauge D is held for at most 10 miles.",
         "* The idea was that with the carried datum, every mark would have a stage on the gauge's scale: `hwm_stage_ft` (surveyed Helene mark), "
         "`model_stage_ft` (Helene map), `fis_1pct_stage_ft` (FIS 1%), comparable with the NWS thresholds and with the "
         "gauge's own records. Near a gauge these are close to what the gauge would read; far from it, or past a major "
         "tributary, they are approximate (`distance_to_gauge_ft`).",
         "* Gauges not carried (see `Gauge_FIS_Stations.csv`, `note`): no FIS cross-sections within 500 ft, reservoir or "
         f"dam gauges, USGS altitudes less accurate than {MAX_DATUM_ACY_FT:g} ft, datums at or above the FIS 1% WSE or "
         "above the Helene map, NWS flood stages at or above the FIS 1% stage, and the poorer datum where two gauges share "
         "one site.", "",
         "### Why it did not work", "",
         "* A gauge datum is tied to the **low-water channel** at one site (gauge zero is set just below low water). The "
         "channel bottom and the low-water surface fall in steps (dams, riffles, bedrock ledges, scour holes) that the FIS "
         "1% profile smooths over, because those features are drowned out at flood flows. Moving the datum parallel to the "
         "1% profile therefore drifts away from the channel it is supposed to represent.",
         "* **Example, HWM 231 (FB-72-R, Marshall, river mile 125.18):** the datum was carried from the Marshall gauge "
         "(03453500, datum 1,646.46 ft NAVD88, ~1.5 mi upstream) across the dam at Marshall. Lidar shows the low-water "
         "surface falling ~15 ft through that reach while the 1% profile falls ~9 ft; the carried datum (1,628.65 ft) ended "
         "2.4 ft **above** the lidar low-water surface (1,626.26 ft), which is impossible for a gauge zero. The 1960 TVA "
         "datum for Marshall (1,624.47 ft, NGVD29; 1,624.10 ft NAVD88 by VDatum) lies ~2.2 ft below low water, as a gauge "
         "zero should. Stage of the mark: 22.94 ft on the carried datum vs 27.50 ft on the TVA datum (both NAVD88).",
         "* **Across all marks** (`Helene_HWM.gpkg`, check run 2026-11-16): the carried datum sits more than 0.5 ft above "
         "the lidar low-water surface near the mark's station for 271 of 1,102 marks (about a quarter), mostly on the "
         "Swannanoa, Cane Creek, French Broad, Watauga and Hominy Creek. The check only catches datums that are too high; "
         "datums that are too low are not detectable this way, so the remaining values are not validated either.",
         "* **Between gauges:** each interior gauge's datum predicted from its neighbours missed by up to about 4 ft "
         "(table below).",
         "* **Conclusion:** a datum is a property of one site. Stage away from a gauge needs the channel geometry at that "
         "site (a surveyed or historical gauge datum, or a channel survey), not a profile-parallel transfer. A continuous "
         "datum (and stage) surface was therefore not built.", "",
         "## Linkage", "",
         "* Key: **`HWM_ID`** (integer, unique for all 2,193 marks in `Raw/HWM/HWM_StatePlane.shp`). Each HWM table has one "
         "row per HWM_ID, including marks with no station (blank values plus a status).",
         "* Check columns: `HWM_Name` (also unique) and `HWM_Elevat` are copied from the shapefile; if either differs after "
         "a join, the HWM file has changed and these tables must be regenerated.",
         f"* Source checksums (SHA-256): `HWM_StatePlane.shp` {sha256(HWM_SHP)}, `HWM_StatePlane.dbf` "
         f"{sha256(HWM_SHP[:-4] + '.dbf')}.",
         "* QGIS: Layer Properties > Joins > join layer (the CSV), join field `HWM_ID`, target field `HWM_ID`. The join is "
         "virtual; the shapefile is not edited.",
         "* Python/pandas: `hwm.merge(pd.read_csv('HWM_FIS_Stations.csv'), on='HWM_ID', validate='one_to_one')`.", "",
         "## Files", "",
         "| File | Rows | Content |", "|---|---|---|",
         f"| `Helene_HWM.gpkg` | - | everything below plus gauges, historical marks, cross-sections, station lines, saved "
         "queries, dictionary, provenance |",
         f"| `HWM_FIS_Stations.csv` | {n} | FIS stream, county, station and river mile, 1% WSE and bed at the mark, HWM and "
         "map minus FIS 1%, bracketing cross-sections, overlapping-study alternates, v5.2 path and station |",
         f"| `EXPERIMENTAL_HWM_Carried_Datum_Stages.csv` | {n} | **not for reporting**: carried datum and stages |",
         f"| `EXPERIMENTAL_XS_Carried_Datum_Profile.csv` | {n_xs} with a datum | **not for reporting**: carried datum at "
         "cross-sections |",
         f"| `Gauge_FIS_Stations.csv` | {len(gauges)} | gauges with a NAVD88 datum, on the stationing; carried or why not |",
         f"| `Historical_FIRM_HWM_Stages.csv` | {len(hist)} | historical high-water marks from the FIRM databases (mostly "
         "at USGS gauges, 1916-2004) with their approximate recurrence, on the same stationing and datum |", "",
         "## Results", "",
         f"* HWMs with a FIS station: **{n_st}** of {n} ({n_ok} on their own stream and inside the studied reach).",
         f"* Helene HWM elevation minus FIS 1% WSE at the mark: {stat([r['hwm_minus_fis_1pct_ft'] for r in ST_ROWS if r['stn_status'] == 'ok'])} "
         "(marks on their own stream inside the studied reach).",
         f"* Helene map minus HWM at the marks: {stat([r['model_minus_hwm_ft'] for r in ST_ROWS])} (goodness of fit; "
         "the marks built the map).",
         f"* (Experimental) HWMs with a carried datum: {n_dt}; gauges carried: {sum(g['ok'] for g in gauges)} of {len(gauges)}.",
         f"* {nchains} station lines in {nsys} station systems. Station units: feet (FIRM LEN_LID 1010; median station "
         f"difference / map distance between cross-sections = {unit_ratio:.2f}).", "",
         "## Checks", "",
         "**(Experimental) Leave-one-out at the gauges.** Each interior gauge's datum predicted from its two neighbours on the same "
         "stationing (carried along the FIS profile as above), minus its actual datum:", "",
         "| Gauge | Between | Distances (mi) | Predicted - actual datum (ft) |", "|---|---|---|--:|"] + [
         f"| {m} | {a} and {b} | {da:.1f} / {db:.1f} | {e:+.2f} |" for m, a, b, da, db, e in LOO] + ["",
         "**Historical high-water marks (FIRM databases).** Their elevation minus the FIS 1% WSE at the same place, by "
         "approximate recurrence interval:", "",
         "| Recurrence (yr) | Marks | Median elevation - FIS 1% (ft) |", "|--:|--:|--:|"] + [
         f"| {int(k)} | {len(v)} | {statistics.median(v):+.1f} |" for k, v in sorted(
             {fr: [r['elev_minus_fis_1pct_ft'] for r in hh if r['approx_recurrence_yr'] == fr]
              for fr in {r['approx_recurrence_yr'] for r in hh}}.items())] + ["",
         "100-year marks should sit near the FIS 1% WSE, rarer floods above it and more frequent ones below; the full list "
         "(with the Helene map at the same place) is in `Historical_FIRM_HWM_Stages.csv` (its `datum_navd88_ft` and "
         "`stage_ft` columns are experimental).", "",
         "## Column notes", "",
         "* `stream_stn_ft` (and `stream_stn_mi`): FIS STREAM_STN interpolated between the two bracketing cross-sections. "
         "Stations can restart at county lines or between studies, so compare stations only within one `station_system`.",
         "* Overlapping studies: where one stream has two cross-section sets on the same reach (e.g. the French Broad in "
         "Madison County: stationing from the mouth, ~125 mi at Marshall, and a local stationing from about the state "
         "line, ~22.6 mi at Marshall), the mark is stationed on the larger, continuous system; the other is given in "
         "`alt_station_system`, `alt_stream_stn_ft` and `alt_wsel1pct_ft`. A mark is matched first to a FIS stream of "
         "exactly its own name (East Fork Pigeon River is not the Pigeon River).",
         "* `stn_status`: `ok`; `nearest other stream (name differs)` (no FIS stream of the HWM's name within 2,500 ft, so "
         "the nearest within 1,000 ft); `beyond studied reach` (station clamped, values blank); or no station.",
         "* `v52_path`, `v52_station_ft`: the v5.2 kriging path and its own along-path station (different origin from FIS).",
         f"* `model_wse_ft`: the Helene map (v5.2 product WSE, standard tier then lower confidence) at the nearest mapped cell "
         f"within {MODEL_SNAP_FT:g} ft of the mark.",
         "* (Experimental) `nws_*_stage_ft`: NWS thresholds of the gauge(s) used, on the carried stage scale; "
         "`model_stage_minus_flood_stage_ft` = modelled stage - NWS flood stage.", ""]
    open(os.path.join(OUT, "README_HWM_Stations.md"), "w", encoding="utf-8", newline="\n").write("\n".join(L))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
