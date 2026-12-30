r"""
Helene_Merge_County_FIRM.py -- merges county FIRM geodatabases (FRIS downloads) into ONE basin-wide
GeoPackage for Helene_WSE_Run_Basin.py, and reports what the merge needs checking.

County GDBs clip their streams, cross-sections and structures at the county line, so a river that
crosses counties arrives in pieces, and a river that FORMS a county line may be digitised in both.
For each county this copies the stream centerlines, the cross-sections (1% WSE) and the structures
(preliminary V_P_* layers when the GDB has them, else effective V_E_*), adds 'county' and 'study'
fields, then:
  * drops DUPLICATE stream segments (>= 80% of a segment within DUP_TOL_FT of another county's) and
    duplicate cross-sections (same location within DUP_TOL_FT and 1% WSE within 0.5 ft), keeping the
    preliminary study where the two differ;
  * closes end-to-end gaps (<= GAP_JOIN_FT) between pieces of the same river, so v5 builds one path
    (a river weaving along a county line arrives as dozens of pieces from each county), and trims
    the short overshoot stubs (< STUB_FT) where the two counties' pieces cross each other;
  * reports every stream name whose network is still broken where it crosses a county line
    (piece ends from different counties, and the gap between them).
Output: <out_gpkg> with layers streams, xs, structures (EPSG:6543) + <out_gpkg>.merge_report.txt

  <QGIS python> Helene_Merge_County_FIRM.py <out_gpkg> <county.gdb> [<county.gdb> ...]
"""
import os, re, sys
from collections import defaultdict
from osgeo import gdal, ogr, osr
gdal.UseExceptions(); ogr.UseExceptions()

DUP_TOL_FT = 25.0
RESTUDY_TOL_FT = 150.0     # a county's preliminary restudy centerline this close to its effective one = same reach
STUB_FT = 200.0           # dead-end stubs shorter than this, at a crossing of the same river, are trimmed
GAP_JOIN_FT = 300.0      # free ends of two pieces of the same river closer than this are connected
LAYERS = {"streams": ("V_P_STREAMCNTRLINE", "V_E_STREAMCNTRLINE", "S_PROFIL_BASLN"),
          "xs": ("V_P_HYDRACROSSSECTION", "V_E_HYDRACROSSSECTION", "S_XS"),
          "structures": ("V_P_STRUC", "V_E_STRUC", "S_STRUCT")}
KEEP = {"streams": ("SEGNAME", "WTR_NM", "STRMLINEID", "SEGNAME_ORIG"),
        "xs": ("WSEL1PCT", "WTR_NM", "STREAM_STN", "BED_ELEV", "XSNAME", "XSECTID"),
        "structures": ("STRUC_ID", "STRUCT_LID", "STRUCT_NM", "COMMENTS", "ROADNM")}


def lines_of(g):
    """Single LineStrings (clones) inside any geometry (empty / None -> [])."""
    if g is None or g.IsEmpty():
        return []
    t = ogr.GT_Flatten(g.GetGeometryType())
    if t == ogr.wkbLineString:
        return [g.Clone()]
    out = []
    for k in range(g.GetGeometryCount()):
        out += lines_of(g.GetGeometryRef(k))
    return out


def county_of(gdb):
    m = re.search(r"NCFlood_(Prelim|Effective)_([A-Za-z]+)_GDB", gdb, re.I)
    return (m.group(2), m.group(1).lower()) if m else (os.path.basename(gdb), "?")


def main(out, gdbs):
    sr = osr.SpatialReference(); sr.ImportFromEPSG(6543)
    if os.path.exists(out):
        os.remove(out)
    dst = ogr.GetDriverByName("GPKG").CreateDataSource(out)
    rep = []
    feats = defaultdict(list)          # role -> [(county, study, geom, attrs)]
    for gdb in gdbs:
        county, study_hint = county_of(gdb)
        src = ogr.Open(gdb)
        names = {src.GetLayer(i).GetName().upper(): src.GetLayer(i).GetName() for i in range(src.GetLayerCount())}
        for role, cands in LAYERS.items():
            nm = next((names[c] for c in cands if c in names and src.GetLayerByName(names[c]).GetFeatureCount() > 0), None)
            if nm is None:
                rep.append(f"{county}: no {role} layer")
                continue
            study = "preliminary" if nm.upper().startswith("V_P") else "effective"
            L = src.GetLayerByName(nm)
            ct = osr.CoordinateTransformation(L.GetSpatialRef(), sr) if L.GetSpatialRef() and not L.GetSpatialRef().IsSame(sr) else None
            flds = [L.GetLayerDefn().GetFieldDefn(i).GetName() for i in range(L.GetLayerDefn().GetFieldCount())]
            n = 0
            for f in L:
                g = f.GetGeometryRef()
                if g is None:
                    continue
                g = g.Clone()
                if ct:
                    g.Transform(ct)
                attrs = {k: f.GetField(k) for k in KEEP[role] if k in flds}
                feats[role].append([county, study, g, attrs])
                n += 1
            rep.append(f"{county}: {n} {role} from {nm} ({study})")

    # ---- a county's preliminary RESTUDY of part of its effective study ------------------------------
    # (e.g. Haywood: the preliminary GDB is a ~3000 ft restudy of Jonathan Creek inside the countywide
    # effective study). On the restudied reach the preliminary cross-sections replace the effective ones
    # (effective XS that cross a preliminary centerline are dropped). The preliminary centerline is dropped
    # when the effective one runs along >= 80% of it within RESTUDY_TOL_FT (one centerline per reach; the
    # preliminary XS still cross it), else kept.
    n_rx, n_rs = 0, 0
    for p in [s for s in feats["streams"] if s[1] == "preliminary"]:
        eff_s = [s for s in feats["streams"] if s[0] == p[0] and s[1] == "effective"]
        if not eff_s:
            continue
        keep_x = []
        for x in feats["xs"]:
            if x[0] == p[0] and x[1] == "effective" and x[2].Intersects(p[2]):
                n_rx += 1
                continue
            keep_x.append(x)
        feats["xs"] = keep_x
        zone = None
        for s in eff_s:
            if s[2].Distance(p[2]) <= RESTUDY_TOL_FT:
                b = s[2].Buffer(RESTUDY_TOL_FT)
                zone = b if zone is None else zone.Union(b)
        if zone is not None and p[2].Intersection(zone).Length() >= 0.8 * p[2].Length():
            p[2] = None; n_rs += 1
    feats["streams"] = [s for s in feats["streams"] if s[2] is not None]
    if n_rx or n_rs:
        rep.append(f"preliminary restudies inside an effective study: {n_rx} effective cross-sections replaced by the "
                   f"preliminary ones; {n_rs} preliminary centerline(s) dropped in favour of the effective one")

    # ---- duplicates across counties ------------------------------------------------------------
    def drop_dups(role, test):
        items = feats[role]
        drop = set()
        for i, a in enumerate(items):
            if i in drop:
                continue
            ea = a[2].GetEnvelope()
            for j in range(i + 1, len(items)):
                b = items[j]
                if j in drop or b[0] == a[0]:
                    continue
                eb = b[2].GetEnvelope()
                if eb[0] > ea[1] + DUP_TOL_FT or eb[1] < ea[0] - DUP_TOL_FT or eb[2] > ea[3] + DUP_TOL_FT or eb[3] < ea[2] - DUP_TOL_FT:
                    continue
                if test(a, b):
                    # keep the preliminary study (newer) when the two differ, else the first
                    drop.add(i if (a[1] == "effective" and b[1] == "preliminary") else j)
        feats[role] = [x for k, x in enumerate(items) if k not in drop]
        return len(drop)

    def seg_dup(a, b):
        short, long_ = (a, b) if a[2].Length() <= b[2].Length() else (b, a)
        inter = short[2].Intersection(long_[2].Buffer(DUP_TOL_FT))
        return inter is not None and short[2].Length() > 0 and inter.Length() / short[2].Length() >= 0.8

    def xs_dup(a, b):
        wa, wb = a[3].get("WSEL1PCT") or 0, b[3].get("WSEL1PCT") or 0
        return a[2].Centroid().Distance(b[2].Centroid()) <= DUP_TOL_FT and abs(wa - wb) <= 0.5
    rep.append(f"duplicates dropped: {drop_dups('streams', seg_dup)} stream segments, {drop_dups('xs', xs_dup)} cross-sections")

    # ---- stream names from the cross-sections ----------------------------------------------------------
    # Counties name centerlines inconsistently (Avery 'ER-5', 'WR-1'; Watauga NULL; 'lds_cane_rvr_upstream')
    # while the cross-sections carry the water name (WTR_NM). v5 builds each river from its NAME, so a
    # river named 'WR-1' in one county and 'Watauga River' in the next would become two rivers. Each
    # segment takes the water name of the cross-sections crossing it near their middle when
    #   >= 3 of them vote and >= 80% agree, or the segment name is blank / a short code and all agree.
    # The original name is kept in SEGNAME_ORIG.
    code_re = re.compile(r"^[A-Za-z]{1,10}[A-Za-z0-9]*-?[0-9A-Za-z]*$")
    xs_items = [(x[2], (x[3].get("WTR_NM") or "").strip()) for x in feats["xs"] if (x[3].get("WTR_NM") or "").strip()]
    xs_env = [g.GetEnvelope() for g, _ in xs_items]
    n_ren = 0
    renames = []
    for s in feats["streams"]:
        g = s[2]
        e = g.GetEnvelope()
        votes = defaultdict(int)
        for (xg, nm), xe in zip(xs_items, xs_env):
            if xe[0] > e[1] or xe[1] < e[0] or xe[2] > e[3] or xe[3] < e[2] or not xg.Intersects(g):
                continue
            ip = xg.Intersection(g)
            if ip is None or ip.IsEmpty():
                continue
            c = ip.Centroid()
            # position of the crossing along the XS (0..1): distance from the XS start along its vertices
            pts = [xg.GetGeometryRef(k).GetPoints() if xg.GetGeometryCount() else xg.GetPoints()
                   for k in range(max(1, xg.GetGeometryCount()))]
            pts = [p for part in pts for p in part]
            tot, best, acc = 0.0, None, 0.0
            for a, b in zip(pts[:-1], pts[1:]):
                L_ = ((b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2) ** 0.5
                tot += L_
            for a, b in zip(pts[:-1], pts[1:]):
                L_ = ((b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2) ** 0.5
                if L_ > 0:
                    t = max(0.0, min(1.0, ((c.GetX() - a[0]) * (b[0] - a[0]) + (c.GetY() - a[1]) * (b[1] - a[1])) / L_ ** 2))
                    px, py = a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])
                    d = ((px - c.GetX()) ** 2 + (py - c.GetY()) ** 2) ** 0.5
                    if best is None or d < best[0]:
                        best = (d, acc + t * L_)
                acc += L_
            if best and tot > 0 and 0.25 <= best[1] / tot <= 0.75:
                votes[nm] += 1
        if not votes:
            continue
        nm, n = max(votes.items(), key=lambda kv: kv[1])
        tot_v = sum(votes.values())
        seg = (s[3].get("SEGNAME") or "").strip()
        is_code = (not seg) or seg.upper() == "NULL" or bool(code_re.match(seg))
        if nm.lower() == seg.lower():
            continue
        if (tot_v >= 3 and n / tot_v >= 0.8) or (is_code and n == tot_v):
            s[3]["SEGNAME_ORIG"] = seg
            s[3]["SEGNAME"] = nm
            n_ren += 1
            renames.append(f"  {s[0]:9s} {seg or '(blank)':30s} -> {nm}  ({n}/{tot_v} XS)")
    rep.append(f"stream names taken from the cross-sections: {n_ren} segments")
    rep += sorted(set(renames))

    # ---- river name key (as v5 groups centerlines into paths) ----------------------------------------
    def nkey(nm):
        s = re.sub(r"[^a-z0-9 ]", " ", str(nm or "").lower())
        return " ".join(t for t in s.split() if t not in ("river", "rvr", "creek", "crk", "lds", "dtl", "redel", "cl"))

    # ---- close end-to-end gaps between pieces of the same river ------------------------------------
    # v5 builds each river by merging its same-named centerlines; ANY gap starts a new path, and a
    # short path with no HWMs is not mapped, so its valley falls to the neighbouring path's end level
    # (the lower Watauga River, clipped at the Avery/Watauga line as it weaves across it, was flooded
    # 150 ft deep that way). A free piece end within GAP_JOIN_FT of another piece's free end (same
    # river name key) gets a straight connector to it. 'Free' = touching no other piece of that river.
    S = feats["streams"]
    ends_by_key = defaultdict(list)       # key -> [(stream index, (x, y))]
    for i, s in enumerate(S):
        for part in lines_of(s[2]):
            n = part.GetPointCount()
            for p in (part.GetPoint_2D(0), part.GetPoint_2D(n - 1)):
                ends_by_key[nkey(s[3].get("SEGNAME"))].append((i, p))
    n_join, join_rep = 0, []
    for k_, es in ends_by_key.items():
        if not k_:
            continue
        geoms_k = {i: S[i][2] for i, _ in es}
        def free(i, p):
            pt = ogr.Geometry(ogr.wkbPoint); pt.AddPoint_2D(*p)
            # touching = EXACT contact: v5 merges lines only where they share a vertex, and county clips
            # often miss each other by ~0.1 ft
            return all(j == i or g.Distance(pt) > 1e-6 for j, g in geoms_k.items())
        fe = [(i, p) for i, p in es if free(i, p)]
        used = set()
        cand = sorted(((((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2) ** 0.5, a, b)
                       for a, (i, p) in enumerate(fe) for b, (j, q) in enumerate(fe) if a < b and i != j),
                      key=lambda t: t[0])
        for d, a, b in cand:
            if d > GAP_JOIN_FT:
                break
            if a in used or b in used:
                continue
            used.update((a, b))
            (i, p), (j, q) = fe[a], fe[b]
            con = ogr.Geometry(ogr.wkbLineString); con.AddPoint_2D(*p); con.AddPoint_2D(*q)
            m = ogr.Geometry(ogr.wkbMultiLineString)
            for part in lines_of(S[i][2]):
                m.AddGeometry(part)
            m.AddGeometry(con)
            S[i][2] = m
            n_join += 1
            join_rep.append(f"  {k_:28s} {S[i][0]}-{S[j][0]}: {d:6.1f} ft gap closed")
    rep.append(f"gaps closed between pieces of the same river (<= {GAP_JOIN_FT:.0f} ft): {n_join}")
    rep += join_rep

    # ---- trim overshoot stubs where pieces of the same river cross ---------------------------------
    # Counties clip at the county line, but the clips overshoot: where a river weaves along the line,
    # the two counties' pieces CROSS each other, leaving short dead-end stubs at every crossing, and
    # v5 cannot chain a river through a 4-way node (the lower Watauga became ~50 short paths and its
    # valley was flooded from the end of the main path, 150 ft too high). Per river name: node all its
    # pieces, then repeatedly remove dead-end edges shorter than STUB_FT whose other end is a junction.
    # Each kept edge returns to the original feature it came from (attributes unchanged).
    def node_key(p):
        return (round(p[0], 2), round(p[1], 2))
    by_k = defaultdict(list)
    for i, s in enumerate(S):
        by_k[nkey(s[3].get("SEGNAME"))].append(i)
    n_stub, stub_rep = 0, []
    for k_, ids in by_k.items():
        if not k_ or len(ids) < 2:
            continue
        coll = ogr.Geometry(ogr.wkbMultiLineString)
        for i in ids:
            for p in lines_of(S[i][2]):
                coll.AddGeometry(p)
        noded = coll.UnaryUnion()          # nodes the lines at every crossing
        edges = lines_of(noded)
        if len(edges) <= len(ids):
            continue
        alive = [True] * len(edges)
        ends = [(node_key(e.GetPoint_2D(0)), node_key(e.GetPoint_2D(e.GetPointCount() - 1))) for e in edges]
        removed = 0
        while True:
            deg = defaultdict(int)
            for a_, (u, v) in zip(alive, ends):
                if a_:
                    deg[u] += 1; deg[v] += 1
            hit = [e for e in range(len(edges)) if alive[e] and edges[e].Length() < STUB_FT
                   and ((deg[ends[e][0]] == 1 and deg[ends[e][1]] >= 3) or (deg[ends[e][1]] == 1 and deg[ends[e][0]] >= 3))]
            if not hit:
                break
            for e in hit:
                alive[e] = False; removed += 1
        if not removed:
            continue
        geoms_k = {i: S[i][2] for i in ids}
        new = {i: ogr.Geometry(ogr.wkbMultiLineString) for i in ids}
        for e, a_ in zip(edges, alive):
            if not a_:
                continue
            mid = e.Centroid() if e.GetPointCount() < 3 else ogr.CreateGeometryFromWkt(
                "POINT ({} {})".format(*e.GetPoint_2D(e.GetPointCount() // 2)))
            owner = min(ids, key=lambda i: geoms_k[i].Distance(mid))
            new[owner].AddGeometry(e)
        for i in ids:
            S[i][2] = new[i] if new[i].GetGeometryCount() else None
        n_stub += removed
        stub_rep.append(f"  {k_:28s} {removed} stub(s) < {STUB_FT:.0f} ft removed")
    feats["streams"] = [s for s in S if s[2] is not None]
    rep.append(f"overshoot stubs trimmed where pieces of the same river cross: {n_stub}")
    rep += stub_rep

    # ---- write ---------------------------------------------------------------------------------------
    for role, items in feats.items():
        gt = ogr.wkbMultiLineString
        L = dst.CreateLayer(role, sr, gt)
        for k in ("county", "study") + KEEP[role]:
            L.CreateField(ogr.FieldDefn(k, ogr.OFTReal if k in ("WSEL1PCT", "STREAM_STN", "BED_ELEV") else ogr.OFTString))
        for county, study, g, attrs in items:
            f = ogr.Feature(L.GetLayerDefn())
            f.SetField("county", county); f.SetField("study", study)
            for k, v in attrs.items():
                if v is not None:
                    f.SetField(k, v)
            f.SetGeometry(ogr.ForceToMultiLineString(g))
            L.CreateFeature(f)
    dst = None

    # ---- joins across county lines (piece ends of the same stream name, from different counties) -----
    def key(nm):
        s = re.sub(r"[^a-z ]", " ", str(nm or "").lower())
        w = [t for t in s.split() if t not in ("river", "rvr", "creek", "crk", "branch", "lds", "dtl", "us", "ds", "cl",
                                               "redel", "lower", "upper", "the", "fork")]
        return " ".join(w[:2])
    ends = defaultdict(list)
    for county, study, g, attrs in feats["streams"]:
        k = key(attrs.get("SEGNAME") or attrs.get("WTR_NM"))
        for i in range(max(1, g.GetGeometryCount())):
            part = g.GetGeometryRef(i) if g.GetGeometryCount() else g
            n = part.GetPointCount()
            if n >= 2:
                ends[k].append((county, part.GetPoint_2D(0)))
                ends[k].append((county, part.GetPoint_2D(n - 1)))
    rep.append("\nstreams that reach another county (nearest piece ends across the county line):")
    for k, es in sorted(ends.items()):
        cs = {c for c, _ in es}
        if len(cs) < 2 or not k:
            continue
        best = None
        for c1, p1 in es:
            for c2, p2 in es:
                if c1 < c2:
                    d = ((p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2) ** 0.5
                    if best is None or d < best[0]:
                        best = (d, c1, c2)
        state = "joined" if best[0] < 1 else ("small gap" if best[0] <= 180 else "GAP")
        rep.append(f"  {k:24s} {best[1]}-{best[2]}: {best[0]:8.1f} ft  {state}")
    open(out + ".merge_report.txt", "w", encoding="utf-8").write("\n".join(rep) + "\n")
    print("\n".join(rep))
    print(f"\nwritten: {out}")


if __name__ == "__main__":
    main(os.path.abspath(sys.argv[1]), sys.argv[2:])
    sys.stdout.flush()
    os._exit(0)
