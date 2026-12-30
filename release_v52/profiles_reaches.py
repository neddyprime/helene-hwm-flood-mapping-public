# Flood profiles, step 2: assigns every mapped reach to a county and to the station numbering published in that county's Flood Insurance Study.
# Writes _Working\flood_profiles\reaches.pkl and Flood_Profiles\Stream_Index.csv
import release_config as C51
import pickle, csv, collections, glob, os, re, sqlite3
import numpy as np
from osgeo import ogr, osr, gdal
gdal.PushErrorHandler("CPLQuietErrorHandler")
V = C51.B; S = C51.PROFILES; OUT = (C51.PROFILES + r"\out"); os.makedirs(OUT, exist_ok=True)
CO = {"021": "Buncombe", "089": "Henderson", "175": "Transylvania", "115": "Madison", "099": "Jackson", "113": "Macon", None: "Haywood"}
T = pickle.load(open(S + r"\xs_types.pkl", "rb")); ROAD = {}
for p in glob.glob((C51.RAW + r"\FIS_FIRM\*\*.gdb")):
    L = ogr.Open(p); L_ = L.GetLayerByName("V_E_STRUC") or L.GetLayerByName("V_P_STRUC")
    for f in L_ or []: ROAD[f.GetField("STRUC_ID")] = (f.GetField("ROADNM") or "").strip()
SMALL = {"Of": "of", "And": "and", "The": "the", "To": "to", "Off": "off", "Us": "US", "Nc": "NC", "Sr": "SR", "Hwy": "Hwy", "I": "I", "Rd": "Rd", "Nw": "NW", "Ne": "NE", "Sw": "SW", "Se": "SE"}
def road(t):
    t = re.sub(r"\s+", " ", t or "").strip()
    if t.upper() in ("", "NP", "N/A", "NONE", "UNKNOWN", "-9999", "NULL"): return ""
    if t.isupper(): t = " ".join(SMALL.get(w.capitalize(), w if any(c.isdigit() for c in w) else w.capitalize()) for w in t.split())
    t = re.sub(r"\bMc([a-z])", lambda q: "Mc" + q.group(1).upper(), t); t = re.sub(r" On ", " on ", t); return t if len(t) <= 27 else t[:27].rsplit(" ", 1)[0]
R, idx = [], []; nstray = 0; MI = 5280.0
sr = osr.SpatialReference(); sr.ImportFromEPSG(4326); sr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); sp = osr.SpatialReference(); sp.ImportFromEPSG(6543); sp.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); TR = osr.CoordinateTransformation(sr, sp)
GA = [dict(g, xy=TR.TransformPoint(float(g["lon"]), float(g["lat"]))[:2]) for g in csv.DictReader(open(V + r"\Gauges\Gauge_Stages.csv", encoding="utf-8-sig")) if g["obs_crest_elev_ft"]]
# Named roads (Census TIGER 2024) in State Plane feet, for crossings
s83 = osr.SpatialReference(); s83.ImportFromEPSG(4269); s83.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); T83 = osr.CoordinateTransformation(s83, sp)
RM = ogr.GetDriverByName("Memory").CreateDataSource("r"); RL = RM.CreateLayer("r", sp, ogr.wkbMultiLineString); RL.CreateField(ogr.FieldDefn("n", ogr.OFTString)); RL.CreateField(ogr.FieldDefn("c", ogr.OFTString))
for p in glob.glob((C51.RAW + r"\Roads\Census_TIGER_2024\*.zip")):
    d = ogr.Open("/vsizip/" + p.replace("\\", "/"))
    for f in d.GetLayer(0):
        if f.GetField("FULLNAME") and f.GetField("MTFCC") in ("S1100", "S1200", "S1400"):
            g = f.GetGeometryRef().Clone(); g.Transform(T83); o = ogr.Feature(RL.GetLayerDefn()); o.SetGeometry(g); o.SetField("n", f.GetField("FULLNAME")); o.SetField("c", f.GetField("MTFCC")); RL.CreateFeature(o)
def crossings(P):
    xy = P["xy"]; g = ogr.Geometry(ogr.wkbLineString); [g.AddPoint_2D(float(a), float(b)) for a, b in xy]; RL.SetSpatialFilter(g); v = xy[1:] - xy[:-1]; Ls = np.sqrt((v ** 2).sum(1)); cs = np.r_[0, np.cumsum(Ls)]; o = []
    for f in RL:
        i = g.Intersection(f.GetGeometryRef())
        if i is None or i.IsEmpty(): continue
        for q in ([i] if i.GetGeometryCount() == 0 else [i.GetGeometryRef(k) for k in range(i.GetGeometryCount())]):
            if q.GetPointCount() < 1: continue
            p = np.array(q.GetPoint_2D(0)); t_ = np.clip(((p - xy[:-1]) * v).sum(1) / np.where(Ls > 0, Ls ** 2, 1), 0, 1); j = int(np.hypot(*(xy[:-1] + v * t_[:, None] - p).T).argmin()); s_ = cs[j] + t_[j] * Ls[j]; o.append((P["L"] - s_ if P["flip"] else s_, f.GetField("n"), f.GetField("c")))
    o.sort(); k = []
    for z in o:
        if not any(q[1] == z[1] and z[0] - q[0] < 500 or z[0] - q[0] < 60 for q in k): k.append(z)
    return k
used_g = set()
# Two studies with different station numbers meet at a cross-section: basin, path -> (first station of the upper study, the same point in the lower study), read from the printed panels
MEET = {("FrenchBroad", "reems#1"): (37204.0, 35900.0)}
for b in "FrenchBroad Nolichucky Pigeon TuckasegeeOconaluftee WataugaElk LittleTennessee".split():
    PP = pickle.load(open(S + rf"\{b}.pkl", "rb"))
    OLD = {P["id"]: P for P in pickle.load(open(C51.SRC + rf"\flood_profiles\reference_reaches\{b}.pkl", "rb"))}   # reference list: the same reaches are kept, in the same order, because the panel traces refer to them by number
    H = collections.defaultdict(list); c = sqlite3.connect(rf"file:{V}\{b}\04_HWMs_and_Flags\HWM_Residuals.gpkg?mode=ro", uri=True)
    for i, e, q, p, s, u, fl in c.execute("select hwm_id,elev,quality,path,station,used,sigma from HWM_Residuals where path is not null and station is not null and coalesce(flag,'') not like 'OTHER_CREEK%' and hwm_id <> '2053'"): H[p].append((float(s), float(e), str(i), q, bool(u) and str(i) not in ("591", "647"), float(fl)))   # 591 and 647 left out in the revision
    def main_name(P):
        k = collections.Counter(x["wtr"] for x in P["xs"] if x["wtr"] and T.get(x["xsid"], (x["typ"],))[0] != "1020"); return k.most_common(1)[0][0] if k else None
    NM = {P["id"]: main_name(P) for P in PP}; kids = collections.defaultdict(list)
    for P in PP:
        if P["receiving"] and P["recv_station"] is not None and NM[P["id"]]: kids[P["receiving"]].append((float(P["recv_station"]), NM[P["id"]]))
    for P in PP:
        was = np.any(OLD[P["id"]]["mapped"])                  # reaches mapped for the first time go to the end of the list, so that the numbers of the others stay
        if P["mapped"] is None or not (was or np.any(np.asarray(P["mapped"], float) > 0)): continue
        st, w, sd, m = (np.asarray(P[k], float) for k in ("pred_st", "pred_w", "pred_sd", "mapped")); m = m > 0
        npool = 0                                            # stations of the level backwater from the receiving stream, counted from the mouth
        while P["receiving"] and npool < len(st) and m[npool] and abs(w[npool] - w[0]) < 1e-6: npool += 1
        pool = np.arange(len(st)) < (npool if npool > 1 else 0)
        us = [h["station"] for h in P["hwms"] if h["used"]]; low = np.isfinite(w) & ~m & (st >= min(us, default=1e12)) & (st <= max(us, default=-1e12)); show = (m & np.isfinite(w)) | low
        X = []
        for x in P["xs"]:
            t = T.get(x["xsid"], (x["typ"],))[0]
            if x["stn"] is None or float(x["stn"]) < -1000 or t == "1020": continue
            X.append((float(x["s"]), float(x["stn"]), CO.get(x["county"], x["county"]), x["wtr"] or "", x["ltr"], t))
        X.sort(); pieces = []
        for x in X:                                          # numbering systems along the path; a cross-section that belongs to another stream does not split them
            for q in reversed(pieces[-3:]):
                a = q[-1]
                if abs((x[1] - a[1]) - (x[0] - a[0])) <= 500 + 0.15 * (x[0] - a[0]): q.append(x); break
            else: pieces.append([x])
        keep = [q for q in pieces if len(q) >= 4] or sorted(pieces, key=len)[-1:]; nstray += sum(len(q) for q in pieces) - sum(len(q) for q in keep)
        keep = [q for q in keep if not any(o is not q and o[0][0] <= q[0][0] and o[-1][0] >= q[-1][0] and len(o) > len(q) for o in keep)]
        CR = crossings(P); surveyed = any(sm["source"] == "SURVEYED" for sm in P["struct_meta"] or [])
        base = dict(basin=b, path=P["id"])
        if not keep or len(keep[0]) < 2:                     # no published numbering: channel distance measured on the map
            nm = NM[P["id"]] or (P["sname"] or P["id"]); cc = X[0][2] if X else ("Avery" if b == "Nolichucky" else "Jackson")
            segs = [(0.0, float(P["L"]), cc, None, nm, np.array([0.0, P["L"]]), np.array([0.0, P["L"]]), False)]
        else:
            segs = []
            for i, q in enumerate(keep):
                lo = 0.0 if i == 0 else (keep[i - 1][-1][0] + q[0][0]) / 2; hi = float(P["L"]) if i == len(keep) - 1 else (q[-1][0] + keep[i + 1][0][0]) / 2
                z, a = [q[0][0]], [q[0][1]]
                for x in q[1:]:
                    if x[0] > z[-1] + 1 and x[1] > a[-1]: z.append(x[0]); a.append(x[1])
                mt = MEET.get((b, P["id"]))
                if mt:
                    up = lambda g_: abs(g_[0][1] - mt[0]) < 60                    # the piece that starts where the studies meet
                    if i + 1 < len(keep) and up(keep[i + 1]): hi = keep[i + 1][0][0]; z.append(hi); a.append(mt[1])
                    if up(q): lo = q[0][0]
                z = np.array([z[0] - 1e5] + z + [z[-1] + 1e5]); a = np.array([a[0] - 1e5] + a + [a[-1] + 1e5])
                runs = []                                    # county runs; runs under 1 mile join their neighbors
                for x in q:
                    if runs and runs[-1][0] == x[2]: runs[-1][2] = x[0]
                    else: runs.append([x[2], x[0], x[0]])
                nrun = len(runs); cnt = collections.Counter(x[2] for x in q); name = collections.Counter(x[3] for x in q).most_common(1)[0][0]
                if nrun > 6 and len(cnt) > 1: segs.append((lo, hi, cnt.most_common(1)[0][0], " and ".join(sorted(cnt)), name, z, a, True)); continue
                while len(runs) > 1 and min(r[2] - r[1] for r in runs) < MI:
                    k = min(range(len(runs)), key=lambda j: runs[j][2] - runs[j][1]); runs.pop(k); k2 = 1
                    while k2 < len(runs):
                        if runs[k2][0] == runs[k2 - 1][0]: runs[k2 - 1][2] = runs[k2][2]; runs.pop(k2)
                        else: k2 += 1
                e = [lo] + [(runs[j][2] + runs[j + 1][1]) / 2 for j in range(len(runs) - 1)] + [hi]
                for j, r in enumerate(runs): segs.append((e[j], e[j + 1], r[0], None, name, z, a, True))
        for lo, hi, county, joint, name, z, a, pub in segs:
            k = (st >= lo) & (st <= hi)
            if not ((show | (np.asarray(OLD[P["id"]]["mapped"]) > 0 if was else False)) & k).any(): continue
            f = lambda s: np.interp(np.asarray(s, float), z, a); fs = np.asarray(P["fis_st"], float); fk = (fs >= lo) & (fs <= hi)
            bed = np.array([(x["s"], x["bed"]) for x in P["xs"] if x["bed"] is not None and np.isfinite(x["bed"]) and x["bed"] > 0 and lo <= x["s"] <= hi], float).reshape(-1, 2); bed = bed[np.argsort(bed[:, 0])] if len(bed) else bed
            sts = []
            for sm in P["struct_meta"] or []:
                if sm["source"] != "SURVEYED" or not lo <= sm["s_dn"] <= hi: continue
                nms = [road(ROAD.get(i, "")) for i in str(sm["id"]).split(";")]; nm = next((n for n in nms if n), ""); sts.append((float(f((sm["s_dn"] + sm["s_up"]) / 2)), sm["struct_type"] or "Structure", nm))
                if not nm or nm.lower() in ("private drive", "private road", "driveway"):
                    near = [z for z in CR if sm["s_dn"] - 150 <= z[0] <= sm["s_up"] + 150]
                    if near: sts[-1] = sts[-1][:2] + (near[0][1],)
            if not surveyed: sts += [(float(f(z[0])), "Road", z[1]) for z in CR if lo <= z[0] <= hi]
            g_ = []
            for g in GA:
                d = np.hypot(P["xy"][:, 0] - g["xy"][0], P["xy"][:, 1] - g["xy"][1])
                xy = P["xy"]; v = xy[1:] - xy[:-1]; L2 = (v ** 2).sum(1); t_ = np.clip(((np.array(g["xy"]) - xy[:-1]) * v).sum(1) / np.where(L2 > 0, L2, 1), 0, 1); q_ = xy[:-1] + v * t_[:, None]; dd = np.hypot(*(q_ - g["xy"]).T); j = int(dd.argmin())
                s_ = np.r_[0, np.cumsum(np.sqrt(L2))][j] + t_[j] * np.sqrt(L2[j]); s_ = P["L"] - s_ if P["flip"] else s_
                if dd[j] < 300 and lo <= s_ <= hi: g_.append((float(f(s_)), float(g["obs_crest_elev_ft"]), g["name"])); used_g.add(g["name"])
            bz = np.isfinite(w)
            r = dict(base, new=not was, county=county, joint=joint, name=name, published=pub, st=f(st[k]), s=st[k], w=w[k], sd=sd[k], m=m[k], low=low[k], pool=pool[k], fst=f(fs[fk]), fw=np.asarray(P["fis_w"], float)[fk], bst=f(bed[:, 0]) if len(bed) else np.array([]), bed=bed[:, 1] if len(bed) else np.array([]),
                     hwm=[(float(f(h[0])),) + h[1:] for h in H[P["id"]] if lo <= h[0] <= hi], structs=sts, conf=[(float(f(s)), n) for s, n in kids[P["id"]] if lo <= s <= hi], gauges=g_,
                     xs=[(float(f(x[0])), str(x[4]) if x[4] else f"{x[1]:.0f}") for x in X if x[5] in ("1000", None) and lo <= x[0] <= hi and abs(f(x[0]) - x[1]) < 60]); R.append(r)
R.sort(key=lambda r: (r["new"], r["county"], r["name"].lower(), r["st"][0])); pickle.dump(R, open(S + r"\reaches.pkl", "wb"))
print("mapped for the first time:", [(r["county"], r["name"], r["path"]) for r in R if r["new"]])
km = lambda r, k: r[k].sum() * 25 * 0.0003048
print("reaches", len(R), "paths", len({(r['basin'], r['path']) for r in R}), "cross-sections of other streams left out of the numbering", nstray, "gauges placed", len(used_g), "of", len(GA), "missing", [g["name"] for g in GA if g["name"] not in used_g])
print("standard km %.0f low km %.0f" % (sum(km(r, "m") for r in R), sum(km(r, "low") for r in R)))
for c_, n in collections.Counter(r["county"] for r in R).items(): print(c_, n)
print("joint", [(r["name"], r["joint"]) for r in R if r["joint"]]); print("not published", [(r["name"], r["basin"]) for r in R if not r["published"]])
print("marks", sum(len(r["hwm"]) for r in R), "used", sum(h[4] for r in R for h in r["hwm"])); print("no bed", sum(len(r["bed"]) < 2 for r in R))
for r in R:
    if "French Broad" in r["name"]: print(r["county"], r["st"][[0, -1]], len(r["xs"]), len(r["structs"]), len(r["bed"]), r["structs"][:4], r["conf"][:4])