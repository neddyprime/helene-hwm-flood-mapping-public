# Roads, bridges, culverts and dams near the high-water marks, v5.2. Roads: Census TIGER/Line 2024 (already on disk).
# Part A: factors at each mark, compared between poorly fitting marks and the others, and the error with and without each factor.
# Part B: does the Helene residual (mark minus FIS 1% level) jump at a crossing? Neighboring marks on the same stream with a surveyed
#         structure between them, compared with neighboring marks at the same spacing with none.
import release_config as C51
import csv, glob, json, math, os, re, sys, time
import numpy as np
from osgeo import gdal, ogr, osr
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon
gdal.UseExceptions(); ogr.UseExceptions(); t0 = time.time()
W = C51.W; B = os.path.dirname(W); H = C51.HOME.replace("\\", "/"); OUT = B + r"\Roads_and_Structures"; os.makedirs(OUT, exist_ok=True); FT = .3048006
V = C51.V5RUNS.replace("\\", "/"); NMG = V + "/NorthernMountains/_dem/dem03_tiles/dem03_gaps.vrt"; WATC = H + "/Raw/DEM/County_3ft/Watauga_QL1_2025_03ft_CountywideRaster.tif"
PH = C51.terrain_2025()
DEMS = {"FrenchBroad": [V + "/Haywood_FrenchBroadTribs/_dem/dem03_tiles/dem03_gaps.vrt", W + r"\dem\Buncombe_2025_pit_patch.tif"] + PH["FB"], "Nolichucky": [NMG, WATC], "Pigeon": [V + "/Pigeon/_dem/dem03_tiles/dem03_gaps.vrt"],
        "TuckasegeeOconaluftee": PH["TUCK"], "WataugaElk": [NMG, WATC], "LittleTennessee": PH["LTR"]}
SHORT = {"FrenchBroad": "French Broad", "TuckasegeeOconaluftee": "Tuckasegee", "WataugaElk": "Watauga", "LittleTennessee": "Little Tennessee"}
hd = ogr.Open(H + "/Raw/HWM/HWM_StatePlane.shp"); hl = hd.GetLayer(); sp = hl.GetSpatialRef(); sp.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
info = {str(g.GetField("HWM_ID")): (g.GetGeometryRef().GetPoint(0)[:2], g.GetField("HWM_Elevat"), g.GetField("Descriptio") or "") for g in hl}
RD = []
for z in sorted(glob.glob(H + "/Raw/Roads/Census_TIGER_2024/*.zip")):
    d = ogr.Open("/vsizip/" + z.replace(os.sep, "/")); l = d.GetLayer(0); r = l.GetSpatialRef(); r.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); T = osr.CoordinateTransformation(r, sp)
    for f in l: g = f.GetGeometryRef().Clone(); g.Transform(T); g.FlattenTo2D(); RD.append((g, f.GetField("FULLNAME") or "", f.GetField("MTFCC")))
EN = np.array([g.GetEnvelope() for g, _, _ in RD]); assert len(RD) > 10000
def parts(g): return [g] if g.GetGeometryCount() == 0 else [g.GetGeometryRef(i) for i in range(g.GetGeometryCount())]
RAS = {}
def dem_line(b, p, q):
    if b not in RAS: RAS[b] = [(d, d.GetGeoTransform(), d.GetRasterBand(1)) for d in map(gdal.Open, DEMS[b])]
    n = max(2, int(math.hypot(q[0] - p[0], q[1] - p[1]) / 3) + 1); X, Y, Z = np.linspace(p[0], q[0], n), np.linspace(p[1], q[1], n), np.full(n, np.nan)
    for d, gt, bd in RAS[b]:
        c = np.floor((X - gt[0]) / gt[1]).astype(int); r = np.floor((Y - gt[3]) / gt[5]).astype(int); c0, c1, r0, r1 = max(c.min(), 0), min(c.max(), d.RasterXSize - 1), max(r.min(), 0), min(r.max(), d.RasterYSize - 1)
        if c0 > c1 or r0 > r1: continue
        A = bd.ReadAsArray(int(c0), int(r0), int(c1 - c0 + 1), int(r1 - r0 + 1)).astype(float); A[(A < -500) | (A > 9000)] = np.nan
        k = (c >= c0) & (c <= c1) & (r >= r0) & (r <= r1) & np.isnan(Z); Z[k] = A[r[k] - r0, c[k] - c0]
    return X, Y, Z
def kind(t): t = (t or "").lower(); return "culvert" if "culvert" in t else "bridge" if "bridge" in t else "dam" if "dam" in t or "weir" in t else "other"


rows, pairs = [], []
for b in DEMS:
    run = rf"{W}\runs\{b}_t5_profiles"; d = ogr.Open(run + r"\HWM_Residuals.gpkg"); M = [f.items() for f in d.GetLayer(0)]; M = [m for m in M if m["used"] and m["loo_z"] is not None]
    sig = json.load(open(run + r"\run_signature.json")); sig["stream"] = C51.current(sig["stream"]); sd = ogr.Open(sig["stream"].split("|")[0]); SL = sd.GetLayerByName(sig["stream"].split("layername=")[1]) if "layername=" in sig["stream"] else sd.GetLayer(0)
    S = {}
    for r in csv.DictReader(open(run + r"\Structures.csv")):
        if r["source"] == "SURVEYED": S.setdefault(r["path"], []).append((kind(r["struct_type"]), *sorted((float(r["s_dn"]), float(r["s_up"])))))
    for m in M:
        i = str(m["hwm_id"]); (x, y), elev, note = info[i]; p = ogr.Geometry(ogr.wkbPoint); p.AddPoint_2D(x, y); w = 2500; s = m["station"]; st = S.get(m["path"], [])
        near = [RD[j] for j in np.nonzero((EN[:, 0] <= x + w) & (EN[:, 1] >= x - w) & (EN[:, 2] <= y + w) & (EN[:, 3] >= y - w))[0]]; ds = [(g.Distance(p), nm, mt) for g, nm, mt in near]; best = min(ds, default=(None, "", ""))
        SL.SetSpatialFilterRect(x - w, y - w, x + w, y + w); lines = []
        for f in SL: g = f.GetGeometryRef().Clone(); g.FlattenTo2D(); lines += [k.Clone() for k in parts(g)]
        o = dict(basin=SHORT.get(b, b), hwm_id=i, quality=m["quality"], path=m["path"], station_ft=round(s), residual_ft=round(m["residual"], 2), error_ft=round(m["loo_err"], 2), error_in_sd=round(m["loo_z"], 2), poor_fit=int(abs(m["loo_z"]) > 3 and abs(m["loo_err"]) >= 3),
                 road_ft=None if best[0] is None else round(best[0]), road_name=best[1], road_class=best[2], main_road_ft=min((round(a) for a, _, c in ds if c in ("S1100", "S1200", "S1630")), default=None), road_between=0, road_crest_above_mark_ft=None, road_crossing_ft=None)
        for k in ("bridge", "culvert", "dam"): o[k + "_ft"] = min((round(0 if a <= s <= c else min(abs(s - a), abs(s - c))) for kk, a, c in st if kk == k), default=None)
        if lines:
            G = min(lines, key=lambda k: k.Distance(p)); A = np.array(G.GetPoints())[:, :2]; v = A[1:] - A[:-1]; n = (v ** 2).sum(1); n[n == 0] = 1e-9; t = np.clip(((np.array([x, y]) - A[:-1]) * v).sum(1) / n, 0, 1); K = A[:-1] + t[:, None] * v; k = K[np.hypot(*(K - [x, y]).T).argmin()]
            ln = ogr.Geometry(ogr.wkbLineString); ln.AddPoint_2D(x, y); ln.AddPoint_2D(float(k[0]), float(k[1])); pts = [u.GetPoint(0)[:2] for g, _, _ in near if g.Intersects(ln) for u in parts(g.Intersection(ln)) if u.GetPointCount()]
            if pts:
                o["road_between"] = 1; X, Y, Z = dem_line(b, (x, y), k); q = np.zeros(X.size, bool)
                for a in pts: q |= np.hypot(X - a[0], Y - a[1]) <= 50
                if np.isfinite(Z[q]).any(): o["road_crest_above_mark_ft"] = round(float(np.nanmax(Z[q]) - elev), 1)
            c = [g.Intersection(u).Distance(p) for g, _, _ in near for u in lines if g.Intersects(u)]; o["road_crossing_ft"] = round(min(c)) if c else None
        o["note_mentions"] = ", ".join(k for k, a in dict(bridge=r"\bbridge", culvert="culvert", road=r"\b(road|roadway|rd|hwy|highway|street|railroad|embankment)\b", blockage=r"clog|block(ed|age)|backwater|debris jam").items() if re.search(a, note, re.I)); rows.append(o)
    P = {}
    for m in M: P.setdefault(m["path"], []).append(m)
    for k, q in P.items():
        q.sort(key=lambda m: m["station"])
        for lo, hi in zip(q[:-1], q[1:]):
            gap = hi["station"] - lo["station"]
            if not 25 <= gap <= 3000 or abs(lo["loo_z"]) > 4 or abs(hi["loo_z"]) > 4: continue
            bt = [a for a in S.get(k, []) if a[1] >= lo["station"] and a[2] <= hi["station"]]
            pairs.append(dict(basin=SHORT.get(b, b), path=k, down=lo["hwm_id"], up=hi["hwm_id"], gap_ft=round(gap), jump_ft=round(hi["residual"] - lo["residual"], 2), structures=len(bt), kinds=", ".join(sorted({a[0] for a in bt})), stream_has_structures=int(k in S)))
for n, X in (("Marks_roads_and_structures.csv", rows), ("Neighboring_mark_pairs.csv", pairs)):
    with open(rf"{OUT}\{n}", "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(X[0])); w.writeheader(); w.writerows(X)
le = lambda k, n: lambda r: r[k] is not None and r[k] <= n
F = [("Road within 100 ft (30 m)", le("road_ft", 100)), ("Main road or ramp within 300 ft (90 m)", le("main_road_ft", 300)), ("Road between the mark and the channel", lambda r: r["road_between"] == 1), ("Road ground higher than the mark, between mark and channel", lambda r: (r["road_crest_above_mark_ft"] or -1) > 0),
     ("Road crosses the stream within 500 ft (150 m)", le("road_crossing_ft", 500)), ("Surveyed bridge within 500 ft (150 m) along the stream", le("bridge_ft", 500)), ("Surveyed culvert within 500 ft (150 m) along the stream", le("culvert_ft", 500)), ("Surveyed dam within 500 ft (150 m) along the stream", le("dam_ft", 500))]
A = [r for r in rows if r["poor_fit"]]; C = [r for r in rows if not r["poor_fit"]]; T = [["factor", "poor-fit marks with it", "poor-fit marks", "%", "other marks with it", "other marks", "% ", "Fisher p", "median |error| with, m", "median |error| without, m", "Mann-Whitney p", "mean error with, m", "mean error without, m"]]
for n, f in F:
    a, c = sum(map(f, A)), sum(map(f, C)); e1, e0 = np.array([r["error_ft"] for r in rows if f(r)]), np.array([r["error_ft"] for r in rows if not f(r)])
    T.append([n, a, len(A), round(100 * a / len(A), 1), c, len(C), round(100 * c / len(C), 1), round(fisher_exact([[a, len(A) - a], [c, len(C) - c]])[1], 3), *(round(float(v) * FT, 2) for v in (np.median(abs(e1)), np.median(abs(e0)))), round(float(mannwhitneyu(abs(e1), abs(e0)).pvalue), 4), *(round(float(v) * FT, 2) for v in (e1.mean(), e0.mean()))])
U = [["pairs of neighboring marks", "pairs", "median spacing, m", "median jump upstream minus downstream, m", "mean jump, m", "share with a rise over 0.3 m, %", "median |jump|, m", "p, jump differs from zero", "p, jump differs from matched pairs without a structure", "p, |jump| differs from matched pairs"]]
none = [p for p in pairs if not p["structures"] and p["stream_has_structures"]]; rng = np.random.default_rng(1)
def line(n, Q, ref=None):
    j, g = np.array([p["jump_ft"] for p in Q]), np.array([p["gap_ft"] for p in Q]); o = [n, len(Q), round(float(np.median(g)) * FT), round(float(np.median(j)) * FT, 2), round(float(j.mean()) * FT, 2), round(100 * float((j > 1).mean()), 1), round(float(np.median(abs(j))) * FT, 2), round(float(wilcoxon(j).pvalue), 4)]
    U.append(o + ([round(float(mannwhitneyu(j, ref).pvalue), 4), round(float(mannwhitneyu(abs(j), abs(ref)).pvalue), 4)] if ref is not None else ["", ""]))
def match(Q):      # for each pair with a structure, up to 3 pairs without one, closest in spacing (none used twice)
    L = sorted(none, key=lambda p: p["gap_ft"]); used, out = set(), []
    for p in rng.permutation(np.array(Q, dtype=object)):
        for i in sorted((i for i in range(len(L)) if i not in used), key=lambda i: abs(L[i]["gap_ft"] - p["gap_ft"]))[:1]: used.add(i); out.append(L[i])
    return out
for n, sel in (("Any surveyed structure between them", lambda p: p["structures"]), ("Bridge only", lambda p: p["kinds"] == "bridge"), ("Culvert, with or without others", lambda p: "culvert" in p["kinds"]), ("Dam, with or without others", lambda p: "dam" in p["kinds"])):
    Q = [p for p in pairs if sel(p)]
    if len(Q) < 8: U.append([n, len(Q)] + ["too few pairs"] + [""] * 7); continue
    R = match(Q); line(n, Q, np.array([p["jump_ft"] for p in R])); line("   matched pairs without a structure", R)
for n, X in (("Statistics_marks.csv", T), ("Statistics_pairs.csv", U)):
    with open(rf"{OUT}\{n}", "w", newline="", encoding="utf-8-sig") as fh: csv.writer(fh).writerows(X)
print("roads", len(RD), "marks", len(rows), "poor fit", len(A), "pairs", len(pairs), "sec %.0f" % (time.time() - t0))
for r in T + U: print(" | ".join(map(str, r)))
sys.stdout.flush(); os._exit(0)
