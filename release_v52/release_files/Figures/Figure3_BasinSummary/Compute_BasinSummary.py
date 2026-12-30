"""Basin summary measures for Figure 2 -> data/*.csv   (python-qgis-ltr.bat Compute_BasinSummary.py)

elevation    ft NAVD88, every 200-ft cell of each basin inside North Carolina (Figure 1's dem200.tif and basins.gpkg)
slope        ft/mi, FIS 1% water-surface slope of 1-mile reaches of the studied streams: straight-line fit of
             WSEL1PCT on distance along the stream, at least 3 cross-sections spanning at least half a mile;
             reservoir pools (< 0.5 ft/mi) are left out
drainage     sq mi, sampled every 100 ft along the studied streams from each product's DrainageArea_100ft_sqmi.tif;
             largest value within 250 ft, the rule used in the project's drainage-area test
density      marks used in the v5 surface per mapped (main tier, kriging SD <= 2 ft) stream mile, per flow path
residual     HWM elevation minus FIS 1% elevation, marks stationed on their own stream (as in Figure 1)
"""
import os as _os; _ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."] * 4)).replace("\\", "/"); REL51 = _os.environ.get("HELENE_RELEASE_REL", "v5.2"); T25 = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Inputs/v5.1_Sources/terrain_2025"; PIT = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Results/" + REL51 + "/_Working/dem"
import collections, csv, glob, os, sys
import numpy as np
from osgeo import gdal, ogr
gdal.UseExceptions(); ogr.UseExceptions()
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); from basin_style import ORDER, key
R = os.environ.get("HELENE_DATA_ROOT", _ROOT).rstrip("/") + "/"; F1 = os.path.dirname(HERE) + "/Figure2_StudyArea/data/"
OUT = HERE + "/data/"; os.makedirs(OUT, exist_ok=True)
FB = REL51 + "/FrenchBroad"
P = {"French Broad": FB, "French Broad (Haywood tributaries)": FB, "Nolichucky": REL51 + "/Nolichucky",
     "Watauga/Elk": REL51 + "/WataugaElk", "Pigeon": REL51 + "/Pigeon",
     "Tuckasegee/Oconaluftee": REL51 + "/TuckasegeeOconaluftee", "Little Tennessee (Franklin)": REL51 + "/LittleTennessee"}


def save(n, head, rows):
    with open(OUT + n + ".csv", "w", newline="", encoding="utf-8") as f: w = csv.writer(f); w.writerow(head); w.writerows(rows)


def ends(g): return [q for i in range(g.GetGeometryCount()) for q in ends(g.GetGeometryRef(i))] if g.GetGeometryCount() else [g.GetPoint_2D(g.GetPointCount() // 2)]


def show(n, d): print(n); [print("  %-17s n=%-6d min %.2f p5 %.2f q1 %.2f med %.2f q3 %.2f p95 %.2f max %.2f" % (b, len(d[b]), *np.percentile(d[b], [0, 5, 25, 50, 75, 95, 100]))) for b in ORDER if len(d[b])]


# basins on the 200-ft grid
z = gdal.Open(F1 + "dem200.tif"); gt = z.GetGeoTransform(); Z = z.ReadAsArray(); _b = ogr.Open(F1 + "basins.gpkg"); lay = _b.GetLayer(0)
m = gdal.GetDriverByName("MEM").Create("", z.RasterXSize, z.RasterYSize, 1, gdal.GDT_Byte); m.SetGeoTransform(gt); m.SetProjection(z.GetProjection())
for i, b in enumerate(ORDER):
    name = next(f["basin"] for f in lay if key(f["basin"]) == b); lay.ResetReading(); lay.SetAttributeFilter(f"basin = '{name}'"); gdal.RasterizeLayer(m, [1], lay, burn_values=[i + 1]); lay.SetAttributeFilter(None)
ID = m.ReadAsArray()
def basin_at(xy): return ID[((xy[:, 1] - gt[3]) / gt[5]).astype(int), ((xy[:, 0] - gt[0]) / gt[1]).astype(int)]
el = {b: Z[(ID == i + 1) & (Z > 0)] for i, b in enumerate(ORDER)}; show("elevation", el)
save("elevation_percentiles", ["basin", "n_cells"] + [f"p{q}" for q in range(101)], [[b, len(el[b])] + [round(float(v), 1) for v in np.percentile(el[b], range(101))] for b in ORDER])

# studied streams: one line per station system part
d = ogr.Open(R + "Inputs/HWM/Helene_HWM.gpkg"); L = []
for f in d.GetLayerByName("station_lines"):
    a = np.array(f.GetGeometryRef().GetPoints())[:, :2]; s = np.r_[0, np.hypot(*np.diff(a, axis=0).T).cumsum()]
    q = np.arange(min(50, s[-1] / 2), s[-1], 100); p = np.c_[np.interp(q, s, a[:, 0]), np.interp(q, s, a[:, 1])]
    L.append(dict(prod=f["product"], sys=f["station_system"], stream=f["fis_stream"], county=f["county"], a=a, s=s, p=p, b=basin_at(p)))
rows, da, neg = [], collections.defaultdict(list), collections.Counter()
for n, p in P.items():
    g = gdal.Open(R + "Results/" + p + "/10_Input_Data/DrainageArea_100ft_sqmi.tif"); t = g.GetGeoTransform(); A = g.ReadAsArray(); A[(A == -9999) | ~np.isfinite(A)] = 0
    for l in (l for l in L if l["prod"] == n):
        for (x, y), i in zip(l["p"], l["b"]):
            if not i: continue
            c, r = int((x - t[0]) / 100), int((t[3] - y) / 100); w = A[max(r - 2, 0):r + 3, max(c - 2, 0):c + 3].ravel()
            if not w.size: continue
            v = w[np.abs(w).argmax()]; b = ORDER[i - 1]; da[b].append(abs(v)); neg[b] += v < 0; rows.append([b, l["stream"], round(x), round(y), round(float(abs(v)), 3), int(v < 0)])
show("drainage", da); print("  share where the raster flags off-grid contributing area:", {b: round(neg[b] / len(da[b]), 3) for b in ORDER}); save("drainage_area_points", ["basin", "stream", "x", "y", "drainage_sqmi", "lower_bound"], rows)
print("studied stream miles", {b: round(len(da[b]) * 100 / 5280, 1) for b in ORDER})

# reach slopes: every cross-section of the same stream name is placed where it crosses the station line
X = collections.defaultdict(list)
for f in d.GetLayerByName("xs"):
    if (f["WSEL1PCT"] or -1) > 0: X[f["product"], f["WTR_NM"], f["county"]].append((f.GetGeometryRef().Clone(), f["WSEL1PCT"]))
rows, sl, flat, hit = [], collections.defaultdict(list), collections.Counter(), collections.Counter()
for l in L:
    a, s = l["a"], l["s"]; g = ogr.Geometry(ogr.wkbLineString); [g.AddPoint_2D(*map(float, v)) for v in a]; e = g.GetEnvelope(); q = []
    for h, w in X[l["prod"], l["stream"], l["county"]]:
        k = h.GetEnvelope()
        if k[0] > e[1] or k[1] < e[0] or k[2] > e[3] or k[3] < e[2] or not h.Intersects(g): continue
        x, y = ends(h.Intersection(g))[0]; u = np.diff(a, axis=0); n2 = np.maximum((u ** 2).sum(1), 1e-9); v = np.array([x, y]) - a[:-1]
        c = np.clip((u * v).sum(1) / n2, 0, 1); j = np.hypot(*(v - c[:, None] * u).T).argmin(); q.append((s[j] + c[j] * np.sqrt(n2[j]), w))
    hit["lines"] += 1; hit["lines with 3+ sections"] += len(q) > 2; hit["sections"] += len(q)
    if len(q) < 3: continue
    q = np.array(sorted(q)); k = (q[:, 0] // 5280).astype(int)
    for j in np.unique(k):
        w = q[k == j]; mid = np.interp(w[:, 0].mean(), s, a[:, 0]), np.interp(w[:, 0].mean(), s, a[:, 1]); i = basin_at(np.array([mid]))[0]
        if len(w) < 3 or np.ptp(w[:, 0]) < 2640 or not i: continue
        m1 = abs(np.polyfit(w[:, 0], w[:, 1], 1)[0]) * 5280; b = ORDER[i - 1]
        if m1 < .5: flat[b] += 1; continue          # reservoir pools
        sl[b].append(m1); rows.append([b, l["stream"], round(mid[0]), round(mid[1]), len(w), round(np.ptp(w[:, 0])), round(m1, 2)])
show("slope", sl); print("  flat reaches left out (< 0.5 ft/mi):", dict(flat), dict(hit)); save("reach_slopes", ["basin", "stream", "x", "y", "n_xs", "length_ft", "slope_ft_per_mi"], rows)

# flow paths of the v5 runs -> basin, through the centerline name (the French Broad and Tuckasegee runs reach past their basin)
nb = collections.defaultdict(collections.Counter); Q1 = {n: p for n, p in P.items() if "Haywood" not in n}   # one French Broad run
for n, p in Q1.items():
    q = ogr.Open(glob.glob(R + "Results/" + p + "/10_Input_Data/*Stream_Centerlines.gpkg")[0])
    for f in q.GetLayer(0):
        for i in basin_at(np.array(ends(f.GetGeometryRef()))): nb[n, (f["SEGNAME"] or "").lower()][int(i)] += f.GetGeometryRef().Length()
lost = collections.Counter()
drows, den, tot = [], collections.defaultdict(list), collections.defaultdict(lambda: [0, 0, 0])
for n, p in Q1.items():
    T = R + "Results/" + p + "/05_Tables/"; 
    for r in csv.DictReader(open(T + "Path_Summary.csv", encoding="utf-8-sig")):
        c = nb.get((n, r["stream_name"].lower())); mi, u, lm = float(r["mapped_ft"]) / 5280, int(r["n_hwm_used"]), float(r["length_ft"]) / 5280
        if c is None: lost[n, "name not matched, product basin used"] += round(lm, 1)
        i = c.most_common(1)[0][0] if c else ORDER.index(key(n)) + 1
        if not i: lost[n, "outside the six basins"] += round(lm, 1); lost[n, "outside: mapped mi"] += round(mi, 2); lost[n, "outside: marks"] += u; continue
        b = ORDER[i - 1]; q = tot[b]; q[0] += u; q[1] += mi; q[2] += lm
        if mi >= .25: den[b].append(u / mi); drows.append([b, r["path"], r["stream_name"], u, round(mi, 3), round(u / mi, 3)])
print("  paths:", dict(lost))
show("density", den); print("  pooled (marks, mapped mi, marks/mi, studied mi):", {b: (tot[b][0], round(tot[b][1], 1), round(tot[b][0] / tot[b][1], 2), round(tot[b][2], 1)) for b in ORDER})
save("hwm_density_by_path", ["basin", "path", "stream", "marks_used", "mapped_mi", "marks_per_mi"], drows); save("hwm_density_pooled", ["basin", "marks_used", "mapped_mi", "studied_mi"], [[b, tot[b][0], round(tot[b][1], 2), round(tot[b][2], 1)] for b in ORDER])

res, rows = collections.defaultdict(list), []
for f in d.GetLayerByName("hwm"):
    if f["stn_status"] == "ok": res[key(f["Watershed"])].append(f["hwm_minus_fis_1pct_ft"]); rows.append([key(f["Watershed"]), f["HWM_ID"], f["v5_product"], f["v5_used"], f["hwm_minus_fis_1pct_ft"]])
show("residual, all marks on their own stream", res); save("residuals", ["basin", "HWM_ID", "v5_product", "v5_used", "hwm_minus_fis_1pct_ft"], rows)
u = collections.defaultdict(list); [u[r[0]].append(r[4]) for r in rows if r[3] == 1]; show("residual, only marks used in v5", u)
