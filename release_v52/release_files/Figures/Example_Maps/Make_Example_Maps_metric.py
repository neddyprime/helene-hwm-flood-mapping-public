"""Study-area map and ten example reach maps, each on its own page, with a location inset drawn from the study-area map.

    python-qgis-ltr.bat Make_Example_Maps_metric.py [dpi] [map numbers, 0 = study area]      e.g.  Make_Example_Maps_metric.py 150 6 8

Metric version of Make_Example_Maps.py (2026-12-28), for the paper. The source data stay in US survey feet; values are converted when drawn.
Mark classes break at 0, 1.5 and 3 m (0, 5 and 10 ft in the first version) and the depth scale ends at 9 m (30 ft).
Writes to Metric/: Study_Area_Map.png, Example_NN_*.png, and rows/NN.json with the values printed on each map.
Layers, filters, colors and helper functions come from ../Figure2_StudyArea/Make_Figure1.py, which is run first (its figure is not saved).
"""
import os as _os; _ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."] * 4)).replace("\\", "/"); REL51 = _os.environ.get("HELENE_RELEASE_REL", "v5.2"); T25 = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Inputs/v5.1_Sources/terrain_2025"; PIT = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Results/" + REL51 + "/_Working/dem"
import csv, json, os, runpy, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); from matplotlib.figure import Figure
from osgeo import gdal, ogr
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = HERE + "/Metric"; os.makedirs(OUT + "/rows", exist_ok=True); FT = 1200 / 3937; FIG = os.path.dirname(HERE)
DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 400; ONLY = [int(v) for v in sys.argv[2:]] or list(range(11))
sys.argv = ["Make_Figure1.py", "50"]; _save, Figure.savefig = Figure.savefig, lambda *a, **k: None; N = runpy.run_path(FIG + "/Figure2_StudyArea/Make_Figure1.py"); Figure.savefig = _save; N["plt"].close("all")
plt, Rectangle, LineCollection, PolyCollection, LightSource = (N[k] for k in ("plt", "Rectangle", "LineCollection", "PolyCollection", "LightSource"))
R, H, lines, warp, halo, key, COLOR, CLS, DEP, dn, INK, SUB, WATER, HWM_C, GAUGE_C, srs, sg, med, to_xy = (N[k] for k in "R H lines warp halo key COLOR CLS DEP dn INK SUB WATER HWM_C GAUGE_C srs sg med to_xy".split())
ds = ogr.Open(R + "Inputs/HWM/Helene_HWM.gpkg"); xs = ds.GetLayerByName("xs"); hx = N["hx"]
BLD = {**json.load(open(FIG + "/Figure2_StudyArea/data/bld.json")), **json.load(open(HERE + "/data/bld_new.json"))}

H = [dict(h, d=None if h["d"] is None else h["d"] * FT) for h in H]; med = {k: v * FT for k, v in med.items()}; dn = N["Normalize"](0, 9)     # meters from here on
CLS = [(-99, 0, CLS[0][2], "below"), (0, 1.5, CLS[1][2], "0 to 1.5"), (1.5, 3, CLS[2][2], "1.5 to 3"), (3, 999, CLS[3][2], "above 3")]

C3, RUNS, EF, PF = R + "Raw/DEM/County_3ft/", R + "Inputs/v5.1_Sources/v5_inputs/runs/", "Effective/NCFlood_Effective_%s_GDB", "Preliminary/NCFlood_Prelim_%s_GDB"
FBP = REL51 + "/FrenchBroad"
MAPS = [  # number, title, setting, basin, main stream, centre, DEM, flood maps, product, buildings, terrain under the depth grid
    (1, "Little Tennessee River at Franklin", "Valley confluence with the Cullasaja River", "Little Tennessee River", "Little Tennessee River", (693500, 546500), [T25 + "/Macon_2025_Franklin.tif"], [EF % "Macon"], REL51 + "/LittleTennessee", "LTN", "2025 post-Helene"),
    (2, "Tuckasegee River at Bryson City", "Lower-exceedance basin", "Tuckasegee River", "Tuckasegee River", (678600, 641200), [T25 + "/Swain_2025_with_Jackson_2025.vrt"], [PF % "Swain"], REL51 + "/TuckasegeeOconaluftee", "TUC", "2025 post-Helene"),
    (3, "Pigeon River at Canton", "Town center along the river", "Pigeon River", "Pigeon River", (856926, 670574), RUNS + "Pigeon/_dem/dem03_tiles/*.tif", [EF % "Haywood"], REL51 + "/Pigeon", "PIG", "2025 post-Helene"),
    (4, "French Broad River at Marshall", "Town in a narrow river valley", "French Broad River", "French Broad River", (907763, 765183), [T25 + "/Madison_2025.tif"], [EF % "Madison"], FBP, "MAR", "2025 post-Helene"),
    (5, "French Broad River at Asheville", "Broad alluvial mainstem", "French Broad River", "French Broad River", (938500, 680000), [T25 + "/Buncombe_2025.tif", PIT + "/Buncombe_2025_pit_patch.tif"], [EF % "Buncombe"], FBP, "FB", "2025 post-Helene"),
    (6, "Swannanoa River at Biltmore Village", "Urban floodplain near the river mouth", "French Broad River", "Swannanoa River", (946864, 679714), [T25 + "/Buncombe_2025.tif", PIT + "/Buncombe_2025_pit_patch.tif"], [EF % "Buncombe"], FBP, "BIL", "2025 post-Helene"),
    (7, "Swannanoa River at the North Fork", "Headwater / urban tributary", "French Broad River", "Swannanoa River", (999500, 692200), [T25 + "/Buncombe_2025.tif", PIT + "/Buncombe_2025_pit_patch.tif"], [EF % "Buncombe"], FBP, "SWA", "2025 post-Helene"),
    (8, "Mud Creek at Hendersonville", "Urban creek, Henderson County", "French Broad River", "Mud Creek", (968383, 585382), [T25 + "/Henderson_2025.tif"], [EF % "Henderson"], FBP, "HEN", "2025 post-Helene"),
    (9, "Nolichucky River below Cane River", "Confined high-energy gorge", "Nolichucky River", "Nolichucky River", (1013400, 848800), RUNS + "NorthernMountains/_dem/dem03_tiles/*.tif", [PF % "Mitchell", PF % "Yancey"], REL51 + "/Nolichucky", "NOL", "2025 post-Helene"),
    (10, "Watauga River above Valle Crucis", "Upper mountain valley", "Watauga River", "Watauga River", (1188016, 901107), [C3 + "Watauga_QL1_2025_03ft_CountywideRaster.tif"], [PF % "Watauga"], REL51 + "/WataugaElk", "WAT", "2025 post-Helene"),
]
SCALE, MW, MH = 12000, 6.84, 5.0; WF, HF = MW * SCALE / 12, MH * SCALE / 12; W, HT = 240 / 25.4, 5.42
LABEL = {3: (856660, 671620, -62), 5: (937326, 679892, 9), 8: (969209, 585774, 51), 9: (1012765, 848439, 86)}      # number: (x, y, rotation) of the main river name where the automatic place is poor
EXTRA = {1: [(696095, 545046, "Cullasaja R.", -62)], 6: [(949651, 678914, "Sweeten Cr.", -14)], 5: [(940930, 679130, "Swannanoa R.", 0)], 7: [(999900, 693330, "North Fork", 30)]}


def base(ax, big):
    """The study-area map of Figure 1(a); big adds the marks, gauges and names."""
    ax.set_facecolor("#f6f6f6"); ax.imshow(N["img"], extent=N["ext"], interpolation="bilinear", zorder=0); k = 1.25 if big else .6
    for n, g in N["CTY"] if big else []: ax.add_collection(LineCollection(lines(g), colors="#8f8f8f" if n in N["study"] else "#c4c4c4", lw=.6 if n in N["study"] else .35, linestyles=(0, (5, 1.6)), zorder=2))
    ax.add_collection(LineCollection([a for _, a in N["major"]], colors=WATER, lw=[k * (.55 + .5 * np.log10(d / N["MAJOR_SQMI"])) for d, _ in N["major"]], zorder=3, capstyle="round"))
    for *_, g in N["BAS"]: ax.add_collection(LineCollection(lines(g), colors=INK, lw=.75 if big else .45, zorder=4))
    ax.set_xticks([]); ax.set_yticks([])


def study_area():
    w, h, m = 8.0, 7.05, .30; f = plt.figure(figsize=(w + m + .1, h + m + .32), facecolor="white"); ax = f.add_axes([m / (w + m + .1), m / (h + m + .32), w / (w + m + .1), h / (h + m + .32)]); base(ax, True)
    e = N["dom"].GetEnvelope(); wf = (e[1] - e[0]) * 1.05; hf = wf * h / w; cx, cy = (e[0] + e[1]) / 2, (e[2] + e[3]) / 2 - hf * .035; b = (cx - wf / 2, cy - hf / 2, cx + wf / 2, cy + hf / 2); ax.set_xlim(b[0], b[2]); ax.set_ylim(b[1], b[3])
    ax.scatter(hx[:, 0], hx[:, 1], s=8, c=HWM_C, ec="white", lw=.2, zorder=6); ax.scatter(*np.array(list(N["usgs"])).T, marker="^", s=17, c="white", ec=INK, lw=.6, zorder=7); ax.scatter(*np.array(list(N["nws"])).T, marker="^", s=21, c=GAUGE_C, ec=INK, lw=.6, zorder=8)
    for n, (x, y) in {**N["CPOS"], **CPOS}.items(): ax.text(x, y, n, fontsize=7.5, style="italic", color="#5a5a5a", ha="center", va="center", path_effects=halo(1.6), zorder=9)
    place_names(f, ax)
    for x, y, s in ((905000, 880000, "TENNESSEE"), (905000, 487000, "SOUTH CAROLINA"), (640000, 470000, "GEORGIA")): ax.text(x, y, s, fontsize=8, color="#8a8a8a", ha="center")
    for lon in np.arange(-84, -81, .5):
        q = np.array([to_xy.TransformPoint(float(lon), float(v))[:2] for v in np.linspace(34.5, 37, 40)]); ax.plot(*q.T, c="#7a8a99", lw=.3, alpha=.6, zorder=1); x = np.interp(b[1], q[:, 1], q[:, 0])
        if b[0] < x < b[2]: ax.text(x, b[1] - hf * .008, f"{abs(lon):.1f}°W", fontsize=7, ha="center", va="top", color=SUB)
    for lat in np.arange(35, 37, .5):
        q = np.array([to_xy.TransformPoint(float(v), float(lat))[:2] for v in np.linspace(-85, -81, 40)]); ax.plot(*q.T, c="#7a8a99", lw=.3, alpha=.6, zorder=1); y = np.interp(b[0], q[:, 0], q[:, 1])
        if b[1] < y < b[3]: ax.text(b[0] - wf * .008, y, f"{lat:.1f}°N", fontsize=7, ha="right", va="center", rotation=90, color=SUB)
    ax.text(0, 1.012, "Study area: six basins, 12 counties, 2,193 high-water marks", transform=ax.transAxes, fontsize=10.5, weight="bold", va="bottom")
    lg = ax.inset_axes([.735, .010, .257, .375], zorder=30); lg.set_xlim(0, 1); lg.set_ylim(0, 1); lg.set_xticks([]); lg.set_yticks([]); lg.set_facecolor("white")
    for i, (k, s) in enumerate(N["ent"]):
        s = s.replace("≥22 mi²", "≥57 km²"); y = .95 - i * .085; k = dict(k); mk = k.get("marker"); k.update({"ms": k["ms"] * 1.3} if mk else {}); lg.plot([.09] if mk else [.03, .15], [y] if mk else [y, y], **k); lg.text(.20, y, s, fontsize=7.6, va="center")
    cb = lg.inset_axes([.05, .305, .88, .042]); cb.imshow(N["fade"](N["HYP"](np.linspace(0, 1, 256))[None, :, :3]), aspect="auto", extent=(1200 * FT, 6600 * FT, 0, 1)); cb.set_yticks([]); cb.set_xticks([500, 1000, 1500, 2000], ["500", "1,000", "1,500", "2,000"], fontsize=7); cb.tick_params(length=2, width=.5, pad=1); lg.text(.05, .358, "Elevation (m NAVD88)", fontsize=7.6, va="bottom")
    for y, n, un, s in ((.075, 25, 1000 / FT, "km"),):
        u = n * un / (wf * .257)
        for i in range(2): lg.add_patch(Rectangle((.06 + i * u / 2, y), u / 2, .022, fc=INK if i == 0 else "white", ec=INK, lw=.5))
        lg.text(.06 + u + .025, y + .011, f"{n} {s}", fontsize=7, va="center")
    lg.annotate("", (.90, .165), (.90, .035), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1, mutation_scale=8)); lg.text(.90, .168, "N", fontsize=8, weight="bold", ha="center", va="bottom")
    lo = ax.inset_axes([.01, .70, .36, .29], zorder=30); lo.set_facecolor("#dfe9f0"); k = N["k"]; sl = N["w"]; src = ogr.Open(sl.GetName()) if hasattr(sl, "GetName") else None
    for c in N["lo"].collections:                     # one terrain tone for the study area, one background for every state
        own = c.get_zorder() == 5; lo.add_collection(PolyCollection([p.vertices for p in c.get_paths()], fc=TONE if own else "#fbfbf9", ec=INK if own else "#8c8c8c", lw=.4, zorder=c.get_zorder()))
    for x, y, s in N["SA"].values(): lo.text(x * k, y, s, fontsize=7.5, color=SUB, ha="center", va="center")
    lo.text(-82.15 * k, 36.95, "Southern Appalachians", fontsize=7.2, style="italic", rotation=36, ha="center", va="center", color="#5b4a36", path_effects=halo(1.2), zorder=6); lo.set_xlim(-88.3 * k, -75.3 * k); lo.set_ylim(31.4, 39.1); lo.set_aspect("auto"); lo.set_xticks([]); lo.set_yticks([])
    return f


CPOS = {}     # county label places that differ from Figure 1(a)
_i = N["img"][N["inside"]].mean(0); TONE = tuple(_i * (.90, .87, .76)); SHADE = "#8f8a5c"     # the map's own brown-green for the locator; a stronger tone of it for the basin of an example map
# basin: (x, y, text, font size). Places inside each basin that cover no mark, gauge, stream or county name (checked by place_names)
BNAME = {"Little Tennessee": (657000, 555200, "LITTLE\nTENNESSEE", 7.3), "Tuckasegee": (738200, 642600, "TUCKASEGEE", 7.3), "Pigeon": (784600, 686300, "PIGEON", 7.3), "French Broad": (905300, 685000, "FRENCH\nBROAD", 7.3), "Nolichucky": (1025100, 810700, "NOLICHUCKY", 6.5), "Watauga": (1161300, 899800, "WATAUGA", 7.3)}


def place_names(f, ax):
    """Draw the basin names, and report anything they cover or any that leave their basin."""
    f.canvas.draw(); r = f.canvas.get_renderer(); inv = ax.transData.inverted(); pts = {"marks": hx, "gauges": np.array(list(N["nws"]) + list(N["usgs"])), "stream points": np.vstack([a for _, a in N["major"]])}; cn = [t.get_window_extent(r) for t in ax.texts]
    for k, (x, y, s, fs) in BNAME.items():
        t = ax.text(x, y, s, fontsize=fs, weight="bold", color="#111111", ha="center", va="center", linespacing=.95, zorder=10, path_effects=halo(2)); e = t.get_window_extent(r); (x0, y0), (x1, y1) = inv.transform(e); g = next(g for n, _, g in N["BAS"] if key(n) == k)
        box = ogr.CreateGeometryFromWkt(f"POLYGON(({x0} {y0},{x1} {y0},{x1} {y1},{x0} {y1},{x0} {y0}))"); print("name", k, "inside basin", g.Buffer(0).Contains(box), {n: int(((P[:, 0] > x0) & (P[:, 0] < x1) & (P[:, 1] > y0) & (P[:, 1] < y1)).sum()) for n, P in pts.items()}, "county names", sum(e.overlaps(q) for q in cn))


def floodplain(firms, bb):
    un = ogr.Geometry(ogr.wkbMultiPolygon)
    for fb in firms:
        q = ogr.Open(R + "Raw/FIS_FIRM/" + fb + ".gdb"); L = next(q.GetLayer(j) for j in range(q.GetLayerCount()) if q.GetLayer(j).GetName().endswith("FLD_HAZ_AR")); L.SetSpatialFilterRect(*bb)
        for f in L:
            if str(f["ZONE_LID_VALUE"]).upper().startswith("A"): [un.AddGeometry(s) for s in N["parts"](f.GetGeometryRef().GetLinearGeometry())]
    assert un.GetGeometryCount(), firms; return un.UnionCascaded().Buffer(4).Buffer(-4)     # closes hairline gaps between flood-zone polygons


def example(no, name, kind, basin, stream, c, dem, firms, prod, bk, vint):
    x, y = c; bb = (x - WF / 2, y - HF / 2, x + WF / 2, y + HF / 2); ex = (bb[0], bb[2], bb[1], bb[3]); pr = R + "Results/" + prod; r = 3.0
    f = plt.figure(figsize=(W, HT), facecolor="white"); at = lambda a, b_, w, h: f.add_axes([a / W, b_ / HT, w / W, h / HT]); a = at(.06, .06, MW, MH)
    z = warp(dem, bb, r); assert (z > 0).all(), ("DEM gap", no, (z <= 0).sum())
    a.imshow(1 - .40 * (1 - LightSource(315, 45).hillshade(z, vert_exag=1.4, dx=r, dy=r)), cmap="gray", vmin=0, vmax=1, extent=ex, interpolation="bilinear", zorder=0)
    a.add_collection(PolyCollection([np.array(q) for q in BLD[bk]], fc="#8d867e", ec="none", zorder=1))
    d1 = warp([pr + "/01_Depth/Depth_all_runs.vrt"], bb, r); p2 = pr + "/09_LowConfidence/01_Depth/Depth_LowConfidence_all_runs.vrt"; d2 = warp([p2], bb, r) if os.path.exists(p2) else d1 * 0
    low = (d2 > 0) & ~(d1 > 0); dd = np.where(d1 > 0, d1, np.where(d2 > 0, d2, np.nan)) * FT; a.imshow(dd, cmap=DEP, norm=dn, extent=ex, alpha=.80, zorder=2)
    if low.any(): a.contourf(low[::-1].astype(float), levels=[.5, 1.5], colors="none", hatches=["////"], extent=ex, zorder=3)
    fp = lines(floodplain(firms, bb)); a.add_collection(LineCollection(fp, colors="white", lw=2.1, alpha=.8, zorder=4)); a.add_collection(LineCollection(fp, colors="#111111", lw=.95, linestyles=(0, (4, 1.5)), zorder=5))
    near = [h for h in H if bb[0] < h["x"] < bb[2] and bb[1] < h["y"] < bb[3]]; on = [h for h in near if h["ok"]]
    for lo_, hi, col, _ in CLS:
        s = [h for h in on if lo_ <= h["d"] < hi]
        if s: a.scatter([h["x"] for h in s], [h["y"] for h in s], s=36, c=col, ec=INK, lw=.8, zorder=8)
    off = [h for h in near if not h["ok"]]
    if off: a.scatter([h["x"] for h in off], [h["y"] for h in off], s=22, marker="x", c=INK, lw=1, zorder=8)
    # reach slope and flow direction from the main stream's FIS cross-sections inside the map
    xs.SetAttributeFilter("WTR_NM = '%s'" % stream); xs.SetSpatialFilterRect(*bb); sw = {}
    for q in xs:
        if q["STREAM_STN"] is not None and q["WSEL1PCT"] and q["WSEL1PCT"] > 0: sw.setdefault((q["product"], q["study"], q["station_system"]), []).append((q["STREAM_STN"], q["WSEL1PCT"], *np.vstack(lines(q.GetGeometryRef())).mean(0)))
    P = np.array(sorted(max(sw.values(), key=len))); slope = abs(np.polyfit(P[:, 0], P[:, 1], 1)[0]) * 1000
    ins = [i for i in range(1, len(P) - 1) if bb[0] + 900 < P[i, 2] < bb[2] - 900 and bb[1] + 500 < P[i, 3] < bb[3] - 500] or [len(P) // 2]; far = lambda i: min([np.hypot(h["x"] - P[i, 2], h["y"] - P[i, 3]) for h in near] + [1500]); i = max(ins, key=far)
    lo_i, hi_i = max(i - 1, 0), min(i + 1, len(P) - 1); v = P[lo_i, 2:4] - P[hi_i, 2:4]; tx, ty = P[i, 2:4]; rot = np.degrees(np.arctan2(v[1], v[0])); rot = rot - 180 if rot > 90 else rot + 180 if rot < -90 else rot
    if no in LABEL: tx, ty, rot = LABEL[no]; i = int(np.argmin(np.hypot(P[:, 2] - tx, P[:, 3] - ty))); v = P[max(i - 2, 0), 2:4] - P[min(i + 2, len(P) - 1), 2:4]
    s = stream.replace(" River", " R.").replace(" Creek", " Cr."); u = np.array([np.cos(np.radians(rot)), np.sin(np.radians(rot))]); u = u * (np.sign(u @ v) or 1); q = np.array([tx, ty]) + u * (len(s) * 26 + 60)
    a.text(tx, ty, s, fontsize=8, style="italic", color="#08306b", rotation=rot, ha="center", va="center", path_effects=halo(1.8), zorder=12); a.annotate("", q + u * 300, q, arrowprops=dict(arrowstyle="-|>", color="#08306b", lw=1.4, mutation_scale=9, shrinkA=0, shrinkB=0, path_effects=halo(2.2)), zorder=12)
    for X, Y, s_, ro in EXTRA.get(no, []): a.text(X, Y, s_, fontsize=8, style="italic", color="#08306b", rotation=ro, ha="center", va="center", path_effects=halo(1.8), zorder=12)
    u_ = 150 / FT; x0, y0 = bb[2] - 1330, bb[1] + 110; a.add_patch(Rectangle((x0 - 90, y0 - 60), 1370, 260, fc="white", ec="none", alpha=.88, zorder=15))
    for j in range(2): a.add_patch(Rectangle((x0 + j * u_, y0), u_, 35, fc=INK if j == 0 else "white", ec=INK, lw=.5, zorder=16)); a.text(x0 + j * u_, y0 + 55, ("0", "150")[j], fontsize=7, ha="center", zorder=16)
    a.text(x0 + 2 * u_, y0 + 55, "300 m", fontsize=7, ha="center", zorder=16); a.annotate("", (bb[2] - 170, bb[3] - 100), (bb[2] - 170, bb[3] - 480), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2, mutation_scale=9, path_effects=halo(2)), zorder=16); a.text(bb[2] - 170, bb[3] - 560, "N", fontsize=8, weight="bold", ha="center", va="center", path_effects=halo(2), zorder=16)
    a.set_xlim(bb[0], bb[2]); a.set_ylim(bb[1], bb[3]); a.set_xticks([]); a.set_yticks([])
    f.text(.06 / W, (HT - .17) / HT, name, fontsize=11, weight="bold", va="center"); f.text((.06 + MW) / W, (HT - .17) / HT, kind, fontsize=8.5, color=SUB, ha="right", va="center")
    # side column: location inset, facts, key
    sx, sW = .06 + MW + .14, W - MW - .26; e = N["dom"].GetEnvelope(); pad = (e[1] - e[0]) * .03; iw = e[1] - e[0] + 2 * pad; ih = e[3] - e[2] + 2 * pad; sh = sW * ih / iw; o = at(sx, .06 + MH - sh, sW, sh); base(o, False)
    g = next(g for n, _, g in N["BAS"] if n == basin); o.add_collection(PolyCollection(lines(g), fc=SHADE, alpha=.62, ec="none", zorder=2.5)); o.set_xlim(e[0] - pad, e[1] + pad); o.set_ylim(e[2] - pad, e[3] + pad)
    o.scatter([x], [y], marker="s", s=30, fc=HWM_C, ec="white", lw=.9, zorder=9); o.text(.03, .96, "Location", transform=o.transAxes, fontsize=7.5, weight="bold", va="top"); o.text(.03, .885, key(basin) + " basin", transform=o.transAxes, fontsize=7.5, va="top")
    kh = MH - sh - .1; k = at(sx, .06, sW, kh); k.axis("off"); k.set_xlim(0, sW); k.set_ylim(0, kh); yy = kh - .1; md = np.median([h["d"] for h in on])
    for lab, val in (("Reach slope (FIS 1%)", f"{slope:.1f} m/km" if slope >= .95 else f"{slope:.2f} m/km"), ("Median mapped depth", f"{np.nanmedian(dd):.1f} m"), ("High-water marks", str(len(near))), ("Median HWM minus FIS 1%", sg(md) + " m"), ("   range", f"{sg(min(h['d'] for h in on))} to {sg(max(h['d'] for h in on))} m"), ("   whole basin, median", sg(med[basin]) + " m"), ("Terrain under depth", vint)): k.text(0, yy, lab, fontsize=7.5, color=SUB, va="center"); k.text(sW, yy, val, fontsize=7.5, ha="right", va="center"); yy -= .158
    yy -= .0; k.plot([0, sW], [yy + .06] * 2, c="#b0b0b0", lw=.5); yy -= .06; k.text(0, yy, "HWM elevation minus FIS 1% (m)", fontsize=7.5, va="center"); yy -= .165
    for j, (_, _, col, t) in enumerate(CLS): k.scatter([.06 + (0, .50, 1.06, 1.65)[j]], [yy], s=32, c=col, ec=INK, lw=.75); k.text(.14 + (0, .50, 1.06, 1.65)[j], yy, t, fontsize=7.2, va="center")
    yy -= .20; k.text(0, yy, "Helene peak depth (m)", fontsize=7.5, va="center"); c2 = k.inset_axes([.02, yy - .20, sW - .1, .09], transform=k.transData); c2.imshow(np.linspace(0, 9, 256)[None], cmap=DEP, norm=dn, aspect="auto", extent=(0, 9, 0, 1), alpha=.85); c2.set_yticks([]); c2.set_xticks([0, 3, 6, 9], ["0", "3", "6", "9+"], fontsize=7); c2.tick_params(length=1.5, width=.5, pad=1)
    yy -= .47; k.plot([0, .24], [yy, yy], c="#111111", lw=1, ls=(0, (4, 1.5))); k.text(.32, yy, "FIS 1% floodplain", fontsize=7.5, va="center"); k.add_patch(Rectangle((1.38, yy - .045), .13, .09, fc="#8d867e", ec="none")); k.text(1.57, yy, "Building", fontsize=7.5, va="center")
    if low.any(): yy -= .165; k.add_patch(Rectangle((0, yy - .05), .24, .10, fc="#6baed6", ec=INK, lw=.3, hatch="//////")); k.text(.32, yy, "Kriging SD above 0.6 m", fontsize=7.5, va="center")
    if off: yy -= .165; k.scatter([.12], [yy], s=22, marker="x", c=INK, lw=1); k.text(.32, yy, "HWM without FIS value", fontsize=7.5, va="center")
    row = [no, name, key(basin), stream, round(x), round(y), round(float(slope), 2), len(P), round(float(np.nanmedian(dd)), 2), len(near), len(on), round(float(md), 2), round(min(h["d"] for h in on), 2), round(max(h["d"] for h in on), 2), vint, "; ".join(v.split("/")[1][8:-4] for v in firms), round(float(low.sum() / np.isfinite(dd).sum()), 2)]
    print(row, "label", round(tx), round(ty), round(rot), "y left", round(yy, 2)); return f, row, dict(labels=[(tx, ty, s, rot)] + EXTRA.get(no, []), arrow=(tuple(q), tuple(q + u * 300)), bb=bb, slope=slope)


if __name__ == "__main__":
    rows = []
    if 0 in ONLY: f = study_area(); f.savefig(OUT + "/Study_Area_Map.png", dpi=DPI)
    for m in MAPS:
        if m[0] in ONLY: f, row, _ = example(*m); f.savefig(f"{OUT}/Example_{m[0]:02d}_{m[1].split(' River ')[0].split(' Creek ')[0].replace(' ', '')}_{m[1].split(' at ')[-1].split(' below ')[-1].split(' above ')[-1].replace('the ', '').replace(' ', '')}.png", dpi=DPI); rows.append(row)
    for q in rows: json.dump(dict(zip("map,title,basin,main_stream,center_x_ft,center_y_ft,reach_slope_m_per_km,n_cross_sections,median_depth_m,marks,marks_with_fis,median_hwm_minus_fis1_m,min_m,max_m,terrain,flood_map,share_low_confidence".split(","), q)), open(f"{OUT}/rows/{q[0]:02d}.json", "w", encoding="utf8"))
