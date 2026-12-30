"""Building exposure tables, exposed-building layer and map, from the two overlay tables.   python-qgis-ltr.bat Summarize_Exposure.py

Exposed        at least one 3.125-ft depth cell center inside the footprint is wet in the v5.2 maps.
Main / low     main = any wet cell in the main tier (kriging SD <= 2 ft); low = wet only in the LowConfidence tier.
Depth          deepest cell inside the footprint, above ground (not above the finished floor).
Basin          footprint centroid in Figure2_StudyArea/data/basins.gpkg. County: the FIPS code in the building data.
"""
import os as _os; _ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."] * 4)).replace("\\", "/"); REL51 = _os.environ.get("HELENE_RELEASE_REL", "v5.2"); T25 = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Inputs/v5.1_Sources/terrain_2025"; PIT = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Results/" + REL51 + "/_Working/dem"
import csv, json, os
import numpy as np, pandas as pd
import shapely, shapely.wkb
from osgeo import gdal, ogr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, LinearSegmentedColormap
gdal.UseExceptions(); ogr.UseExceptions()
E = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; H = os.environ.get("HELENE_DATA_ROOT", _ROOT).rstrip("/") + "/"; FIG = H + "Results/" + REL51 + "/Figures/"
FEMA = H + "Raw/Buildings/FEMA_USA_Structures/USA_Structures_WNC.gpkg"; MS = H + "Inputs/v5.1_Sources/buildings/ms.gpkg"
ORDER = ["Little Tennessee", "Tuckasegee", "Pigeon", "French Broad", "Nolichucky", "Watauga"]; OUT = "Outside the six basins"
NAME = json.load(open(H + "Raw/Buildings/FEMA_USA_Structures/download_log.json"))["counties"]
FIPS = {"37011": "Avery", "37021": "Buncombe", "37087": "Haywood", "37089": "Henderson", "37099": "Jackson", "37113": "Macon", "37115": "Madison", "37121": "Mitchell", "37173": "Swain", "37175": "Transylvania", "37189": "Watauga", "37199": "Yancey", "37043": "Clay", "37075": "Graham"}

_d = ogr.Open(FIG + "Figure2_StudyArea/data/basins.gpkg"); BAS = {f["basin"].replace(" River", ""): shapely.wkb.loads(bytes(f.GetGeometryRef().ExportToWkb())).buffer(0) for f in _d.GetLayer(0)}; assert set(BAS) == set(ORDER)


def load(path, cols):
    d = ogr.Open(path); l = d.GetLayer(0); r = []
    for f in l:
        g = f.GetGeometryRef(); e = g.Centroid(); r.append((f.GetFID(), e.GetX(), e.GetY(), g.GetArea(), *(f[c] for c in cols)))
    t = pd.DataFrame(r, columns=["bid", "x", "y", "area_sqft", *cols]); p = shapely.points(t.x, t.y); t["basin"] = OUT
    for b, g in BAS.items(): shapely.prepare(g); t.loc[shapely.contains(g, p), "basin"] = b
    return t


def expo(csvf, t):
    o = pd.read_csv(csvf); m = o[o.tier == "main"].set_index("bid"); a = o.groupby("bid").agg(wet_cells=("wet_cells", "sum"), max_depth_ft=("max_depth_ft", "max"))
    a["tier"] = np.where(a.index.isin(m.index), "main", "low"); a["sd_at_max_ft"] = o.sort_values("max_depth_ft").groupby("bid").sd_at_max_ft.last()
    t = t.merge(a, left_on="bid", right_index=True, how="left"); t["wet_share"] = (t.wet_cells * 9.765625 / t.area_sqft).clip(upper=1); return t


def table(x, by, order):
    q = x.groupby(by); e = x[x.max_depth_ft.notna()]; g = e.groupby(by); f = lambda s: e[s].groupby(by).size()
    t = pd.DataFrame({"buildings_total": q.size(), "exposed": g.size(), "exposed_main": f(e.tier == "main"), "exposed_low_confidence_only": f(e.tier == "low"), "half_of_footprint_wet": f(e.wet_share >= .5),
                      "depth_ge_1ft": f(e.max_depth_ft >= 1), "depth_ge_3ft": f(e.max_depth_ft >= 3), "depth_ge_6ft": f(e.max_depth_ft >= 6), "depth_gt_kriging_sd": f(e.max_depth_ft > e.sd_at_max_ft),
                      "residential": f(e.OCC_CLS == "Residential") if "OCC_CLS" in e else 0}).reindex(order).fillna(0).astype(int)
    t.loc["Total"] = t.sum(); md = g.max_depth_ft.median(); md["Total"] = e.max_depth_ft.median(); t["median_max_depth_ft"] = md.round(1); t["pct_low_confidence"] = (100 * t.exposed_low_confidence_only / t.exposed).round(1); return t


B = expo(E + "data/overlay_fema.csv", load(FEMA, ["OCC_CLS", "PRIM_OCC", "FIPS", "SQFEET", "IMAGE_DATE", "UUID"])); B["county"] = B.FIPS.map(FIPS); e = B[B.max_depth_ft.notna()]
bs = table(B, "basin", ORDER + [OUT]); mi = {r["basin"]: r for r in csv.DictReader(open(FIG + "Figure3_BasinSummary/summary/Basin_Summary_Stats.csv"))}
s = pd.DataFrame({b: [float(mi[b]["stream_mi_mapped"]), float(mi[b]["stream_mi_studied"])] for b in ORDER}, index=["main_tier_mapped_mi", "fis_studied_mi"]).T; s.loc["Total"] = s.sum()
bs = bs.join(s); bs["pct_of_fis_miles_mapped"] = (100 * bs.main_tier_mapped_mi / bs.fis_studied_mi).round(0); bs["exposed_main_per_mapped_mi"] = (bs.exposed_main / bs.main_tier_mapped_mi).round(1)
ct = table(B, "county", list(FIPS.values()))
oc = e.groupby(["OCC_CLS", "tier"]).size().unstack(fill_value=0)[["main", "low"]]; oc["exposed"] = oc.sum(axis=1); oc = oc.sort_values("exposed", ascending=False); oc["pct"] = (100 * oc.exposed / len(e)).round(1); po = e.groupby(["OCC_CLS", "PRIM_OCC"]).size().sort_values(ascending=False).rename("exposed").to_frame()
bo = e.groupby(["basin", "OCC_CLS"]).size().unstack(fill_value=0).reindex(ORDER + [OUT]).fillna(0).astype(int)
lab = ["under 1", "1 to 3", "3 to 6", "6 to 10", "10 and over"]; dc = pd.crosstab(e.basin, pd.cut(e.max_depth_ft, [0, 1, 3, 6, 10, 999], right=False, labels=lab)).reindex(ORDER + [OUT]).fillna(0).astype(int); dc.loc["Total"] = dc.sum()
M = expo(E + "data/overlay_microsoft.csv", load(MS, [])); big = M[M.area_sqft >= 450]; mt, mb = table(M, "basin", ORDER + [OUT]), table(big, "basin", ORDER + [OUT])
xc = pd.DataFrame({"fema_exposed": bs.exposed, "microsoft_exposed": mt.exposed, "microsoft_exposed_450sqft_up": mb.exposed, "fema_exposed_main": bs.exposed_main, "microsoft_exposed_main": mt.exposed_main})
T = {"Basin": bs, "County": ct, "Depth_by_basin": dc, "Building_type": oc, "Type_by_basin": bo, "Detailed_type": po, "Microsoft_check": xc}
with pd.ExcelWriter(E + "Building_Exposure.xlsx", engine="openpyxl") as w:
    for n, t in T.items():
        t.to_excel(w, sheet_name=n); t.to_csv(E + f"data/{n}.csv"); ws = w.sheets[n]; ws.freeze_panes = "B2"
        for c in ws.columns: ws.column_dimensions[c[0].column_letter].width = max(12, min(34, max(len(str(v.value or "")) for v in c) + 2))
pd.set_option("display.width", 250, "display.max_columns", 40); [print("\n" + n + "\n", t.head(30)) for n, t in T.items()]
print("\nimage dates", e.IMAGE_DATE.min(), e.IMAGE_DATE.max(), "footprints", len(B), "largest", e.nlargest(3, "area_sqft")[["county", "PRIM_OCC", "area_sqft", "max_depth_ft", "wet_share"]].to_string())

src = ogr.Open(FEMA); L = src.GetLayer(0); p = E + "Exposed_Buildings.gpkg"
if os.path.exists(p): os.remove(p)                       # this script's own output
d = ogr.GetDriverByName("GPKG").CreateDataSource(p); O = d.CreateLayer("exposed_buildings", L.GetSpatialRef(), ogr.wkbMultiPolygon); K = ["basin", "county", "OCC_CLS", "PRIM_OCC", "tier", "max_depth_ft", "sd_at_max_ft", "wet_share", "area_sqft", "IMAGE_DATE", "UUID"]
for k in K: O.CreateField(ogr.FieldDefn(k, ogr.OFTReal if k in ("max_depth_ft", "sd_at_max_ft", "wet_share", "area_sqft") else ogr.OFTString))
O.StartTransaction()
for r in e.itertuples():
    sf = L.GetFeature(int(r.bid)); f = ogr.Feature(O.GetLayerDefn()); f.SetGeometry(sf.GetGeometryRef())
    for k in K:
        v = getattr(r, k); f.SetField(k, round(float(v), 3) if isinstance(v, float) else v)
    O.CreateFeature(f)
O.CommitTransaction(); d = None

# map: exposed buildings in 2-mile hexagons (one sequential hue), counts by basin
INK = "#222222"; bb = np.array([g.bounds for g in BAS.values()]); x0, y0, x1, y1 = bb[:, 0].min() - 15000, bb[:, 1].min() - 15000, bb[:, 2].max() + 15000, bb[:, 3].max() + 15000
W = 9.4; fig, ax = plt.subplots(figsize=(W, W * (y1 - y0) / (x1 - x0) + .35)); fig.subplots_adjust(.01, .01, .99, .95); ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
cd = ogr.Open(H + "Raw/Boundaries/NC_State_County_Boundary_NAD832011/NC_State_County_Boundary_NAD832011.shp"); cl = cd.GetLayer(0); cl.SetSpatialFilterRect(x0, y0, x1, y1)
rings = lambda g: [np.asarray(q.exterior.coords)[:, :2] for q in getattr(g, "geoms", [g])]
for f in cl: ax.add_collection(LineCollection(rings(shapely.wkb.loads(bytes(f.GetGeometryRef().ExportToWkb()))), colors="#c4c4c4", lw=.5, zorder=1))
for g in BAS.values(): ax.add_collection(LineCollection(rings(g), colors=INK, lw=.8, zorder=4))
cm = LinearSegmentedColormap.from_list("b", ["#cfe1f5", "#5598db", "#0d366b"]); nx = int(round((x1 - x0) / 10560)); ny = int(round((y1 - y0) / (10560 * 3 ** .5)))
hb = ax.hexbin(e.x, e.y, gridsize=(nx, ny), extent=(x0, x1, y0, y1), mincnt=1, norm=LogNorm(1, None), cmap=cm, linewidths=.2, edgecolors="white", zorder=3)
# label centre, and where its leader line ends in the basin
POS = {"Little Tennessee": ((680000, 516000), None), "Tuckasegee": ((640000, 752000), (680000, 690000)), "Pigeon": ((755000, 800000), (766000, 749000)), "French Broad": ((817000, 862000), (849000, 800000)), "Nolichucky": ((972000, 910000), (1021000, 858000)), "Watauga": ((1070000, 947000), (1139000, 930000))}
from matplotlib import patheffects as pe
for b, (q, to) in POS.items():
    r = bs.loc[b]; low = f"{r.exposed_low_confidence_only:,.0f} in low-confidence areas"
    ax.annotate(f"{b}\n{r.exposed:,.0f} buildings\n{low}\n{r.main_tier_mapped_mi * 1.609347:,.0f} of {r.fis_studied_mi * 1.609347:,.0f} km mapped", to or q, q, ha="center", va="center", fontsize=8, color=INK, linespacing=1.2, zorder=6, path_effects=[pe.withStroke(linewidth=2.6, foreground="white")], arrowprops=dict(arrowstyle="-", color=INK, lw=.6) if to else None)
c = fig.colorbar(hb, cax=ax.inset_axes([.70, .10, .26, .022]), orientation="horizontal"); hb.set_clim(1, max(hb.get_array())); c.set_ticks([1, 10, 100], labels=["1", "10", "100"]); c.ax.minorticks_off(); c.set_label("Exposed buildings per 3.2 km hexagon (log scale)", fontsize=8); c.ax.tick_params(labelsize=8)
ax.plot([x0 + 20000, x0 + 20000 + 98425], [y1 - 28000] * 2, c=INK, lw=2); ax.text(x0 + 20000 + 49212, y1 - 24000, "30 km", ha="center", fontsize=8)
ax.set_title("Buildings within the mapped Helene peak flood extent", loc="left", fontsize=11, weight="bold"); fig.savefig(E + "Building_Exposure_Map.png", dpi=300); fig.savefig(E + "Building_Exposure_Map.pdf")
