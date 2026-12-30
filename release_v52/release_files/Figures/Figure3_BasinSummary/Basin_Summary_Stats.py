"""
Per-basin summary statistics for the six Helene study basins (PyQGIS + Matplotlib).

RUN IT
    QGIS:          Plugins > Python Console > Show Editor > open this file > Run
    Command line:  <QGIS python> Basin_Summary_Stats.py
It only reads project data. Results go to the "summary" folder beside this script:
    Basin_Summary_Stats.csv   one row per basin
    Basin_Summary_Stats.png   the same statistics as a chart

WHAT IS MEASURED (horizontal EPSG:6543 US ft, elevations ft NAVD88)
    Stream miles    studied: FIS station lines inside the basin
                    mapped:  main-tier length (kriging SD <= 2 ft) from each v5 run's Path_Summary.csv
    HWM count       all marks by Watershed; marks stationed on their own studied stream; marks used in v5
    HWM density     marks used in v5 / mapped mile, and marks on their own stream / studied mile
    Elevation       every DEM cell in the North Carolina part of the basin
    Slope           FIS 1% water-surface slope of 1-mile reaches (line fit; at least 3 cross-sections spanning
                    half a mile; reservoir pools under 0.5 ft/mi are left out)
    Drainage area   every 100 ft along the studied streams, largest grid value within 250 ft. The grids carry a
                    negative sign where water enters from beyond the DEM; those values are lower bounds, and
                    drainage_lower_bound_share gives their share.
Quantile columns are _min, _p05, _p25, _p50, _p75, _p95, _max.
"""
import os as _os; _ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."] * 4)).replace("\\", "/"); REL51 = _os.environ.get("HELENE_RELEASE_REL", "v5.2"); T25 = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Inputs/v5.1_Sources/terrain_2025"; PIT = _os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/") + "/Results/" + REL51 + "/_Working/dem"
import csv
import glob
import os
import sys
from collections import Counter, defaultdict

import numpy as np
from osgeo import gdal, ogr
from qgis.core import QgsApplication, QgsPointXY, QgsGeometry, QgsVectorLayer

gdal.UseExceptions()
ogr.UseExceptions()

# ---------------------------------------------------------------- settings
ROOT = os.environ.get("HELENE_DATA_ROOT", _ROOT).replace("\\", "/").rstrip("/")
FIGURES = ROOT + "/Results/" + REL51 + "/Figures"
OUT_DIR = FIGURES + "/Figure3_BasinSummary/summary"
BASINS = FIGURES + "/Figure2_StudyArea/data/basins.gpkg"      # field "basin"; swap in HUC8 polygons here if wanted
DEM = FIGURES + "/Figure2_StudyArea/data/dem200.tif"          # 200-ft DEM covering all basins
HWM_DB = ROOT + "/Inputs/HWM/Helene_HWM.gpkg"                 # layers hwm, station_lines, xs
FB = REL51 + "/FrenchBroad"
PRODUCTS = {                                                  # name in HWM_DB -> folder in Results
    "French Broad": FB,
    "French Broad (Haywood tributaries)": FB,
    "Nolichucky": REL51 + "/Nolichucky",
    "Watauga/Elk": REL51 + "/WataugaElk",
    "Pigeon": REL51 + "/Pigeon",
    "Tuckasegee/Oconaluftee": REL51 + "/TuckasegeeOconaluftee",
    "Little Tennessee (Franklin)": REL51 + "/LittleTennessee",
}
FT_PER_MI = 5280.0
SAMPLE_FT = 100          # spacing of the drainage-area samples
SNAP_CELLS = 2           # 5 x 5 window of 100-ft cells = within 250 ft
REACH_FT = 5280          # reach length for slope
MIN_REACH_FT, MIN_SECTIONS, POOL_SLOPE = 2640, 3, 0.5
QUANTILES = [("min", 0), ("p05", 5), ("p25", 25), ("p50", 50), ("p75", 75), ("p95", 95), ("max", 100)]

sys.path.insert(0, FIGURES)
from basin_style import COLOR, ORDER, key  # noqa: E402  (the paper's basin order, colors and name matching)


# ---------------------------------------------------------------- helpers
def layer(path, name=None):
    lyr = QgsVectorLayer(path + (f"|layername={name}" if name else ""), name or "layer", "ogr")
    if not lyr.isValid():
        raise RuntimeError(f"Cannot open {path} {name or ''}")
    return lyr


def is_number(v):
    """False for None and for QGIS NULL."""
    return isinstance(v, (int, float))


def results(product):
    return f"{ROOT}/Results/{PRODUCTS[product]}"


class BasinGrid:
    """The basins burned onto the DEM grid: quick basin lookup for points, and elevation cells per basin."""

    def __init__(self):
        dem = gdal.Open(DEM)
        self.gt, self.z = dem.GetGeoTransform(), dem.ReadAsArray()
        self.nodata = dem.GetRasterBand(1).GetNoDataValue()
        self.geom = {}
        src = ogr.GetDriverByName("MEM").CreateDataSource("")
        burn = src.CreateLayer("b", dem.GetSpatialRef(), ogr.wkbMultiPolygon)
        burn.CreateField(ogr.FieldDefn("id", ogr.OFTInteger))
        for f in layer(BASINS).getFeatures():
            b = key(f["basin"])
            self.geom[b] = QgsGeometry(f.geometry())
            o = ogr.Feature(burn.GetLayerDefn())
            o.SetField("id", ORDER.index(b) + 1)
            o.SetGeometry(ogr.CreateGeometryFromWkb(bytes(f.geometry().asWkb())))
            burn.CreateFeature(o)
        mask = gdal.GetDriverByName("MEM").Create("", dem.RasterXSize, dem.RasterYSize, 1, gdal.GDT_Byte)
        mask.SetGeoTransform(self.gt)
        mask.SetProjection(dem.GetProjection())
        gdal.RasterizeLayer(mask, [1], burn, options=["ATTRIBUTE=id"])
        self.id = mask.ReadAsArray()

    def at(self, x, y):
        """Basin name at a point, or None outside the six basins."""
        c, r = int((x - self.gt[0]) / self.gt[1]), int((y - self.gt[3]) / self.gt[5])
        if not (0 <= r < self.id.shape[0] and 0 <= c < self.id.shape[1]):
            return None
        i = self.id[r, c]
        return ORDER[i - 1] if i else None

    def elevations(self, basin):
        return self.z[(self.id == ORDER.index(basin) + 1) & (self.z != self.nodata)]


# ---------------------------------------------------------------- measures
def read_streams():
    out = []
    for f in layer(HWM_DB, "station_lines").getFeatures():
        g = QgsGeometry(f.geometry())
        g.convertToSingleType()
        out.append(dict(product=f["product"], stream=f["fis_stream"], county=f["county"], geom=g, length=g.length()))
    return out


def studied_miles(streams, grid):
    miles = Counter()
    for s in streams:
        box = s["geom"].boundingBox()
        for b, poly in grid.geom.items():
            if poly.boundingBox().intersects(box):
                miles[b] += s["geom"].intersection(poly).length() / FT_PER_MI
    return miles


def drainage_areas(streams, grid):
    area, bounded = defaultdict(list), Counter()
    for product in PRODUCTS:
        ds = gdal.Open(results(product) + "/10_Input_Data/DrainageArea_100ft_sqmi.tif")
        gt, a = ds.GetGeoTransform(), ds.ReadAsArray()
        a[a == ds.GetRasterBand(1).GetNoDataValue()] = 0
        for s in (s for s in streams if s["product"] == product):
            for d in np.arange(min(SAMPLE_FT / 2, s["length"] / 2), s["length"], SAMPLE_FT):
                p = s["geom"].interpolate(float(d)).asPoint()
                b = grid.at(p.x(), p.y())
                if b is None:
                    continue
                c, r = int((p.x() - gt[0]) / gt[1]), int((p.y() - gt[3]) / gt[5])
                w = a[max(r - SNAP_CELLS, 0):r + SNAP_CELLS + 1, max(c - SNAP_CELLS, 0):c + SNAP_CELLS + 1].ravel()
                if w.size:
                    v = float(w[np.abs(w).argmax()])
                    area[b].append(abs(v))
                    bounded[b] += v < 0
    return area, {b: bounded[b] / len(area[b]) for b in area}


def reach_slopes(streams, grid):
    sections = defaultdict(list)
    for f in layer(HWM_DB, "xs").getFeatures():
        if is_number(f["WSEL1PCT"]) and f["WSEL1PCT"] > 0:
            sections[f["product"], f["WTR_NM"], f["county"]].append((QgsGeometry(f.geometry()), f["WSEL1PCT"]))
    slopes = defaultdict(list)
    for s in streams:
        line, box, pts = s["geom"], s["geom"].boundingBox(), []
        for xs, wse in sections[s["product"], s["stream"], s["county"]]:
            if xs.boundingBox().intersects(box) and xs.intersects(line):
                cross = next(xs.intersection(line).vertices())
                pts.append((line.lineLocatePoint(QgsGeometry.fromPointXY(QgsPointXY(cross))), wse))
        if len(pts) < MIN_SECTIONS:
            continue
        pts = np.array(sorted(pts))
        reach = (pts[:, 0] // REACH_FT).astype(int)
        for k in np.unique(reach):
            d, w = pts[reach == k].T
            if len(d) < MIN_SECTIONS or np.ptp(d) < MIN_REACH_FT:
                continue
            mid = line.interpolate(float(d.mean())).asPoint()
            b, slope = grid.at(mid.x(), mid.y()), abs(np.polyfit(d, w, 1)[0]) * FT_PER_MI
            if b and slope >= POOL_SLOPE:
                slopes[b].append(slope)
    return slopes


def mapped_miles(grid):
    """Mapped miles and marks used. Each flow path goes to the basin holding most of the centerline of that name."""
    miles, used = Counter(), Counter()
    for product in (p for p in PRODUCTS if "Haywood" not in p):      # one French Broad run
        where = defaultdict(Counter)
        for f in layer(glob.glob(results(product) + "/10_Input_Data/*Stream_Centerlines.gpkg")[0]).getFeatures():
            g = f.geometry()
            p = g.interpolate(g.length() / 2).asPoint()
            where[str(f["SEGNAME"]).lower()][grid.at(p.x(), p.y())] += g.length()
        with open(results(product) + "/05_Tables/Path_Summary.csv", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                c = where.get(r["stream_name"].lower())
                b = c.most_common(1)[0][0] if c else key(product)
                if b:
                    miles[b] += float(r["mapped_ft"]) / FT_PER_MI
                    used[b] += int(r["n_hwm_used"])
    return miles, used


def mark_counts():
    total, on_stream, residual = Counter(), Counter(), defaultdict(list)
    for f in layer(HWM_DB, "hwm").getFeatures():
        b = key(f["Watershed"])
        total[b] += 1
        if f["stn_status"] == "ok":
            on_stream[b] += 1
            residual[b].append(f["hwm_minus_fis_1pct_ft"])
    return total, on_stream, residual


# ---------------------------------------------------------------- output
def quantiles(prefix, values, digits):
    return {f"{prefix}_{n}": round(float(np.percentile(values, q)), digits) for n, q in QUANTILES}


def plot(rows, path):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig = Figure(figsize=(11, 6.2), facecolor="white", layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots(2, 3, sharey=True).ravel()
    y = np.arange(len(rows))[::-1]
    colors = [COLOR[r["basin"]] for r in rows]

    def bars(a, col, fmt, title):
        v = [r[col] for r in rows]
        a.barh(y, v, height=.55, color=colors, edgecolor="#1c1c1c", linewidth=.6)
        for yy, t in zip(y, v):
            a.annotate(format(t, fmt), (t, yy), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8)
        a.set_xlim(0, max(v) * 1.18)
        a.set_title(title, fontsize=9.5, fontweight="bold", loc="left")

    def boxes(a, prefix, title, log):
        st = [dict(whislo=r[prefix + "_p05"], q1=r[prefix + "_p25"], med=r[prefix + "_p50"], q3=r[prefix + "_p75"], whishi=r[prefix + "_p95"], fliers=[]) for r in rows]
        bp = a.bxp(st, positions=y, vert=False, widths=.5, patch_artist=True, showfliers=False, medianprops=dict(color="#1c1c1c", linewidth=1.8), manage_ticks=False)
        for p, c in zip(bp["boxes"], colors):
            p.set(facecolor=c, edgecolor="#1c1c1c", linewidth=.6)
        if log:
            a.set_xscale("log")
            a.xaxis.set_major_formatter(lambda v, _: f"{v:g}")
        a.set_title(title, fontsize=9.5, fontweight="bold", loc="left")

    bars(ax[0], "stream_mi_studied", ".0f", "Studied stream miles")
    bars(ax[1], "hwm_total", "d", "High-water marks (all)")
    bars(ax[2], "hwm_used_per_mapped_mi", ".1f", "Marks used per mapped mile")
    boxes(ax[3], "elev_ft", "Elevation (ft NAVD88)", False)
    boxes(ax[4], "slope_ft_per_mi", "FIS 1% reach slope (ft/mi)", True)
    boxes(ax[5], "drainage_sqmi", "Drainage area along streams (mi\u00b2)", True)
    for a in ax:
        a.set_yticks(y, [r["basin"] for r in rows])
        a.tick_params(labelsize=8, length=2)
        a.grid(axis="x", color="#e3e3e3", linewidth=.6)
        a.set_axisbelow(True)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
    fig.supxlabel("Lower row: box = middle 50%, line = median, whiskers = 5th to 95th percentile", fontsize=8)
    fig.savefig(path, dpi=200)


def main():
    grid = BasinGrid()
    streams = read_streams()
    studied = studied_miles(streams, grid)
    drainage, bounded = drainage_areas(streams, grid)
    slopes = reach_slopes(streams, grid)
    mapped, used = mapped_miles(grid)
    total, on_stream, residual = mark_counts()
    rows = []
    for b in ORDER:
        elev = grid.elevations(b)
        rows.append({
            "basin": b, "area_sqmi": round(grid.geom[b].area() / FT_PER_MI ** 2, 1),
            "stream_mi_studied": round(studied[b], 1), "stream_mi_mapped": round(mapped[b], 1),
            "hwm_total": total[b], "hwm_on_studied_stream": on_stream[b], "hwm_used_v5": used[b],
            "hwm_used_per_mapped_mi": round(used[b] / mapped[b], 2), "hwm_on_stream_per_studied_mi": round(on_stream[b] / studied[b], 2),
            **quantiles("elev_ft", elev, 0), "elev_range_ft": round(float(np.ptp(elev))),
            "slope_n_reaches": len(slopes[b]), **quantiles("slope_ft_per_mi", slopes[b], 1),
            "drainage_n_points": len(drainage[b]), **quantiles("drainage_sqmi", drainage[b], 2), "drainage_lower_bound_share": round(bounded[b], 3),
            "hwm_minus_fis1pct_ft_p50": round(float(np.median(residual[b])), 1),
        })
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(OUT_DIR + "/Basin_Summary_Stats.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    plot(rows, OUT_DIR + "/Basin_Summary_Stats.png")
    for name in rows[0]:
        print(f"{name:30s}" + "".join(f"{str(r[name]):>18s}" for r in rows))
    print("Saved to", OUT_DIR)


if QgsApplication.instance() is None:      # command line: start QGIS without its window
    _app = QgsApplication([], False)
    _app.initQgis()
    main()
    _app.exitQgis()
else:                                      # QGIS Python console
    main()
