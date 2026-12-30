r"""
Helene_Pit_Mask.py -- delineates a closed terrain depression (e.g. an open-pit quarry) from the bare-earth
DEM and writes it as a mask polygon that can be overlain on the depth grids.

Where a flood surface reaches a quarry pit, depth = WSE - DEM measures down to the pit floor (hundreds of
feet), which is a terrain artefact, not flood depth. The pit is found from the DEM alone:
  1. the county DEMs are averaged to MASK_RES ft in a box around SEED (lat, lon);
  2. depressions are filled (priority flood from the box edge);
  3. the pit = the connected area deeper than MIN_DEPTH_FT below its spill level that contains SEED.
Output: <product>\10_Input_Data\Masks\<NAME>.gpkg (EPSG:6543) and a matching .qml style
(red outline, light hatch), plus a report of the mapped depth inside and outside the mask.

Run with the QGIS Python:  <QGIS python> Helene_Pit_Mask.py [pit.json]
With no argument it makes the French Broad quarry mask. A pit.json sets any of:
  {"name": "...", "label": "...", "seed": [lat, lon], "product": "<product folder>", "dems": [...],
   "half_ft": 5000, "check": ["<depth .vrt or .tif>", ...]}
"""
import heapq, json, os, sys
import numpy as np
from osgeo import gdal, ogr, osr
gdal.UseExceptions(); ogr.UseExceptions()

NAME = "FrenchBroad_QuarryPit_Mask"
LABEL = "Quarry pit beside the French Broad River"
SEED = (35.53630, -82.67009)            # centre of the > 60 ft 'depth' cells in v4b and v4d
HALF_FT = 5000.0
MASK_RES = 6.0
MIN_DEPTH_FT = 5.0
BUFFER_FT = 30.0                        # covers the steep pit wall that the 6 ft averaged DEM pulls inside the rim
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import helene_paths as HP          # data and results folders (helene_settings.json)
PRODUCT = HP.results("FrenchBroad_HeleneWSE_v5_20261112")
DEMS = [HP.data("Raw", "DEM", "County_3ft", f"{c}_Ground_3ft.tif") for c in ("Buncombe", "Henderson", "Madison", "Transylvania")]
CHECK = [os.path.join(HP.results(f"{v}_20261112"), s)
         for v in ("draft/FrenchBroad_HeleneWSE_v4b", "draft/FrenchBroad_HeleneWSE_v4c",
                   "FrenchBroad_HeleneWSE_v5")   # v4d renamed _v5, v4b/v4c moved to draft (2026-11-14)
         for s in ("01_Depth/Depth_all_runs.vrt", "09_LowConfidence/01_Depth/Depth_LowConfidence_all_runs.vrt")]
if len(sys.argv) > 1:
    _c = json.load(open(sys.argv[1], encoding="utf-8-sig"))
    NAME = _c.get("name", NAME); LABEL = _c.get("label", LABEL)
    SEED = tuple(_c.get("seed", SEED)); PRODUCT = _c.get("product", PRODUCT)
    DEMS = _c.get("dems", DEMS); HALF_FT = float(_c.get("half_ft", HALF_FT))
    CHECK = _c.get("check", [os.path.join(PRODUCT, "01_Depth/Depth_all_runs.vrt"),
                             os.path.join(PRODUCT, "09_LowConfidence/01_Depth/Depth_LowConfidence_all_runs.vrt")])
OUT = os.path.join(PRODUCT, "10_Input_Data", "Masks")
os.makedirs(OUT, exist_ok=True)

sp = osr.SpatialReference(); sp.ImportFromEPSG(6543); sp.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
wg = osr.SpatialReference(); wg.ImportFromEPSG(4326); wg.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
sx, sy, _ = osr.CoordinateTransformation(wg, sp).TransformPoint(SEED[1], SEED[0])
vrt = gdal.BuildVRT("", DEMS)
ds = gdal.Warp("", vrt, format="MEM", outputBounds=[sx - HALF_FT, sy - HALF_FT, sx + HALF_FT, sy + HALF_FT],
               xRes=MASK_RES, yRes=MASK_RES, resampleAlg="average", dstNodata=-9999, outputType=gdal.GDT_Float32)
dem = ds.GetRasterBand(1).ReadAsArray().astype(np.float64)
gt = ds.GetGeoTransform()
dem[dem <= -9000] = np.nan
R, C = dem.shape

# Priority-flood depression filling (Barnes et al. 2014), seeded from the box edge.
fill = np.where(np.isfinite(dem), dem, -1e9)
done = np.zeros(dem.shape, bool)
pq = []
for r in range(R):
    for c in (0, C - 1):
        heapq.heappush(pq, (fill[r, c], r, c)); done[r, c] = True
for c in range(1, C - 1):
    for r in (0, R - 1):
        heapq.heappush(pq, (fill[r, c], r, c)); done[r, c] = True
nb = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
while pq:
    z, r, c = heapq.heappop(pq)
    for dr, dc in nb:
        rr, cc = r + dr, c + dc
        if 0 <= rr < R and 0 <= cc < C and not done[rr, cc]:
            done[rr, cc] = True
            if fill[rr, cc] < z:
                fill[rr, cc] = z
            heapq.heappush(pq, (fill[rr, cc], rr, cc))
depth = np.where(np.isfinite(dem), fill - dem, 0.0)

from scipy import ndimage
lab, n = ndimage.label(depth > MIN_DEPTH_FT, structure=np.ones((3, 3)))
r0, c0 = int((gt[3] - sy) / MASK_RES), int((sx - gt[0]) / MASK_RES)
win = lab[r0 - 30:r0 + 31, c0 - 30:c0 + 31]                  # the seed may sit on a bench: take the
ids, cnt = np.unique(win[win > 0], return_counts=True)       # deepest region within 180 ft of it
pit_id = max(ids, key=lambda i: depth[lab == i].max())
pit = ndimage.binary_fill_holes(lab == pit_id)
spill = float(np.nanmax(fill[pit]))
floor = float(np.nanmin(dem[pit]))
area_ac = pit.sum() * MASK_RES ** 2 / 43560

# Polygonize, keep the pit polygon, simplify slightly (1 cell).
mem = gdal.GetDriverByName("MEM").Create("", C, R, 1, gdal.GDT_Byte)
mem.SetGeoTransform(gt); mem.SetProjection(sp.ExportToWkt())
mem.GetRasterBand(1).WriteArray(pit.astype(np.uint8))
gpkg = os.path.join(OUT, NAME + ".gpkg")
if os.path.exists(gpkg):
    os.remove(gpkg)
o = ogr.GetDriverByName("GPKG").CreateDataSource(gpkg)
tmp_ds = ogr.GetDriverByName("MEM").CreateDataSource("t")     # keep a reference (else the layer is freed)
tmp = tmp_ds.CreateLayer("t", sp, ogr.wkbPolygon)
tmp.CreateField(ogr.FieldDefn("v", ogr.OFTInteger))
gdal.Polygonize(mem.GetRasterBand(1), mem.GetRasterBand(1), tmp, 0)
geom = ogr.Geometry(ogr.wkbMultiPolygon)
for f in tmp:
    if f.GetField("v") == 1:
        geom.AddGeometry(f.GetGeometryRef().Clone())
geom = geom.UnionCascaded().Buffer(BUFFER_FT).SimplifyPreserveTopology(MASK_RES)
lyr = o.CreateLayer("pit_mask", sp, ogr.wkbMultiPolygon)
for nm, tp in (("name", ogr.OFTString), ("reason", ogr.OFTString), ("spill_elev_ft", ogr.OFTReal),
               ("floor_elev_ft", ogr.OFTReal), ("pit_depth_ft", ogr.OFTReal), ("area_ac", ogr.OFTReal),
               ("method", ogr.OFTString)):
    lyr.CreateField(ogr.FieldDefn(nm, tp))
f = ogr.Feature(lyr.GetLayerDefn())
f.SetField("name", LABEL)
f.SetField("reason", "Open pit (quarry / mine): DEM floor far below the surrounding ground; mapped 'depth' here is the pit, "
                     "not Helene flood depth. Exclude from depth statistics.")
f.SetField("spill_elev_ft", round(spill, 1)); f.SetField("floor_elev_ft", round(floor, 1))
f.SetField("pit_depth_ft", round(spill - floor, 1)); f.SetField("area_ac", round(geom.GetArea() / 43560, 1))
f.SetField("method", f"Closed depression > {MIN_DEPTH_FT:g} ft below spill level, priority-flood fill of the "
                     f"3 ft DEMs averaged to {MASK_RES:g} ft, buffered {BUFFER_FT:g} ft to cover the pit wall (Helene_Pit_Mask.py)")
f.SetGeometry(ogr.ForceToMultiPolygon(geom))
lyr.CreateFeature(f)
o = None
with open(os.path.join(OUT, NAME + ".qml"), "w", encoding="utf-8") as fh:
    fh.write("""<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>
<qgis version="3.44" styleCategories="Symbology">
 <renderer-v2 type="singleSymbol" symbollevels="0" enableorderby="0" forceraster="0">
  <symbols>
   <symbol type="fill" name="0" alpha="1" clip_to_extent="1" force_rhr="0">
    <layer class="LinePatternFill" enabled="1" locked="0" pass="0">
     <Option type="Map">
      <Option type="QString" name="angle" value="45"/>
      <Option type="QString" name="distance" value="2.5"/>
      <Option type="QString" name="distance_unit" value="MM"/>
      <Option type="QString" name="line_width" value="0.3"/>
      <Option type="QString" name="color" value="214,40,40,160"/>
     </Option>
    </layer>
    <layer class="SimpleLine" enabled="1" locked="0" pass="0">
     <Option type="Map">
      <Option type="QString" name="line_color" value="214,40,40,255"/>
      <Option type="QString" name="line_width" value="0.8"/>
      <Option type="QString" name="line_width_unit" value="MM"/>
     </Option>
    </layer>
   </symbol>
  </symbols>
 </renderer-v2>
</qgis>
""")
print(f"pit: {area_ac:.1f} ac ({geom.GetArea() / 43560:.1f} ac with the {BUFFER_FT:g} ft buffer), spill {spill:.0f} ft, floor {floor:.0f} ft (pit {spill - floor:.0f} ft deep)")
print(f"mask: {gpkg} (+ .qml)")

# ---- check against the mapped depth grids (main + LowConfidence, every version present) ----
mask_ds = gdal.Rasterize("", gpkg, format="MEM", outputBounds=[sx - HALF_FT, sy - HALF_FT, sx + HALF_FT, sy + HALF_FT],
                         xRes=MASK_RES, yRes=MASK_RES, burnValues=[1], outputType=gdal.GDT_Byte)
pit = mask_ds.GetRasterBand(1).ReadAsArray() > 0          # the mask as written (buffered)
for p in CHECK:
    if not os.path.isfile(p):
        continue
    v = next((s for s in p.split(os.sep) if "_HeleneWSE_" in s), "")
    dds = gdal.Warp("", p, format="MEM", outputBounds=[sx - HALF_FT, sy - HALF_FT, sx + HALF_FT, sy + HALF_FT],
                    xRes=MASK_RES, yRes=MASK_RES, resampleAlg="max", dstNodata=-9999)
    d = dds.GetRasterBand(1).ReadAsArray()
    dds = None
    wet = d > -9000
    inside = wet & pit
    outside = wet & ~pit
    print(f"  {v} {os.path.basename(p)}: inside mask {inside.sum() * MASK_RES ** 2 / 43560:5.1f} ac, max "
          f"{(d[inside].max() if inside.any() else 0):5.0f} ft | outside (same box) max "
          f"{(d[outside].max() if outside.any() else 0):4.0f} ft")
sys.stdout.flush()
os._exit(0)
