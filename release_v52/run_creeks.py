# Creeks with no flood study, v5.2. Usage: run_creeks.py <NOL|PIG|FB|WAT|TUC> <prof|map> [auto=1] [code=<kriging script>]
# Channel lines, mark rules and stage model: NonFIS_Creeks_Traced_20261228. Variogram: size-matched exponential model. SD limit 3 ft.
import release_config as C51
import csv, json, os, sys
REPO = C51.REPO; sys.path.insert(0, REPO)
N = C51.SRC + r"\creeks"; sys.path.insert(1, os.path.join(C51.CODE, "creeks"))
import Helene_WSE_Run_Basin as RB
from basins import cfg
from qgis.core import QgsVectorLayer, QgsRasterLayer
from osgeo import ogr
W = C51.W; B = os.path.dirname(W); key, mode = sys.argv[1:3]; X = dict(a.split("=", 1) for a in sys.argv[3:])
C = cfg(key); K = C["W"]; name = C["v"]; sig = json.load(open(C["run"] + r"\05_Tables\run_signature.json"))
if "code" in X: RB.KRIGING = X["code"]
def V(p, n): return QgsVectorLayer(p if p.lower().endswith(".shp") else f"{p}|layername={n}", n, "ogr")
d = ogr.Open(K + r"\NonFIS_inputs.gpkg"); L = d.GetLayerByName("streams"); L.SetAttributeFilter("source = 'FIS'"); nfis = L.GetFeatureCount(); d = None
assert nfis == sig["n_stream"], "stream count differs from v5"
PH = C51.terrain_2025(); T = K + r"\terrain_nonfis.vrt"
# later rasters win: the 2025 terrain comes last
dems = {"FB": ([T] if os.path.isfile(T) else []) + PH["FB"] + [W + r"\dem\Buncombe_2025_pit_patch.tif"], "TUC": [T] + PH["TUCK"]}.get(key) or C["dems"] + [T]
xs = (W + r"\inputs\FrenchBroad_FIS.gpkg", "xs") if key == "FB" else C["xs"]
# decisions: the same file, without the "other creek" rows, because those marks belong to this layer
q = list(csv.DictReader(open(B + r"\_Decisions\Decisions_v5.2.csv", encoding="utf-8-sig"))); D = W + rf"\inputs\Decisions_creeks_{key}.csv"
with open(D, "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(q[0])); w.writeheader(); w.writerows([r for r in q if r["decision"] != "other creek"] + list(csv.DictReader(open(B + r"\_Decisions\Decisions_creeks_v5.2.csv", encoding="utf-8-sig"))))
base = dict(stream=V(K + r"\NonFIS_inputs.gpkg", "streams"), xs=V(*xs), hwm=QgsVectorLayer((C51.RAW + r"\HWM\HWM_StatePlane.shp"), "hwm", "ogr"), structures=[V(*s) for s in C["structures"]],
            dems=[QgsRasterLayer(p, os.path.basename(p)) for p in dems], template="$segname_$objectid", variogram_file=N + r"\variogram\lid_vario.json" if "code" not in X else W + r"\inputs\Variogram_creeks.json", borrow_calibrate=0,
            drainage_area=W + rf"\inputs\DrainageArea_{name}.tif", fallback_variogram_file=RB.BORROW_MODEL)
vm = json.load(open(N + r"\variogram\lid_vario.json")); vm["model"] = "exponential"; vm["fitted_on"] = "524 marks on studied streams treated as unstudied, weighted to the creek sizes"
json.dump(vm, open(W + rf"\inputs\Variogram_creeks_{key}.json", "w"), indent=1); base["variogram_file"] = W + rf"\inputs\Variogram_creeks_{key}.json"
base.update({k: float(x) for k, x in sig["params"].items() if k in RB.PA_ADOPT}); base["krige_k"] = int(base["krige_k"])
base.update(hwm_rule=json.load(open(K + r"\hwm_rule.json")), n_fis_segments=nfis, thalweg_smooth_ft=300.0, dem_floor_ft=5.0, nofis_reach=[200.0, 0.2, 150.0, 600.0], stage_model=(C51.SRC + r"\stage_models" + r"\Stage_Model_all.json"),
            sigma_set="v5.1", decisions_file=D, xs_screen_ft=1000.0, auto_exclude=int(X.get("auto", 0)), sd_max=3.0, lateral=0)
if mode == "map": base["only_segments"] = json.load(open(K + r"\segments_nonfis.json"))
for l in [base["stream"], base["xs"], base["hwm"], *base["structures"], *base["dems"]]: assert l.isValid(), l.source()
out = W + rf"\runs\Creeks_{key}_{mode}" + (f"_auto{X['auto']}" if "auto" in X else "") + X.get("suffix", ""); print(key, mode, out, dems, flush=True)
RB.run_v5(base, out, "standard", mode != "map"); sys.stdout.flush(); os._exit(0)
