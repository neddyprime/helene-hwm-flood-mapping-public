# Runs one basin with the v5.2 code. Usage: run_basin.py <basin> <variant> <standard|lowconf|profiles>
#   t0  v5 method on the v5.2 inputs' terrain (reference)     t1  + watershed-area grids corrected (and Hominy Creek joined)
#   t2  + eight cross-sections left out                       t3  + reviewed marks (left out, or moved to creeks with no flood study)
#   t4  + mark accuracy as a 95% interval, one SD for Poor and Very Poor  = v5.2
# Writes only to ..\runs\<basin>_<variant>_<tier>. An extra argument "key=value" overrides a setting and is added to the folder name.
# t5 uses the variograms fitted before the backwater correction of 2026-12-29 (inputs\Variogram_<basin>.json), so that only the backwater and the reviewed marks change.
import release_config as C51
import csv, json, os, sys
REPO = C51.REPO; sys.path.insert(0, REPO)
import Helene_WSE_Run_Basin as RB
from qgis.core import QgsVectorLayer, QgsRasterLayer
W = C51.W; TMP = W + r"\temp_code"; os.makedirs(TMP, exist_ok=True); B = os.path.dirname(W)
basin, var, tier = sys.argv[1:4]; step = int(var[1]); extra = dict(a.split("=", 1) for a in sys.argv[4:]); shard = extra.pop("shard", ""); refit = tier == "profiles" and extra.get("refit") == "1"   # refit=1: fit the variograms again instead of reading inputs\Variogram_<basin>.json
R = C51.V5PRODUCTS; V = C51.V5RUNS; I = C51.INPUTS; RAW = C51.RAW
PH = C51.terrain_2025(); NM = V + r"\NorthernMountains\_dem\dem03_tiles\dem03_gaps.vrt"; WATC = RAW + r"\DEM\County_3ft\Watauga_QL1_2025_03ft_CountywideRaster.tif"
HWM = RAW + r"\HWM\HWM_StatePlane.shp"; G = lambda c: RAW + rf"\FIS_FIRM\Effective\NCFlood_Effective_{c}_GDB.gdb|layername=V_E_STRUC"
def firm(n): p = rf"{V}\{n}\inputs\{n}_FIRM.gpkg|layername="; return dict(stream=p + "streams", xs=p + "xs", struct=[p + "structures"])
HAY = V + r"\Haywood_FrenchBroadTribs"; FBI = W + r"\inputs\FrenchBroad_FIS.gpkg|layername="; FBC = ("Buncombe", "Henderson", "Madison", "Transylvania")
C = {"FrenchBroad": dict(prod="FrenchBroad_HeleneWSE_v5_20261112", stream=FBI + "streams", xs=FBI + "xs", struct=[G(c) for c in FBC] + [HAY + r"\inputs\Haywood_FrenchBroadTribs_FIRM.gpkg|layername=structures"],
                         dems=PH["FB"] + [W + r"\dem\Buncombe_2025_pit_patch.tif", HAY + r"\_dem\dem03_tiles\dem03_gaps.vrt"], fit=True),
     "Nolichucky": dict(prod="Nolichucky_HeleneWSE_v5_20261114", dems=[WATC, NM], fit=True, **firm("Nolichucky")),
     "Pigeon": dict(prod="Pigeon_HeleneWSE_v5_20261114", dems=[V + r"\Pigeon\_dem\dem03_tiles\dem03_gaps.vrt"], fit=True, **firm("Pigeon")),
     "TuckasegeeOconaluftee": dict(prod="TuckasegeeOconaluftee_HeleneWSE_v5_20261114", dems=PH["TUCK"], fit=True, **firm("TuckasegeeOconaluftee")),
     "WataugaElk": dict(prod="WataugaElk_HeleneWSE_v5_20261114", dems=[WATC, NM, C51.SRC + r"\watauga_gap\terrain_gap.vrt"], fit=False, **firm("WataugaElk")),
     "LittleTennessee": dict(prod="LittleTennessee_Franklin_HeleneWSE_v5_20261113", dems=PH["LTR"], fit=False, hwm=I + r"\LittleTennessee\LTR_HWM.gpkg|layername=hwm_stateplane",
                             stream=I + r"\LittleTennessee\LTR_Str.gpkg|layername=ltr_str", xs=I + r"\LittleTennessee\LTR_XS.gpkg|layername=ltr_xs__v_e_hydracrosssection", struct=[G("Macon")])}[basin]
sig = json.load(open(rf"{R}\{C['prod']}\05_Tables\run_signature.json")); L = lambda s, n: QgsVectorLayer(s, n, "ogr")
da5 = {"FrenchBroad": R + r"\FrenchBroad_HeleneWSE_v5_20261112\10_Input_Data", "LittleTennessee": V + r"\LittleTennessee_Franklin"}.get(basin, rf"{V}\{basin}") + r"\DrainageArea_100ft_sqmi.tif"
# Watauga/Elk and the Little Tennessee have too few marks for their own fit and borrow the French Broad model: v5's for t0 to t2, then v5.2's
model = RB.BORROW_MODEL if step < 3 else rf"{W}\runs\FrenchBroad_{var}_profiles" + "".join(f"_{k}-{v}" for k, v in extra.items()) + r"\Variogram_Model.json"
out = rf"{W}\runs\{basin}_{var}_{tier}" + "".join(f"_{k}-{v}" for k, v in extra.items())
base = dict(stream=L(C["stream"], "streams"), xs=L(C["xs"], "xs"), hwm=L(C.get("hwm", HWM), "hwm"), structures=[L(s, "structures") for s in C["struct"]], dems=[QgsRasterLayer(p, os.path.basename(p)) for p in C["dems"]],
            template="$segname_$objectid", variogram_file=(rf"{W}\inputs\Variogram_{basin}.json" if step == 5 and not refit else "") if C["fit"] else model, borrow_calibrate=0 if C["fit"] and step == 5 and not refit else 1, drainage_area=da5 if step < 1 else rf"{W}\inputs\DrainageArea_{basin}.tif", fallback_variogram_file=RB.BORROW_MODEL)
for l in [base["stream"], base["xs"], base["hwm"], *base["structures"], *base["dems"]]: assert l.isValid(), l.source()
assert basin == "FrenchBroad" or (base["stream"].featureCount(), base["xs"].featureCount(), base["hwm"].featureCount()) == (sig["n_stream"], sig["n_xs"], sig["n_hwm"]), "inputs differ from v5"
if not C["fit"]: assert os.path.isfile(model), model
base.update({k: float(sig["params"][k]) for k in RB.PA_ADOPT}); base["krige_k"] = int(base["krige_k"])
if step >= 2:                                 # t2 uses only the cross-section decisions
    d = B + r"\_Decisions\Decisions_v5.2.csv"
    if step == 2 or basin == "LittleTennessee":
        d2 = W + rf"\inputs\Decisions_{'xs_only' if step == 2 else 'none'}_{basin}.csv"; q = list(csv.DictReader(open(d, encoding="utf-8-sig")))
        with open(d2, "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(q[0])); w.writeheader(); w.writerows([r for r in q if r["kind"] == "xs"])
        d = d2
    base.update(decisions_file=d, xs_screen_ft=1000.0)
if step == 6:                                 # t6: v5.2 with only the decisions the author has confirmed; the v5 outlier rule stays on
    d6 = W + rf"\inputs\Decisions_confirmed_only_{basin}.csv"; q = list(csv.DictReader(open(B + r"\_Decisions\Decisions_v5.2.csv", encoding="utf-8-sig")))
    with open(d6, "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(q[0])); w.writeheader(); w.writerows([r if (r["decided_by"] == "Author, 2026-12-29") else dict(r, decision="keep") for r in q if r["kind"] == "xs" or ((r["decided_by"] == "Author, 2026-12-29") and basin != "LittleTennessee")])  # proposed cross-sections stay in use
    base["decisions_file"] = d6
if step >= 4: base["sigma_set"] = "v5.1"
if step == 5: base["auto_exclude"] = 0      # t5: outliers are flagged; the 13 v5 outliers and 11 more cross-sections are in the decisions file
base["fill_strips"] = 1
for k, v in extra.items():
    if k == "refit": continue
    if k == "holdout": base["holdout_file"] = W + rf"\holdout\{v}_{basin}.txt"; continue
    if k == "poor": RB.POOR = float(v)
    else: base[k] = float(v)
if "poor" in extra:                           # trial SD for Poor and Very Poor
    src = open(RB.KRIGING, encoding="utf-8").read(); a = '"poor": 1.0, "very poor": 1.0}'; assert src.count(a) == 1
    RB.KRIGING = rf"{TMP}\_trial_{basin}_{extra['poor']}.py"; open(RB.KRIGING, "w", encoding="utf-8").write(src.replace(a, f'"poor": {extra["poor"]}, "very poor": {extra["poor"]}}}'))
if shard and shard != "merge":                # shard=i/n maps every n-th piece in its own process; shard=merge joins them
    i_, n_ = map(int, shard.split("/")); src = open(RB.KRIGING, encoding="utf-8").read()
    a_ = "    for k, pc in enumerate(pieces):\n"; b_ = "    # ---- Run grids (tiled past the size limit)"; assert src.count(a_) == 1 and src.count(b_) == 1
    src = src.replace(a_, a_ + f"        if k % {n_} != {i_}: continue\n").replace(b_, "    print('SHARD DONE'); return CONTEXT\n" + b_)
    if i_:                                    # only the first process writes the tables and plots
        m_ = 'if __name__ in ("__main__", "__console__"):'; assert src.count(m_) == 1
        src = src.replace(m_, "write_csv = write_points_gpkg = lambda *a, **k: None\nplot_profile = lambda *a, **k: 0\n\n\n" + m_)
    RB.KRIGING = rf"{TMP}\_shard_{basin}_{tier}_{i_}of{n_}.py"; open(RB.KRIGING, "w", encoding="utf-8").write(src)
print(basin, var, tier, out, shard, flush=True)
RB.run_v5(base, out, "lowconf" if tier == "lowconf" else "standard", tier == "profiles"); sys.stdout.flush(); os._exit(0)
