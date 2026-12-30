# Builds one final v5.2 basin folder from its two finished runs. Usage: make_product.py <basin>
import release_config as C51
import csv, json, os, shutil, subprocess, sys
REPO = C51.REPO; W = C51.W; B = os.path.dirname(W); b = sys.argv[1]
NAME = {"FrenchBroad": "French Broad", "Nolichucky": "Nolichucky", "Pigeon": "Pigeon", "TuckasegeeOconaluftee": "Tuckasegee/Oconaluftee", "WataugaElk": "Watauga/Elk", "LittleTennessee": "Little Tennessee (Franklin)"}[b]
std, low = rf"{W}\runs\{b}_t5_standard", rf"{W}\runs\{b}_t5_lowconf"
for p in (std, low): assert os.path.isfile(p + r"\RUN_COMPLETE.json"), p + " is not finished"
sig = json.load(open(std + r"\run_signature.json")); out = rf"{B}\{b}"
j = dict(basin=NAME, version="v5.2", run_dir=std, lowconf_run_dir=low, kriging_script=REPO + r"\Helene_WSE_Kriging_v5.py", stream_source=C51.current(sig["stream"]), stream_gpkg=f"{b}_Stream_Centerlines.gpkg",
         scripts=[REPO + r"\Helene_WSE_Run_Basin.py", REPO + r"\Helene_Results_Manager.py", os.path.join(C51.CODE, "run_basin.py")], results_root=B, product_name=b, report_dir="",
         label=f"{NAME} (v5.2, 2026-12-29)", carry_files=[rf"{W}\inputs\DrainageArea_{b}.tif"], method_docs=[])
p = rf"{W}\inputs\product_{b}.json"; json.dump(j, open(p, "w"), indent=1)
r = subprocess.run([sys.executable, "-W", "ignore", REPO + r"\Helene_Results_Manager.py"], env=dict(os.environ, HELENE_BASIN_JSON=p), capture_output=True, text=True, encoding="utf-8", errors="replace"); print(r.stdout[-1500:])
assert os.path.isfile(out + r"\README.md"), r.stderr[-1500:]
for f in ("XS_Review.csv",):
    if os.path.isfile(rf"{std}\{f}"): shutil.copy2(rf"{std}\{f}", rf"{out}\05_Tables\{f}")
shutil.copy2(B + r"\_Decisions\Decisions_v5.2.csv", out + r"\05_Tables\Decisions_v5.2.csv")
# the grid of watershed area keeps the file name that other scripts expect
a = rf"{out}\10_Input_Data\DrainageArea_{b}.tif"
if os.path.isfile(a): os.replace(a, out + r"\10_Input_Data\DrainageArea_100ft_sqmi.tif")
m = {"FrenchBroad": W + r"\masks\FrenchBroad\10_Input_Data\Masks", "Nolichucky": (C51.V5PRODUCTS + r"\Nolichucky_HeleneWSE_v5_20261114\10_Input_Data\Masks")}.get(b)
if m and os.path.isdir(m): shutil.copytree(m, out + r"\10_Input_Data\Masks", dirs_exist_ok=True)
print("finished", b, "masks", m); sys.stdout.flush(); os._exit(0)
