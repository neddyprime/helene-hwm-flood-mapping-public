r"""
run_all.py -- makes the whole version 5.2 release, from the prepared inputs to the maps, tables, figures, QGIS projects
and flood profiles. See RUN_GUIDE.md in this folder.

    python-qgis-ltr.bat run_all.py --list                    the steps, in order
    python-qgis-ltr.bat run_all.py                           every step
    python-qgis-ltr.bat run_all.py --from products           this step and all later ones
    python-qgis-ltr.bat run_all.py --only gauges,checks      only these steps
    python-qgis-ltr.bat run_all.py --basins Pigeon ...       basin steps for these basins only
    python-qgis-ltr.bat run_all.py --fresh ...               set earlier runs of the chosen steps aside and compute them again
    python-qgis-ltr.bat run_all.py --release-parent <folder> write to <folder>\v5.2 instead (a complete test copy)

A step stops the pipeline when one of its programs fails. Finished runs are kept, so the same command continues from there.
Output of every program: <release>\_Working\logs\pipeline\. Times and results: pipeline_log.csv in that folder.
"""
import argparse
import csv
import datetime
import filecmp
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BASINS = ["FrenchBroad", "Nolichucky", "Pigeon", "TuckasegeeOconaluftee", "WataugaElk", "LittleTennessee"]
CREEKS = {"FB": "FrenchBroad", "NOL": "Nolichucky", "PIG": "Pigeon", "WAT": "WataugaElk", "TUC": "TuckasegeeOconaluftee"}
SHARDS = {"FrenchBroad": 8, "Nolichucky": 7, "Pigeon": 6}                      # processes that map one large basin together
SETTINGS = ["poor=0.8", "poor=1.3", "max_lag=4000", "max_lag=6000", "z_flag=2.5", "z_flag=3.5"]   # tested by the sensitivity step

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--list", action="store_true"); ap.add_argument("--only", default=""); ap.add_argument("--from", dest="start", default=""); ap.add_argument("--to", dest="stop", default="")
ap.add_argument("--basins", default=""); ap.add_argument("--fresh", action="store_true"); ap.add_argument("--release-parent", default=""); ap.add_argument("--workers", type=int, default=0, help="most programs at the same time (default: set per step)")
a = ap.parse_args()
sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE)
if a.release_parent:                                                                # a relative folder is inside the results folder
    import helene_paths
    os.environ["HELENE_RELEASE_PARENT"] = os.path.normpath(os.path.join(helene_paths.RESULTS_ROOT, a.release_parent))
import release_config as C                                                           # noqa: E402

B, W, SRC = C.B, C.W, C.SRC
LOG = os.path.join(W, "logs", "pipeline"); STAMP = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
SEL = [b for b in BASINS if not a.basins or b in a.basins.split(",")]
bad = [b for b in a.basins.split(",") if b and b not in BASINS]
if bad: ap.error(f"unknown basin {bad}; choose from {BASINS}")
here = lambda n: os.path.join(HERE, n)
fig = lambda n: os.path.join(B, "Figures", n)
bld = lambda n: os.path.join(B, "Buildings", n)
tool = lambda n: os.path.join(C.REPO, "qgis_tools", n)


def run(jobs, workers):
    """jobs: list of (name, [command, command ...]). The commands of one job run in order; up to 'workers' jobs run at once."""
    os.makedirs(LOG, exist_ok=True); wait, on, failed = list(jobs), [], []; env = C.environment()

    def start(job):
        name, cmds, i = job; f = open(os.path.join(LOG, name + ".txt"), "a" if i else "w", encoding="utf-8")
        f.write("> " + " ".join(cmds[i]) + "\n"); f.flush()
        on.append([subprocess.Popen([sys.executable, "-W", "ignore"] + cmds[i], stdout=f, stderr=subprocess.STDOUT, env=env, cwd=LOG), job, f, time.time()])
    wait = [(n, c, 0) for n, c in wait]
    while wait or on:
        while wait and len(on) < (a.workers or workers) and not failed: start(wait.pop(0))
        for q in list(on):
            p, (name, cmds, i), f, t = q
            if p.poll() is None: continue
            on.remove(q); f.close(); ok = p.returncode == 0; note(name, i, ok, time.time() - t)
            if not ok: failed.append(name)
            elif i + 1 < len(cmds) and not failed: start((name, cmds, i + 1))
        if failed and not on: break
        time.sleep(0.3)
    if failed:
        for n in failed: print(f"\nFAILED: {n}. Last lines of {os.path.join(LOG, n + '.txt')}:\n" + "".join(open(os.path.join(LOG, n + ".txt"), encoding="utf-8", errors="replace").readlines()[-15:]))
        sys.stdout.flush(); os._exit(1)


def note(name, i, ok, sec):
    p = os.path.join(LOG, "pipeline_log.csv"); os.makedirs(LOG, exist_ok=True); new = not os.path.isfile(p)
    with open(p, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if new: w.writerow(["finished", "program", "part", "result", "seconds"])
        w.writerow([datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"), name, i + 1, "ok" if ok else "FAILED", round(sec, 1)])


def aside(*paths):
    """--fresh: moves earlier results into _Working\\superseded\\<date and time>; nothing is deleted."""
    if not a.fresh: return
    for p in paths:
        if os.path.exists(p): q = os.path.join(W, "superseded", "pipeline_" + STAMP, os.path.relpath(p, B)); os.makedirs(os.path.dirname(q), exist_ok=True); shutil.move(p, q); print("   set aside:", os.path.relpath(p, B))


rn = lambda b, k: os.path.join(W, "runs", f"{b}_t5_{k}")
one = lambda n, *x: (n, [[here(n + ".py"), *x]])


def need(paths, what):
    m = [p for p in paths if not os.path.exists(p)]
    if m: sys.exit(f"{what}: not found:\n  " + "\n  ".join(m[:12]))


def s_setup():
    need([C.SRC, C.V5RUNS, C.V5PRODUCTS, os.path.join(C.TERRAIN, "terrain_2025.json"), os.path.join(C.RAW, "HWM", "HWM_StatePlane.shp")], "Inputs"); need([q for v in C.terrain_2025().values() for q in v], "2025 terrain")
    for d in ("logs", "runs", "inputs", "dem", "flood_profiles"): os.makedirs(os.path.join(W, d), exist_ok=True)
    for d in ("Quality_Checks", "Roads_and_Structures", "Gauges", "HWM_Tables", "QGIS", "Flood_Profiles", r"Buildings\data"): os.makedirs(os.path.join(B, d), exist_ok=True)
    shutil.copytree(here("release_files"), B, dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__")); shutil.copytree(os.path.join(SRC, "release_seed"), B, dirs_exist_ok=True)
    os.makedirs(os.path.join(B, "_Decisions"), exist_ok=True)
    for n in ("Decisions_v5.2.csv", "Decisions_creeks_v5.2.csv"):
        s, d = os.path.join(HERE, "decisions", n), os.path.join(B, "_Decisions", n)
        if os.path.isfile(d) and not filecmp.cmp(s, d, shallow=False): shutil.copy2(d, d[:-4] + f"_replaced_{STAMP}.csv"); print("   the release had another", n, "- kept beside the new one")
        shutil.copy2(s, d)
    k = os.path.join(W, "code_used"); shutil.copytree(HERE, k, dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__"))
    for n in ("Helene_WSE_Kriging_v5.py", "Helene_WSE_Run_Basin.py", "Helene_Results_Manager.py", "helene_paths.py"): shutil.copy2(os.path.join(C.REPO, n), k)
    os.makedirs(os.path.join(C.PROFILES), exist_ok=True); shutil.copy2(os.path.join(SRC, "flood_profiles", "FIS_Panel_Index.csv"), C.PROFILES)


def s_inputs(): run([one("fix_pits"), one("make_inputs")], 2)


def s_channels():
    ks = [k for k, b in CREEKS.items() if b in SEL]; aside(*[os.path.join(C.CREEKS, "work", k) for k in ks]); c = lambda n: here(os.path.join("creeks", n + ".py"))
    run([("creeks_inventory", [[c("step0_inventory")]])], 1)
    run([(f"creeks_{k}", [[c(n), k] for n in ("step0b_half_cell", "step1_extract", "step2_select", "step3_network", "step3a_trace", "step3b_rules", "step3c_direction_check")]) for k in ks], 5)


def s_profiles():
    aside(*[rn(b, "profiles") for b in SEL]); f = lambda b: (f"profiles_{b}", [[here("run_basin.py"), b, "t5", "profiles"]])
    if "FrenchBroad" in SEL: run([f("FrenchBroad")], 1)                      # first: two basins borrow its variogram
    run([f(b) for b in SEL if b != "FrenchBroad"], 5)


def s_maps():
    aside(*[rn(b, k) for b in SEL for k in ("standard", "lowconf")]); small = [(f"map_{b}_{k}", [[here("run_basin.py"), b, "t5", k]]) for b in SEL if b not in SHARDS for k in ("standard", "lowconf")]; run(small, 6)
    for b in SEL:
        for k in ("standard", "lowconf"):
            if b not in SHARDS or os.path.isfile(os.path.join(rn(b, k), "RUN_COMPLETE.json")): continue
            n = SHARDS[b]; j = lambda i: (f"map_{b}_{k}_part{i}", [[here("run_basin.py"), b, "t5", k, f"shard={i}/{n}"]])
            shards(b, k, [j(i) for i in range(n)]); run([(f"map_{b}_{k}", [[here("run_basin.py"), b, "t5", k, "shard=merge"]])], 1)


def shards(b, k, jobs):
    """The first process makes the shared folder and its signature; the others start 40 s later."""
    os.makedirs(LOG, exist_ok=True); env = C.environment(); P = []
    for i, (n, (c,)) in enumerate(jobs):
        f = open(os.path.join(LOG, n + ".txt"), "w", encoding="utf-8"); P.append((n, subprocess.Popen([sys.executable, "-W", "ignore"] + c, stdout=f, stderr=subprocess.STDOUT, env=env, cwd=LOG), time.time()))
        if i == 0: time.sleep(40)
    for n, p, t in P: p.wait(); note(n, 0, p.returncode == 0, time.time() - t)
    done = [n for n, _, _ in P if "SHARD DONE" in open(os.path.join(LOG, n + ".txt"), encoding="utf-8", errors="replace").read()]
    if len(done) < len(P): print(f"FAILED: {b} {k}: only {len(done)} of {len(P)} parts finished; see {LOG}"); sys.stdout.flush(); os._exit(1)


def s_products(): aside(*[os.path.join(B, b) for b in SEL]); run([(f"product_{b}", [[here("make_product.py"), b]]) for b in SEL], 6)


def s_creeks():
    ks = [k for k, b in CREEKS.items() if b in SEL]; aside(os.path.join(B, "Creeks_No_Flood_Study"), *[os.path.join(W, "runs", f"Creeks_{k}_{m}") for k in ks for m in ("map", "prof_auto0")])
    run([(f"creeks_{k}_{m}", [[here("run_creeks.py"), k, *x]]) for m, x in (("prof", ["prof", "auto=0"]), ("map", ["map"])) for k in ks], 6); run([one("package_creeks")], 1)


def s_gauges(): run([one("gauges")], 1); run([one("hwm_stations"), one("gauges_final")], 2); run([one("hwm_database")], 1)


def s_checks(): run([one("quality_checks"), one("quality_alone"), one("roads"), one("marks_left_out")], 4); run([one("mark_errors")], 1); run([one("error_histograms"), one("note_flags")], 2)


def s_sensitivity():
    aside(*[rn(b, "profiles_" + s.replace("=", "-")) for b in BASINS for s in SETTINGS]); j = lambda b, s: (f"sensitivity_{b}_{s.replace('=', '-')}", [[here("run_basin.py"), b, "t5", "profiles", s]])
    run([j("FrenchBroad", s) for s in SETTINGS], 6); run([j(b, s) for b in BASINS[1:] for s in SETTINGS], 8); run([one("sensitivity")], 1)


def s_holdout(): aside(*[os.path.join(W, "holdout")], *[os.path.join(W, "runs", d) for d in (os.listdir(os.path.join(W, "runs")) if a.fresh else []) if "_holdout-" in d]); run([one("holdout_test")], 1)


def s_buildings():
    os.makedirs(bld("data"), exist_ok=True); fema = os.path.join(C.RAW, "Buildings", "FEMA_USA_Structures", "USA_Structures_WNC.gpkg"); o = bld(r"scripts\Overlay_Depth.py")
    run([("basin_statistics", [[fig(r"Figure3_BasinSummary\Basin_Summary_Stats.py")]])], 1); run([("overlay_fema", [[o, fema, bld(r"data\overlay_fema.csv")]])], 1); run([("overlay_microsoft", [[o, os.path.join(SRC, "buildings", "ms.gpkg"), bld(r"data\overlay_microsoft.csv")]])], 1)
    run([("buildings_summary", [[bld(r"scripts\Summarize_Exposure.py")]]), ], 1); run([one("buildings_table")], 1)


def s_figures():
    run([("figure3", [[fig(r"Figure3_BasinSummary\Compute_BasinSummary.py")], [fig(r"Figure3_BasinSummary\Make_Figure3.py")]]),
         ("study_area_figure", [[fig(r"Figure2_StudyArea\Make_Figure1.py")]]), ("example_maps", [[fig(r"Example_Maps\Make_Example_Maps_metric.py")]])], 4)


def s_qgis():
    os.makedirs(os.path.join(B, "QGIS"), exist_ok=True); run([("qgis_creeks", [[tool("Helene_Creeks_QGIS.py")]])], 1); run([("qgis_all_basins", [[tool("Helene_Combine_QGIS.py")]]), ("qgis_overview", [[tool("Helene_Overview_QGIS.py")]])], 2)
    run([("qgis_figures", [[fig(r"QGIS\Build_QGIS_Project.py")]]), ("qgis_example_maps", [[fig(r"QGIS\Build_Example_Maps_Project.py")]])], 2)


def s_flood():
    run([(f"flood_{b}", [[here("profiles_capture.py"), b]]) for b in SEL], 6); run([one("profiles_station_systems")], 1); run([one("profiles_reaches")], 1); run([one("profiles_panels")], 1)
    o = os.path.join(B, "Flood_Profiles"); run([("profiles_book", [[here("profiles_book.py"), o]])], 1); shutil.copy2(os.path.join(C.PROFILES, "FIS_Flood_Lines.csv"), o)


def s_summary(): run([one("paper_numbers")], 1); run([one("statistics_workbook"), one("readme_files")], 2)


def s_verify(): run([one("verify_backwater")], 1); print("".join("   " + l for l in open(os.path.join(LOG, "verify_backwater.txt"), encoding="utf-8").readlines()[1:]))


STEPS = [("setup", "folders, fixed files, decisions, copy of the code", s_setup), ("inputs", "pit patch, French Broad network, watershed-area grids", s_inputs),
         ("channels", "creeks with no flood study: channels, reaches, traced lines", s_channels), ("profiles", "water-surface profile of every studied stream", s_profiles),
         ("maps", "depth, water-surface and SD grids (the longest step)", s_maps), ("products", "one folder per basin: grids, marks, tables, styles, QGIS project", s_products),
         ("creeks", "profiles and maps of the creeks with no flood study", s_creeks), ("gauges", "gauge comparison and mark tables", s_gauges), 
         ("checks", "quality checks, roads and structures, marks left out, flags", s_checks), ("sensitivity", "the main settings slightly lower and higher", s_sensitivity), ("holdout", "marks withheld in groups and predicted", s_holdout), ("buildings", "building exposure", s_buildings),
         ("figures", "paper figures and example maps", s_figures), ("qgis", "QGIS projects", s_qgis), ("flood_profiles", "county flood-profile PDFs", s_flood), 
         ("summary", "statistics workbook, summary and README files", s_summary), ("verify", "profile runs must equal the map runs", s_verify)]

if __name__ == "__main__":
    names = [s[0] for s in STEPS]
    if a.list:
        for i, (n, d, _) in enumerate(STEPS, 1): print(f"{i:3d}  {n:15s} {d}")
        sys.exit()
    for q in a.only.split(",") + [a.start, a.stop]:
        if q and q not in names: ap.error(f"unknown step '{q}'; see --list")
    todo = [n for n in names if n in a.only.split(",")] if a.only else names[names.index(a.start) if a.start else 0:(names.index(a.stop) + 1) if a.stop else None]
    print(f"Release folder: {B}\nSteps: {', '.join(todo)}", flush=True); t0 = time.time()
    for n, d, f in STEPS:
        if n not in todo: continue
        t = time.time(); print(f"{datetime.datetime.now():%H:%M:%S}  {n}: {d}", flush=True); f(); note("STEP " + n, 0, True, time.time() - t); print(f"          done in {(time.time() - t) / 60:.1f} min", flush=True)
    print(f"All chosen steps finished in {(time.time() - t0) / 60:.1f} min."); sys.stdout.flush(); os._exit(0)
