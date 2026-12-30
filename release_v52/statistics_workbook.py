# Results and statistics of v5.2 in one workbook (metric first, feet in parentheses or in their own columns). Reads finished outputs only.
import release_config as C51
import collections, csv, glob, json, os, sys
import numpy as np
from osgeo import ogr
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
ogr.UseExceptions(); W = C51.W; B = os.path.dirname(W); FT, KM, HA = .3048006, 1.609347 / 5280, .4046873; miss = []
NAME = {"FrenchBroad": "French Broad", "Nolichucky": "Nolichucky", "Pigeon": "Pigeon", "TuckasegeeOconaluftee": "Tuckasegee", "WataugaElk": "Watauga/Elk", "LittleTennessee": "Little Tennessee"}
def rd(p): return list(csv.DictReader(open(p, encoding="utf-8-sig")))
def marks(ps):
    o = {}
    for p in ps:
        d = ogr.Open(p)
        for f in d.GetLayer(0):
            r = f.items(); i = str(r["hwm_id"])
            if i not in o or (r["used"] and not o[i]["used"]): o[i] = r
    return o
ok = lambda r: bool(r and r["used"] and r["loo_err"] is not None and r["loo_z"] is not None)
def st(M, ids=None):
    q = np.array([(M[i]["loo_err"], M[i]["loo_z"]) for i in (ids or M) if ok(M.get(i))]); e, z = q[:, 0] * FT, q[:, 1]
    return dict(n=len(e), rmse=round(float(np.sqrt((e ** 2).mean())), 3), med=round(float(np.median(abs(e))), 3), bias=round(float(e.mean()), 3), in95=round(float((abs(z) <= 1.96).mean()), 4), in68=round(float((abs(z) <= 1).mean()), 4)), q
def mapped(ps): return sum(float(r["mapped_ft"]) for p in ps for r in rd(p)) * KM
SH = collections.OrderedDict(); two = lambda m: f"{m:.2f} ({m / FT:.1f} ft)"; J = json.load(open(W + r"\paper_numbers.json")); rows, P = [], []
for b in NAME:
    run = rf"{W}\runs\{b}_t5_standard"; M = marks([run + r"\HWM_Residuals.gpkg"]); s, q = st(M); P.append(q)
    rows.append([NAME[b], sum(bool(r["used"]) for r in M.values()), s["n"], s["rmse"], s["med"], s["bias"], s["in95"], s["in68"], round(mapped([run + r"\Path_Summary.csv"]), 1), round(J["sd_standard"]["hectares_by_basin"][b]), round(J["sd_low"]["hectares_by_basin"][b]), J[b]["scale"] or ""])
def pool(q): q = np.vstack(q); e = q[:, 0] * FT; return len(e), round(float(np.sqrt((e ** 2).mean())), 3), round(float(np.median(abs(e))), 3), round(float(e.mean()), 3), round(float((abs(q[:, 1]) <= 1.96).mean()), 4), round(float((abs(q[:, 1]) <= 1).mean()), 4)
c = pool(P); sm = lambda k: sum(r[k] for r in rows); rows.append(["All basins", sm(1), *c, round(sm(8), 1), J["sd_standard"]["hectares"], J["sd_low"]["hectares"], ""])
SH["Basins"] = (["Basin", "Marks used", "Marks tested", "RMSE, m", "Median absolute error, m", "Mean error, m", "Inside 95% range", "Inside 1 SD", "Mapped length, standard, km", "Area, standard, ha", "Area, lower confidence, ha", "Factor on the borrowed variogram"], rows,
                "Errors are leave-one-out: each mark is predicted from the others. Standard maps: kriging SD at most 0.61 m (2 ft). Areas are those of the grids with a kriging SD.")
SH["Decisions"] = (lambda q: (list(q[0]), [list(r.values()) for r in q], "Every decision on cross-sections and marks, with who proposed and who reviewed it. The author confirmed on 2026-12-29 that creek marks 1186 and 1619 stay out. The code reads this file; changing a row and rerunning the basin changes the map."))(rd(B + r"\_Decisions\Decisions_v5.2.csv") + rd(B + r"\_Decisions\Decisions_creeks_v5.2.csv"))
q = [dict(basin=NAME[b], **r) for b in NAME if os.path.isfile(rf"{W}\runs\{b}_t5_standard\XS_Review.csv") for r in rd(rf"{W}\runs\{b}_t5_standard\XS_Review.csv")]
if q: SH["Flagged cross-sections"] = (list(q[0]), [[r.get(k) for k in q[0]] for r in q], "Cross-sections flagged by the screening rule. A flag alone changes nothing; the decision does. Units as in the column names (US survey feet).")
for n, f, note in (("Creeks marks", B + r"\Creeks_No_Flood_Study\Marks.csv", "Creeks with no flood study: less certain than the studied streams."), ("Creeks streams", B + r"\Creeks_No_Flood_Study\Streams.csv", "Creeks with no flood study: length traced and length mapped (kriging SD at most 0.9 m, or 3 ft)."),
                   ("Roads, factors", B + r"\Roads_and_Structures\Statistics_marks.csv", "Poor fit: off by more than 3 SD and at least 0.9 m (3 ft). Roads: Census TIGER/Line 2024. Structures: surveyed in the flood studies. Error is mark minus prediction."), ("Roads, pairs", B + r"\Roads_and_Structures\Statistics_pairs.csv", "Does the height above the 1% level jump at a structure? Neighboring marks with a structure between them against pairs at the same spacing without one."),
                   ("Marks", B + r"\Roads_and_Structures\Marks_roads_and_structures.csv", "Every mark with a leave-one-out result, with the nearest roads and structures. US survey feet."), ("Gauges", B + r"\Gauges\Gauges_v5.2.csv", "Map against measured crests. Gauges were not used to make the maps."), ("Buildings", B + r"\Buildings\Buildings_v5.2.csv", "Buildings at least partly in the mapped extent (FEMA USA Structures). Not a count of damaged buildings."),
                   ("Marks left out", B + r"\Quality_Checks\Marks_left_out.csv", "Marks on studied streams that do not shape the surface, compared with their neighbors, the lidar ground, roads and structures. They stay in the dataset, flagged."),
                   ("Check 1 flood study input", B + r"\Quality_Checks\1_Flood_study_input.csv", "Places where the 1% level of the flood studies rises in the downstream direction."), ("Check 2 steep streams", B + r"\Quality_Checks\2_Steep_streams_marks.csv", "Marks on steep streams, where a small position error changes the level most. Flag only."),
                   ("Check 4 reaches held out", B + r"\Quality_Checks\4_Reaches_held_out.csv", "Error when all marks within a distance on both sides are hidden, not only the mark itself."), ("Check 5 stated uncertainty", B + r"\Quality_Checks\5_Stated_uncertainty.csv", "Share of marks inside the predicted 95% range, by basin, rating and slope."),
                   ("Check 6 mapped surface", B + r"\Quality_Checks\6_Mapped_surface.csv", "Rises in the downstream direction and jumps away from structures in the mapped water surface."), ("Check 6b marks alone", B + r"\Quality_Checks\6b_Marks_alone_between_structures.csv", "Used marks with no other mark between the same two structures. The leave-one-out test cannot test them."),
                   ("Check 7 settings", B + r"\Quality_Checks\7_Sensitivity_summary.csv", "The main settings slightly lower and higher, compared with v5.2."), ("Check 7 sensitive reaches", B + r"\Quality_Checks\7_Sensitive_reaches.csv", "Reaches where a changed setting moves the water surface by more than 0.3 m (1 ft)."), ("Check 9 hold-out test", B + r"\Quality_Checks\9_Holdout_summary.csv", "Marks withheld in groups, a fifth at a time, with the variograms fitted again without them. Mean of three random divisions."), ("Check 9 hold-out marks", B + r"\Quality_Checks\9_Holdout_marks.csv", "Every withheld mark in every repeat."), ("Check 8 note flags", B + r"\Quality_Checks\8_Note_and_rating_flags.csv", "Marks to look at: doubt in the surveyor's note, debris in a pile or on the ground, or a Poor or Very Poor mark at least 0.9 m and 2 SD below its neighbors. A flag changes nothing in the maps.")):
    if not os.path.isfile(f): miss.append(f); continue
    q = list(csv.reader(open(f, encoding="utf-8-sig"))); SH[n] = (q[0], q[1:], note)
wb = Workbook(); s = wb.active; s.title = "Read me"
T = [("Hurricane Helene high-water maps, version 5.2: results and statistics", ""), ("Units", "Meters, kilometers and hectares first; feet in parentheses or in the columns that say so. Grids stay in US survey feet."),
     ("Error, all basins", f"{two(c[1])} root-mean-square, {two(c[2])} median, {c[0]} marks, each predicted from the others."),
     ("95% range", f"{c[4]:.1%} of the marks fall inside the predicted 95% range, so the range is a little narrow. {c[5]:.1%} fall within 1 SD (68% expected)."),
     ("Mapped length, standard", f"{rows[-1][8]:g} km."), ("Borrowed variogram", "Watauga/Elk and Little Tennessee have too few marks for a variogram of their own. They use the French Broad variogram times a factor, chosen from fixed steps (1, 1.5, 2, 3, 4, 6 ...) by how well it predicts their marks. In Watauga/Elk the steps 1.5 and 2 score almost the same (2.306 and 2.325, lower is better); 1.5 is used."),
     ("Cross-valley uncertainty term", "Held at zero. It gained almost nothing in the leave-one-out test and would leave cells far from the channel out of the maps."),
     ("Backwater", "The level of a larger stream is carried up a tributary until it meets the tributary's own flood profile: its fitted Helene surface where it has marks nearby, otherwise the 1% annual chance flood plus 0.55 m (1.8 ft). Marks inside this backwater also help to estimate the level of the larger stream at the junction."),
     ("Marks left out", "Outliers and marks on other streams are listed in the sheet 'Decisions' with the reason, and compared with their neighbors in the sheet 'Marks left out'.")]
for t in T: s.append(t)
s.append(()); s.append(("Sheet", "What it holds"))
for n, (_, r, note) in SH.items(): s.append((n, f"{note} ({len(r)} rows)"))
if miss: s.append(("Not finished yet", ", ".join(os.path.basename(m) for m in miss)))
s.column_dimensions["A"].width = 28; s.column_dimensions["B"].width = 120; s["A1"].font = Font(bold=True, size=14)
for r in s.iter_rows(min_row=2):
    r[0].font = Font(bold=True)
    for k in r: k.alignment = Alignment(wrap_text=True, vertical="top")
def num(v):
    try: f = float(v); return int(f) if f == int(f) and "." not in str(v) else f
    except (TypeError, ValueError): return v
for n, (h, r, note) in SH.items():
    s = wb.create_sheet(n[:31]); s.append([note]); s["A1"].font = Font(italic=True); s.append(h)
    for q in r: s.append([num(v) for v in q])
    for k in s[2]: k.font = Font(bold=True); k.fill = PatternFill("solid", fgColor="DCE6F1"); k.alignment = Alignment(wrap_text=True, vertical="top")
    for i, t in enumerate(h, 1):
        L = max([len(str(q[i - 1])) for q in r[:300] if i <= len(q) and q[i - 1] is not None] + [9]); s.column_dimensions[get_column_letter(i)].width = min(60, max(11, L + 2))
        if "nside 95% range" in t or t.startswith("Share"):
            for k in range(3, s.max_row + 1): s.cell(k, i).number_format = "0.0%"
    s.freeze_panes = "B3"; s.auto_filter.ref = f"A2:{get_column_letter(len(h))}{s.max_row}"
out = B + r"\Results_and_Statistics_v5.2.xlsx"; wb.save(out)
for t in T: print(" - ".join(t))
for r in [SH["Basins"][0]] + rows: print(" | ".join(str(v) for v in r))
print("missing:", miss); sys.stdout.flush(); os._exit(0)
