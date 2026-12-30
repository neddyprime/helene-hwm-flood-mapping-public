# Adds the v5.2 section to each basin README (once; an older copy of the section is replaced) and writes the README of the v5.2 folder.
import release_config as C51
import csv, json, os, sys
W = C51.W; B = os.path.dirname(W); FT = .3048006; A, Z = "<!-- v5.2 start -->", "<!-- v5.2 end -->"
BAS = ("FrenchBroad", "Nolichucky", "Pigeon", "TuckasegeeOconaluftee", "WataugaElk", "LittleTennessee"); done = []
for b in BAS:
    p = rf"{B}\{b}\README.md"
    if not os.path.isfile(p): print("no folder yet:", b); continue
    t = open(p, encoding="utf-8").read().replace(r"Results\_v5_runs", r"Inputs\v5.1_Sources\v5_inputs\runs"); j = json.load(open(rf"{B}\{b}\05_Tables\Variogram_Model.json", encoding="utf-8")); D = [r for r in csv.DictReader(open(rf"{B}\{b}\05_Tables\XS_Review.csv", encoding="utf-8-sig"))] if os.path.isfile(rf"{B}\{b}\05_Tables\XS_Review.csv") else []
    s = f"""{A}
## Version 5.2: read this first
How this version was made:
* **Marks inside backwater:** a mark near the mouth of a tributary, inside the backwater of the larger stream, is also used to estimate the level of the larger stream at the junction. It is listed once, on the tributary; the column `pool_path` in the marks layer names the larger stream.
* **Terrain:** 2025 lidar in all basins. The ground includes changes made by the flood and by later repairs, so depths can differ from the depths during the flood.
* **Cross-sections:** a rule flags flood-study cross-sections that disagree with their neighbors; a person decides. The flags are in `05_Tables/XS_Review.csv` ({len(D)} here) and the decisions, with reasons, in `05_Tables/Decisions_v5.2.csv`. To change a decision, edit that file and run the basin again.
* **Marks:** outliers are flagged and stay in the data. The marks that do not shape the surface are listed in the decisions file. Rows marked "Proposed by the analysis; reviewed by the author" were found by the analysis and reviewed by the author on 2026-12-29.
* **Accuracy of the marks:** SD = stated accuracy / 1.96 (Excellent 0.026 ft, Good 0.051 ft, Fair 0.102 ft); Poor and Very Poor share 1.0 ft.
* **Cross-valley uncertainty term:** held at zero.
* **Thin strips** between mapped pieces are filled from the same profile and stored in `09_LowConfidence`, also where their SD is below 2 ft.
* **Uncertainty is too small for some marks.** Over all basins about 90% of the marks fall inside the predicted 95% range. Treat the range as a little narrow.
""" + (f"* **Borrowed variogram:** this basin has too few marks for its own model. It uses the French Broad model times {j['borrow_scale']:g}, chosen from fixed steps by how well it predicts the marks here. The step decides how much falls in the standard level and how much in the lower-confidence level.\n" if j.get("borrow_scale") else "") + ("* **French Broad:** Hominy and North Hominy creeks in Haywood County are part of this run.\n" if b == "FrenchBroad" else "") + Z + "\n\n"
    if A in t: t = t[:t.index(A)] + t[t.index(Z) + len(Z):].lstrip("\n")
    i = t.index("## Method in one line"); open(p, "w", encoding="utf-8").write(t[:i] + s + t[i:]); done.append(b)
open(B + r"\README.md", "w", encoding="utf-8").write("""# Hurricane Helene peak water surface, version 5.2

Peak water-surface elevation, depth, and kriging standard deviation of the September 2024 flood in western North Carolina, estimated from surveyed high-water marks and the flood profiles of the Flood Insurance Studies.

| Folder or file | Contents |
|---|---|
| `FrenchBroad`, `Nolichucky`, `Pigeon`, `TuckasegeeOconaluftee`, `WataugaElk`, `LittleTennessee` | The maps of the studied streams, one folder per basin. Each has a README. |
| `Creeks_No_Flood_Study` | Maps of creeks that have no flood study. Less certain; a separate layer. |
| `_Decisions` | Every decision on cross-sections and marks, with the reason and who made it. |
| `Flood_Profiles` | Flood profiles along the streams, one PDF per county. |
| `Gauges`, `Figures` | Comparison with stream gauges, and figures made from the maps. |
| `Quality_Checks` | Checks of the marks, the profiles and the stated uncertainty, and the hold-out test. |
| `Roads_and_Structures`, `Buildings` | Analyses for a later paper. Not part of the published data. |
| `QGIS` | Projects to open in QGIS: all basins, overview, creeks, and context layers. See its README. |
| `HWM_Tables` | Stations, flood-study levels and map values for every mark, and one database of all marks (`Helene_HWM.gpkg`). |
| `Summary_v5.2.md` | Two-page summary of the results. |
| `Results_and_Statistics_v5.2.xlsx` | All results and statistics in one workbook, in metric units. |
| `_Working` | Code, inputs and run folders. Not part of the published data. |

Grids are in US survey feet (EPSG:6543, NAVD88). Reports give metric units first.

To repeat a basin after changing a decision: edit `decisions/Decisions_v5.2.csv` in the code folder, then run `run_all.py --basins <basin> --fresh`. `RUN_GUIDE.md` in the code folder explains the steps.
"""); print("README sections:", done); sys.stdout.flush(); os._exit(0)
