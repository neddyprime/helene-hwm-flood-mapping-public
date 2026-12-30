# Three screening flags from the surveyor's note and the rating (2026-12-29). They change nothing in the maps: they list marks for a hydrologist to look at.
import release_config as C51
import collections, csv, json, os, re, sys
import numpy as np
from osgeo import ogr
ogr.UseExceptions(); W = C51.W; B = os.path.dirname(W); FT = .3048006
DOUBT = r"not sure|unsure|may |maybe|approx|\+/-|guess|estimate"; PILE = r"pile|laying|on ground|lying"; LOW_M, LOW_SD = .9, 2.
E = {r["id"]: r for r in json.load(open(W + r"\logs\eda.json"))}; Q, n_all = [], 0
for b in ("FrenchBroad", "Nolichucky", "Pigeon", "TuckasegeeOconaluftee", "WataugaElk", "LittleTennessee"):
    d = ogr.Open(rf"{W}\runs\{b}_t5_standard\HWM_Residuals.gpkg")
    for f in d.GetLayer(0):
        m = f.items(); i = str(m["hwm_id"])
        if i not in E or m["loo_err"] is None: continue
        assert abs(E[i]["e"] - m["loo_err"]) < .01, i
        n_all += 1; e, z, note = m["loo_err"] * FT, m["loo_z"], E[i]["note"] or ""
        a, p, l = bool(re.search(DOUBT, note, re.I)), bool(re.search(PILE, note, re.I)), m["quality"] in ("Poor", "Very Poor") and e < -LOW_M and z < -LOW_SD
        if a or p or l: y = lambda v: "yes" if v else ""; Q.append({"Basin": b, "Mark": i, "Stream": m["stream"], "Rating": m["quality"], "Used in the map": "yes" if m["used"] else "no", "Mark minus level predicted from the others, m": round(e, 2), "In predicted SD": round(z, 1), "Doubt in the note": y(a), "Debris in a pile or on the ground": y(p), "Poor or Very Poor mark well below its neighbors": y(l), "Surveyor's note": note, "_e": e})
other = lambda k: [E[i]["e"] * FT for i in E if i not in {r["Mark"] for r in Q if r[k]}]
for k in ("Doubt in the note", "Debris in a pile or on the ground", "Poor or Very Poor mark well below its neighbors"):
    e = np.array([r["_e"] for r in Q if r[k]]); o = np.array(other(k)); print(f"{k}: {len(e)} marks, median {np.median(e):+.2f} m, median size {np.median(abs(e)):.2f} vs {np.median(abs(o)):.2f} m, over 1 m {np.mean(abs(e) > 1):.0%} vs {np.mean(abs(o) > 1):.0%}")
print(n_all, "marks tested;", len(Q), "flagged;", sum(sum(bool(r[k]) for k in ("Doubt in the note", "Debris in a pile or on the ground", "Poor or Very Poor mark well below its neighbors")) > 1 for r in Q), "with two or more flags")
Q.sort(key=lambda r: -abs(r["_e"])); [r.pop("_e") for r in Q]
with open(B + r"\Quality_Checks\8_Note_and_rating_flags.csv", "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(Q[0])); w.writeheader(); w.writerows(Q)
for r in Q[:12]: print(" | ".join(str(v)[:70] for v in r.values()))
sys.stdout.flush(); os._exit(0)