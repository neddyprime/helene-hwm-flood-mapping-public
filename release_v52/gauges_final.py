# Map against the measured Helene crests, for the paper's 22 gauges (published NAVD88 datum). Gauges are not used to make the maps.
# Reads Gauge_Stages.csv (gauges.py). Two entries are set as in the paper: Mills River (USGS continuous record, 15.55 ft) and Marshall (NWS crest, 21.36 ft).
import release_config as C51
import csv, os, sys
import numpy as np
B = C51.B; FT = .3048006; rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8-sig"))); f = lambda v: float(v) if v not in ("", None) else None
O = rd(B + r"\Gauges\Gauge_Stages.csv"); key = lambda r: r["usgs_site"] or r["nws_lid"]
pub = [r for r in O if r["datum_source"] in ("NWS (NAVD88)", "USGS (NAVD88)") and f(r["datum_navd88_ft"]) is not None]; print("gauges with a published NAVD88 datum :", len(pub)); rows = []
for r in pub:
    k, crest, src = key(r), f(r["obs_crest_stage_ft"]), r["obs_crest_source"]
    if k == "03446000": crest, src = 15.55, "USGS continuous record"
    if "Marshall" in r["name"] and "French Broad" in r["name"] and crest: crest, src = 21.36, "NWS crest"
    if crest is None or r["grid_tier"].startswith("prototype") or f(r["model_wse_ft"]) is None: continue
    z, m = f(r["datum_navd88_ft"]) + crest, f(r["model_wse_ft"])
    rows.append([r["basin_product"].replace(" (Haywood tributaries)", ""), r["name"], r["usgs_site"], r["nws_lid"], src, crest, round(z, 2), round(m, 2), round(crest * FT, 2), round(z * FT, 2), round(m * FT, 2), round((m - z) * FT, 2), r["grid_tier"], round(m - z, 3)])
with open(B + r"\Gauges\Gauges_v5.2.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh); w.writerow(["Basin", "Gauge", "USGS site", "NWS id", "Crest source", "Crest stage, ft", "Crest elevation, ft NAVD88", "Map, ft NAVD88", "Crest stage, m", "Crest elevation, m NAVD88", "Map, m NAVD88", "Map minus crest, m", "Level of the map"]); w.writerows(r[:-1] for r in rows)
def st(e): e = np.array(e, float); return f"n {e.size}, mean {e.mean():+.2f} ft ({e.mean() * FT:+.2f} m), median {np.median(e):+.2f} ft ({np.median(e) * FT:+.2f} m), RMSE {np.sqrt((e ** 2).mean()):.2f} ft ({np.sqrt((e ** 2).mean()) * FT:.2f} m), within 0.5/1/2 ft {(abs(e) <= .5).sum()}/{(abs(e) <= 1).sum()}/{(abs(e) <= 2).sum()}"
s = "Map minus gauge crest: " + st([r[-1] for r in rows]); print(s); open(B + r"\Gauges\Summary.txt", "w", encoding="utf-8").write(s + "\n")
for r in rows: print(f"{r[1][:42]:42s} {r[4][:10]:10s} {r[-1]:+6.2f} ft  {r[-2]}")
