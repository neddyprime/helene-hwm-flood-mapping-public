# Every mark that is on a studied stream but left out of the v5.2 surface: how far it is from the level its neighbors predict, the ground, the nearest used marks, roads and structures.
# Uses the road and terrain functions of roads.py unchanged.
import release_config as C51
import os, sys
here = os.path.dirname(os.path.abspath(__file__)); t = open(here + r"\roads.py", encoding="utf-8").read()
a = 'M = [m for m in M if m["used"] and m["loo_z"] is not None]'; assert t.count(a) == 1
t = t.replace(a, 'ALL.update({(b, str(m["hwm_id"])): m for m in M}); M = [m for m in M if (m["flag"] or "").startswith("LEFT_OUT") and m["station"] is not None]')
i = t.index("    P = {}\n    for m in M: P.setdefault"); __file__ = here + r"\roads.py"; ALL = {}
exec(compile(t[:i], "roads (marks only)", "exec")); inv = {v: k for k, v in SHORT.items()}
dec = {r["id"]: r for r in csv.DictReader(open(B + r"\_Decisions\Decisions_v5.2.csv", encoding="utf-8-sig")) if r["kind"] == "hwm"}; Q = []
for r in rows:
    b = inv.get(r["basin"], r["basin"]); m = ALL[(b, r["hwm_id"])]; (x, y), elev, note = info[r["hwm_id"]]; g = dem_line(b, (x, y), (x + .1, y))[2]; g = float(g[0]) if np.isfinite(g[0]) else None
    nb = [q for (c, _), q in ALL.items() if c == b and q["path"] == m["path"] and q["used"]]; dn = max((q for q in nb if q["station"] <= m["station"]), key=lambda q: q["station"], default=None); up = min((q for q in nb if q["station"] > m["station"]), key=lambda q: q["station"], default=None)
    f = lambda v, n=2: None if v is None else round(v * FT, n); o = {"Basin": r["basin"], "Mark": r["hwm_id"], "Stream": m["stream"], "Rating": m["quality"], "Mark elevation, ft NAVD88": round(m["elev"], 2), "Mark minus level predicted from the others, m": f(m["loo_err"]), "In predicted SD": round(m["loo_z"], 1) if m["loo_z"] is not None else None,
         "Mark minus FIS 1% level, m": f(m["residual"]), "Mark above lidar ground, m": None if g is None else f(elev - g), "Distance from channel, m": f(m["dist_cl"], 0)}
    for n, q in (("Next mark downstream", dn), ("Next mark upstream", up)): o[n] = q["hwm_id"] if q else ""; o[n + ", m along stream"] = f(abs(q["station"] - m["station"]), 0) if q else None; o[n + ": its height above the 1% level, m"] = f(q["residual"]) if q else None
    o.update({"Nearest road, m": f(r["road_ft"], 0), "Road name": r["road_name"], "Road between mark and channel": "yes" if r["road_between"] else "no", "Road ground above mark, m": f(r["road_crest_above_mark_ft"], 1), "Bridge along stream, m": f(r["bridge_ft"], 0), "Culvert along stream, m": f(r["culvert_ft"], 0), "Dam along stream, m": f(r["dam_ft"], 0)})
    e = m["loo_err"] or 0; why = []
    if g is not None and elev - g < -1.5: why.append("below the lidar ground")
    if g is not None and elev - g > 10: why.append("far above the lidar ground")
    if r["road_between"]: why.append("a road separates it from the channel" + (" and is higher than the mark" if (r["road_crest_above_mark_ft"] or -1) > 0 else ""))
    if any(r[k] is not None and r[k] <= 500 for k in ("bridge_ft", "culvert_ft", "dam_ft")): why.append("a surveyed structure within 150 m")
    if m["dist_cl"] and m["dist_cl"] > 500: why.append("more than 150 m from the channel")
    near = [q for q in (dn, up) if q and abs(q["station"] - m["station"]) <= 1000]; o["Direction"] = "too high" if e > 0 else "too low"; o["Used mark within 300 m"] = "yes" if near else "no"; o["What is notable"] = "; ".join(why) or "nothing in these data"; o["Surveyor's note"] = note; d = dec.get(r["hwm_id"], {}); o["Decision basis"] = d.get("reason", ""); o["Decided by"] = d.get("decided_by", ""); Q.append(o)
with open(B + r"\Quality_Checks\Marks_left_out.csv", "w", newline="", encoding="utf-8-sig") as fh: w = csv.DictWriter(fh, list(Q[0])); w.writeheader(); w.writerows(Q)
for o in Q: print(" | ".join(str(o[k]) for k in ("Basin", "Mark", "Stream", "Rating", "Mark minus level predicted from the others, m", "Mark above lidar ground, m", "Distance from channel, m", "Next mark downstream, m along stream", "Next mark upstream, m along stream", "What is notable")), "|", o["Surveyor's note"][:110])
print(len(Q), "marks"); sys.stdout.flush(); os._exit(0)
