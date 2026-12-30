# Quality check 7: the main settings slightly lower and higher, compared with v5.2 along every mapped profile.
import release_config as C51
import csv, os, sqlite3, sys
import numpy as np
W = C51.W; B = os.path.dirname(W); FT = .3048006; O = B + r"\Quality_Checks"; KM = 25 * FT / 1000
N = {"FrenchBroad": "French Broad", "Nolichucky": "Nolichucky", "Pigeon": "Pigeon", "TuckasegeeOconaluftee": "Tuckasegee", "WataugaElk": "Watauga/Elk", "LittleTennessee": "Little Tennessee"}
V = {"poor-0.8": "SD of Poor and Very Poor marks 0.24 m (0.8 ft) instead of 0.30 m (1.0 ft)", "poor-1.3": "SD of Poor and Very Poor marks 0.40 m (1.3 ft)", "max_lag-4000": "Longest pair distance 1.2 km instead of 1.5 km", "max_lag-6000": "Longest pair distance 1.8 km", "z_flag-2.5": "Structure step at |z| over 2.5 instead of 3", "z_flag-3.5": "Structure step at |z| over 3.5"}
def prof(p):
    r = list(csv.DictReader(open(p + r"\Profiles.csv"))); return {(x["path"], x["station"]): (float(x["wse"]), x["mapped"] == "True") for x in r}
def err(p):
    c = sqlite3.connect(p + r"\HWM_Residuals.gpkg"); return {i: e for i, e in c.execute("select hwm_id, loo_err from HWM_Residuals where used and loo_err is not null")}
A, R, T = {}, [], []
base = {b: (prof(rf"{W}\runs\{b}_t5_profiles"), err(rf"{W}\runs\{b}_t5_profiles")) for b in N}
for v, n in V.items():
    tot = np.zeros(6); sq = [[], []]
    for b in N:
        p = rf"{W}\runs\{b}_t5_profiles_{v}"
        if not os.path.isfile(p + r"\Path_Summary.csv"): print("missing", p); continue
        a, e = prof(p), err(p); P, E = base[b]; k = [s for s in P if s in a]; both = [s for s in k if P[s][1] and a[s][1]]; d = np.array([a[s][0] - P[s][0] for s in both])
        m = np.array([sum(P[s][1] for s in P), sum(a[s][1] for s in a), len(both), (abs(d) > .5).sum(), (abs(d) > 1).sum(), (abs(d) > 3).sum()], float); tot += m; same = [i for i in E if i in e]; sq[0] += [E[i] for i in same]; sq[1] += [e[i] for i in same]
        for s, x in zip(both, d):
            if abs(x) > 1: A.setdefault((b, s[0]), {}).setdefault(float(s[1]), []).append((x, v))
        R.append([n, N[b], round(m[0] * KM, 1), round(m[1] * KM, 1), round(100 * m[4] / m[2], 2), round(100 * m[5] / m[2], 2), round(float(np.sqrt(np.mean(np.square([E[i] for i in same])))) * FT, 3), round(float(np.sqrt(np.mean(np.square([e[i] for i in same])))) * FT, 3)])
    R.append([n, "All basins", round(tot[0] * KM, 1), round(tot[1] * KM, 1), round(100 * tot[4] / tot[2], 2), round(100 * tot[5] / tot[2], 2), round(float(np.sqrt(np.mean(np.square(sq[0])))) * FT, 3), round(float(np.sqrt(np.mean(np.square(sq[1])))) * FT, 3)])
for (b, p), S in A.items():
    s = np.array(sorted(S))
    for g in np.split(s, np.flatnonzero(np.diff(s) > 60) + 1): x = max((y for t in g for y in S[t]), key=lambda y: abs(y[0])); T.append([N[b], p, round(g[0]), round(g[-1]), round((g[-1] - g[0] + 25) * FT), round(x[0] * FT, 2), V[x[1]]])
T.sort(key=lambda r: -r[4])
for n, h, r in (("7_Sensitivity_summary", ["Changed setting", "Basin", "Mapped length v5.2, km", "Mapped length with the change, km", "Share of length changed by over 0.3 m (1 ft), %", "Share changed by over 0.9 m (3 ft), %", "RMSE v5.2, m", "RMSE with the change, m"], R), ("7_Sensitive_reaches", ["Basin", "Path", "From station, ft", "To station, ft", "Length, m", "Largest change of the water surface, m", "Setting that caused it"], T)):
    with open(rf"{O}\{n}.csv", "w", newline="", encoding="utf-8-sig") as fh: w = csv.writer(fh); w.writerow(h); w.writerows(r)
for r in R:
    if r[1] == "All basins": print(r)
print("reaches sensitive to a setting (over 0.3 m):", len(T), "total km", round(sum(r[4] for r in T) / 1000, 1), "by basin", {n: round(sum(r[4] for r in T if r[0] == n) / 1000, 1) for n in N.values()}); [print(r) for r in T[:12]]
