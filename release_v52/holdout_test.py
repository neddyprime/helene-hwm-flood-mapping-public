r"""
Hold-out test: marks are withheld in groups, the variograms are fitted again without them, and the finished profile is
compared with the withheld marks. No map is changed.

    holdout_test.py            makes the groups, runs every basin (finished runs are kept) and writes Quality_Checks\9_Holdout_*.csv
    holdout_test.py report     only reads finished runs and writes the tables again

Design: the used marks of each basin are divided into 5 parts of about equal size. Marks on the same stream that follow one
another within 1,000 ft (305 m) stay in the same part, up to a stretch of 5,000 ft (1.5 km). The parts are balanced by rating.
Each part is withheld once, so every mark is predicted once. The division is repeated 3 times with other random numbers.
Only the variograms are fitted again. The other settings, and the decisions on outliers, were made with all marks.
"""
import release_config as C51
import collections, csv, os, random, sqlite3, subprocess, sys, time
import numpy as np
W, B, FT = C51.W, C51.B, .3048006; H = W + r"\holdout"; PARTS, REPEATS, GAP, SPAN = 5, 3, 1000.0, 5000.0
NAME = {"FrenchBroad": "French Broad", "Nolichucky": "Nolichucky", "Pigeon": "Pigeon", "TuckasegeeOconaluftee": "Tuckasegee", "WataugaElk": "Watauga/Elk", "LittleTennessee": "Little Tennessee"}
run = lambda b, k: rf"{W}\runs\{b}_t5_profiles_holdout-{k}_refit-1"; KEYS = [f"r{i}p{j}" for i in range(1, REPEATS + 1) for j in range(1, PARTS + 1)]


def marks(folder):
    c = sqlite3.connect(folder + r"\HWM_Residuals.gpkg"); c.row_factory = sqlite3.Row
    return [dict(r) for r in c.execute("select hwm_id, path, station, quality, sigma, used, flag, loo_err, loo_sd, loo_z from HWM_Residuals where path is not null")]


def groups(b):
    """Neighboring marks of one stream, in order along it."""
    P = collections.defaultdict(list); G = []
    for m in marks(rf"{W}\runs\{b}_t5_profiles"):
        if m["used"]: P[m["path"]].append(m)
    for L in P.values():
        L.sort(key=lambda m: m["station"]); g = [L[0]]
        for m in L[1:]:
            if m["station"] - g[-1]["station"] <= GAP and m["station"] - g[0]["station"] <= SPAN: g.append(m)
            else: G.append(g); g = [m]
        G.append(g)
    return G


def divide():
    os.makedirs(H, exist_ok=True)
    for b in NAME:
        G = groups(b); print(NAME[b], sum(map(len, G)), "marks in", len(G), "groups; largest", max(map(len, G)))
        for i in range(1, REPEATS + 1):
            R = random.Random(f"{b} {i}"); q = list(G); R.shuffle(q); q.sort(key=len, reverse=True); parts = [[] for _ in range(PARTS)]; n = [collections.Counter() for _ in range(PARTS)]
            for g in q:
                j = min(range(PARTS), key=lambda j: (len(parts[j]) + sum(n[j][m["quality"]] for m in g) / len(g), R.random())); parts[j] += g; n[j].update(m["quality"] for m in g)
            for j, p in enumerate(parts, 1):
                with open(rf"{H}\r{i}p{j}_{b}.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(sorted((m["hwm_id"] for m in p), key=int)) + "\n")


def compute(jobs, most):
    tried = set(); wait, on = [j for j in jobs if not os.path.isfile(run(*j) + r"\holdout_finished.txt")], []; env = C51.environment(); os.makedirs(H + r"\logs", exist_ok=True)
    while wait or on:
        while wait and len(on) < most:
            b, k = wait.pop(0); f = open(rf"{H}\logs\{b}_{k}.txt", "w", encoding="utf-8")
            on.append((subprocess.Popen([sys.executable, "-W", "ignore", os.path.join(C51.CODE, "run_basin.py"), b, "t5", "profiles", f"holdout={k}", "refit=1"], stdout=f, stderr=subprocess.STDOUT, env=env, cwd=H), b, k, f))
        for q in list(on):
            if q[0].poll() is None: continue
            on.remove(q); q[3].close()
            if q[0].returncode and q[1:3] not in tried: tried.add(q[1:3]); wait.insert(0, q[1:3]); print("stopped, started once more:", *q[1:3], flush=True); continue
            if q[0].returncode: [o[0].kill() for o in on]; sys.exit(f"failed: {q[1]} {q[2]}, see {H}\\logs")
            open(run(q[1], q[2]) + r"\holdout_finished.txt", "w").close()
        time.sleep(.3)


def report():
    D = []
    for b in NAME:
        full = {m["hwm_id"]: m for m in marks(rf"{W}\runs\{b}_t5_profiles")}
        for k in KEYS:
            held = {l.strip() for l in open(rf"{H}\{k}_{b}.txt", encoding="utf-8") if l.strip()}; M = marks(run(b, k)); keep = collections.defaultdict(list)
            for m in M:
                if m["used"]: keep[m["path"]].append(m["station"])
            got = {m["hwm_id"]: m for m in M if m["hwm_id"] in held}; assert set(got) == held and all(m["flag"].startswith(("WITHHELD", "HWM")) and not m["used"] for m in got.values()), (b, k)
            for i, m in got.items():
                near = min((abs(s - m["station"]) for s in keep[m["path"]]), default=None); sd = None if m["loo_sd"] is None else max(m["loo_sd"] ** 2 - m["sigma"] ** 2, 0) ** .5
                D.append(dict(rep=k[:2], part=k[2:], basin=NAME[b], id=i, path=m["path"], quality=m["quality"], err=m["loo_err"], sd=m["loo_sd"], z=m["loo_z"], ksd=sd, near=near, loo=full[i]["loo_err"]))
    save("9_Holdout_marks", ["Repeat", "Part", "Basin", "HWM-ID", "Path", "Rating", "Error, m", "Predicted SD with mark error, m", "Error in SD", "Kriging SD, m", "Distance to nearest mark kept on the same stream, m", "Leave-one-out error, m"],
         [[d["rep"][1:], d["part"][1:], d["basin"], d["id"], d["path"], d["quality"], *(None if v is None else round(v * FT, 3) for v in (d["err"], d["sd"])), None if d["z"] is None else round(d["z"], 2), None if d["ksd"] is None else round(d["ksd"] * FT, 3), None if d["near"] is None else round(d["near"] * FT), None if d["loo"] is None else round(d["loo"] * FT, 3)] for d in D])
    ok = lambda d: d["err"] is not None and d["z"] is not None; T = [("All marks", lambda d: True), ("Where the standard map would cover the mark (kriging SD at most 0.61 m)", lambda d: d["ksd"] <= 2.0), ("Elsewhere (kriging SD over 0.61 m)", lambda d: d["ksd"] > 2.0)]
    T += [(n, lambda d, n=n: d["basin"] == n) for n in NAME.values()] + [("Rating: " + q, lambda d, q=q: (d["quality"] or "").lower() == q.lower()) for q in ("Excellent", "Good", "Fair", "Poor", "Very Poor")]
    e = [0, 1000, 2500, 5000, 10000, 1e12]; T += [(f"Nearest mark kept: {a * FT / 1000:.1f} to {z * FT / 1000:.1f} km" if z < 1e11 else f"Nearest mark kept: over {a * FT / 1000:.1f} km", lambda d, a=a, z=z: d["near"] is not None and a < d["near"] <= z) for a, z in zip(e, e[1:])]
    R = []
    for n, f in T:
        S = []
        for r in range(1, REPEATS + 1):
            q = [d for d in D if d["rep"] == f"r{r}"]; g = [d for d in q if ok(d) and f(d)]
            if not g: continue
            x, z = np.array([d["err"] for d in g]) * FT, np.array([d["z"] for d in g]); S.append([len(g), np.sqrt((x ** 2).mean()), np.median(abs(x)), x.mean(), (abs(z) <= 1.96).mean(), (abs(z) <= 1).mean()])
        if S: S = np.array(S); m = S.mean(0); R.append([n, round(m[0]), round(m[1], 2), f"{S[:, 1].min():.2f} to {S[:, 1].max():.2f}", round(m[2], 2), round(m[3], 2), round(m[4], 3), round(m[5], 3)])
    save("9_Holdout_summary", ["Marks", "Number of marks (mean of 3 repeats)", "RMSE, m", "RMSE, lowest to highest repeat, m", "Median absolute error, m", "Mean error, m", "Inside the 95% range", "Inside 1 SD"], R)
    for r in R: print(" | ".join(map(str, r)))
    s = [d for d in D if ok(d) and d["loo"] is not None]; print("same marks: hold-out RMSE %.3f m, leave-one-out %.3f m, n %d" % (*(np.sqrt(np.mean([(d[k] * FT) ** 2 for d in s])) for k in ("err", "loo")), len(s) / REPEATS))
    print("withheld marks per repeat", len(D) / REPEATS, "; without a prediction because no mark was left on the stream:", sum(not ok(d) for d in D) / REPEATS)


def save(n, h, r):
    with open(rf"{B}\Quality_Checks\{n}.csv", "w", newline="", encoding="utf-8-sig") as fh: w = csv.writer(fh); w.writerow(h); w.writerows(r)


if __name__ == "__main__":
    if "report" not in sys.argv:
        t = time.time(); divide(); compute([("FrenchBroad", k) for k in KEYS], 8); compute([(b, k) for b in list(NAME)[1:] for k in KEYS], 12); print(f"runs finished in {(time.time() - t) / 60:.1f} min")
    report(); sys.stdout.flush(); os._exit(0)
