# Flood profiles, step 2: collects what was read from the printed FIS panels into panels.pkl (one record per panel): axis, 10/2/0.2% lines, stream bed, structure names
# Inputs in _Working\flood_profiles\panel_traces: axis.json (scanned panels), tr_*.json and fixed.json (traced lines, corrected lines), vec_*.json (drawn panels of the preliminary studies), structs.json, todo.json (structure names)
import release_config as C51
import json, glob, pickle, re, csv, numpy as np
S = C51.PROFILES; P = C51.SRC + r"\flood_profiles\panel_traces"; R = pickle.load(open(S + r"\reaches.pkl", "rb")); J = lambda f: json.load(open(P + "\\" + f)); MI = 5280.0
BADBED = {("Watauga", "Cove Creek"): 30700.0, ("Watauga", "Brushy Fork"): 7800.0}      # below these stations the "ground" line of the preliminary study lies above its flood lines, so it is not the stream bed and is left out
for r in R:
    if (r["county"], r["name"]) in BADBED: k = np.asarray(r["bst"], float) > BADBED[(r["county"], r["name"])]; r["nobed"] = True; r["bst"], r["bed"] = np.asarray(r["bst"], float)[k], np.asarray(r["bed"], float)[k]
A = J("axis.json"); FX = J("fixed.json"); TR = {}
for f in sorted(glob.glob(P + r"\tr_*.json"), key=lambda f: int(re.findall(r"tr_(\d+)", f)[0])):
    for r in json.load(open(f)): TR[r["name"]] = r
for n in ("Haywood_55", "Buncombe_43"): TR.pop(n, None)          # replaced by their parts a and b
TR.update(FX)
SPLIT = {"Buncombe_6": 1, "Buncombe_50": 2, "Buncombe_57": 1, "Buncombe_58": 1, "Buncombe_43": 1, "Haywood_55": 1, "Buncombe_70": 2, "Buncombe_99": 1, "Haywood_15": 1}      # heavy squares taken up by a second elevation scale
DROP = {"Buncombe_13", "Transylvania_14"}                        # drawn for a stream or channel that is not ours
CHECK1 = {f"Buncombe_{k}" for k in (9, 11, 14, 15, 26, 32, 56, 76, 87, 97, 103)} | {"Avery_28", "Haywood_9", "Jackson_24", "Transylvania_10", "Transylvania_38"}      # print and digital 1% differ in places
CLOSE2 = {"Henderson_53", "Haywood_19", "Transylvania_15", "Buncombe_2", "Buncombe_15", "Buncombe_16"}
nz = lambda s: re.sub(r"[^a-z0-9]", "", re.sub(r"\(.*?\)", "", s.lower())); par = lambda s: (re.findall(r"\((.*?)\)", s) or [""])[0].lower()
def one(ids):                                                    # digital 1% line of the reaches on a panel
    q = np.array(sorted((a, b) for i in ids for a, b in zip(R[i]["fst"], R[i]["fw"]) if np.isfinite(b))); u = np.r_[True, np.diff(q[:, 0]) > 0]; return q[u, 0], q[u, 1]
def bed(ids):
    q = np.array(sorted((a, b) for i in ids for a, b in zip(R[i]["bst"], R[i]["bed"]) if np.isfinite(b)))
    if len(q) < 2: return None
    u = np.r_[True, np.diff(q[:, 0]) > 0]; return q[u, 0], q[u, 1]
def line(st, el): x, y = np.array(st, float), np.array(el, float); x = np.maximum.accumulate(x + np.arange(len(x)) * 1e-6); return x, y
def finish(p, L, gaps, d1):                                      # L: class -> list of (stations, elevations); order check against the digital 1% line
    ax = p["x1"] - p["x0"]; fx, fw = one(p["reaches"]); lo, hi = p["lo"], p["hi"]; X = np.unique(np.r_[[lo, hi], fx[(fx > lo) & (fx < hi)], *[v[0][(v[0] > lo) & (v[0] < hi)] for k, v in L.items() if k in ("0.2", "2", "10")], np.linspace(lo, hi, 800)]); o = np.interp(X, fx, fw); o[(X < fx[0] - 1) | (X > fx[-1] + 1)] = np.nan
    Y = {k: np.interp(X, *L[k], left=np.nan, right=np.nan) for k in ("0.2", "2", "10") if k in L}; bad = np.zeros(len(X), bool)
    with np.errstate(invalid="ignore"):
        for k, y in Y.items(): bad |= (y < o - 0.5) if k == "0.2" else (y > o + 0.5)
        if d1 is not None: bad |= abs(np.interp(X, *d1) - o) > 1.0
    g = np.zeros(len(X), bool); i = 0                             # short mismatches at steps are put in order; long ones are left out
    while i < len(X):
        if bad[i]:
            j = i
            while j + 1 < len(X) and (bad[j + 1] or (bad[j + 1:] & (X[j + 1:] < X[j] + 0.012 * ax)).any()): j += 1
            if X[j] - X[i] > 0.012 * ax: g[i:j + 1] = True
            i = j + 1
        else: i += 1
    p["left_out"] = round(float(np.interp(X, X, g).mean()) if g.any() else 0, 3); p["lines"] = {}; two = None
    for k in ("0.2", "2", "10"):
        if k not in Y: continue
        y = Y[k].copy(); y[g] = np.nan; q = np.where(np.isfinite(o), o, np.nan); y = np.fmax(y, np.where(np.isfinite(y), q, np.nan)) if k == "0.2" else np.fmin(y, np.where(np.isfinite(y), q, np.nan))
        if k == "10" and two is not None: y = np.fmin(y, np.where(np.isfinite(y), two, np.nan))
        for a, b in gaps.get(k, []): y[(X >= a) & (X <= b)] = np.nan
        fin = np.isfinite(y).astype(int); e1 = np.where(np.diff(np.r_[0, fin, 0]))[0].reshape(-1, 2)      # stray pieces shorter than 1.5% of the page between gaps
        if len(e1) > 1:
            for q1, q2 in e1:
                if X[q2 - 1] - X[q1] < 0.015 * ax: y[q1:q2] = np.nan
        if k == "2": two = y
        if np.isfinite(y).mean() > 0.05: p["lines"][k] = (X, y)
    p["missing"] = [k for k in ("10", "2", "0.2") if k not in p["lines"]]
def pick_bed(p, tb, src):                                        # the digital bed where it agrees with the print, otherwise the bed read from the print
    b = bed(p["reaches"]); fx, _ = one(p["reaches"]); a, z = max(p["lo"], fx[0]), min(p["hi"], fx[-1]); g = np.linspace(a, z, 300); p["dbed"] = None
    if b is not None and z > a:
        j = np.searchsorted(b[0], g).clip(1, len(b[0]) - 1); cov = ((g >= b[0][0] - 1) & (g <= b[0][-1] + 1) & (b[0][j] - b[0][j - 1] <= 4000)).mean()      # long gaps between cross sections do not count as covered
        if tb is None: p["bed"], p["bedsrc"] = (b, "digital") if ((b[0] >= a) & (b[0] <= z)).sum() > 1 else (None, ""); return
        k = (b[0] >= a) & (b[0] <= z); d = abs(np.interp(b[0][k], *tb) - b[1][k]) if k.any() else np.array([99.0]); p["dbed"] = (round(float(np.median(d)), 2), round(float(np.percentile(d, 90)), 2), round(float(cov), 2))
        if cov > 0.9 and p["left_out"] > 0.5 and k.sum() >= 5 or cov > 0.9 and np.median(d) < 1 and np.percentile(d, 90) < 2: p["bed"], p["bedsrc"] = b, "digital"; return
    if tb is not None and src == "scan":                         # a false jump at either end of a traced bed, where the line meets the page edge or a grid line
        x, y = tb; e = 0.012 * (p["x1"] - p["x0"])
        while len(x) > 3 and x[-1] - x[-2] < e and abs(y[-1] - y[-2]) > 4: x, y = x[:-1], y[:-1]
        while len(x) > 3 and x[1] - x[0] < e and abs(y[1] - y[0]) > 4: x, y = x[1:], y[1:]
        if len(x) < len(tb[0]): print("bed end trimmed:", p["id"], len(tb[0]) - len(x), "points")
        tb = (x, y)
    if tb is not None: k = (tb[0] >= p["lo"] - 1) & (tb[0] <= p["hi"] + 1); p["bed"], p["bedsrc"] = (tb[0][k], tb[1][k]), src
    else: p["bed"], p["bedsrc"] = None, ""
# third part of Buncombe 70P, printed with a third elevation scale; read by eye
TR["Buncombe_70c"] = dict(name="Buncombe_70c", rng=[6000.0, 7360.0], reaches=TR["Buncombe_70b"]["reaches"], lines={k: dict(st=[6000.0, 6280.0, 6730.0, 7000.0, 7360.0], el=e, hid=None) for k, e in {"0.2": [1903.9, 1906.8, 1909.4, 1911.9, 1913.1], "1": [1901.7, 1903.5, 1907.8, 1909.7, 1910.1], "2": [1900.8, 1902.2, 1907.1, 1908.6, 1909.3], "10": [1898.7, 1899.9, 1903.5, 1906.0, 1906.8], "bed": [1886.5, 1888.0, 1890.4, 1893.5, 1896.2]}.items()})
PAN = []
for n, a in A.items():
    if n in DROP: continue
    t = [TR[k] for k in ((n + "a", n + "b", n + "c") if n in SPLIT else (n,)) if k in TR]; per = (a["x1"] - a["x0"]) / 13; x1 = a["x1"] - SPLIT.get(n, 0) * per
    p = dict(id=n, county=a["county"], k=a["k"], stream=a["stream"], ed="eff", unit=a["unit"], x0=a["x0"], x1=x1, step=a["xstep"], reaches=sorted({i for r in t for i in r["reaches"]}), err=round(0.02 * a["ystep"], 1), scan=True); L = {}; G = {}
    p["lo"], p["hi"] = min(r["rng"][0] for r in t), max(r["rng"][1] for r in t)
    for r in t:
        for k, v in r["lines"].items():
            if k in r.get("drop", []): continue
            x, y = line(v["st"], v["el"]); lo, hi = r["rng"]; q = np.unique(np.r_[lo, x[(x > lo) & (x < hi)], hi]); y = np.interp(q, x, y); L.setdefault(k, []).append((q, y)); G.setdefault(k, []).extend(r.get("gap", {}).get(k, []) + (v["hid"] or []))
    L = {k: line(*[np.concatenate([u[i] for u in v]) for i in (0, 1)]) for k, v in L.items()}
    finish(p, L, G, L.get("1") if n in CHECK1 else None); pick_bed(p, L.get("bed"), "scan"); p["note2"] = n in CLOSE2 and "2" in p["missing"]; PAN.append(p)
for f in sorted(glob.glob(P + r"\vec_*.json")):
    for v in json.load(open(f)):
        px = lambda x: np.polyval(v["bx"], x); py = lambda y: np.polyval(v["by"], y); L = {}
        if (v["county"], v["k"]) == ("Mitchell", 58):                # the first piece of the 0.2% line was read as stream bed
            j = [z for z in v["lines"] if z[0] == "bed"]; i = int(np.argmax([np.mean(py(np.array(z[1], float)[:, 1])) for z in j])); j[i][0] = "0.2"
        if v["county"] == "Watauga" and v["k"] in (8, 9, 13, 14, 15, 16, 17, 18): v["lines"] = [z for z in v["lines"] if z[0] != "bed"]
        for z in v["lines"]: q = np.array(z[1], float); L.setdefault(str(z[0]), []).append((px(q[:, 0]), py(q[:, 1])))
        if (v["county"], v["k"]) == ("Yancey", 159): continue
        L = {k: line(*np.array(sorted((a, b, i) for u in w for i, (a, b) in enumerate(zip(*u))), float).T[:2]) if len(w) > 1 else line(*(w[0] if w[0][0][0] <= w[0][0][-1] else (w[0][0][::-1], w[0][1][::-1]))) for k, w in L.items()}; ref = L.get("1") or L.get("0.2")
        if ref is None: print("no lines", v["county"], v["k"]); continue
        if "2" in L:                                             # a few points read into the 2% class where the panel prints no 2% line
            u = ref[0]; c = ((L["2"][0][-1] - L["2"][0][0]) / (u[-1] - u[0]), np.mean(np.interp(u, *L["2"]) > np.interp(u, *ref) + 0.5), np.mean(np.interp(u, *L["2"]) < np.interp(u, *L["10"]) - 0.5) if "10" in L else 0)
            if c[0] < 0.8 or max(c[1:]) > 0.05: del L["2"]
        x0, x1 = sorted(px(np.array([v["box"][0], v["box"][2]]))); ids = []
        for i, r in enumerate(R):
            if nz(r["name"]) != nz(v["stream"]) or v["county"] not in r["county"] + " " + (r["joint"] or "") or (par(r["name"]) and par(v["stream"]) and par(r["name"]) != par(v["stream"])): continue
            g = np.isfinite(r["fw"]) & (r["fst"] >= ref[0][0]) & (r["fst"] <= ref[0][-1])
            if g.sum() and "1" in L and np.median(abs(np.interp(r["fst"][g], *L["1"]) - r["fw"][g])) < 1: ids.append(i)
        if not ids: continue
        p = dict(id=f"{v['county']}_{v['k']}", county=v["county"], k=v["k"], stream=v["stream"], ed="pre", unit=1.0, x0=round(float(x0), -1), x1=round(float(x1), -1), step=None, reaches=ids, err=0.1, scan=False, lo=float(ref[0][0]), hi=182925.0 if (v["county"], v["k"]) == ("Yancey", 64) else float(ref[0][-1])); finish(p, L, {}, None); pick_bed(p, L.get("bed"), "drawing"); p["note2"] = False
        p["names"] = [(float(px(t[0])), t[3].title().replace("(Culvert)", "").replace("(Bridge)", "").strip()) for t in v["text"] if not re.fullmatch(r"[\d.,]+", t[3])]; PAN.append(p)
# panel 159P of Yancey County is a scan inside a drawn set; read by eye
ids = [i for i, r in enumerate(R) if r["name"] == "South Toe River" and "Yancey" in r["county"] + " " + (r["joint"] or "")]; L = {"0.2": ([93423, 95490, 97201, 101763, 103402, 104000], [2642, 2648.8, 2654.2, 2666.4, 2672.5, 2674.5]), "2": ([93423, 94000, 97000, 98000, 100000, 102000, 103000, 104000], [2633.4, 2635.4, 2644.8, 2647.7, 2653.8, 2660.3, 2663.5, 2667.1]), "10": ([93459, 94000, 95000, 96000, 97000, 98000, 99000, 100000, 101000, 102000, 103000, 104000], [2628.2, 2630, 2633.2, 2636.3, 2639.5, 2642.6, 2645.9, 2649.3, 2652.6, 2656, 2659.3, 2662.5]), "bed": ([93423, 95220, 97950, 101848, 103794, 104000], [2611.1, 2616.8, 2628.6, 2643, 2646.5, 2647.6])}
p = dict(id="Yancey_159", county="Yancey", k=159, stream="South Toe River", ed="pre", unit=1.0, x0=91000.0, x1=104000.0, step=1000, reaches=ids, err=0.3, scan=True, lo=93423.0, hi=104000.0); L = {k: line(*v) for k, v in L.items()}; finish(p, L, {}, None); pick_bed(p, L["bed"], "scan"); p["note2"] = False; PAN.append(p)
# structure names
EX = {0: "Old Toe River Road, SR 1157", 1: "Private Dr", 2: "Private Dr", 3: "Private Dr", 4: "Dam", 15: "Shenandoah Terrace", 16: "Dam", 17: "Killian Road", 18: "Interstate 26", 20: "NC 81", 21: "US 70", 35: "Sand Hill Road, SR 3412, and dam", 36: "Private Drive", 37: "Private Drive", 38: "Ox Creek", 40: "Lake Kenilworth Dam", 41: "Railroad", 43: "I-240", 45: "US 25", 47: "US 25", 51: "NC Hwy 110, SR 1909", 52: "Max Thompson Road, SR 1105", 53: "US Hwy 276", 54: "Goat Knob Trail", 55: "US Hwy 276", 56: "Private Drive", 59: "Happy Hollow Drive", 60: "Jay Drive / US Hwy 19/23", 62: "Grace Lane", 63: "Heart Lane", 65: "Private Drive", 66: "NC Hwy 215, Champion Drive, SR 1643", 67: "I-40", 70: "Wells Road, SR 1869", 71: "US Hwy 23", 72: "Private Drive", 73: "I-40", 78: "Dam", 79: "Mountain Springs Lane", 81: "US Hwy 19", 82: "Tracy Grove Road, SR 1932", 96: "Old Spartanburg Highway, SR 1764", 99: "Railroad", 101: "West Barkers Creek Road, SR 1392", 102: "Jewel J. Revis Memorial Bridge", 103: "Dam", 105: "Sylva Road, US Hwy 23/64/441", 107: "I-26", 109: "Claude Honeycutt Drive, SR 1557", 110: "Hyatt Creek Road, SR 1168"}
GONE = {7, 9, 10, 26, 61, 104, 106}                  # the same crossing is taken at its printed place, or not a structure
T = J("todo.json"); NM, ADD, RM = {}, {}, {}                     # (county, stream) -> {digital station: name}, [(station, name)], {digital stations}
for i, (f, n, q) in enumerate(T):
    k = (A[n]["county"], A[n]["stream"])
    if i in EX: NM.setdefault(k, {})[q[0]] = EX[i]
    if i in GONE: RM.setdefault(k, set()).add(q[0])
FIX = {("Buncombe_1", 5): "Secondary Road", ("Madison_15", 3): "Redmon Bridge / Little Pine Road, SR 1135 (approximate location)"}
for n, o, u in J("structs.json"):
    k = (A[n]["county"], A[n]["stream"])
    for q in o:
        t = q[2]
        if (n, q[1]) == ("Madison_15", 2): continue
        if (n, q[1]) == ("Madison_15", 3): ADD.setdefault(k, []).append((646798.0, FIX[(n, 3)])); continue
        if (n, q[1]) == ("Buncombe_103", 3): q[3] = 2600.0
        if (n, q[1]) == ("Buncombe_42", 0): ADD.setdefault(k, []).append((78215.0, "Railroad")); continue
        if (n, q[1]) == ("Buncombe_42", 1): NM.setdefault(k, {})[78514.3] = t; continue
        if q[4] is not None: NM.setdefault(k, {})[q[4]] = t
        else: ADD.setdefault(k, []).append((q[3], t))
ADD.setdefault(("Buncombe", "Reems Creek"), []).append((28930.0, "Dam"))      # printed on panel 73P, not in the digital data
SRC = {k: sorted({(round(a), b) for a, b in v}) for k, v in ADD.items()}
for k, v in SRC.items():                                         # the same added structure read on two panels
    o = []
    for z in v:
        if not (o and z[1] == o[-1][1] and z[0] - o[-1][0] < 60): o.append(z)
    SRC[k] = o
pickle.dump(dict(panels=sorted(PAN, key=lambda p: (p["county"], p["k"])), names=NM, add=SRC, gone=RM), open(S + r"\panels.pkl", "wb"))
with open(S + r"\FIS_Flood_Lines.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(["county", "stream", "panel", "edition", "source", "annual_chance_percent", "station_ft", "elev_ft_navd88"])
    for p in PAN:
        for k, (x, y) in p["lines"].items():
            keep = [i for i in range(len(x)) if np.isfinite(y[i])]
            m = [i for j, i in enumerate(keep) if j in (0, len(keep) - 1) or i - 1 != keep[j - 1] or i + 1 != keep[j + 1] or abs(y[i] - np.interp(x[i], [x[i - 1], x[i + 1]], [y[i - 1], y[i + 1]])) > 0.004]
            w.writerows([p["county"], p["stream"], f"{p['k']}P", "effective" if p["ed"] == "eff" else "preliminary", "traced from scan" if p["scan"] else "taken from drawing", k, round(x[i], 1), round(y[i], 2)] for i in m)
if __name__ == "__main__":
    print(len(PAN), "panels", sum(p["scan"] for p in PAN), "scans"); print("left out > 3%:", [(p["id"], p["left_out"]) for p in PAN if p["left_out"] > .03]); print("missing lines:", [(p["id"], p["missing"]) for p in PAN if p["missing"] and p["county"] != "Watauga"]); print("Watauga without 2%:", sum("2" in p["missing"] for p in PAN if p["county"] == "Watauga"))
    print("bed from print:", [(p["id"], p["dbed"]) for p in PAN if p["bedsrc"] in ("scan", "drawing")]); print("no bed:", [p["id"] for p in PAN if not p["bedsrc"]])