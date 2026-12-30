# Flood profiles, step 3: draws one page. profiles_draw.py plan | sample <county> <sheet number> <out.png>. The county files are made by profiles_book.py
# Layout follows the flood profile panels of the Flood Insurance Studies: elevation against published stream distance, 1% profile, stream bed, structures, confluences and lettered cross-sections, plus the Helene peak and its 95% range.
import release_config as C51
import textwrap, pickle, sys, math, csv, os, re, warnings
import numpy as np, matplotlib
warnings.filterwarnings("ignore"); matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MultipleLocator, FuncFormatter
from matplotlib.legend_handler import HandlerBase; from matplotlib.text import Text; from matplotlib.lines import Line2D; from matplotlib.patches import Patch
matplotlib.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "font.size": 9, "path.simplify": True})
V = C51.B; S = C51.PROFILES; OUT = (C51.PROFILES + r"\out"); BLUE = "#1f5fa8"; TRIB = "0.15"; KSD = float(os.environ.get("KSD", "1")); RNG = "68% range (±1 SD)" if KSD == 1 else "95% range"; R = pickle.load(open(S + r"\reaches.pkl", "rb")); MI = 5280.0; NICE = {"lds_conley_crk": "Conley Creek", "KC LOMR": "Tributary “KC” (letter of map revision)"}
from matplotlib.path import Path
_a = np.radians([90, 150, 210, 270, 330, 390]); _h = [(math.cos(q), math.sin(q)) for q in _a]
HEX = Path(_h + [_h[0], (0, 1), (0, 1.55)], [1, 2, 2, 2, 2, 2, 79, 1, 2])
def hexmark(radius): return dict(marker=HEX, ms=2 * 1.55 * radius, mfc="white", mec="0.15", mew=0.7, ls="")
def brk(x, y, gap): x, y = np.asarray(x, float), np.asarray(y, float); j = np.where(np.diff(x) > gap)[0] + 1; return np.insert(x, j, np.nan), np.insert(y, j, np.nan)
# structure names as printed on the flood profile panels: (county, stream): panels, [(station in miles, type, printed name)]
PRINTED = {("Buncombe", "Swannanoa River"): [(79042, "Bridge", "Davidson Road, SR 2432"), (83592, "Bridge", "Riverwood Road, SR 2436"), (87038, "Bridge", "Whitson Avenue, SR 2727"), (107173, "Bridge", "N Blue Ridge Road, SR 2500"), (109876, "Bridge", "Rec Park Drive"), (110024, "Culvert", "I-40"), (112882, "Bridge", "S Blue Ridge Road"), (116458, "Culvert", "I-40"), (117415, "Bridge", "Foot Bridge"), (117902, "Bridge", "Black Mountain Avenue"), (118338, "Culvert", "NC Hwy 9"), (120198, "Bridge", "Railroad"), (122061, "Culvert", "Private Road"), (123250, "Bridge", "I-40"), (125724, "Culvert", "E Old US Hwy 70, SR 2702")],
           ("Buncombe", "French Broad River"): [(142.115 * MI, "Dam", "Craggy Dam", "add"), (143.09 * MI, "Bridge", "Old Leicester Highway, SR 1002"), (145.72 * MI, "Bridge", "Pearson Bridge Road"), (147.07 * MI, "Bridge", "Railroad", "add"), (147.24 * MI, "Bridge", "I-240, NC 23, NC 19, and NC 74A"), (147.26 * MI, "Bridge", "Patton Avenue"), (147.34 * MI, "Bridge", "West Haywood Street"), (147.67 * MI, "Bridge", "Haywood Road")],
           ("Haywood", "Pigeon River"): [(200404.5, "Bridge", "NC Hwy 215 S", 200504), (200912.5, "Bridge", "NC Hwy 215 N", 200817), (202105.5, "Bridge", "Railroad"), (203259.5, "Footbridge", "Catwalk"), (204025, "Bridge", "Railroad"), (204415.5, "Bridge", "Park Street"), (204804, "Bridge", "Main Street, US Hwy 19/23"), (207402, "Bridge", "Pigeon Street"), (209216.5, "Bridge", "Penland Street, NC Hwy 215", 209366)],
           ("Madison", "French Broad River"): [(125.083 * MI, "Bridge", "Meadows Town Road, SR 1001"), (661690, "Dam", "Capitola Dam", "add")]}     # "add": drawn on the printed panel but missing from the digital structures; a number: station read from the panel, where the digital one is off by 75 ft or more
BADBED = {("Watauga", "Cove Creek"): 30700.0, ("Watauga", "Brushy Fork"): 7800.0}      # below these stations the "ground" line of the preliminary study lies above its flood lines, so it is not the stream bed and is left out
for r in R:
    if (r["county"], r["name"]) in BADBED: k = np.asarray(r["bst"], float) > BADBED[(r["county"], r["name"])]; r["nobed"] = True; r["bst"], r["bed"] = np.asarray(r["bst"], float)[k], np.asarray(r["bed"], float)[k]
PAN = pickle.load(open(S + r"\panels.pkl", "rb"))                # panels of the printed studies, from profiles_panels.py
def printed(r):
    p = PRINTED.get((r["county"], r["name"]))
    if p:
        o = list(r["structs"]); n = 0
        for z in p:
            if z[-1] == "add": o.append(z[:3]); continue
            i = min(range(len(o)), key=lambda i: abs(o[i][0] - z[0])); assert abs(o[i][0] - z[0]) < 32, (r["name"], z, o[i]); o[i] = (z[3] if len(z) > 3 else o[i][0], z[1], z[2]) + tuple(o[i][3:]); n += 1
        r["structs"] = o; r["printed"] = True
def prep(r, panel):                                          # the reach (or the reaches) drawn on one panel, with the bed that belongs to it, cut where the panel's own profile stops and a neighbor carries on
    if not panel: return r
    ids = panel["reaches"]; r = dict(R[ids[0]]); q = [R[i] for i in sorted(ids, key=lambda i: np.nanmin(R[i]["st"]))]; r["name"] = panel["stream"] if len(ids) > 1 else r["name"]
    if len(q) > 1:
        for keys in (("st", "s", "w", "sd", "m", "low"), ("fst", "fw"), ("bst", "bed")):
            for n in keys: r[n] = np.concatenate([np.r_[np.asarray(u[n], float), (np.asarray(u[keys[0]], float)[-1:] + 0.01) if n == keys[0] else [0.0 if n in ("m", "low") else np.nan] * min(1, len(u[keys[0]]))] for u in q])
        r["m"], r["low"] = r["m"] > 0, r["low"] > 0
        for n in ("hwm", "structs", "conf", "gauges", "xs"):
            o = []
            for u in q:
                for z in u[n]:
                    if not any(abs(z[0] - v[0]) < 1 and z[1:3] == v[1:3] for v in o): o.append(z)
            r[n] = sorted(o, key=lambda z: z[0])
        own = {z[1] for z in r["conf"]} & {r["name"]}; r["conf"] = [z for z in r["conf"] if z[1] not in own]
    b = panel["bed"]; r["bst"], r["bed"] = b if b else (np.zeros(0), np.zeros(0)); r["bedkind"] = panel["bedsrc"]; r["bedsrc"] = {"scan": "Stream bed, traced from scan", "drawing": "Stream bed, from FIS drawing"}.get(panel["bedsrc"], "Stream bed, state digital data")
    a, e = panel["show"]; r["m"], r["low"] = r["m"] & (r["st"] >= a) & (r["st"] <= e), r["low"] & (r["st"] >= a) & (r["st"] <= e)
    for q, v in (("fst", "fw"), ("bst", "bed")): r[q], r[v] = cutline(r[q], r[v], a, e, 4000 if q == "bst" and panel["bedsrc"] == "digital" else 1e12)
    for q in ("hwm", "structs", "conf", "gauges", "xs"): r[q] = [z for z in r[q] if a <= z[0] <= e]
    return r
GNAME = {"HOMINY CREEK NR WEST ASHEVILLE, NC": "Hominy Creek near West Asheville", "Pigeon River (NC) near (W Fork) nr Retreat": "West Fork Pigeon River near Retreat", "Pigeon River (NC) above (W Fork) Abv Lake Logan": "West Fork Pigeon River above Lake Logan", "Mud Creek (NC) at N Main St 1 N Hendersonville": "Mud Creek at North Main Street, Hendersonville", "Tuckasegee River at sr1172 nr Cullowhee": "Tuckasegee River at SR 1172 near Cullowhee", "Tuckasegee River at Barkers creek nr Dillsboro": "Tuckasegee River at Barkers Creek near Dillsboro", "S Toe River below Whiteoak Ck, 2 SSE Celo": "South Toe River below Whiteoak Creek near Celo", "French Broad River above Silver Mine Ck, in Hot Springs": "French Broad River at Hot Springs", "French Broad River at Grove Bridge Rd, in Blantyre": "French Broad River at Blantyre"}
def top_of(xx, x, y): v = np.interp(xx, x, y, left=np.nan, right=np.nan); return np.nanmax(v) if np.isfinite(v).any() else -1e9      # highest and lowest value of a line over a stretch, without extending the line past its ends
def low_of(xx, x, y): v = np.interp(xx, x, y, left=np.nan, right=np.nan); return np.nanmin(v) if np.isfinite(v).any() else 1e9
def stub(x, y, a, b): x = np.asarray(x, float)[np.isfinite(y)]; x = x[(x >= a) & (x <= b)]; return len(x) < 2 or x.max() - x.min() < 0.02 * (b - a)      # shorter than 2% of the page: left out
def clip(x, y, a, b):                                        # a line cut to the page, with its values at the page edges
    g = np.isfinite(y); x, y = np.asarray(x, float)[g], np.asarray(y, float)[g]; n = np.argsort(x, kind="stable"); x, y = x[n], y[n]
    if len(x) < 2 or x[0] >= b or x[-1] <= a: return np.zeros(0), np.zeros(0)
    e = np.array([v for v in (a, b) if x[0] < v < x[-1] and not (x == v).any()]); k = (x >= a) & (x <= b); X, Y = np.r_[x[k], e], np.r_[y[k], np.interp(e, x, y)]; n = np.argsort(X, kind="stable"); return X[n], Y[n]
def cutline(x, y, a, b, gap=1e12):                           # the same for a line with breaks: the breaks stay
    x, y = np.asarray(x, float), np.asarray(y, float); X, Y = [], []
    for i in range(len(x)):
        if i:
            for v in (a, b):
                if x[i - 1] < v < x[i] and x[i] - x[i - 1] <= gap and np.isfinite(y[i - 1] + y[i]): X.append(v); Y.append(y[i - 1] + (y[i] - y[i - 1]) * (v - x[i - 1]) / (x[i] - x[i - 1]))
        if a <= x[i] <= b: X.append(x[i]); Y.append(y[i])
    return np.array(X), np.array(Y)
def bedparts(r, a, b):                                       # the digital bed is not drawn across stretches of more than 4,000 ft without a cross section
    x, y = np.asarray(r["bst"], float), np.asarray(r["bed"], float); g = np.isfinite(y); x, y = x[g], y[g]; n = np.argsort(x, kind="stable"); x, y = x[n], y[n]; j = np.where(np.diff(x) > 4000)[0] + 1 if r.get("bedkind", "digital") == "digital" else []
    return [q for q in (clip(p, v, a, b) for p, v in zip(np.split(x, j), np.split(y, j)) if len(p) > 1) if len(q[0]) > 1]
def floods(r, panel): return {k: v for k, v in panel["lines"].items()} if panel else {}
D1 = (8, 2.2, 2, 2, 2, 2.2); FSTY = {"0.2": dict(color="0.38", lw=0.9), "2": dict(color="0.38", lw=0.9, dashes=(10, 2.4, 2.4, 2.4)), "10": dict(color="0.38", lw=0.9, dashes=(3.4, 2))}      # line patterns of the FIS legend
def windows(r):
    miles = np.nanmax(r["st"]) > 100000 and r["published"]; W = 2.6 * MI if miles else 6500.0; ok = (r["m"] | r["low"]); s = r["st"][ok]; lo, hi = s.min(), s.max(); step = 0.2 * MI if miles else 500.0
    lo = min([lo] + [h[0] for h in r["hwm"]]); a = 0.0 if -5 <= lo < 0 else math.floor(lo / step) * step; o = []
    while a < hi - 1e-6:
        k = ok & (r["st"] >= a) & (r["st"] <= a + W)
        if k.sum() > 1: o.append((a, a + W)); a += W
        else: a = math.floor(s[s > a].min() / step) * step if (s > a + W).any() else hi
    return miles, o
def labels(ax, items, top, x0, x1):                      # vertical labels at the top, moved sideways where they would touch
    items = sorted(i for i in items if x0 < i[0] < x1); w = (x1 - x0) * 0.0135; pos = []
    for x, t, _ in items: pos.append(max(x, pos[-1] + w) if pos else x)
    if pos and pos[-1] > x1 - w / 2:
        pos[-1] = x1 - w / 2
        for i in range(len(pos) - 2, -1, -1): pos[i] = min(pos[i], pos[i + 1] - w)
    tr = ax.get_xaxis_transform()
    for (x, t, c), p in zip(items, pos):
        ax.plot([x, x, p], [0.70, 0.735, 0.75], transform=tr, color=c, lw=0.6, clip_on=False); t = textwrap.fill(t, max(28, len(t) // 2 + 6)) if len(t) > 46 else t; n = max(map(len, t.split("\n"))); ax.text(p, 0.755, t, transform=tr, rotation=90, ha="center", va="bottom", fontsize=min(5.3 if "\n" in t else 6.6, 6.6 * 38 / max(n, 1)), linespacing=1.0, color=c, bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
class IdKey(HandlerBase):                                    # legend symbol for the HWM-ID: a sample number on its pale line, as above the graph
    def create_artists(self, lg, o, x0, y0, w, h, fs, tr):
        c = x0 + w / 2; return [Line2D([c, c], [-6, -1], color="#d1382c", lw=0.6, alpha=0.7, transform=tr), Text(c, 0, "123", rotation=90, ha="center", va="bottom", fontsize=6, color="#8f2119", transform=tr)]
IDIN = os.environ.get("IDPOS", "in") == "in"                 # HWM-IDs inside the graph just above the points ("in") or on a strip above the graph ("top")
def xsno(q):                                                 # cross section number as printed: station in hundreds of feet
    return f"{(int(q[1]) + 50) // 100:03d}" if str(q[1]).isdigit() and q[0] >= 1000 and abs(int(q[1]) - q[0]) < 100 else str(q[1])
def page(r, miles, a, b, no, tot, tag, simple=False, panel=None):   # simple: observed marks and the 1% flood only, without the mapped Helene surface
    r = prep(r, panel); FL = {n: v for n, v in floods(r, panel).items() if not stub(*clip(*v, a, b), a, b)}; U = MI if miles else 1.0; fig = plt.figure(figsize=(14, 8.5)); ax = fig.add_axes([0.055, 0.085, 0.775, 0.85]); k = (r["st"] >= a) & (r["st"] <= b) & (r["m"] | r["low"]); fk = (r["fst"] >= a - 3000) & (r["fst"] <= b + 3000); bk = (r["bst"] >= a - 3000) & (r["bst"] <= b + 3000)
    x = r["st"]; w = r["w"]; sd = r["sd"]; H = [h for h in r["hwm"] if a <= h[0] <= b]; one_ = cutline(r["fst"], r["fw"], a, b); one_ = (np.zeros(0), np.zeros(0)) if stub(*one_, a, b) else one_; BP = [q for q in bedparts(r, a, b) if not stub(*q, a, b)]
    last = {0: -9e9, 1: -9e9, 2: -9e9}; pw = (b - a) * 0.0205; xs = [(q[0], xsno(q)) for q in r["xs"] if a <= q[0] <= b]; row = []
    for s_, tx in xs:
        lv = next((v for v in last if s_ - last[v] > pw), None)
        if lv is not None: last[lv] = s_; row.append((s_, tx, lv))
    nr = 1 + max([q[2] for q in row], default=0)
    y = np.concatenate([w[k] if not simple else w[:0], *[clip(*v, a, b)[1] for v in FL.values()], one_[1], *[q[1] for q in BP], [h[1] for h in H], [g[1] for g in r["gauges"] if a <= g[0] <= b]]); y = y[np.isfinite(y)]; lo, hi = y.min(), y.max()
    # vertical scale: the tightest span at which the profile fits below the labels and clears the hexagons under it
    base = []
    for p_, q_ in ((r["st"][k], w[k]), one_, *BP, *[clip(*v, a, b) for v in FL.values()]):
        g_ = np.isfinite(q_); p_, q_ = p_[g_], q_[g_]; oo = np.argsort(p_)
        if len(p_): base.append((p_[oo], q_[oo]))
    MJ = {250: 50, 350: 50, 40: 5, 60: 10, 80: 10, 100: 10, 120: 20, 160: 20, 200: 20, 300: 50, 400: 50, 600: 100, 800: 100}
    def under(s_): return min(low_of(np.linspace(s_ - pw / 2, s_ + pw / 2, 9), p_, q_) for p_, q_ in base)
    need = [(under(s_), 0.027 + 0.052 * lv + 0.050) for s_, tx, lv in row]
    for span in (40, 60, 80, 100, 120, 160, 200, 250, 300, 350, 400, 600, 800, 1000, 1500, 2000, 3000):
        M = MJ.get(span, 200); top = min([lo - 0.03 * span] + [e - q * span for e, q in need]); y0 = math.floor(top / M) * M; y1 = y0 + span
        near = [q[0] for q in r["structs"] + r["conf"] if any(abs(q[0] - m_[0]) < 0.03 * (b - a) for m_ in H)] if IDIN else []      # labels here must clear the HWM-IDs
        if hi <= y0 + 0.72 * span and all(max([top_of(np.linspace(s_ - pw, s_ + pw, 9), p_, q_) for p_, q_ in base] + [m_[1] for m_ in H if abs(m_[0] - s_) < pw]) + 0.075 * span <= y0 + 0.70 * span for s_ in near): break
    ax.set_xlim(a / U, b / U); ax.set_ylim(y0, y1); ax.yaxis.set_major_locator(MultipleLocator(M)); ax.yaxis.set_minor_locator(MultipleLocator(M / 5)); X = (panel["step"] or (b - a) / 13) if panel else (b - a) / 13 / U; ax.xaxis.set_major_locator(MultipleLocator(X)); ax.xaxis.set_minor_locator(MultipleLocator(X / 5))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.2f}".rstrip("0") if miles and abs(v * 10 - round(v * 10)) > 1e-6 else f"{v:,.1f}" if miles else f"{v:,.0f}")); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}")); ax.grid(which="major", color="0.72", lw=0.6); ax.grid(which="minor", color="0.90", lw=0.35); ax.set_axisbelow(True)
    sec = ax.secondary_yaxis("right", functions=(lambda v: v * 1200 / 3937, lambda v: v * 3937 / 1200)); sec.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if True else "")); sec.yaxis.set_major_locator(MultipleLocator(next(q for q in (1, 2, 5, 10, 20, 50, 100, 200) if span * 0.3048 / q <= 12))); sec.set_ylabel("Elevation (m NAVD88)", labelpad=0.5)
    def cut(mask, arr): return np.where(mask, arr, np.nan)
    sh = r["m"] | r["low"]
    if not simple: ax.fill_between(x / U, cut(sh, w - KSD * sd), cut(sh, w + KSD * sd), color=BLUE, alpha=0.16, lw=0, zorder=2)
    ax.plot(one_[0] / U, one_[1], color="black", lw=1.1, dashes=D1, zorder=4); [ax.plot(v[0] / U, v[1], zorder=3.6, **FSTY[n]) for n, v in FL.items()]; [ax.plot(q[0] / U, q[1], color="#6b4e2e", lw=1.2, zorder=3) for q in BP]
    if BP:                                         # three short patches of hatching below the bed, as on the FIS panels
        PX, PY = 1085.0, 723.0
        for c in (0.13, 0.47, 0.82):
            for n_ in range(5):
                for d_ in (0, 1):
                    for m_ in range(3):                      # chevrons: three strokes leaning left, then three leaning right
                        X0 = a / U + (c + (n_ * 13 + m_ * 2.6 + 6.5 * d_) / PX) * (b - a) / U
                        q_ = next((q for q in BP if q[0][0] <= X0 * U <= q[0][-1]), None)
                        if q_ is None: continue
                        Y0 = np.interp(X0 * U, *q_); L_h = 7.5 - 0.8 * m_; dx = (1 if d_ else -1) * L_h * 0.75 / PX * (b - a) / U
                        ax.plot([X0, X0 + dx], [Y0, Y0 - L_h / PY * span], color="#6b4e2e", lw=0.6, zorder=2.8)
    if not simple: ax.plot(x / U, cut(r["m"], w), color=BLUE, lw=1.9, zorder=5); ax.plot(x / U, cut(r["low"], w), color=BLUE, lw=1.5, ls=(0, (2, 1.6)), zorder=5)
    for h in H:                                              # hollow dots so that the water-surface line stays visible; IDs are listed beside the graph
        x_ = h[0] / U
        ax.plot(x_, h[1], "o" if h[4] else "x", ms=2.7 if h[4] else 3.4, mfc="white" if h[4] else "none", mec="#d1382c", mew=0.8, zorder=7)
    it = [(q[0] / U, (q[2] or "Unnamed") + ("" if q[1].lower() in (q[2] or "").lower() else f" ({q[1].lower()})" if q[1] and q[1] != "Road" else ""), "0.15") for q in r["structs"]] + [(q[0] / U, "Confluence of " + q[1].split(" (")[0], TRIB) for q in r["conf"] if q[1] != r["name"]]; labels(ax, it, y1, a / U, b / U)
    tq = ax.get_xaxis_transform(); shown = len(row)
    for s_, tx, lv in row:                                   # cross section numbers in hexagons; crowded ones go to a higher row
        yy = 0.027 + 0.052 * lv; ax.plot(s_ / U, yy, transform=tq, zorder=6, clip_on=False, **hexmark(9.0)); ax.text(s_ / U, yy - 0.001, tx, transform=tq, ha="center", va="center", fontsize=min(5.8, 23.0 / max(len(tx), 1)), zorder=6.1)
    nm = NICE.get(r["name"], r["name"]); cty = (r["joint"] + " Counties") if r["joint"] else (panel["county"] if panel else r["county"]) + " County"
    ax.set_xlabel(("Stream distance in " + ("miles" if miles else "feet") + (" (station published in the Flood Insurance Study)" if r["published"] else " above the mouth, measured on the map (no published stations)"))); ax.set_ylabel("Elevation (ft NAVD88)")
    h = [Line2D([], [], color=BLUE, lw=1.9), Line2D([], [], color=BLUE, lw=1.5, ls=(0, (2, 1.6))), Patch(fc=BLUE, alpha=0.16), Line2D([], [], color="black", lw=1.1, dashes=D1), Line2D([], [], color="#6b4e2e", lw=1.2), Line2D([], [], marker="o", ls="", ms=4.6, color="#d1382c"), Line2D([], [], marker="o", ls="", ms=4.6, mfc="white", mec="#d1382c"), Line2D([], [], marker="D", ls="", ms=6, mfc="#f0b429", mec="black"), Line2D([], [], marker="s", ls="", ms=6, mfc="white", mec="0.35")]
    L_ = ["Helene water surface", "Helene, lower confidence", "Helene " + RNG, "1% annual chance flood", r.get("bedsrc", "Stream bed, state digital data"), "High-water mark (HWM)", "HWM not used", "Helene crest at gauge", "Cross section location"]
    h[-1] = Line2D([], [], **hexmark(4.6)); h[6] = Line2D([], [], marker="x", ls="", ms=3.4, mec="#d1382c", mew=0.8)
    h[5] = Line2D([], [], marker="o", ls="", ms=2.7, mfc="white", mec="#d1382c", mew=0.8)
    on = [not simple, not simple and bool((r["low"] & k).any()), not simple, len(one_[0]) > 0, bool(BP), any(q[4] for q in H), any(not q[4] for q in H), False, True]
    h.insert(8, Line2D([], [], ls="")); L_.insert(8, " "); on.insert(8, True)      # empty row that separates the hexagon and its line from the symbol above
    ik = Line2D([], [], ls="")
    h.insert(7, ik); L_.insert(7, "HWM-ID" if IDIN else "HWM-ID (above the graph)"); on.insert(7, bool(H))
    for i_, n in ((3, "0.2"), (5, "2"), (6, "10")): h.insert(i_, Line2D([], [], **FSTY[n])); L_.insert(i_, n + "% annual chance flood"); on.insert(i_, n in FL)
    fig.legend([q for q, z in zip(h, on) if z], [q for q, z in zip(L_, on) if z], loc="lower left", bbox_to_anchor=(0.872, 0.075), fontsize=6.4, frameon=False, handlelength=3.6, borderpad=0, handler_map={ik: IdKey()}, labelspacing=0.7 if FL else 1.0)
    fig.text(0.918, 0.955, "HURRICANE HELENE\nFLOOD PROFILES", rotation=90, ha="center", va="top", fontsize=11, weight="bold"); fig.text(0.944, 0.955, nm, rotation=90, ha="center", va="top", fontsize=min(13, 13 * 26 / len(nm))); fig.text(0.966, 0.955, cty + ", North Carolina", rotation=90, ha="center", va="top", fontsize=min(10, 10 * 35 / len(cty + ", North Carolina"))); fig.text(0.984, 0.955, f"September 2024 · dataset version 5.2{tag}", rotation=90, ha="center", va="top", fontsize=6.3 if tag else 7.5, color="0.3"); fig.text(0.948, 0.03, no, ha="center", fontsize=15, weight="bold"); fig.text(0.948, 0.015, (panel["county"] + " County") if panel else r["county"] + " County", ha="center", fontsize=6.4, color="0.2")
    def ranges(v):
        v = sorted({int(q) for q in v if str(q).isdigit()}); o = []
        for q in v:
            if o and q == o[-1][1] + 1: o[-1][1] = q
            else: o.append([q, q])
        return ", ".join(str(p) if p == q else (f"{p}, {q}" if q == p + 1 else f"{p}\u2013{q}") for p, q in o)
    ids = [("High-water marks on this sheet", [q[2] for q in H if q[4]]), ("Marks not used", [q[2] for q in H if not q[4]])]; txt = "\n\n".join(n + ":\n" + textwrap.fill(ranges(v), 27, break_long_words=False) for n, v in ids if v)
    gs = [g for g in r["gauges"] if a <= g[0] <= b]; side = lambda q: next((0 if g[0] - max([m_[0] for m_ in H if m_[0] < g[0] - 25], default=-9e9) >= min([m_[0] for m_ in H if m_[0] > g[0] + 25], default=9e9) - g[0] else 2 for g in gs if abs(q[0] - g[0]) <= 25), None)
    def order(q): sd_ = side(q); g0 = next((g[0] for g in gs if abs(q[0] - g[0]) <= 25), q[0]); return (q[0], 0) if sd_ is None else (g0, sd_)
    hs = sorted([(*order(q), q) for q in H] + [(g[0], 1, None) for g in gs], key=lambda q: (q[0], q[1], q[2][0] if q[2] else 0)); pin = {i: q[0] / U for i, q in enumerate(hs) if q[1] == 1}; hs = [q[2] or (q[0], None) for q in hs]; wd = (b - a) / U * 0.0092; ps = []         # mark IDs on a strip above the graph, in station order, each tied to its dot by a pale line
    for q in hs: ps.append(max(q[0] / U, ps[-1] + wd) if ps else q[0] / U)
    for _ in range(300):                                     # spread crowded numbers evenly to both sides
        for n_ in range(len(ps)): ps[n_] += 0.2 * (hs[n_][0] / U - ps[n_])
        for n_ in range(1, len(ps)):
            o_v = wd - (ps[n_] - ps[n_ - 1])
            if o_v > 0: ps[n_] += o_v / 2; ps[n_ - 1] -= o_v / 2
        for n_, v_ in pin.items(): ps[n_] = v_
    tr = ax.get_xaxis_transform()
    if IDIN and hs:                                          # each number stands above the highest line near its point; numbers side by side share a height
        ps = list(np.clip(ps, a / U + wd * 0.6, b / U - wd * 0.6)); bs = []
        for i in range(len(ps) - 2, -1, -1): ps[i] = min(ps[i], ps[i + 1] - wd)
        for n_, v_ in pin.items():
            ps[n_] = v_
            for i in range(n_ - 1, -1, -1): ps[i] = min(ps[i], ps[i + 1] - wd * (1.25 if i == n_ - 1 else 1))
            for i in range(n_ + 1, len(ps)): ps[i] = max(ps[i], ps[i - 1] + wd * (1.25 if i == n_ + 1 else 1))
        ps = [v_ for i, v_ in enumerate(ps) if i not in pin]; hs = [q for i, q in enumerate(hs) if i not in pin]; hb = []
        env = [(p_ / U, q_) for p_, q_ in base] + ([(x[k] / U, (w + KSD * sd)[k])] if not simple else [])
        for q, p_ in zip(hs, ps):
            xx = np.linspace(min(q[0] / U, p_) - wd / 2, max(q[0] / U, p_) + wd / 2, 15); ev = [top_of(xx, u_[np.argsort(u_)], v_[np.argsort(u_)]) for u_, v_ in env if len(u_)]
            bs.append(max(ev + [m_[1] for m_ in hs if xx[0] <= m_[0] / U <= xx[-1]]) + 0.030 * span)
        hb = [max(bs[j] for j in range(len(ps)) if abs(j - i) <= 2 and abs(ps[j] - ps[i]) < 1.15 * wd * max(abs(j - i), 1)) for i in range(len(ps))]
        for q, p_, y_ in zip(hs, ps, hb):
            if y_ - q[1] > 0.25 * span: print("long leader:", r["county"], no, q[2], round((y_ - q[1]) / span, 2))
            c_ = "#8f2119" if q[4] else "0.45"; kx, ky = 781.2 * U / (b - a), 520.2 / span; dx, dy = (p_ - q[0] / U) * kx, (y_ - 0.003 * span - q[1]) * ky; f_ = 1.5 / math.hypot(dx, dy)
            ax.plot([q[0] / U + f_ * dx / kx, p_], [q[1] + f_ * dy / ky, y_ - 0.003 * span], color="#d1382c", lw=0.55, alpha=0.9, zorder=6.6)
            ax.text(p_, y_, q[2], rotation=90, ha="center", va="bottom", fontsize=6.4, color=c_, zorder=8, bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.8))
    for g in r["gauges"]:                                    # gauge name above the marks at the gauge, without a symbol, with a pointer to its place on the river
        if not a <= g[0] <= b: continue
        t_ = "Gauge: " + GNAME.get(g[2], g[2].split(",")[0].split(" (")[0]); t_ = textwrap.fill(t_, max(22, len(t_) // 2 + 4)); hw = max(map(len, t_.split("\n"))) * 1.55 / 781 * (b - a) / U; c_ = min(max(g[0] / U, a / U + hw), b / U - hw); xx = np.linspace(c_ - hw, c_ + hw, 40)
        lv_ = [top_of(xx, p_ / U, q_) + 0.02 * span for p_, q_ in base] + ([y_ + 0.045 * span for p_, y_ in zip(ps, hb) if c_ - hw - wd / 2 <= p_ <= c_ + hw + wd / 2] if IDIN and hs else []); y_ = max(lv_ + [g[1] + 0.03 * span])
        if y_ > y0 + 0.685 * span: print("gauge label is close to the structure labels:", r["name"], no, t_)
        e_ = min((m_ for m_ in H if abs(m_[0] - g[0]) <= 25), key=lambda m_: abs(m_[0] - g[0]), default=g)[1]      # the pointer ends at the mark at the gauge, or at the recorded crest
        ax.annotate("", (g[0] / U, e_ + 1.8 / 520.2 * span), (g[0] / U, y_ + 0.002 * span), arrowprops=dict(arrowstyle="-|>,head_width=0.09,head_length=0.24", color="0.1", lw=0.8, shrinkA=0, shrinkB=0), zorder=6.5)
        ax.text(c_, y_, t_, ha="center", va="bottom", fontsize=6.4, color="0.1", zorder=8, bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
    for q, p_ in (zip(hs, ps) if not IDIN else ()):
        ax.plot([q[0] / U] * 2, [q[1] + 0.008 * span, y1], color="#d1382c", lw=0.35, alpha=0.45, zorder=1.5); ax.plot([q[0] / U, p_], [1, 1.014], transform=tr, color="#d1382c", lw=0.4, alpha=0.7, clip_on=False)
        ax.text(p_, 1.017, q[2], transform=tr, rotation=90, ha="center", va="bottom", fontsize=6, color="#8f2119" if q[4] else "0.45")
    st_ = sources(r, bool(BP), panel, FL, a, b); top_ = 0.66; room = top_ - (0.075 + sum(on) * 6.4 * (1.72 if FL else 2.0) / 72 / 8.5 + 0.015); f_s = min(6.4, room / (st_.count("\n") + 1) * 72 * 8.5 / 1.42); fig.text(0.876, top_, st_, ha="left", va="top", fontsize=max(f_s, 4.6), linespacing=1.4, color="0.2")
    if f_s < 5: print("small source text:", r["name"], no, round(f_s, 2))
    if hs and not IDIN: fig.text(0.05, 0.96, "HWM-ID", ha="right", va="center", fontsize=6.5, color="#8f2119")
    return fig, len(xs), shown
def names(r):                                                # printed structure names from all panels of the stream; structures missing in the digital data are added
    if not len(r["fst"]): return
    ok = [k for k in set(PAN["names"]) | set(PAN["add"]) | set(PAN["gone"]) if k[0] in r["county"] + " " + (r["joint"] or "") and re.sub(r"\(.*?\)", "", k[1]).strip() == re.sub(r"\(.*?\)", "", r["name"]).strip()]; o = [q for q in r["structs"] if q[1] != "1280"]; lo, hi = np.nanmin(r["fst"]) - 200, np.nanmax(r["fst"]) + 200
    ids = {id_ for p in PAN["panels"] for id_ in p["reaches"] if R[id_] is r}
    if not ids: return
    for k in ok:
        nm, gone = PAN["names"].get(k, {}), PAN["gone"].get(k, set()); o = [q for q in o if not any(abs(q[0] - g) < 0.6 for g in gone)]
        o = [(q[0], q[1], next((v for g, v in nm.items() if abs(q[0] - g) < 0.6), q[2])) + tuple(q[3:]) for q in o] + [(a, "", b) for a, b in PAN["add"].get(k, []) if lo < a < hi]
    for p in PAN["panels"]:
        if ids & set(p["reaches"]):
            for a, b in p.get("names", []):
                n = min(range(len(o)), key=lambda n: abs(o[n][0] - a), default=None)
                if n is not None and abs(o[n][0] - a) < 60: o[n] = (o[n][0], o[n][1], b) + tuple(o[n][3:])
                elif lo < a < hi: o.append((a, "", b))
    r["structs"] = sorted(o, key=lambda q: q[0])
for r in R: names(r); printed(r)
EFF = {"Avery": "December 2, 2008", "Buncombe": "January 6, 2010", "Haywood": "April 3, 2012", "Henderson": "October 2, 2008", "Jackson": "April 19, 2010", "Macon": "May 4, 2009", "Madison": "June 2, 2009", "Swain": "April 19, 2010", "Transylvania": "October 2, 2009"}      # dates printed on the county studies
PRE = {"Mitchell": "April 30, 2025", "Yancey": "April 30, 2025", "Watauga": "October 31, 2024", "Swain": "December 30, 2025"}
def AND(v): return v[0] if len(v) == 1 else " and ".join(v) if len(v) == 2 else ", ".join(v[:-1]) + ", and " + v[-1]
JOINED = {"Buncombe_73": "Two studies with different station numbers meet here: station 35,900 on this sheet is station 37,204 on sheet 74P.",
          "Buncombe_74": "Two studies with different station numbers meet here: station 37,204 on this sheet is station 35,900 on sheet 73P."}
def sources(r, bed, p, FL, a, b):
    c = p["county"] if p else r["county"]; ed = p["ed"] if p else ("pre" if c in PRE and c not in EFF else "eff" if c in EFF and c not in PRE else ""); study = c + " County" + (f", study effective {EFF[c]}" if ed == "eff" else f", preliminary study of {PRE[c]}" if ed == "pre" else ""); W_ = lambda s: textwrap.fill(s, 37); T_ = []; kind = r.get("bedkind", "digital") if bed else ""; err = f"{p['err']:g} ft" if p else ""; book = f"the printed {c} County study" if ed == "eff" else f"the preliminary {c} County study"
    if kind == "digital": T_.append(W_(f"Stream bed elevation, 1% annual chance flood, and cross sections from the North Carolina Floodplain Mapping Program digital data, {study}."))
    else: T_.append("1% annual chance flood and\ncross sections:\n" + W_(f"North Carolina Floodplain Mapping Program digital data, {study}."))
    if r.get("nobed") and not bed: T_.append(W_("The ground line in the preliminary study lies above its flood lines here. It is not the stream bed and is left out."))
    elif not bed: T_.append(W_("No stream bed is given for these stations."))
    if p:
        k = [n + "%" for n in ("10", "2", "0.2") if n in FL]; w = (AND(k) + " annual chance flood" + ("s" if len(k) > 1 else "")) if k else ""; what = " and stream bed".join([w, ""]) if w and kind in ("scan", "drawing") else w or ("Stream bed" if kind in ("scan", "drawing") else "")
        if what: T_.append(W_(what + (f" traced from a scan of this panel in {book}. Estimated reading error about {err}." if p["scan"] else f" taken from the drawing of this panel in {book}.")))
        ms = [n + "%" for n in p["missing"]]; full = p["left_out"] > 0.9
        if p["note2"]: T_.append(W_("The 2% line is too close to the 1% line on the printed panel to be read."))
        elif ms and full: T_.append(W_("The printed 10%, 2%, and 0.2% lines are left out because this panel does not agree with the digital 1% line."))
        elif ms and p["scan"]: T_.append(W_(f"The {AND(ms)} line" + ("s" if len(ms) > 1 else "") + " could not be read from the scan of this panel."))
        elif ms: T_.append(W_(f"The panel in the preliminary study does not show the {AND(ms)} flood" + ("s." if len(ms) > 1 else ".")))
        if p["left_out"] > 0.03 and not full and k: T_.append(W_("These lines are left out where the panel does not agree with the digital 1% line."))
        if p["id"] in JOINED: T_.append(W_(JOINED[p["id"]]))
        if r["structs"]: T_.append(W_("Structure names from the same printed study; where it gives none, from the digital data." if ed == "eff" or p.get("names") else "Structure names from the digital data."))
    else:
        ov = [f"{q['k']}P" for q in SHOWN if any(R[i]["name"] == r["name"] and (R[i]["county"], R[i]["joint"]) == (r["county"], r["joint"]) for i in q["reaches"]) and q["county"] == c and min(q["show"][1], b) - max(q["show"][0], a) > 0.01 * (b - a)]; bk_ = "the " + c + " County study" if not ed else book
        T_.append(W_(f"No flood profile panel in {bk_} covers " + (f"all of these stations. Part of them is also on sheet{'s' if len(ov) > 1 else ''} {AND(ov)}." if ov else "these stations.")))
    return "SOURCES\n" + "\n\n".join(T_) + "\n\n" + W_("High Water Marks taken from USACE (2025).") + "\n" + W_("Helene water surface elevation derived from USACE High Water Marks (Gardiner, 2027).")
def table_pages(pdf, C, rows):
    n = 56; per = 2 * n; tot = math.ceil(len(rows) / per); cols = [(0.0, "Sheet"), (0.045, "Stream"), (0.205, "Mark"), (0.25, "Station"), (0.315, "ft"), (0.36, "m"), (0.40, "Quality"), (0.45, "Used")]
    for p in range(tot):
        fig = plt.figure(figsize=(14, 8.5)); fig.text(0.03, 0.955, f"High-water marks on the flood profiles, {C} County, North Carolina", fontsize=13, weight="bold"); fig.text(0.03, 0.935, "Elevations are NAVD88. Stations are miles where they end in “mi” and feet otherwise, as on the sheets.", fontsize=8); fig.text(0.97, 0.955, f"Table page {p + 1} of {tot}", ha="right", fontsize=10)
        for c in range(2):
            q = rows[p * per + c * n:p * per + (c + 1) * n]; x0 = 0.03 + c * 0.485
            if not q: continue
            for dx, h in cols: fig.text(x0 + dx * 0.95, 0.91, h, fontsize=7.5, weight="bold")
            for i, row in enumerate(q):
                for (dx, _), v in zip(cols, row): fig.text(x0 + dx * 0.95, 0.895 - i * 0.0152, v, fontsize=6.8, color="0.1")
        pdf.savefig(fig); plt.close(fig)
SHOWN = []                                                   # the FIS panels that are drawn
def plan():                                                  # all sheets: FIS panels that carry our results, then the H series for stretches without a panel
    SHOWN.clear(); PS = [dict(p) for p in PAN["panels"]]; log = []; keep = []
    by = {}
    for p in PS: by.setdefault((p["county"], p["ed"], re.sub(r"\W", "", p["stream"].lower())), []).append(p)
    for v in by.values():
        v.sort(key=lambda p: p["lo"])
        for n, p in enumerate(v):
            ax = p["x1"] - p["x0"]; a, e = p["x0"], p["x1"]
            if p["ed"] == "pre": a, e = max(a, p["lo"] - 1), min(e, p["hi"] + 1)
            nx, pv = v[n + 1] if n + 1 < len(v) else None, v[n - 1] if n else None
            if nx and p["hi"] < p["x1"] - 0.005 * ax and nx["lo"] <= p["hi"] + 0.02 * ax: e = p["hi"] + 1
            if pv and p["lo"] > p["x0"] + 0.005 * ax and pv["hi"] >= p["lo"] - 0.02 * ax: a = p["lo"] - 1
            p["show"] = (a, e)
    cov = {}; ONLY = []
    for p in PS:
        a, e = p["show"]; n = nm = 0
        for i in p["reaches"]: r = R[i]; g = (r["st"] >= a) & (r["st"] <= e) & (r["m"] | r["low"]); n += g.sum() * 25.0; nm += sum(a <= h[0] <= e for h in r["hwm"])
        if n < 0.04 * (p["x1"] - p["x0"]) and not nm:
            if n: log.append((p["id"], "skipped, Helene length", float(n)))
            continue
        if not nm and not any(((R[i]["st"] >= a) & (R[i]["st"] <= e) & (R[i]["m"] | R[i]["low"]) & ~R[i]["pool"]).any() for i in p["reaches"]): log.append((p["id"], "backwater only", float(n))); ONLY.append(p); [cov.setdefault(i, []).append(p["show"]) for i in p["reaches"]]; continue
        keep.append(p); SHOWN.append(p); [cov.setdefault(i, []).append(p["show"]) for i in p["reaches"]]
    H = {}; unit = {}
    for p in keep: [unit.setdefault(i, p["unit"]) for i in p["reaches"]]
    for i, r in enumerate(R):
        ok = r["m"] | r["low"]
        if ok.sum() < 2: continue
        inn = lambda s: any(a - 1 <= s <= e + 1 for a, e in cov.get(i, [])); s = np.array(sorted([v for v in r["st"][ok] if not inn(v)] + [h[0] for h in r["hwm"] if not inn(h[0])])); mk = np.array([h[0] for h in r["hwm"] if not inn(h[0])])
        if len(s) == 0: continue
        miles = unit.get(i, MI if np.nanmax(r["st"]) > 100000 and r["published"] else 1.0) == MI
        for s in np.split(s, np.where(np.diff(s) > 2000)[0] + 1):          # each uncovered stretch by itself
            if len(s) * 25 < 150 and not any(s[0] - 1 <= m <= s[-1] + 1 for m in mk): log.append((r["county"], r["name"], "short rest without a sheet, ft", len(s) * 25)); continue
            step = next((q for q in ((0.05 * MI, 0.1 * MI) if miles else (100.0, 200.0)) if s[-1] - s[0] < 11.5 * q), 0.2 * MI if miles else 500.0); W = 13 * step; a = 0.0 if -5 <= s[0] < 0 else math.floor(s[0] / step) * step
            while True:
                g = (r["st"] >= a) & (r["st"] <= a + W) & ok
                if (g & ~r["pool"]).any() or any(a <= h[0] <= a + W for h in r["hwm"]): H.setdefault(r["county"], []).append((NICE.get(r["name"], r["name"]), a, a + W, i, miles))
                else: log.append((r["county"], r["name"], "backwater only, H sheet left out, ft", float(g.sum() * 25)))
                z = s[s > a + W]
                if not len(z): break
                a = a + W if z[0] < a + 2 * W and z[0] - (a + W) < step else math.floor(z[0] / step) * step
    Z = {}
    for p in keep: Z.setdefault(p["county"], []).append(dict(no=f"{p['k']}P", stream=NICE.get(p["stream"], p["stream"]), reach=p["reaches"][0], ids=p["reaches"], miles=p["unit"] == MI, a=p["x0"], b=p["x1"], panel=p, show=p["show"], ed=p["ed"]))
    for c, v in H.items():
        for n, (nm, a, b, i, miles) in enumerate(sorted(v, key=lambda q: (q[0], q[3], q[1])), 1): Z.setdefault(c, []).append(dict(no=f"{n:02d}H", stream=nm, reach=i, ids=[i], miles=miles, a=a, b=b, panel=None, show=(a, b), ed=""))
    return Z, log
def sheet(z): SHOWN or plan(); return page(R[z["reach"]], z["miles"], z["a"], z["b"], z["no"], 0, " \u00b7 preliminary FIS" if z["ed"] == "pre" else "", False, z["panel"])[0]
def chunk(q):                                                # a few sheets in one file; the files are joined afterwards
    f, zs = q
    with PdfPages(f) as pdf:
        for z in zs: fig = sheet(z); pdf.savefig(fig); plt.close(fig)
    return f
if __name__ == "__main__":
    if sys.argv[1] == "sample":                              # sample <county> <sheet number> <out.png>
        z = next(z for z in plan()[0][sys.argv[2]] if z["no"] == sys.argv[3]); sheet(z).savefig(sys.argv[4], dpi=int(os.environ.get("DPI", "130"))); os._exit(0)
    if sys.argv[1] == "plan":
        Z, log = plan(); [print(c, sum(z["no"][-1] == "P" for z in v), "panels", sum(z["no"][-1] == "H" for z in v), "H sheets") for c, v in sorted(Z.items())]; print(*log, sep="\n"); sys.stdout.flush(); os._exit(0)
