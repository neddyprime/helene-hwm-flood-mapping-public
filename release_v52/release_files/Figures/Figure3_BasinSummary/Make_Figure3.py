"""Figure 3: how the six basins differ, metric units, panels a to e (python-qgis-ltr.bat Make_Figure3.py [dpi]).
Run Compute_BasinSummary.py first. The data files stay in feet and miles; values are converted here. Make_Figure2.py is the earlier version."""
import collections, csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE)); from basin_style import COLOR, ORDER
DPI = int(sys.argv[1]) if len(sys.argv) > 1 else 600
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": .6, "pdf.fonttype": 42})
INK, SUB = "#1c1c1c", "#555555"


FT, MI = .3048006, 1.609347  # US survey foot in m, mile in km


def read(n, col, k=1.):
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{HERE}/data/{n}.csv", encoding="utf-8")): d[r["basin"]].append(float(r[col]))
    return {b: np.array(d[b]) * k for b in ORDER}


E = {r["basin"]: r for r in csv.DictReader(open(HERE + "/data/elevation_percentiles.csv", encoding="utf-8"))}
elev = {b: [float(E[b][f"p{q}"]) * FT for q in (5, 25, 50, 75, 95)] for b in ORDER}
slope, da, den, res = read("reach_slopes", "slope_ft_per_mi", FT / MI), read("drainage_area_points", "drainage_sqmi", MI ** 2), read("hwm_density_by_path", "marks_per_mi", 1 / MI), read("residuals", "hwm_minus_fis_1pct_ft", FT)
T = {r["basin"]: r for r in csv.DictReader(open(HERE + "/data/hwm_density_pooled.csv", encoding="utf-8"))}
km = {b: float(T[b]["mapped_mi"]) * MI for b in ORDER}; pool = {b: float(T[b]["marks_used"]) / km[b] for b in ORDER}

W, H = 240 / 25.4, 78 / 25.4; fig = plt.figure(figsize=(W, H), facecolor="white")
Y0, HT, GAP = .74, 1.98, .16; X0 = 1.12; w = (W - X0 - .06 - 4 * GAP) / 5
AX = [fig.add_axes([(X0 + i * (w + GAP)) / W, Y0 / H, w / W, HT / H]) for i in range(5)]
rows = {b: 5 - i for i, b in enumerate(ORDER)}; rng = np.random.default_rng(1)


def panel(a, data, fmt, n=None, few=8, dots=False, lab=None):
    for b in ORDER:
        v, y, c = data[b], rows[b], COLOR[b]
        q = v if data is elev else np.percentile(v, [5, 25, 50, 75, 95])
        if data is not elev and len(v) < few: a.scatter(v, y + (np.linspace(-.16, .16, len(v)) if len(v) > 2 else np.zeros(len(v))), s=11, c=c, ec=INK, lw=.4, zorder=4)
        else:
            a.plot([q[0], q[4]], [y, y], c=INK, lw=.7, zorder=2); a.barh(y, q[3] - q[1], left=q[1], height=.42, fc=c, ec=INK, lw=.6, zorder=3)
            if dots: a.scatter(v, y + rng.uniform(-.17, .17, len(v)), s=2.2, c=INK, lw=0, alpha=.55, zorder=4)
        a.plot([q[2]] * 2, [y - .21, y + .21], c="white", lw=2.6, zorder=5, solid_capstyle="butt"); a.plot([q[2]] * 2, [y - .21, y + .21], c=INK, lw=1.3, zorder=6, solid_capstyle="butt")
        a.text(1.0, y + .40, fmt(q[2] if lab is None else lab[b]), transform=a.get_yaxis_transform(), fontsize=6.1, ha="right", va="center", color=INK, zorder=8, bbox=dict(fc="white", ec="none", pad=.4, alpha=.85))
        if n: a.text(.0, y + .40, n(b), transform=a.get_yaxis_transform(), fontsize=5.3, ha="left", va="center", color=SUB, zorder=8, bbox=dict(fc="white", ec="none", pad=.4, alpha=.85))


sg = lambda v: f"{v:+.1f}".replace("-", "\u2212")
panel(AX[0], elev, lambda v: f"{v:,.0f}")
panel(AX[1], slope, lambda v: f"{v:.1f}", lambda b: f"{len(slope[b])} reaches")
panel(AX[2], da, lambda v: f"{v:.0f}", lambda b: f"{len(da[b]) * 100 * FT / 1000:.0f} km")
panel(AX[3], den, lambda v: f"{v:.1f}", lambda b: f"{int(T[b]['marks_used'])} marks / {km[b]:.{1 if km[b] < 10 else 0}f} km", dots=True, lab=pool)
for b in ORDER: AX[3].scatter(pool[b], rows[b], marker="D", s=19, fc="white", ec=INK, lw=.9, zorder=7)
panel(AX[4], res, sg, lambda b: f"{len(res[b])} marks"); AX[4].axvline(0, c=INK, lw=.8, ls=(0, (4, 2)), zorder=1)
AX[1].set_xscale("log"); AX[2].set_xscale("log"); AX[0].set_xlim(400, 1770); AX[1].set_xlim(.4, 115); AX[2].set_xlim(.2, 5200); AX[3].set_xlim(-.25, 8.2); AX[4].set_xlim(-3.35, 5.95)
AX[0].set_xticks([500, 1000, 1500]); AX[0].set_xticklabels(["500", "1,000", "1,500"]); AX[3].set_xticks([0, 2, 4, 6, 8])
AX[1].set_xticks([1, 3, 10, 30, 100]); AX[1].set_xticklabels(["1", "3", "10", "30", "100"]); AX[2].set_xticks([1, 10, 100, 1000]); AX[2].set_xticklabels(["1", "10", "100", "1,000"]); AX[4].set_xticks([-2, 0, 2, 4]); AX[4].set_xticklabels(["\u22122", "0", "+2", "+4"])
for i, (a, l, t, x) in enumerate(zip(AX, ("a", "b", "c", "d", "e"), ("Elevation", "Reach slope", "Drainage area", "High-water mark density", "Helene peak minus FIS 1%"),
                                    ("m NAVD88", "FIS 1% water-surface slope (m/km)", "km\u00b2, along studied streams", "marks per mapped stream km", "HWM minus FIS 1% elevation (m)"))):
    a.set_ylim(-.5, 5.68); a.set_yticks([]); a.tick_params(length=2, width=.5, labelsize=6.2, pad=2); a.minorticks_off(); a.grid(axis="x", c="#e3e3e3", lw=.5, zorder=0); a.set_axisbelow(True)
    for s in ("top", "right", "left"): a.spines[s].set_visible(False)
    a.set_xlabel(x, fontsize=6.5, labelpad=2.5); a.text(0, 1.045, l, transform=a.transAxes, fontsize=9, weight="bold"); a.text(.085, 1.045, t, transform=a.transAxes, fontsize=7.6, weight="bold")
    for y in range(5): a.axhline(y + .62, c="#d0d0d0", lw=.4, zorder=0)
for b in ORDER:
    fig.text((X0 - .12) / W, (Y0 + HT * (rows[b] + .5) / 6.18) / H, b, ha="right", va="center", fontsize=7.4, weight="bold", color=INK)
    fig.add_artist(plt.Rectangle(((X0 - .08) / W, (Y0 + HT * (rows[b] + .25) / 6.18) / H), .045 / W, HT * .5 / 6.18 / H, fc=COLOR[b], ec="none"))
fig.legend(handles=[Patch(fc="#bdbdbd", ec=INK, lw=.6, label="Middle 50%"), Line2D([], [], c=INK, lw=.7, label="5th to 95th percentile"), Line2D([], [], c=INK, lw=0, marker="|", ms=7, mew=1.4, label="Median (value at right in a, b, c, e)"),
                    Line2D([], [], lw=0, marker="o", ms=2.2, c=INK, label="One stream (d)"), Line2D([], [], lw=0, marker="D", ms=4.2, mfc="white", mec=INK, label="Whole basin (value at right in d)"),
                    Line2D([], [], lw=0, marker="o", ms=3.8, mfc="#bdbdbd", mec=INK, mew=.4, label="Individual values where fewer than 8")], loc="lower center", ncol=6, frameon=False, fontsize=6.3, handletextpad=.5, columnspacing=1.5, bbox_to_anchor=(.5, .005))
out = HERE + "/Figure3_BasinSummary"
if DPI < 300: fig.savefig(out + "_preview.png", dpi=DPI)
else: fig.savefig(out + ".png", dpi=DPI); fig.savefig(out + ".pdf")
print("saved", out)
