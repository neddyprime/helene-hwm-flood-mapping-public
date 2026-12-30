import release_config as C51
import json,re,sys,os,collections
import numpy as np
from osgeo import ogr
from scipy.stats import mannwhitneyu,wilcoxon,fisher_exact
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ogr.UseExceptions(); B=C51.B; FT=.3048006; M=json.load(open(B+r"\_Working\logs\eda.json"))
L=ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")).GetLayer(0) if False else None
d=ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")); L=d.GetLayer(0); T={str(g.GetField("HWM_ID")):(g.GetField("HWM_Type"),g.GetField("Measured_H"),g.GetField("Surveyed_H")) for g in L}
for r in M: r["m"]=r["e"]*FT; r["t"]=T[r["id"]][0]; r["pv"]=r["q"] in("Poor","Very Poor")
rob=lambda e:1.4826*np.median(abs(e-np.median(e)))
print("types",collections.Counter((r["t"]) for r in M).most_common(12)); print("sample h",[T[r["id"]][1:] for r in M[:5]])
for q in ("Excellent","Good","Fair","Poor","Very Poor"): e=np.array([r["m"] for r in M if r["q"]==q]); print(q,"wilcoxon vs 0 p",round(wilcoxon(e).pvalue,4),"share >3SD",round(np.mean([abs(r["z"])>3 for r in M if r["q"]==q]),3))
def cmp(n,f,X):
    a=np.array([r["m"] for r in X if f(r)]); b=np.array([r["m"] for r in X if not f(r)])
    if len(a)<8 or len(b)<8: print("  ",n,"n",len(a),"too few"); return
    print(f"   {n:34s} n {len(a):4d} med {np.median(a):+.2f} vs {np.median(b):+.2f} (p {mannwhitneyu(a,b).pvalue:.3f}) med|e| {np.median(abs(a)):.2f} vs {np.median(abs(b)):.2f} (p {mannwhitneyu(abs(a),abs(b)).pvalue:.3f}) |e|>1m {np.mean(abs(a)>1):.0%} vs {np.mean(abs(b)>1):.0%}")
W={"note: snag":r"snag","note: mud line":r"mud ?line|mudline|silt","note: undercut/erosion":r"undercut|erod|scour","note: tree/veg/riparian":r"\btree|veget|riparian|buffer|shrub|honeysuckle","note: fence":r"fence","note: resident/witness":r"resident|owner|witness|per |stated|claim","note: pile/ground/laying":r"pile|laying|on ground|lying","note: building/wall/door/window":r"door|window|wall|house|barn|building|siding|garage","note: not sure/may/approx":r"not sure|unsure|may |maybe|approx|\+/-|guess|estimate","note: higher/lower remark":r"higher|lower","note: culvert/bridge":r"culvert|bridge","note: water at least/min":r"at least|minimum"}
for lab,X in (("POOR + VERY POOR",[r for r in M if r["pv"]]),("ALL MARKS",M)):
    print(lab,len(X))
    for n,p in W.items(): cmp(n,lambda r:bool(re.search(p,r["note"],re.I)),X)
    cmp("within 15 m of channel",lambda r:(r["d"] or 0)*FT<15,X); cmp("over 100 m from channel",lambda r:(r["d"] or 0)*FT>100,X)
    for t,_ in collections.Counter(r["t"] for r in X).most_common(4): cmp("type "+str(t),lambda r:r["t"]==t,X)
# neighbour screen: a Poor/Very Poor mark against the nearest Excellent/Good mark on the same path within 300 m
P=collections.defaultdict(list); [P[(r["b"],r["path"])].append(r) for r in M]
# figure
fig,ax=plt.subplots(1,2,figsize=(9.2,3.9),sharey=True,dpi=200); fig.subplots_adjust(.075,.15,.985,.80,wspace=.13); bins=np.arange(-7,7.01,.25); INK="#222222"; ref=np.array([r["m"] for r in M if r["q"] in("Excellent","Good")]); lim=4
for a,q in zip(ax,("Poor","Very Poor")):
    X=[r for r in M if r["q"]==q]; e=np.array([r["m"] for r in X]); w=lambda x:np.full(len(x),100/len(x)); c=lambda x:np.clip(x,-lim+.01,lim-.01); bb=np.arange(-lim,lim+.01,.25)
    a.hist(c(e),bb,weights=w(e),color="#2a78d6",edgecolor="white",lw=.7,label=f"{q} marks"); a.hist(c(ref),bb,weights=w(ref),histtype="step",color="#6b6b6b",lw=1.4,label="Excellent and Good marks")
    a.axvline(0,c=INK,lw=.8); a.set_xlim(-lim,lim); a.spines[["top","right"]].set_visible(False); a.set_xlabel("Mark minus level predicted from the other marks (m)",fontsize=8.5); a.tick_params(labelsize=8); a.set_xticks(range(-4,5),["\u22644" if False else "\u2264\u22124"]+[str(i).replace("-","\u2212") for i in range(-3,4)]+["\u22654"])
    a.set_title(f"{q}: {len(e)} marks, typical spread {rob(e):.2f} m, {np.mean(abs(e)>1):.0%} off by over 1 m",fontsize=8.3,loc="left",color=INK); a.legend(frameon=False,fontsize=8,loc="upper left")
ax[0].set_ylabel("Share of marks (%)",fontsize=8.5); fig.suptitle("Errors of the Poor and Very Poor marks, v5.2, all basins (marks left out of the maps are included)",fontsize=9.5,x=.075,ha="left",y=.96,weight="bold")
fig.savefig(B+r"\Quality_Checks\Error_histograms_Poor_and_Very_Poor.png"); print("ref core",rob(ref),"n",len(ref),"beyond 4 m ref",(abs(ref)>4).sum()); sys.stdout.flush(); os._exit(0)