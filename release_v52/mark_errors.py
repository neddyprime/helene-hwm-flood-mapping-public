# Leave-one-out errors of every mark with the surveyor's note (logs\eda.json), read by note_flags.py and error_histograms.py
import release_config as C51
import sqlite3,csv,collections,re,json,os,sys
import numpy as np
from osgeo import ogr
from scipy.stats import skew,kurtosis,mannwhitneyu,fisher_exact
ogr.UseExceptions(); B=C51.B; FT=.3048006
d=ogr.Open((C51.RAW + r"\HWM\HWM_StatePlane.shp")); L=d.GetLayer(0); dn=L.GetLayerDefn(); print([dn.GetFieldDefn(i).GetName() for i in range(dn.GetFieldCount())])
I={str(g.GetField("HWM_ID")):g.items() for g in L}
RS={r["hwm_id"]:r for r in csv.DictReader(open(B+r"\Roads_and_Structures\Marks_roads_and_structures.csv",encoding="utf-8-sig"))}
ST={}
p=B+r"\Quality_Checks\2_Steep_streams_marks.csv"; q=list(csv.DictReader(open(p,encoding="utf-8-sig"))); print(list(q[0])); 
M=[]
for b in ("FrenchBroad","Nolichucky","Pigeon","TuckasegeeOconaluftee","WataugaElk","LittleTennessee"):
    c=sqlite3.connect(rf"{B}\_Working\runs\{b}_t5_standard\HWM_Residuals.gpkg"); c.row_factory=sqlite3.Row
    for r in c.execute("select * from HWM_Residuals"):
        r=dict(r)
        if r["loo_err"] is None: continue
        r["b"]=b; r["out"]=0 if r["used"] else 1; M.append(r)
print("marks",len(M),"left out with error",sum(r["out"] for r in M))
for q in ("Excellent","Good","Fair","Poor","Very Poor"):
    for lab,X in (("used",[r for r in M if r["quality"]==q and not r["out"]]),("+left out",[r for r in M if r["quality"]==q])):
        e=np.array([r["loo_err"] for r in X])*FT; mad=1.4826*np.median(abs(e-np.median(e)))
        print(f"{q:10s}{lab:10s} n {len(e):4d} mean {e.mean():+.2f} med {np.median(e):+.2f} RMSE {np.sqrt((e**2).mean()):.2f} core SD {mad:.2f} skew {skew(e):+.2f} exkurt {kurtosis(e):.1f} |e|>1m {np.mean(abs(e)>1):.1%} low<-1 {np.sum(e<-1)} high>1 {np.sum(e>1)} | p5 {np.percentile(e,5):+.2f} p95 {np.percentile(e,95):+.2f}")
json.dump([dict(id=str(r["hwm_id"]),b=r["b"],q=r["quality"],e=r["loo_err"],z=r["loo_z"],sd=r["loo_sd"],out=r["out"],d=r["dist_cl"],path=r["path"],s=r["station"],note=(I[str(r["hwm_id"])].get("Descriptio") or "")) for r in M],open(B+r"\_Working\logs\eda.json","w"))
print("\nlargest Poor/Very Poor"); 
for r in sorted((r for r in M if r["quality"] in ("Poor","Very Poor")),key=lambda r:-abs(r["loo_err"]))[:22]: print(r["hwm_id"],r["b"][:4],r["quality"],r["path"],round(r["loo_err"]*FT,2),"z",round(r["loo_z"],1),"OUT" if r["out"] else "","dist",round((r["dist_cl"] or 0)*FT),"|",(I[str(r["hwm_id"])].get("Descriptio") or "")[:150])
sys.stdout.flush(); os._exit(0)
