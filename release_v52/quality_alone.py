# Marks that stand alone between structures: no other mark checks them, so the code cannot flag them. Each is predicted here from the other marks on the same stream, ignoring the structures.
import release_config as C51
import csv, json, math, os, sys
import numpy as np
from osgeo import ogr
W=C51.W; O=(C51.B + r"\Quality_Checks"); FT=.3048006
sys.path.insert(0,C51.REPO); import Helene_WSE_Kriging_v5 as K
N={"FrenchBroad":"French Broad","Nolichucky":"Nolichucky","Pigeon":"Pigeon","TuckasegeeOconaluftee":"Tuckasegee","WataugaElk":"Watauga/Elk","LittleTennessee":"Little Tennessee"}; R=[]; tot=0; alone=0
for b,nm in N.items():
    run=rf"{W}\runs\{b}_t5_profiles"; j=json.load(open(run+r"\Variogram_Model.json")); vg=K.PowerVariogram(j["c0"],j["b"],j["a"],j["mean_err_var"]); P={}
    for r in csv.DictReader(open(run+r"\Profiles.csv")):
        if r["mapped"]=="True": P.setdefault(r["path"],{}).setdefault(int(float(r["domain"])),[]).append(float(r["station"]))
    T={r["path"]:r["stream_name"] for r in csv.DictReader(open(run+r"\Path_Summary.csv"))}; G={}; d=ogr.Open(run+r"\HWM_Residuals.gpkg")
    for f in d.GetLayer(0):
        r=f.items()
        if r["used"] and r["residual"] is not None: G.setdefault(r["path"],[]).append(r)
    for k,q in G.items():
        for i,r in enumerate(q):
            tot+=1
            if r["loo_err"] is not None: continue
            o=[x for x in q if x is not r]; mp=0
            for L in P.get(k,{}).values():
                L=np.array(L)
                if np.abs(L-r["station"]).min()<=30: mp=len(L)*25
            alone+=1
            if not o: R.append([nm,r["hwm_id"],T[k],r["quality"],round(r["station"]),round(r["residual"]*FT,2),"","","",round(mp*FT)]); continue
            s=np.array([x["station"] for x in o]); p,v=K.krige_local(s,np.array([x["residual"] for x in o]),np.array([x["sigma"]**2 for x in o]),np.array([r["station"]]),vg,15); e=r["residual"]-p[0]; sd=math.sqrt(v[0]+r["sigma"]**2)
            R.append([nm,r["hwm_id"],T[k],r["quality"],round(r["station"]),round(r["residual"]*FT,2),round(e*FT,2),round(e/sd,1),round(np.abs(s-r["station"]).min()*FT),round(mp*FT)])
R.sort(key=lambda r:-abs(r[7]) if r[7]!="" else 0)
with open(O+r"\6b_Marks_alone_between_structures.csv","w",newline="",encoding="utf-8-sig") as fh: w=csv.writer(fh); w.writerow(["Basin","Mark","Stream","Quality","Station, ft","Height above 1% level, m","Difference from the other marks on the stream, m","Difference in SD","Distance to nearest other mark, m","Mapped length that depends on it, m"]); w.writerows(R)
print(tot,"used marks;",alone,"without a leave-one-out test"); big=[r for r in R if r[7]!="" and abs(r[7])>3 and abs(r[6])>=.91]; print("off by more than 3 SD and 0.9 m:",len(big))
for r in big: print(r)
sys.stdout.flush(); os._exit(0)