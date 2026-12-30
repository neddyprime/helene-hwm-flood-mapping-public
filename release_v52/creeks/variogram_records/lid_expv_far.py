import sys; LIM=float(sys.argv[1]); import csv, numpy as np
from osgeo import ogr
import os; S=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 2)); import release_config as C51; K=C51.RESULTS + r"\_Development\NonFIS_Creeks_Traced_20261228"; T=0; F={1000:0,2500:0,5000:0}; mx=0
for b in ("NOL","PIG","FB","WAT","TUC"):
    M={r["hwm_id"]:r for r in csv.DictReader(open(K+rf"\outputs\{b}\Marks.csv",encoding="utf-8-sig"))}; keep={r["mapped_as"] for r in M.values()}; O={}; d=ogr.Open(S+rf"\lidv_{b}\HWM_Residuals.gpkg")
    for f in d.GetLayer(0):
        r=f.items()
        if r["path"] in keep and r["used"]: O.setdefault(r["path"],[]).append(r["station"])
    Q={}
    for r in csv.DictReader(open(S+rf"\lidv_{b}\Profiles.csv")):
        if r["path"] in keep: Q.setdefault(r["path"],[]).append((float(r["station"]),float(r["sd"] or "nan")))
    for p,v in Q.items():
        v=np.array(sorted(v)); g=np.diff(v[:,0]); ok=v[1:,1]<=LIM; dist=np.min(abs(v[1:,0][:,None]-np.array(O.get(p,[1e9]))[None]),axis=1); T+=g[ok].sum(); mx=max(mx,np.nanmax(v[:,1]) if np.isfinite(v[:,1]).any() else 0)
        for k in F: F[k]+=g[ok&(dist>k)].sum()
print("SD<=LIM miles",round(T/5280,1),"farther than (ft) from a used mark on the same creek",{k:round(v/5280,1) for k,v in F.items()},"max SD",round(mx,2))