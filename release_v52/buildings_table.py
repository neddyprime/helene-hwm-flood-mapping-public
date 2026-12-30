import release_config as C51
import csv,os,sys
from osgeo import ogr
ogr.UseExceptions(); W=C51.W; d=ogr.Open(W+r"\runs\Nolichucky_t5_standard\HWM_Residuals.gpkg"); L=[f.items() for f in d.GetLayer(0)]
p={m["path"] for m in L if str(m["hwm_id"]) in("1544","1545")}; print(p)
for m in sorted((m for m in L if m["path"] in p),key=lambda m:m["station"] or 0): print(m["hwm_id"],m["quality"],"sta",m["station"],"elev",m["elev"],"above1% ft",m["residual"],"loo",m["loo_err"],m["loo_z"],"dist",m["dist_cl"],m["flag"],m["used"])
for v,f in (("t5","Nolichucky_t5_standard"),): 
    r=[x for x in csv.DictReader(open(W+rf"\runs\{f}\Path_Summary.csv")) if x.get("path") in p]; print(r)
B=os.path.dirname(W)+r"\Buildings"; q=list(csv.DictReader(open(B+r"\data\Basin.csv",encoding="utf-8-sig"))); print(list(q[0]))
g=lambda k,r:r.get(k) or ""
F=.3048006; M=1.609347; o=[]
for r in q:
    x=lambda k:float(r[k]) if r[k] not in("","nan") else None; km=x("main_tier_mapped_mi")
    o.append({"Basin":r["basin"],"Buildings, all":int(x("buildings_total")),"In the mapped extent":int(x("exposed")),"In the standard level":int(x("exposed_main")),"Only in the lower-confidence level":int(x("exposed_low_confidence_only")),"Half of the footprint wet":int(x("half_of_footprint_wet")),"Depth at least 0.3 m (1 ft)":int(x("depth_ge_1ft")),"Depth at least 0.9 m (3 ft)":int(x("depth_ge_3ft")),"Depth at least 1.8 m (6 ft)":int(x("depth_ge_6ft")),"Depth greater than 1 SD":int(x("depth_gt_kriging_sd")),"Residential":int(x("residential")),"Median of the greatest depth, m":round(x("median_max_depth_ft")*F,2) if x("median_max_depth_ft") else "","Buildings per mapped km, standard level":round(x("exposed_main_per_mapped_mi")/M,1) if x("exposed_main_per_mapped_mi") else ""})
fh=open(B+r"\Buildings_v5.2.csv","w",newline="",encoding="utf-8-sig"); w=csv.DictWriter(fh,list(o[0])); w.writeheader(); w.writerows(o); fh.close(); print(o[-1]); sys.stdout.flush(); os._exit(0)