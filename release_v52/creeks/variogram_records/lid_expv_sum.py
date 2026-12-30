import json, numpy as np, os
S=os.path.dirname(os.path.abspath(__file__)); D=[json.load(open(S+rf"\lidv_{b}.json")) for b in ("NOL","PIG","FB","WAT","TUC")]
f=lambda V:(lambda e,z:f"n {len(e)} RMSE {np.sqrt((e**2).mean()):.2f} within {100*(abs(z)<=1.96).mean():.0f}% rms z {np.sqrt((z**2).mean()):.2f}")(*np.array(V).T) if len(V) else "not tested"
A={"cur":[],"own":[]}; C={"cur":[],"own":[]}
for d in D:
    c=[i for i in d["cur"] if i in d["own"]]
    for k in A: A[k]+=list(d[k].values()); C[k]+=[d[k][i] for i in c]
    print(d["basin"],"current:",f(list(d["cur"].values())),"mi",d["mi_cur"],"| own:",f(list(d["own"].values())),"mi",d["mi_own"],"| level change within 0.5/1 ft, max",np.round(d["wse"],2), "used changed", sorted(set(d["cur"])^set(d["own"])))
print("ALL current",f(A["cur"]),"| own",f(A["own"]),"| same marks",f(C["cur"]),"->",f(C["own"])); print("miles current",np.sum([d["mi_cur"] for d in D],axis=0).round(1),"own",np.sum([d["mi_own"] for d in D],axis=0).round(1))