# The profile runs repeated with the released code must equal the profiles of the map runs.
import release_config as C51
import csv
W=(C51.W + r"\runs")
for b in ("FrenchBroad","Nolichucky","Pigeon","TuckasegeeOconaluftee","WataugaElk","LittleTennessee"):
    x,y=(list(csv.reader(open(rf"{W}\{b}_t5_{k}\Profiles.csv",encoding="utf-8-sig"))) for k in ("profiles","standard")); print(b,len(x),len(y),"rows that differ",sum(p!=q for p,q in zip(x,y)))