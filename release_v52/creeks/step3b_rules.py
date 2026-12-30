# Made by make_scripts.py. Usage: step3b_rules.py <basin>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))); import release_config as C51
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); from basins import cfg; C = cfg(sys.argv[1])
# Step 3b: (a) which marks keep their v5 stream, which are held out; (b) development copy of the v5 kriging script with one added option, "hwm_rule".
import csv, json, os, sys
from osgeo import ogr
HERE = C51.CREEKS; W = C["W"]
REPO = C51.REPO
MOVE = C['move']
cand = {m["hwm_id"] for m in csv.DictReader(open(W + r"\candidate_marks.csv", encoding="utf-8-sig"))}
net = json.load(open(W + r"\network.json")); cov = {i for r in net for i in r["marks"]}
d = ogr.Open(C["run"] + r"\04_HWMs_and_Flags\HWM_Residuals.gpkg"); rule = {}
for f in d.GetLayer(0):
    i = str(f.GetField("hwm_id"))
    if i in MOVE: continue
    if f.GetField("path") and f.GetField("residual") is not None: rule[i] = "fis"
    elif i in cand and i not in cov: rule[i] = "drop"
json.dump(rule, open(W + r"\hwm_rule.json", "w"))
import collections; print(collections.Counter(rule.values())); print("held out", sorted(k for k, v in rule.items() if v == "drop"))
sys.stdout.flush(); os._exit(0)
