"""Test only: profile run with the FIS 1% levels hidden on every studied stream (trend_mode dem). Output in the scratch folder."""
import sys, os
S = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 2)); import release_config as C51; K = C51.RESULTS + r"\_Development\NonFIS_Creeks_Traced_20261228"; b = sys.argv[1]; sys.path.insert(0, K + r"\code"); sys.argv = ["x", b, "prof"]; OUT = S + rf"\hid_{b}"
t = open(K + r"\code\step4_run.py", encoding="utf-8").read()
for a, c in {'os.path.join(W, "runs", v)': "OUT", "os.path.dirname(os.path.abspath(__file__))": 'K + r"\\code"', 'if "map" in v:': 'base["trend_mode"] = "dem"\nif "map" in v:'}.items(): assert a in t, a; t = t.replace(a, c)
exec(compile(t, "s4", "exec"))