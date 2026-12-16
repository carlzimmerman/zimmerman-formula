"""LIP1 diagnostic after the grade (information; changes no word): why the extra host-term line of K4 printed nan.
The frozen K4 line is the base stack only (passed, 1.9e-15)."""
import runpy, sys, numpy as np
src = open("lip1.py").read(); cut = src.index("# ---------------- lens population")
sys.argv = ["lip1.py", "--mutate"]; g = {"__name__": "lip1_diag", "__file__": "lip1.py"}
exec(compile(src[:cut], "lip1.py", "exec"), g)
NS = g["NS"]; comp = NS["components"]("B", "canonical", 3, "central", "R6cX"); b = NS["BINS"][2]
mine = g["host_esd"]("canonical", b["lmG_med"] + 0.095 + b["fe"] * 0.15); h = comp[2]["host"]
print("harness host:", np.round(h, 5).tolist()); print("lip1 host   :", np.round(mine, 5).tolist())
print("max abs diff", float(np.max(np.abs(mine - h))), " zeros in harness host", int((h == 0).sum()))
