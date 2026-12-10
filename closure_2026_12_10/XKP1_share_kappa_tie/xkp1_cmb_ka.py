#!/usr/bin/env python3
"""XKP1 G14 KA: CSA1's B5c, B5a and B6P points re-evaluated through this folder's path (must match CSA1's chi2 to 0.05)."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = [sys.argv[0]]
import importlib.util
spec = importlib.util.spec_from_file_location("xkp1_cmb", os.path.join(HERE, "xkp1_cmb.py")); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
import numpy as np
out = {}
for k in ("B5c", "B5a", "B6P"):
    r = json.load(open(os.path.join(M.C.PARTS, f"fit_{k}.json"))); pr = {q: r["pars"][q] for q in ("h", "ob", "oc", "lnA", "ns", "tau")}
    g = M.f1a.PA(M.C.theory(**pr), {a: np.array(b) for a, b in M.C.F1A["chi2"]["nuis"].items()})
    out[k] = dict(chi2=g["PA"], ref=r["chi2"]["PA"], diff=g["PA"] - r["chi2"]["PA"], X=pr["oc"] / pr["ob"], pass_=abs(g["PA"] - r["chi2"]["PA"]) <= 0.05)
    print(k, json.dumps(out[k]), flush=True)
json.dump(out, open(os.path.join(HERE, "parts", "cmb_ka.json"), "w"), indent=1, default=float)
print("exit", 0 if all(v["pass_"] for v in out.values()) else 1); sys.exit(0 if all(v["pass_"] for v in out.values()) else 1)
