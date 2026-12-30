import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..", "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

for fn in sorted(glob.glob(os.path.join(EVP1, "evp1_search_*.json"))):
    J = json.load(open(fn))
    print("==", os.path.basename(fn))
    for k, v in J.items():
        if not isinstance(v, dict) or "set" not in v:
            continue
        g = E.grade(dict(v["set"]), "canonical" if "canonical" in fn else "alt")
        print(f"   {k[:45]:45s} p1={g['p1']:.4f} p3={g['p3']:.4f} p4={g['p4']:.4f} "
              f"p5={g['p5']:.4f} p6={g['p6']:.4f} p7={g['p7']:.4f} p8={g['p8']:.4f} p19={g['p19']:.4f} p1b={g['p1b']:.4f}")
