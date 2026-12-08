"""TWS1, ADDED AFTER THE RESULT (information only, no word, not in the Lean file, not the registered chi2):
each template plus one free flat offset c on the seven bins, chi2 minimised over c (6 degrees of freedom).

  python3 -I -B tws1_after_result_offset.py   -> tws1_after_result_offset.out
"""
import json, os
import numpy as np
from scipy.stats import chi2 as CH
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "tws1_stage1.json"))); RB = np.array(J["RB"]); SB = np.array(J["SB"]); w = 1 / SB ** 2
OUT = ["TWS1 after the result: templates plus one free flat offset (information only; not the registered no-offset chi2; no word)"]
for f in ("canonical", "alt"):
    for X in ("NEWTON", "STEP", "SMOOTH", "BARE", "V1"):
        T = np.array(J["templates"][f][X]) if X != "NEWTON" else np.zeros(7)
        c = float(np.sum((RB - T) * w) / np.sum(w)); x = float(np.sum(((RB - T - c) / SB) ** 2)); x0 = float(np.sum(((RB - T) / SB) ** 2))
        OUT.append(f"[{f}] {X:6s}: no offset chi2 {x0:7.3f} (7 dof); best offset {c:+.4f}, chi2 {x:7.3f} (6 dof, p {CH.sf(x, 6):.4g})")
open(os.path.join(HERE, "tws1_after_result_offset.out"), "w").write("\n".join(OUT) + "\n"); print("\n".join(OUT))
