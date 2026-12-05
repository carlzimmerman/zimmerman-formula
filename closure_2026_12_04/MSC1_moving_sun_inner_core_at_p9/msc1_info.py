#!/usr/bin/env python3
"""MSC1 information-only reading of the graded ladder (msc1_grade.json): the words the frozen ladder rule would give if
the power control P1 had passed (it FAILED, so the frozen words are NOT DECIDED (KNOWN ANSWER FAILED)), plus the same
rule applied to the l >= 2 part at Mars and to alpha2 alone (not a frozen convention). Reads only; no new run."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SFX = sys.argv[1] if len(sys.argv) > 1 else ""
R = json.load(open(os.path.join(HERE, f"msc1_grade{SFX}.json")))
LAD = ("coarse", "medium", "fine")
def br(st, k):
    X = [st[r][k][0] for r in LAD]; S = max(st[r][k][1] for r in LAD); D = abs(X[2] - X[1])
    L = max(0.0, min(X) - D - S); U = max(X) + D + S
    return X, D, S, L, U, (D <= 0.3 * max(X[1], X[2]) or U < 1e-2)
def word(items):
    if not all(c for *_, c in items): return "NOT DECIDED (CONVERGENCE)"
    if all(U < 1 for *_, U, c in items): return "UNDER THE LINE"
    if any(L > 1 for *_, L, U, c in items): return "OVER THE LINE"
    return "NOT DECIDED (CONVERGENCE)"
out = []
conv = {"absorbed": ("Mars_absorbed", "Saturn_absorbed", "alpha2"), "counted": ("Mars_counted", "Saturn_counted", "alpha2"),
        "l>=2 only (Mars l>=2, alpha2)": ("Mars_l_ge2", "alpha2")}
for key, st in R["table"].items():
    for cname, ks in conv.items():
        items = [br(st, k) for k in ks]
        w = word(items)
        out.append(f"{key:24s} {cname:30s} {w:26s} " + "; ".join(f"{k} fine {it[0][2]:.3e} [L {it[3]:.2e}, U {it[4]:.2e}]{'' if it[5] else ' NC'}" for k, it in zip(ks, items)))
# drag share of the absorbed Mars value on fine
for key, st in R["table"].items():
    f = st["fine"]; out.append(f"{key:24s} fine: drag / absorbed Mars = {f['Mars_drag'][0] / f['Mars_absorbed'][0]:.4f}; "
                               f"absorbed Mars coarse/medium/fine {st['coarse']['Mars_absorbed'][0]:.3e} / {st['medium']['Mars_absorbed'][0]:.3e} / {f['Mars_absorbed'][0]:.3e}")
open(os.path.join(HERE, f"msc1_info{SFX}.out"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
