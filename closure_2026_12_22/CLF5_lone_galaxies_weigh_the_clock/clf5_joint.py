"""CLF5: the words of the lane. Section 8: the milder of the two programs counts, row by row weakest first; pairs from clf5_pairs.json for both. Reads clf5_real.json, blind/b_fit_real.json. No new fit. python3 -B clf5_joint.py"""
import json, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); L = []; A = json.load(open(H + "/clf5_real.json"))["words"]; B = json.load(open(H + "/blind/b_fit_real.json")); PR = json.load(open(H + "/clf5_pairs.json")); MU = [0, .5, .95, 1.5, 2, 2.3, 2.6, 3, 3.5, 5, 6.3, 10]; word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"
def P(s): print(s); L.append(s)
for ft in ("canonical", "alt"):
    rows = [k for k in B if k.endswith("|" + ft)] if any("|" in k for k in B) else []; b = np.array([min(B[k][f"ONE {m:g}"]["S"] for k in rows) for m in MU]); a, p = np.array(A[ft]["light"]), np.array(A[ft]["pairs"]); m = np.minimum(a, b); S = np.hypot(m, p); g = np.linspace(0, 10, 10001); P(f"{ft} ({len(rows)} rows in the second program): mu | light main program, second | pairs | joint main, second | counts (milder)")
    for i, u in enumerate(MU): P(f"  {u:5g} | {a[i]:.2f} {b[i]:.2f} | {p[i]:.2f} | {np.hypot(a[i], p[i]):.2f} {np.hypot(b[i], p[i]):.2f} | {S[i]:.2f} {word(S[i])}")
    for nm, s in (("main program", np.hypot(a, p)), ("second program", np.hypot(b, p)), ("LANE", S)):
        v = np.interp(g, MU, s); r = lambda q: [(round(float(g[x]), 1), round(float(g[y - 1]), 1)) for x, y in zip(*(lambda e: (e[::2], e[1::2]))(np.flatnonzero(np.diff(np.r_[0, q.astype(int), 0]))))]; P(f"{ft} {nm}: " + (f"WINDOW {r(v < 3)}" if (v < 3).any() else f"ONLY STRAINED LEFT {r(v < 5)}" if (v < 5).any() else "NOTHING LEFT") + f"; lowest joint score {v.min():.2f} at {g[v.argmin()]:.1f}")
    for u in ("6.3", "10", "16"): t = [min(B[k][f"TERM {u}"]["S"] for k in rows), A[ft]["term_light"][["6.3", "10", "16"].index(u)]]; P(f"{ft} TERM {u}: light {t[1]:.2f} (main), {t[0]:.2f} (second); milder {min(t):.2f} {word(min(t))}")
open(H + "/clf5_joint.out", "w").write("\n".join(L) + "\n")
