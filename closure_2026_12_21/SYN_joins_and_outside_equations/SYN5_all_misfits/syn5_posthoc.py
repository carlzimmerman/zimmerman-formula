#!/usr/bin/env python3
"""SYN5 POST HOC (after the frozen fits; sets no word). python3 -B syn5_posthoc.py -> syn5_posthoc.out. Rows whose error was measured, against CAG6-ledger rows whose 0.05 is a guess;
an independent solver; which rows carry the failure. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, warnings
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); warnings.filterwarnings("ignore")
import numpy as np
S = open(os.path.join(HERE, "syn5_fit.py")).read(); N = {"__file__": os.path.join(HERE, "syn5_fit.py"), "__name__": "lib"}; _a = sys.argv; sys.argv = ["x"]; exec(compile(S[:S.index("for f, R in J[")], "syn5_fit.py", "exec"), N); sys.argv = _a
J, ten, cov, best, line, lx, gls, VAR = (N[k] for k in ("J", "ten", "cov", "best", "line", "lx", "gls", "VAR")); OUT = []
def P(s): print(s); OUT.append(s)
GUESS = {"diskmass", "mw_kz", "atlas3d", "pne", "sluggs_low", "sluggs_massive", "slacs", "pairs", "erass1_groups", "xcop_core", "xcop_02", "clash", "bullet", "tdg"}
for f, R in J["rows"].items():
    D = np.array([r["D"] for r in R]); C = cov(R); W = np.linalg.solve(C, np.eye(len(R))); dev = 0
    for k in VAR.values():
        X = np.c_[np.ones(len(R)), lx(R, k)]; b = np.linalg.solve(X.T @ W @ X, X.T @ W @ D); r = D - X @ b; dev = max(dev, abs(r @ W @ r - gls(D, C, X)[0]))
    P(f"[{f}] second solver (normal equations) against the first: largest chi2 difference {dev:.1e}")
    for nm, kp in (("rows with a measured error", lambda r: r["id"] not in GUESS), ("the same without hosted", lambda r: r["id"] not in GUESS and r["cls"] != "hosted"), ("the same without hosted, X-COP's two inner rows put back", lambda r: (r["id"] not in GUESS or r["id"][:5] == "xcop_") and r["cls"] != "hosted"), ("without hosted and diffuse, X-COP's two inner rows put back", lambda r: (r["id"] not in GUESS or r["id"][:5] == "xcop_") and r["cls"] not in ("hosted", "diffuse")), ("the same without hosted and diffuse", lambda r: r["id"] not in GUESS and r["cls"] not in ("hosted", "diffuse"))):
        RR = [r for r in R if kp(r)]; d = np.array([r["D"] for r in RR]); T = ten(RR, d, cov(RR)); P(f"[{f}] {nm} ({len(RR)}): constant {T['constant']['chi2']:.0f} / {T['constant']['dof']}; {line(T)}")
        P("     " + "; ".join(f"{k} {v['chi2']:.0f}/{v['dof']} p {v['p']:.2g}" for k, v in T.items() if k != "constant"))
        for q in ({"hud", "agc114905"} if "diffuse" not in nm else set()) | {"kids_early", "li_200", "lov2500"}:
            S2 = [r for r in RR if r["id"] != q]; P(f"        without {q}: {line(ten(S2, np.array([r['D'] for r in S2]), cov(S2)))}")
    RR = [r for r in R if r["cls"] != "hosted"]; d = np.array([r["D"] for r in RR]); c0 = best(ten(RR, d, cov(RR)))[1]["chi2"]; g = sorted(((c0 - best(ten(S2, np.array([r["D"] for r in S2]), cov(S2)))[1]["chi2"], q["id"]) for q in RR for S2 in [[r for r in RR if r is not q]]), reverse=True)[:7]; P(f"[{f}] without hosted, fall in the best chi2 when one row goes: " + ", ".join(f"{i} {x:.0f}" for x, i in g))
open(os.path.join(HERE, "syn5_posthoc.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
