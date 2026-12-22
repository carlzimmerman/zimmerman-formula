#!/usr/bin/env python3
"""ALL17 part B (FROZEN_CRITERIA.md section 5): G11a read only where the KiDS team says its isolated lenses can test a model (R < 0.3 Mpc, Brouwer et al. 2021, appendix A).
The grader is NWT32R's r32_grade.py (KRR1 through ISO1), executed read-only with its cache folder moved; the lens list it needs is linked, not copied.
    nice -n 10 python3 -B all17_range.py B|law SCRATCH   -> SCRATCH/range_<arm>.json;      python3 -B all17_range.py table SCRATCH -> all17_range.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
import numpy as np
from scipy.stats import chi2 as CHI2
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); arm, S = sys.argv[1], os.path.abspath(sys.argv[2]); os.makedirs(S, exist_ok=True)
R32 = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review"); ROW = {"stored": "(i) lens masses as the gate stores them", "pub+0.0": "(ii) masses put right, early types + 0.15 kept", "noE+0.0": "(ii) masses put right, exactly as published"}; FOOTS = ("canonical", "alt")
if arm != "table":
    src = open(os.path.join(R32, "r32_grade.py")).read().split('if __name__ == "__main__":')[0]; N = {"__file__": os.path.join(R32, "r32_grade.py"), "__name__": "r32"}; exec(compile(src, "r32_grade", "exec"), N); N["C"] = S
    if not os.path.exists(os.path.join(S, "lists.npz")): os.symlink(os.path.join(R32, "cache", "lists.npz"), os.path.join(S, "lists.npz"))
    H = N["harness"](N["lensfile"]("gate", 0)); N["remember"](H); fimf = dict(H["FIMF"]); out = {}
    if arm == "law": H["M3_formB"] = N["law"]
    for row in ROW:
        kind, sh, early, _ = N["ROWS"][row]; H["ISO_NB"] = N["NBF"]; N["relens"](H, N["lensfile"](kind, sh)); H["_cache"].clear(); H["FIMF"].update(fimf if early else dict(central=0.0, top=0.0))
        for f in FOOTS: out[f"{row}|{f}"] = np.asarray(H["corner_set"]("B", f, 3, "R6cX")[0]["CENTRAL"]).tolist(); print(arm, row, f, "%.2f" % H["grade"](np.array(out[f"{row}|{f}"]))["chi2"], flush=True)
    json.dump(dict(m=out, R=H["RR"].tolist(), d=H["dvec"].tolist(), C=H["COV"].tolist()), open(os.path.join(S, f"range_{arm}.json"), "w")); sys.exit(0)
OUT = []; P = lambda s="": (print(s), OUT.append(s)); J = {a: json.load(open(os.path.join(S, f"range_{a}.json"))) for a in ("B", "law")}; R = np.array(J["B"]["R"]); d = np.array(J["B"]["d"]); C = np.array(J["B"]["C"]); RES = {}; ok = []
ix = lambda lo, hi: np.array([b * 15 + i for b in range(4) for i in np.where((R >= lo) & (R <= hi))[0]])
def c2(m, i): r = d[i] - m[i]; return float(r @ np.linalg.solve(C[np.ix_(i, i)], r))
def A(m, i): w = np.linalg.solve(C[np.ix_(i, i)], m[i]); n = m[i] @ w; return float(w @ d[i] / n), float(n ** -0.5)
allr, inn = ix(0.08, 9), ix(0.08, 0.30); P(f"ALL17 part B. G11a, CENTRAL corner, B21 profile. All radii: {len(allr)} points; inside 0.30 Mpc: {len(inn)} points at " + ", ".join(f"{x:.3f}" for x in R[(R >= 0.08) & (R <= 0.30)]) + " Mpc in four mass bins. Footings never pooled")
for a, nm in (("B", "form B"), ("law", "law alone")):
    for f in FOOTS:
        for row, t in ROW.items():
            m = np.array(J[a]["m"][f"{row}|{f}"]); g = [A(m, ix(*x)) for x in ((0.08, 0.13), (0.15, 0.25))]; whole = A(m, inn); c, ca = c2(m, inn), c2(m, allr); p = float(CHI2.sf(c, len(inn))); s = p >= 0.01 and all(abs(x - 1) <= 2 * e for x, e in g)
            if row == "stored": k = {"B": (199.11, 195.83), "law": (127.03, 95.08)}[a][FOOTS.index(f)]; ok.append(abs(ca - k) < 0.02)
            RES[f"{a}|{f}|{row}"] = dict(chi2_all=ca, chi2_in=c, n=len(inn), p=p, groups=g, whole=whole, passes=bool(s)); P(f"  {nm:9s} {f:9s} {t:48s}: all radii {ca:6.1f} (48) | inside 0.30: chi2 {c:5.1f} ({len(inn)}), p {p:.1e}, data/model {g[0][0]:.2f}+-{g[0][1]:.2f}, {g[1][0]:.2f}+-{g[1][1]:.2f}, whole {whole[0]:.2f}+-{whole[1]:.2f}  {'passes' if s else 'fails'}")
P("controls, the stored rows return 199.11 / 195.83 and 127.03 / 95.08: " + ("PASS" if all(ok) else "FAIL"))
for f in FOOTS:
    i, ii = RES[f"B|{f}|stored"]["passes"], [RES[f"B|{f}|{r}"]["passes"] for r in ("pub+0.0", "noE+0.0")]; w = "RANGE IS NOT THE REASON" if not i else "RANGE IS THE REASON" if all(ii) else "MASSES DECIDE" if not any(ii) else "MASSES DECIDE (one of the two corrected rows passes)"; RES[f"word|{f}"] = w; P(f"PART B WORD [{f}]: {w}")
json.dump(RES, open(os.path.join(HERE, "all17_range.json"), "w"), indent=1); open(os.path.join(HERE, "all17_range.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if all(ok) else 2)
