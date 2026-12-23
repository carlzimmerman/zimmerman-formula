"""FCP1 step 4: clusters (the push gives the law and no more), groups, and the SPARC price. FROZEN_CRITERIA.md section 4. python3 -B fcp1_rest.py -> fcp1_rest.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(ME); sys.path[:0] = [os.path.join(UP, "OFC1_clock_in_clusters"), os.path.join(UP, "OPR7_three_regime_clock")]
import numpy as np, ofc1_core as O, opr7_groups as Gp; LG = []; J = {}
def P(s=""): print(s, flush=True); LG.append(s)
at = lambda y, r: float(np.exp(np.interp(math.log(r), O.L, np.log(np.maximum(y, 1e-9))))); CC = O.load()
for f, a0 in O.A0.items():
    A = []
    for k in O.NAMES:
        c = CC[k]; r = c["R500"]; b = at(np.atleast_2d(c["gas"] + c["star"])[0], r); M = at(np.atleast_2d(c["M"])[0], r); law = O.law(O.G * b / r ** 2, a0) * r * r / O.G; A.append((math.log((M - b) / (law - b)), (M - b) / b, (law - b) / b))
    A = np.array(A); a = A[:, 0]; m, s = a.mean(), a.std(ddof=1); C, C3 = (max(m / math.sqrt(s * s / 12 + e * e), 0) for e in (.2, .3)); J[f] = dict(C=C, C3=C3, mean=m, spread=s, A=a.tolist(), X=A[:, 1].tolist(), Xlaw=A[:, 2].tolist())
    P(f"clusters, {f}: ln(measured cold mass / the law's) inside R500, mean {m:.2f}, spread {s:.2f}, 12 clusters: C {C:.2f}, with common error 0.3 {C3:.2f}; cold over ordinary mass, measured {np.median(A[:, 1]):.1f}, the law's {np.median(A[:, 2]):.1f}")
    lo, hi, ok = Gp.gate(1e-6, None, Gp.A0[f]); J[f]["groups"] = [lo, hi, bool(ok)]; P(f"groups, {f}, no vote: measured over the law's, stars equal to gas to no stars: {lo:+.2f} to {hi:+.2f} dex; line 0.05: {'meets' if ok else 'misses'}")
json.dump(J, open(ME + "/fcp1_rest.json", "w"), indent=0); P("Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/fcp1_rest.out", "w").write("\n".join(LG) + "\n")
