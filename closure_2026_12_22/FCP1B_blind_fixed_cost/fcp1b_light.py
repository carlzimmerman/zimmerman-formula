"""FCP1B steps 2 and 3: halos exactly on the law g^2/(1+g) = 1/x^2, cut at the share X, their light, and CLF5's fit for the main row. CLF5's lenses, errors, company and fit are imported unchanged; the halos and their projection are this program's own.
Units: pull a0, length r_M = sqrt(G M_b/a0), mass M_b. Mass inside x: l(x) = x^2 g = 1/2 + sqrt(1/4 + x^2); charge 1 at the centre plus l - 1 spread. Share X ends at x_e = sqrt(X (X + 1)), where the pull is 1/X.
Projection: a thin sphere of radius a gives, at projected radius p < a, (mass in the cylinder - pi p^2 Sigma) = 1 - c - p^2/(2 a^2 c) with c = sqrt(1 - p^2/a^2), and 1 for p > a. With a = p cosh t the sum over spheres is smooth. Rings: exact mean over the ring's area, split where the halo ends.
python3 -B fcp1b_light.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from numpy.polynomial.legendre import leggauss
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")); import clf5_fit as F5
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); KPC = 3.0856776e19; GMS = 6.6743e-11 * 1.98892e30; Y0 = (.01, .02, .03, .04, .05, .065, .08, .10, .13, .185); ASK = (.03, .05, .08); LOG = []
END = "FCP1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
def P(s=""): print(s, flush=True); LOG.append(s)
XS = np.unique(np.round(np.r_[np.geomspace(3, 150, 121), [1 / y for y in Y0]], 10)); ell = lambda x: .5 + np.sqrt(.25 + x * x); dell = lambda x: x / np.sqrt(.25 + x * x); T_, WT = leggauss(56); PG, WG = leggauss(12)
def G(p, xe):
    """cylinder less pi p^2 Sigma, in M_b, for p < xe"""
    p = np.asarray(p, float); L = np.arccosh(xe / p)[..., None]; t = L * (T_ + 1) / 2; c = np.cosh(t); return ell(p) + p * (dell(p[..., None] * c) * ((1 - np.tanh(t)) * np.sinh(t) - .5 / c) * WT * L / 2).sum(-1)
def rings(M, ft, X):
    """mean DeltaSigma, Msun/pc^2, [mass, share, ring]"""
    r = np.sqrt(GMS * M / A0[ft]) / KPC; e = F5.ED[None, :] / r[:, None]; a, b = e[:, :-1], e[:, 1:]; o = np.zeros((len(M), len(X), a.shape[1]))
    for j, x in enumerate(X):
        xe = math.sqrt(x * (x + 1)); lo, hi = np.log(np.minimum(a, xe)), np.log(np.minimum(b, xe)); inn = np.zeros(a.shape); k = hi > lo + 1e-14
        if k.any(): h = (hi - lo)[k][:, None] / 2; q = np.exp(lo[k][:, None] + h * (PG + 1)); inn[k] = (G(np.minimum(q, xe * (1 - 1e-13)), xe) * WG * h).sum(1)
        out = (1 + x) * (np.log(np.maximum(b, xe)) - np.log(np.maximum(a, xe))); o[:, j] = 2 * M[:, None] / (math.pi * r[:, None] ** 2 * (b * b - a * a)) * (inn + out) / 1e6
    return o
if __name__ == "__main__":
    # checks of the projection
    x, w = leggauss(4000); xe = math.sqrt(20 * 21.); worst = 0
    for p in (.3, 2., 9., 19.):                         # by plain sums over the density: Sigma along the line of sight, cylinder from Sigma
        def Sig(q): z = np.sqrt(xe ** 2 - q ** 2) * (x + 1) / 2; s = np.sqrt(q * q + z * z); return (dell(s) / (4 * math.pi * s * s) * w).sum() * np.sqrt(xe ** 2 - q ** 2)
        v = (T_ + 1) / 2; cyl = 1 + sum(2 * math.pi * p * vv * Sig(p * vv) * p * ww / 2 for vv, ww in zip(v, WT)); worst = max(worst, abs((cyl - math.pi * p * p * Sig(p)) / float(G(np.array(p), xe)) - 1))
    P(f"{'PASS' if worst < 2e-3 else 'FAIL'} projection against plain sums over the density, share 20, four radii: largest difference {worst:.1e}")
    D = F5.Data(); NB, V, NG = F5.NB, F5.V, F5.NG; B = [D.bin(b, 0) for b in range(NB)]; F = F5.Fit([x["y"] for x in B], [F5.inv(x["C"], x["n"], V) for x in B], V, F5.CP["CO"][0], .15); ORD = F([F5.model("ORD", None, None, B[b]["h"]) for b in range(NB)], True)
    P(f"Main row: lenses per bin {[x['N'] for x in B]}; {NB * len(V)} rings; ordinary halos chi-square {ORD['chi2']:.2f} (CLF5 48.73), by bin {np.round(ORD['bin'], 1).tolist()}"); out = dict(ORD=ORD["chi2"]); MB = 10 ** F5.LB; C5 = dict(canonical=44.09, alt=42.75)
    def show(d, X): return f"by bin {np.round(d['bin'], 1).tolist()}, N {np.round(d['N'], 2).tolist()}, X {np.round(X[d['X']], 1).tolist()}, A {d['A']:.2f}"
    for ft in F5.FT:
        F5._c[("ONE", ft, 0.)] = rings(MB, ft, XS); M = [F5.model("ONE", ft, 0., B[b]["h"]) for b in range(NB)]; fit = lambda cap: F([m[:, XS <= cap * (1 + 1e-9)] for m in M], True); fill = lambda c: F([m[:, [int(np.argmin(abs(XS - c)))]] for m in M], True)
        fr = fit(150.); P(f"\n{ft}: no cap (shares 3 to 150): chi-square {fr['chi2']:.2f} (CLF5 {C5[ft]}), {show(fr, XS)}"); R = {y: fit(1 / y) for y in Y0}; best = min(v["chi2"] for v in R.values()); ref = min(ORD["chi2"], best); P(f"  S compares with the smaller of ordinary halos {ORD['chi2']:.2f} and the best of the ten y0 {best:.2f}"); out[ft] = dict(free=fr, ref=ref, y0={})
        for y in Y0: d = R[y]; S = math.sqrt(max(d["chi2"] - ref, 0)); out[ft]["y0"][f"{y:g}"] = dict(d, S=S, Xval=XS[d["X"]].tolist()); P(f"  y0 {y:<5g} cap {1 / y:5.1f}: chi-square {d['chi2']:7.2f}, S {S:5.2f}{' *' if y in ASK else '  '} {show(d, XS)}")
        FL = {y: fill(1 / y) for y in Y0}; rf = min(ORD["chi2"], min(v["chi2"] for v in FL.values())); P("  every galaxy full, X = 1/y0 (extra, not asked): " + "; ".join(f"{y:g}: {v['chi2']:.1f} (S {math.sqrt(max(v['chi2'] - rf, 0)):.2f})" for y, v in FL.items())); out[ft]["filled"] = {f"{y:g}": v["chi2"] for y, v in FL.items()}
    P(); P(END); json.dump(out, open(os.path.join(HERE, "fcp1b_light.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "fcp1b_light.out"), "w").write("\n".join(LOG) + "\n")
