#!/usr/bin/env python3
"""NWT32 part A: the isolated lenses (list V8) stacked with this lane's own code, no random points, against the published profile. MUTATE=1: ellipticities x 1.2, exit 1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import json, time
MUT = os.environ.get("MUTATE") == "1"; TAG = "_MUTATE" if MUT else ""; P = Out("nwt32_a" + TAG); P(__doc__.split("\n")[0]); T0 = time.time()
l = np.load(os.path.join(C, "lens.npz")); NP = int(l["npatch"]); g = np.where(l["mbin"] >= 0, l["mbin"].astype(int) * NP + l["patch"], -1); pub = published(); U = np.tile(np.arange(15) >= 3, 4); REF = np.array([1.014, 1.027, 1.045, 1.009])
assert np.allclose(pub["R"][0], RC, rtol=.02)
def levels(acc, col=5, xcol=6, m=False, rho=None):
    """NWT30's written test, own code: d = L x, difference covariance with shared noise rho measured from the two cross shears"""
    fac = 1.0
    if m: W = acc[..., 0].sum(1); fac = 1 + (W * MB).sum(-1) / W.sum(-1)
    A = acc.sum((1, 3)); x = A[..., col] / A[..., 0] / fac; xx = A[..., xcol] / A[..., 0] / fac; es = np.sqrt(A[..., 1] * SE2) / A[..., 0] / fac
    d = pub["d"].ravel()[U]; Cp = pub["cov"][np.ix_(U, U)]; sp = np.sqrt(np.diag(Cp)); cor = Cp / np.outer(sp, sp); so = es.ravel()[U]; Cx = cor * np.outer(so, so); Sp, Sx = np.linalg.cholesky(Cp), np.linalg.cholesky(Cx)
    a, b = np.linalg.solve(Sp, -pub["x"].ravel()[U]), np.linalg.solve(Sx, xx.ravel()[U]); r = float(np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b))) if rho is None else rho; r = min(max(r, 0), 0.98); X = np.zeros((48, 4))
    for q in range(4): X[12 * q:12 * q + 12, q] = x[q, 3:]
    L = np.ones(4)
    for _ in range(50):
        l_ = np.repeat(L, 12); D = Cp + np.outer(l_, l_) * Cx - r * (Sp @ Sx.T * l_[None, :] + (Sp @ Sx.T * l_[None, :]).T); iD = np.linalg.inv(D); Ci = np.linalg.inv(X.T @ iD @ X); L = Ci @ (X.T @ iD @ d)
    e = d - X @ L; return L, np.sqrt(np.diag(Ci)), float(e @ iD @ e), r, x, es, xx
s = Src("D", scale=1.2 if MUT else 1.0, s2=-1.0); SE2 = float(np.average((s.e[:, 0] ** 2 + s.e[:, 1] ** 2) / 2, weights=s.w ** 2)); P(f"ellipticity scatter per component {np.sqrt(SE2):.4f}")
from scipy.stats import chi2 as X2
RES = {}; ROW = [("primary: n(z), Omega_m 0.2793", dict(om=.2793), False, False), ("same, m per Z_B bin", None, False, True)] + ([] if MUT else [("Omega_m 0.3", dict(om=.3), False, False), ("point Z_B", dict(om=.2793), True, False)])
for name, kw, pt, m in ROW:
    if kw is not None:
        kf = k_table(s.zb, s.w, om=kw["om"], point=pt); a, _ = stack(s, l["ra"], l["dec"], l["z"], kf, [g], om=kw["om"]); acc = a[0]; acc = np.concatenate([acc, np.zeros((4 * NP - len(acc),) + acc.shape[1:])]).reshape(4, NP, 15, 5, NQ)
        if name.startswith("primary"): np.savez_compressed(os.path.join(C, f"A_acc{TAG}.npz"), acc=acc.astype("f8"), SE2=SE2)
    L, e, c2, r, x, es, xx = levels(acc, m=m); RES[name] = dict(L=L.tolist(), err=e.tolist(), chi2=c2, p=float(X2.sf(c2, 44)), rho=r)
    P(f"{name:32s} published / ours {np.round(L,3)} +- {np.round(e,3)}; shape chi2 {c2:.1f} on 44, p {X2.sf(c2,44):.3f}; shared noise {r:+.2f}")
    if name.startswith("primary"):
        keep = (acc.copy(), x, es, xx, L)
        for dr in (-.04, .04): q = levels(acc, rho=min(r + dr, .98)); P(f"    shared noise {min(r+dr,.98):.2f}: {np.round(q[0],3)}, chi2 {q[2]:.1f}, p {X2.sf(q[2],44):.4f}")
        Lp = np.array([np.sum(pub['d'][q, 3:] * x[q, 3:] / pub['err'][q, 3:] ** 2) / np.sum(x[q, 3:] ** 2 / pub['err'][q, 3:] ** 2) for q in range(4)]); P(f"    plain weighting by the published errors: {np.round(Lp,3)}"); RES["plain"] = Lp.tolist()
acc, x, es, xx, L = keep; J = acc.sum(3); prof, ej, _ = zip(*[jack(J[q][..., 5], J[q][..., 0]) for q in range(4)]); xp, xj, xL = zip(*[jack(J[q][..., 6], J[q][..., 0]) for q in range(4)])
A = acc.sum((1, 3)); P(f"pair weight, published / ours, median per bin: {np.round(np.median(pub['wk2']/A[...,0]*np.median(A[...,0]/A[...,0]),1),3)} (units differ by a constant: spread over rings {np.round(np.std(np.log(pub['wk2']/A[...,0]),axis=1),3)})")
P("  R/Mpc  " + "".join(f"|  bin {q+1}: ours  sky  shape | publ.  err  ratio " for q in range(4)))
for i in range(15): P(f"  {RC[i]:.3f}  " + "".join(f"| {prof[q][i]:6.2f} {ej[q][i]:5.2f} {es[q][i]:5.2f} | {pub['d'][q,i]:6.2f} {pub['err'][q,i]:5.2f} {pub['d'][q,i]/prof[q][i]:6.3f} " for q in range(4)))
P(f"sky error over counted noise, median {np.median(np.array(ej)[:,3:]/es[:,3:]):.3f}"); rr, re, _ = zip(*[jack(J[q][..., 9], J[q][..., 0]) for q in range(4)]); z3 = np.sum((np.array(rr) / es) ** 2); P(f"C3 rotated ellipticities: chi2 {z3:.1f} on 60 against the counted noise; C6 cross shear chi2 {np.sum((np.array(xp)/es)**2):.1f} on 60")
RES["C3"] = z3; ok3 = 30 < z3 < 100; agree = bool(np.all(np.abs(L - REF) <= 0.03)); word = "AGREES" if agree else "DOES NOT AGREE"; RES["word"] = word
P(f"differences from NWT30: {np.round(L-REF,3)} (line 0.03)"); P(f"PART A WORD: {word}   [{time.time()-T0:.0f} s]"); json.dump(RES, open(os.path.join(HERE, f"nwt32_a{TAG}.json"), "w"), indent=1); P.save(); sys.exit(0 if agree and ok3 else 1)
