#!/usr/bin/env python3
"""BLW6 controls and part 3, the lone galaxy with its counted halo.   nice -n 10 python3 -W ignore -B blw6_check.py [MUTATE] -> blw6_check[_MUTATE].out ; exit 1 if a control fails
1 a point mass gives the law, no law gives Newton, energy and pull agree; 2 convexity of w; 3 curves of lone galaxies against max(law(b), b + c) by hand. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from blw6_lib import *
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
P(f"BLW6 controls{' MUTATE (deep constant 1/2)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== 1. Controls"); P(f"the extra e(u) = u (H - 1) has its top {ETOP:.4f} at u = {UTOP:.4f}: a ball whose cold part is stronger than {ETOP:.3f} a0 R^2/G is Newton's whatever ordinary matter it holds")
r = np.array([1., 3, 10, 30, 100, 300.])
for f in FEET:
    S = Round(r, point=1e10, mean=False); b = GK * 1e10 / r ** 2; o = {}
    for F in FORMS: o[F] = np.log10((b + S.pull(F, 0, f)[0]) / law(b, A0[f]))
    check(f"point_mass_law {f}", max(abs(v).max() for v in (o["A"], o["B"])) < .004, "log pull / law, 1 to 300 kpc: " + "; ".join(f"{F} {o[F].round(4).tolist()}" for F in FORMS))
rng = np.random.default_rng(6); ub, uc = 10 ** rng.uniform(-6, 1, 4000), 10 ** rng.uniform(-6, 1, 4000)
for F in FORMS:
    ud = ub * 10 ** rng.uniform(-3, 1, 4000); h = 1e-4; xb, xc = ex(F, ub, uc, ud); nb = (wx(F, ub * (1 + h), uc, ud) - wx(F, ub * (1 - h), uc, ud)) / (2 * h * ub); nc = (wx(F, ub, uc * (1 + h), ud) - wx(F, ub, uc * (1 - h), ud)) / (2 * h * uc); t = ub + uc + e(ub); d = np.maximum(abs(nb - xb), abs(nc - xc)) / t; check(f"energy_and_pull {F}", np.percentile(d, 97) < 5e-3, f"derivatives of w against the pulls, 4000 random balls: 97 per cent within {np.percentile(d, 97):.1e} (the rest sit on a jump)")
P("\n== 2. Is w convex? (midpoint test, 400000 random pairs of balls of one size; a single ball)")
q = [10 ** rng.uniform(-5, 1, 400000) for _ in range(4)]
for F in FORMS:
    for D_ in (0., 1e-3):
        W = lambda b, c: (b + c) ** 2 / 2 + wx(F, b, c, D_); s_ = W(q[0], q[1]) + W(q[2], q[3]); g_ = (.5 * s_ - W((q[0] + q[2]) / 2, (q[1] + q[3]) / 2)) / s_; P(f"   {F}, switch at u = {D_:g}: smallest gap over the energy {g_.min():+.1e}: {'convex' if g_.min() > -1e-5 else 'NOT convex'}")
P("\n== 3. Lone galaxies with their counted halos, as counted (no answer), today, the mean counted. log10 (pull / max(law(b), b + c) by hand)")
r = np.array([3, 6, 12, 25, 50, 100, 200, 400, 800.])
P(f"   radii {r.astype(int).tolist()} kpc")
for f in FEET:
    for Mb in (1e9, 1e10, 6e10, 1e11):
        M = m200(Mb); sh = shells(M, 0.); S = Round(r, point=Mb, cs=sh[0], cm=sh[1]); b, c = GK * Mb / r ** 2, GK * coldin(M, r, 0.) / r ** 2; hand = np.maximum(law(b, A0[f]), b + c)
        for F in FORMS:
            for D in (0, 20, 200) if F == "B" else (0,):
                xb, xc = S.pull(F, D, f); P(f"[{f}] {Mb:.0e} {F} D {D or 'none'}: {np.log10((b + c + xb) / hand).round(3).tolist()}" + (f"; cold's own pull over Newton's {((b + c + xc) / (b + c)).round(2).tolist()}" if D == 0 else ""))
        P(f"[{f}] {Mb:.0e} law alone over the hand rule {np.log10(law(b, A0[f]) / hand).round(3).tolist()}, halo without law {np.log10((b + c) / hand).round(3).tolist()}")
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"blw6_check{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
