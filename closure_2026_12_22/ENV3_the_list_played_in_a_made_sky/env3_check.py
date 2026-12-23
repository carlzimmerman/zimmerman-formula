#!/usr/bin/env python3
"""ENV3 step 3, section 5: is the made sky good enough? Shares that pass the rule, satellites, and ALL galaxies of KiDS against the made ALL. MUTATE=1: satellites get the halo of a central of like star mass and no host; section 5 must fail, exit 1.
nice -n 10 python3 -B env3_check.py -> env3_check.out, .json. Nothing here looks at the list's light bending. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env3_stack import *
MUT = os.environ.get("MUTATE") == "1"; P = Out("env3_check" + ("_MUTATE" if MUT else "")); RES = {}; P(__doc__.split("\n")[0]); Q = measured(); nA, nV = Q["n_all"], Q["n_list"]; tag = "_mut" if MUT else ""; F3 = lambda v: ", ".join(f"{x:.3f}" for x in v)
pas, sa, sl = [], [], []
for a in range(3):
    S = E3sky(a); b, i = S["b"], S["iso"]; t = S["sat"] & (not MUT); wl = weights(S, Q, 1)[:, 6]
    pas.append([i[b == q].mean() for q in range(4)]); sa.append([t[b == q].mean() for q in range(4)]); sl.append([np.average(t[b == q], weights=wl[b == q]) for q in range(4)])
pas, sa, sl = (np.mean(x, 0) for x in (pas, sa, sl)); real = nV / nA; ok1 = bool(np.all(np.abs(pas - real) <= .05)); P.check("5.1 share that passes the rule", ok1, f"made {F3(pas)}; real {F3(real)}; line 0.05")
fl, fa = sl @ nV / nV.sum(), sa @ nA / nA.sum(); ok2 = bool(abs(fl - .223) <= .05 and abs(fa - .313) <= .05); P.check("5.2 satellites", ok2, f"list {fl:.3f} (GAMA 0.223 +- 0.05), all {fa:.3f} (0.313 +- 0.05); per bin, list {F3(sl)}, all {F3(sa)}")
y, e = prof(Q["all"]); c = 1 / e ** 2; dy = draws(Q["all"]); M = made(Q, tag=tag); g = lambda k: M["all", k][0]; qq = lambda k: M["all", k][1]; own, sur = g("own") + g("star"), g("sur"); m = own + sur
P("\nALL galaxies, Msun/pc^2, weighted mean of the rings of a range: measured | made = own halo and stars + surroundings")
for b in range(4):
    r = [ranges(v[b:b + 1], c[b:b + 1]) for v in (y, m, own, sur)]; P(f"   bin {b + 1}: " + "    ".join(f"{k} {r[0][n]:.2f} | {r[1][n]:.2f} = {r[2][n]:.2f} + {r[3][n]:.2f}" for n, k in enumerate(KN)))
def rat(A):
    """measured over made in the three ranges; error: sky patches and quarters of the box"""
    z = ranges(own + A * sur, c); zq = qq("own") + qq("star") + A * qq("sur"); rq = np.array([[ranges(zq[a, k], c) for k in range(4)] for a in range(3)]); R = ranges(y, c) / z; return R, np.hypot(half(ranges(dy, c)) / z, spread(rq) / z * R)
R, er = rat(1.); P("measured over made, joined over the bins: " + ", ".join(f"{k} {R[n]:.3f} +- {er[n]:.3f}" for n, k in enumerate(KN)))
ix = np.r_[RIX["middle"], RIX["outer"]]; fa_ = lambda d: float((c * (d - own) * sur)[:, ix].sum() / (c * sur ** 2)[:, ix].sum()); A = fa_(y); dA = float(half(np.array([fa_(d) for d in dy]))); R2, e2 = rat(A)
P(f"one factor on the surroundings, 0.4 to 2.6 Mpc: A = {A:.3f} +- {dA:.3f}; then " + ", ".join(f"{k} {R2[n]:.3f} +- {e2[n]:.3f}" for n, k in enumerate(KN)))
P("ring centres " + " ".join(f"{v:6.3f}" for v in RC))
for b in range(4):
    for nm, v in ((f"bin {b + 1} measured", y), ("  error", e), ("  made", m), ("  own", own), ("  with A", own + A * sur)): P(f"   {nm:15s}" + " ".join(f"{x:6.2f}" for x in v[b]))
in_ = lambda r: bool(np.all((r[1:] >= .85) & (r[1:] <= 1.15))); w = "NOT GOOD ENOUGH" if not (ok1 and ok2) else "GOOD" if in_(R) else "GOOD AFTER ONE NUMBER" if in_(R2) and .6 <= A <= 1.4 else "NOT GOOD ENOUGH"
P(f"\nSECTION 5: {w}"); RES.update(pas=pas, real=real, sat_list=fl, sat_all=fa, R=R, eR=er, A=A, eA=dA, R_A=R2, eR_A=e2, word=w, use_A=A if w == "GOOD AFTER ONE NUMBER" else 1.); P.save(RES); sys.exit(1 if MUT and w == "NOT GOOD ENOUGH" else 0)
