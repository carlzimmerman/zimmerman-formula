#!/usr/bin/env python3
"""DRV1 addendum A9, R1n (FROZEN_CRITERIA_A9.md section 2). Reuses drv1_a8_regress.py's grid and lattice energy
(its head is executed; A8's own checks are not repeated).
 R1n-a  float64, at HLZ1's no_transverse fixed point: max scaled |dE/du| <= 2.9e-12 (10 x the stated floor 2.87e-13)
 R1n-b  mpmath (dps 40), 5 seeded states u*(1 + 1e-2 noise): HLZ1's residual map (no_transverse) equals
        -4 pi G dE/du (per-face derivative by mp.diff of f(t) = t^2 - 2t + 2 log(1+t)), scaled <= 1e-12
 R1n-b-M  the same with HLZ1's default (transverse) residual map: must FAIL (> 1e-12)
    python3 drv1_a9_r1n.py   (writes drv1_a9_r1n.out)"""
import os, math
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "drv1_a8_regress.py")).read()
src = src[:src.index("# R1: no_transverse fixed point")]
ns = {"__file__": os.path.join(HERE, "drv1_a8_regress.py")}
exec(compile(src, "drv1_a8_regress.py(head)", "exec"), ns)
C, g, Mc, bc, a0, phiN, phib = ns["C"], ns["g"], ns["Mc"], ns["bc"], ns["a0"], ns["phiN"], ns["phib"]
grad_cs, row_scale, faces, dlen = ns["grad_cs"], ns["row_scale"], ns["faces"], ns["dlen"]
G = C.G
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, ok, detail):
    global ok_all
    ok_all &= ok
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")

uA, itA, chA = C.solve_aqual(g, Mc, bc, a0, phiN, tol=1e-15, maxit=5000, mut={"no_transverse": True})
r1a = float(np.max(np.abs(grad_cs(uA)) / row_scale(uA)))
check("R1n-a float64 conditioning line 2.9e-12", r1a <= 2.9e-12, f"max scaled |dE/du| = {r1a:.3e}")

mp.mp.dps = 40
fp = lambda t: mp.diff(lambda s: s * s - 2 * s + 2 * mp.log(1 + s), t)
def grad_mp(u):
    gr = [mp.mpf(float(m)) for m in Mc.ravel()]
    sc = [abs(4 * mp.pi * G * x) for x in gr]
    ur = u.ravel()
    for Ad, n, ia, ib in faces(u):
        d = dlen(Ad, n, ia)
        for Adv, dv, a, b_ in zip(Ad.ravel(), np.broadcast_to(d, Ad.shape).ravel(), ia.ravel(), ib.ravel()):
            ua = mp.mpf(float(ur[a]))
            ub = mp.mpf(float(ur[b_])) if b_ >= 0 else None
            if b_ < 0:                       # Dirichlet face: the boundary value
                continue
            nn = (ub - ua) / mp.mpf(float(dv))
            t = abs(nn) / mp.mpf(a0)
            dEdn = mp.mpf(float(Adv)) * mp.mpf(a0) ** 2 / (8 * mp.pi * G) * fp(t) * mp.sign(nn) / mp.mpf(a0)
            gr[a] -= dEdn / mp.mpf(float(dv)); gr[b_] += dEdn / mp.mpf(float(dv))
            fl = abs(4 * mp.pi * G * dEdn / mp.mpf(float(dv)))
            sc[a] += fl; sc[b_] += fl
    return gr, sc

def grad_mp_full(u):
    gr, sc = grad_mp(u)
    ur = u.ravel()
    for key, (Ad, n, ia, ib) in zip(("R", "z"), [faces(u)[1], faces(u)[3]]):
        d = dlen(Ad, n, ia)
        pbv = phib[key]
        for Adv, dv, a, pb in zip(Ad.ravel(), np.broadcast_to(d, Ad.shape).ravel(), ia.ravel(), np.ravel(pbv)):
            nn = (mp.mpf(float(pb)) - mp.mpf(float(ur[a]))) / mp.mpf(float(dv))
            t = abs(nn) / mp.mpf(a0)
            dEdn = mp.mpf(float(Adv)) * mp.mpf(a0) ** 2 / (8 * mp.pi * G) * fp(t) * mp.sign(nn) / mp.mpf(a0)
            gr[a] -= dEdn / mp.mpf(float(dv))
            sc[a] += abs(4 * mp.pi * G * dEdn / mp.mpf(float(dv)))
    return gr, sc

def hlz1_res(u, trans):
    ff = g.face_fields(u, phib, transverse=trans)
    cc = [C.mu(ff[k][1] / a0) for k in ("Ri", "Ro", "zi", "zo")]
    A, TRo, Tzo, _ = g.assemble(*cc, np.ones(g.nR))
    return A @ u.ravel() + g.rhs_dir(TRo, Tzo, phib).ravel() - 4 * math.pi * G * Mc.ravel()

rng = np.random.default_rng(91)
worst = 0.0; worstM = 0.0
for s in range(5):
    u = uA * (1 + 1e-2 * rng.standard_normal(uA.shape))
    gr, sc = grad_mp_full(u)
    rH = hlz1_res(u, False); rT = hlz1_res(u, True)
    e = max(float(abs(mp.mpf(float(rH[i])) + 4 * mp.pi * G * gr[i]) / sc[i]) for i in range(u.size))
    eM = max(float(abs(mp.mpf(float(rT[i])) + 4 * mp.pi * G * gr[i]) / sc[i]) for i in range(u.size))
    worst = max(worst, e); worstM = max(worstM, eM)
    P(f"  state {s}: no_transverse identity {e:.2e}; transverse (twin) {eM:.2e}")
check("R1n-b HLZ1 no_transverse residual map = -4 pi G dE/du (mpmath)", worst <= 1e-12, f"max scaled {worst:.2e}")
P(f"R1n-b-M twin (default transverse map): max scaled {worstM:.2e} -> {'FAILS as predicted' if worstM > 1e-12 else 'DOES NOT FAIL (twin did not bite)'}")
twin_ok = worstM > 1e-12
P(f"A9 R1n VERDICT: {'ALL PASS' if ok_all else 'FAIL'}; twin {'bites' if twin_ok else 'DOES NOT BITE'}")
open(os.path.join(HERE, "drv1_a9_r1n.out"), "w").write("\n".join(out) + "\n")
