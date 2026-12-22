#!/usr/bin/env python3
"""BLW2 part 1: point-mass control, linear growth for P and T(D), past discs, reach, clouds, sharp switch, round collapse, lognormal estimate.
python3 -B linear_static.py -> linear_static.out ; MUTATE (deep constant 3/4 -> 1/2): a control must trip, exit 1"""
from law import *
from growth_lin import *
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spherical_jn
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def control(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
DS = (2, 3, DTA, 10, 20, 50, 200, "crit"); nm = lambda D: D if isinstance(D, str) else f"{D:.4g}"
P(f"BLW2 linear_static{' MUTATE' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")

P("\n== 0. Controls")
w = 0
for y in (1e-3, .1, 1, 10, 1e3):
    I = quad(lambda t: (1 - .25 * math.exp(-2 * t)) * math.exp(-2 * t) * float(Hx(y * math.exp(-2 * t))), math.log(.5), 24, limit=400, epsabs=0, epsrel=1e-10)[0]; w = max(w, abs(I / (nu(y) - 1) - 1))
control("point_mass", w < 1e-5, f"extra pull of a point mass from the balls against the law, worst relative error {w:.1e}")
w = 0
for f, a0 in FOOT.items():
    for M, d, D, a in ((1e10, .01, 20, .3), (1e11, .3, DTA, 1), (3e11, .1, 200, .8)):
        m = M * MS; RD = (3 * m * a ** 3 / (4 * math.pi * RHOB * D)) ** (1 / 3); d_ = d * MPC
        I = quad(lambda t: (math.exp(2 * t) - d_ ** 2 / 4) * math.exp(-4 * t) * float(Hx(G * m / a0 * math.exp(-2 * t))), math.log(d_ / 2), math.log(RD), limit=400, epsabs=0, epsrel=1e-10)[0] * G * m
        full = (nu(G * m / d_ ** 2 / a0) - 1) * G * m / d_ ** 2; w = max(w, abs(I / full - frac(M, d, D, a, a0)))
control("cut_formula", w < 1e-5, f"closed form of the cut law against direct integration: {w:.1e}")

P(f"   sum of ball weights {SW:.5f} (1)")
P("\n== 1. Linear growth from recombination, over standard (matter; baryons in brackets)")
for f, a0 in FOOT.items():
    for k in (.05, .2, 1, 3):
        la = np.linspace(math.log(1 / 1090), 0, 140); T = [boostP(k, math.exp(x), a0) for x in la]; m, b = grow(k, lambda a: np.interp(math.log(a), la, T)); m0, b0 = grow(k, lambda a: 0.)
        P(f"[{f}] P, k {k}: boost z 1000 / 10 / 3 / 0: {np.interp(math.log(1/1001),la,T):.2f} / {np.interp(math.log(1/11),la,T):.1f} / {np.interp(math.log(.25),la,T):.1f} / {T[-1]:.1f};  growth z 10, 3, 2, 0: " + ", ".join(f"x{x:.2f} ({y:.2f})" for x, y in zip(m / m0, b / b0)))
P("   T(D), D > 1: every ball of the even universe and of any field with no ball above D has extra energy exactly 0 in a whole neighbourhood, so all derivatives are 0: growth ratio exactly 1 (Lean).")

P("\n== 2. Past discs: extra pull at 10 kpc over the full law, lone point mass (line 0.90)")
DEDGE = {}
for f, a0 in FOOT.items():
    for D in DS: P(f"[{f}] D {nm(D):>5}: " + ", ".join(f"z {z:g} {M:.0e}: {frac(M,.01,D,1/(1+z),a0):.3f}" for z in (1, 2.5) for M in (1e10, 1e11)) + ("" if not min(frac(M,.01,D,1/(1+z),a0) for z in (1,2.5) for M in (1e10,1e11)) >= .9 else "   meets the line"))
    ed = lambda M, z, lev=.9, d=.01: math.exp(brentq(lambda l: frac(M, d, math.exp(l), 1 / (1 + z), a0) - lev, math.log(1e-3), math.log(1e7))); DEDGE[f] = min(ed(M, z) for M in (1e10, 1e11) for z in (1, 2.5))
    P(f"   [{f}] edge: D <= " + ", ".join(f"{ed(M,z):.1f} (z {z:g}, {M:.0e})" for z in (1, 2.5) for M in (1e10, 1e11)) + f"  -> D <= {DEDGE[f]:.1f};  line 0.95: {min(ed(M,z,.95) for M in (1e10,1e11) for z in (1,2.5)):.1f}, line 0.8: {min(ed(M,z,.8) for M in (1e10,1e11) for z in (1,2.5)):.1f}")

P("\n== 3. Reach, Mpc: where 90 / 50 per cent of the law's extra pull is left (lone point mass; in brackets with the even universe's own matter in the balls)")
def reach(M, D, a, a0, lev, mean=False): F = lambda l: frac(M, math.exp(l), D, a, a0, mean) - lev; return math.exp(brentq(F, math.log(1e-5), math.log(50))) if F(math.log(1e-5)) > 0 else 0
for f, a0 in FOOT.items():
    for z in (0, .27):
        for D in DS: P(f"[{f}] z {z:<4} D {nm(D):>5}: " + "; ".join(f"{M:.0e}: {reach(M,D,1/(1+z),a0,.9):.3f} / {reach(M,D,1/(1+z),a0,.5):.3f} ({reach(M,D,1/(1+z),a0,.9,True):.3f} / {reach(M,D,1/(1+z),a0,.5,True):.3f})" for M in (1e10, 1e11, 3e11)))
P("   law kept at 0.3 / 1.0 Mpc, z 0.27, 1e11 Msun: " + "; ".join(f"[{f}] D {nm(D)}: {frac(1e11,.3,D,1/1.27,a0):.2f} / {frac(1e11,1,D,1/1.27,a0):.2f}" for f, a0 in FOOT.items() for D in (2, DTA, 20)))

# ---- even ball
nR, nz = 240, 160; xt, wt = np.polynomial.legendre.leggauss(nz)
def ball(Mb, r, rho_out, rho_th, a0, on=None):
    """edge acceleration (inward +) of an even baryon ball (kg, m) from the extra energy, by virtual work; rho_out outside; threshold density rho_th. on='newton': H-1 = 1"""
    R = r * np.exp(np.linspace(math.log(3e-3), math.log(60), nR)); dl = math.log(R[1] / R[0]); rho = 3 * Mb / (4 * math.pi * r ** 3)
    lo, hi = np.zeros_like(R), R + r; mid = np.abs(R - r); out = 0
    for A, B in ((lo, mid), (mid, hi)):
        z = (A + B)[:, None] / 2 + (B - A)[:, None] / 2 * xt[None]; w_ = (B - A)[:, None] / 2 * wt[None]; R_ = R[:, None]
        inside = z + np.minimum(R_, r) <= np.maximum(R_, r); zz = np.maximum(z, 1e-9 * r)
        lens = np.where(inside, 4 * math.pi / 3 * np.minimum(R_, r) ** 3, math.pi * np.maximum(R_ + r - z, 0) ** 2 * (z ** 2 + 2 * z * (R_ + r) - 3 * (R_ - r) ** 2) / (12 * zz))
        cap = 2 * math.pi * r ** 2 * (1 - np.clip((zz ** 2 + r ** 2 - R_ ** 2) / (2 * zz * r), -1, 1)); V = 4 * math.pi / 3 * R_ ** 3
        M = rho * lens + rho_out * (V - lens); dM = (rho) * (cap - 3 * lens / r)
        if on == "newton": e = G * M / (math.pi * R_ ** 5)
        else: e = G * M / (math.pi * R_ ** 5) * Hx(G * M / (a0 * R_ ** 2)) * (M > rho_th * V)
        out += (4 * math.pi * z ** 2 * w_ * e * dM * R_ * dl).sum()
    return -out / (.6 * Mb)
t = ball(1e41, 1e21, 0, 0, 1e-10, "newton") / (G * 1e41 / 1e42); control("even_ball", abs(t - 1) < .01, f"even ball, ordinary slope: {t:.4f} of Newton's pull")
far = [ball(1e41, 1e21, 0, 0, a0) / (G * 1e41 / 1e42) for a0 in (1e-9, 1e-10)]; P(f"   even ball, full law's extra over Newton: {far[0]:.2f}, {far[1]:.2f} (point formula {nu(.00667)-1:.2f}, {nu(.0667)-1:.2f})")
P("\n== 4. Mild clouds: extra pull over ordinary pull (cold included, mean taken off) at the edge of an even round cloud")
for f, a0 in FOOT.items():
    for z in (2, 3, 5):
        for r in (.05, .1, .3):
            a = 1 / (1 + z); rb = RHOB / a ** 3; L = []
            for D in (2, 3, DTA, 10, 20):
                row = []
                for De in (2.5, 4, 7, 12, 30):
                    Mb = De * rb * 4 * math.pi / 3 * (r * MPC) ** 3; row.append(ball(Mb, r * MPC, rb, D * rb, a0) / (G * 4 * math.pi / 3 * (De - 1) * rb / fb * r * MPC))
                L.append(f"D {nm(D)}: " + " ".join(f"{x:.2f}" for x in row))
            P(f"[{f}] z {z} r {r} Mpc, contrast 2.5 4 7 12 30 | " + " | ".join(L))
P("\n== 5. The sharp switch")
for f, a0 in FOOT.items():
    M = 1e11; RD = (3 * M * MS / (4 * math.pi * RHOB * DTA)) ** (1 / 3) / MPC; e = np.array([.9, .99, .999, 1, 1.001]) * 2 * RD
    P(f"[{f}] point mass 1e11, D 5.55, z 0: edge at 2 R_D = {2*RD:.3f} Mpc; share of the law at 0.9, 0.99, 0.999, 1, 1.001 of it: " + ", ".join(f"{frac(M,x,DTA,1,a0):.1e}" for x in e) + "  (goes to 0 as the square of the gap: no jump in the pull or its slope)")
    rb = RHOB * 27; r = .1 * MPC
    for D in (3, DTA, 20):
        j = [ball(D * s * rb * 4 * math.pi / 3 * r ** 3, r, rb, D * rb, a0) / (G * 4 * math.pi / 3 * (D - 1) * rb / fb * r) for s in (.999, 1.001, 1.1)]; P(f"[{f}] perfectly even ball of 0.1 Mpc at z 2 as its contrast crosses D = {nm(D)}: extra over ordinary pull {j[0]:.3f} -> {j[1]:.3f} -> {j[2]:.3f} (at 0.999, 1.001, 1.1 D): a real jump")
P("   merger of two equal point masses 1e11, D 5.55, z 0: pull between them, extra over ordinary, at distances (Mpc)")
for f, a0 in FOOT.items():
    # balls that hold both: extra slope with 2M; balls that hold one: slope with M. Pull on one from balls through the pair: use energy of pair, differentiate
    m = 1e11 * MS; rt = RHOB * DTA
    lg = np.linspace(-14, 8, 6001); ug = 10 ** lg; Qc = np.concatenate([[0], np.cumsum(.5 * (ug[1:] * Hx(ug[1:]) + ug[:-1] * Hx(ug[:-1])) * np.diff(ug))]); Qf = lambda u: np.interp(np.log10(np.maximum(u, 1e-14)), lg, Qc)
    def Uint(d):
        R = np.exp(np.linspace(math.log(d / 2), math.log(40 * MPC), 40000)); V = 4 * math.pi / 3 * R ** 3; both = math.pi * (2 * R - d) ** 2 * (d ** 2 + 4 * d * R) / (12 * d); E = lambda M: a0 ** 2 / (math.pi * G * R) * np.maximum(Qf(G * M / (a0 * R ** 2)) - Qf(G * rt * V / (a0 * R ** 2)), 0) * (M > rt * V)
        F = both * (E(2 * m) - 2 * E(m)); return -np.sum(.5 * (F[1:] + F[:-1]) * np.diff(R))
    ds = np.array([.05, .1, .2, .5, 1, 1.3, 1.6, 1.8, 2]); pl = [(Uint(d * MPC * 1.002) - Uint(d * MPC * .998)) / (.004 * d * MPC) / (G * m * m / (d * MPC) ** 2) for d in ds]
    P(f"   [{f}] " + ", ".join(f"{d:g}: {p:+.2f}" for d, p in zip(ds, pl)) + f";  binding energy between them at 20 kpc over ordinary {Uint(.02*MPC)/(-G*m*m/(.02*MPC)):.2f}")

P("\n== 6. Round collapse: cold and baryons as two even balls, the law on the baryons; time and redshift at which the baryon ball falls in, against standard")
def collapse(Mt, d_i, D, a0, zi=100.):
    ai = 1 / (1 + zi); Mb, Mc = fb * Mt * MS, (1 - fb) * Mt * MS; rm = 3 * H0 ** 2 * Om / (8 * math.pi * G) / ai ** 3; r0 = (3 * Mt * MS / (4 * math.pi * rm * (1 + d_i))) ** (1 / 3); H = H0 * math.sqrt(E2(ai)); la0 = math.log(ai)
    def rhs(x, y):
        a = math.exp(x); rb, vb, rc, vc = y; Hh = H0 * math.sqrt(E2(a)); ro = RHOB / a ** 3; Om_ = OL * H0 ** 2 - Or / a ** 4 * H0 ** 2
        gb = G * (Mb + Mc * min(1, (rb / rc) ** 3)) / rb ** 2; gc = G * (Mc + Mb * min(1, (rc / rb) ** 3)) / rc ** 2; ex = 0
        if D is not None and 3 * Mb / (4 * math.pi * rb ** 3) > .9 * Dof(D, a) * ro: ex = ball(Mb, rb, ro, Dof(D, a) * ro, a0)
        return [vb / Hh, (-gb - ex + Om_ * rb) / Hh, vc / Hh, (-gc + Om_ * rc) / Hh]
    ev = lambda x, y: y[0] / r0 - .3; ev.terminal = True; ev.direction = -1
    v0 = H * r0 * (1 - d_i / 3); s = solve_ivp(rhs, (la0, math.log(3)), [r0, v0, r0, v0], events=ev, rtol=1e-5, atol=[1e-6 * r0, 1e-6 * v0] * 2, max_step=.03); return math.exp(s.t[-1]), len(s.t_events[0]) > 0
nR, nz = 90, 40; xt, wt = np.polynomial.legendre.leggauss(nz)
from functools import lru_cache
age = lambda a: quad(lambda x: 1 / (x * math.sqrt(E2(x))), 1e-6, a)[0]
for zc in (0, 2, 5):
    di = brentq(lambda d: collapse(1e12, d, None, 1)[0] - 1 / (1 + zc), 1.2e-2, .3, xtol=1e-6)
    for f, a0 in FOOT.items():
        for M in (1e9, 1e12, 1e14):
            o = []
            for D in (3, DTA, 20, 200, "crit"): a, ok = collapse(M, di, D, a0); o.append(f"D {nm(D)}: z {1/a-1:.2f}, {age(a)/age(1/(1+zc)):.2f} of the time")
            P(f"[{f}] standard z {zc}, {M:.0e} Msun in all: " + "; ".join(o))

P("\n== 7. Lognormal estimate of what small on-balls do to a long wave (all radii; a check on the mesh, sets no word)")
kv = np.geomspace(1e-4, 3e2, 3000); q_ = kv / (Om * h * h); Tk = np.log(1 + 2.34 * q_) / (2.34 * q_) * (1 + 3.89 * q_ + (16.1 * q_) ** 2 + (5.46 * q_) ** 3 + (6.71 * q_) ** 4) ** -.25; Pk = kv ** .965 * Tk ** 2; W3 = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
sg = lambda r: math.sqrt(np.sum(Pk * W3(kv * r) ** 2 * kv ** 3 / (2 * math.pi ** 2)) * math.log(kv[1] / kv[0])); Pk *= (.81 / sg(8 / h)) ** 2; rr = np.geomspace(3e-3, 300, 120); S = np.array([sg(r) for r in rr])
g_ = np.linspace(-8, 8, 1601); pg = np.exp(-g_ ** 2 / 2); pg /= pg.sum(); ls = np.linspace(math.log(1 / 60), 0, 50); m_, _ = grow(1, lambda a: 0., outs=tuple(np.exp(ls)[:-1]) + (1,)); Dg = m_ / m_[-1]
qq = np.exp(np.linspace(math.log(1e-4), math.log(100), 1200)); w4 = 4 * spherical_jn(1, qq) ** 2 * math.log(qq[1] / qq[0])
def lnB(k, D, a0, amp=1.):
    o = []
    for x, dg in zip(ls, Dg):
        a = math.exp(x); s2 = np.log(1 + (amp * S * dg) ** 2); s_ = np.sqrt(s2); De = np.exp(s_[:, None] * g_ - s2[:, None] / 2); u = 4 * math.pi / 3 * G * RHOB / a ** 3 * De * (rr * a * MPC)[:, None] / a0; F = De * Hx(u) * (De > Dof(D, a)); Ce = (F * g_ * pg).sum(1) / s_
        o.append(float((w4 * np.interp(np.log(qq / k), np.log(rr), Ce)).sum()))
    return o
for f, a0 in FOOT.items():
    for D in (2, 3, DTA, 10, 20, 50, "crit"):
        o = []
        for k in (.05, .2, 3):
            B = lnB(k, D, a0); m, b = grow(k, lambda a: np.interp(math.log(a), ls, B) if a > 1 / 60 else 0., outs=(1 / 5.2, .25, 1 / 3.2, 1 / 3, 1)); m0, b0 = grow(k, lambda a: 0., outs=(1 / 5.2, .25, 1 / 3.2, 1 / 3, 1)); m, b = m / m0 - 1, b / b0 - 1
            o.append(f"k {k}: matter z2 {100*m[3]:+.2f} z0 {100*m[4]:+.2f}" if k < 1 else f"k 3 gas z 4.2, 3, 2.2: {100*b[0]:+.1f} {100*b[1]:+.1f} {100*b[2]:+.1f}")
        P(f"[{f}] D {nm(D):>5}: " + "; ".join(o) + " per cent")
P(f"\ncontrols failed: {BAD}")
open(os.path.join(HERE, f"linear_static{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
