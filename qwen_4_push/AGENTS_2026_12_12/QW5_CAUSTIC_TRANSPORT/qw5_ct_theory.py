#!/usr/bin/env python3
"""QW5_CAUSTIC_TRANSPORT / qw5_ct_theory.py

P1, P2, P4, P5, P6, P9 of FROZEN_CRITERIA.md: the exact statements S1-S4 on
witnesses that this lane controls, and the divergence laws of the smooth-band formula
at a fold.  No device, no network, no fitted numbers.

Writes qw5_ct_theory.out and _scratch/qw5_ct_theory.json (the merge reads the JSON).
Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import json
import math
import os
import random
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

import qw5_ct_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


def check(name, measured, threshold, ok, extra=""):
    P(f"[{name}] measured: {measured}")
    P(f"    threshold: {threshold}")
    P(f"    {'PASS' if ok else 'FAIL'}")
    RES[name] = dict(measured=measured, threshold=threshold, pass_=bool(ok), extra=extra)
    return bool(ok)


# ================================================================ P1: S1 on the exact flow
P("== P1: S1 (pairing transport, smooth tests) on the analytic fold flow")
FLOW = L.FoldFlow(1.0)
LAM0, LAM1, NSH = 0.20, 0.70, 2400
lam = LAM0 + (LAM1 - LAM0) * np.arange(NSH + 1) / NSH
dlam = (LAM1 - LAM0) / NSH
MM = (1.0 + lam) * dlam                       # constant in t (a uniform-normalised label density)
TESTS = {
    "exp(-r^2/2)": (lambda r: np.exp(-0.5 * np.asarray(r) ** 2),
                    lambda r: -np.asarray(r) * np.exp(-0.5 * np.asarray(r) ** 2)),
    "1/(1+r^2)": (lambda r: 1.0 / (1.0 + np.asarray(r) ** 2),
                  lambda r: -2.0 * np.asarray(r) / (1.0 + np.asarray(r) ** 2) ** 2),
    "r^3": (lambda r: np.asarray(r) ** 3, lambda r: 3.0 * np.asarray(r) ** 2),
}


def state(t):
    return FLOW.r(lam, t), FLOW.v(lam, t)


p1_rows, p1_ok = [], True
for tname, (psi, dpsi) in TESTS.items():
    g = lambda tt: L.pairing(MM, state(tt)[0], psi)
    rhs = lambda tt: float(np.sum(MM * state(tt)[1] * dpsi(state(tt)[0])))
    worst, order = 0.0, float("nan")
    exact_poly = False
    for t in (1.5, 2.0, 2.5):
        d1 = L.five_point_deriv(g, t, 1e-3)
        d2 = L.five_point_deriv(g, t, 5e-4)
        r1 = L.rel_err(d1, rhs(t))
        r2 = L.rel_err(d2, rhs(t))
        worst = max(worst, r2)
        # the order is measured in the truncation regime (coarse h); a test whose pairing
        # is a polynomial of degree <= 4 is differentiated exactly and carries no order
        c1 = L.rel_err(L.five_point_deriv(g, t, 1e-1), rhs(t))
        c2 = L.rel_err(L.five_point_deriv(g, t, 5e-2), rhs(t))
        if c1 > 1e-10 and c2 > 1e-10:
            o = math.log(c1 / c2) / math.log(2.0)
            order = o if order != order else max(order, o)
        elif r2 <= 1e-11:
            exact_poly = True
    t0, t1 = 1.5, 2.5
    integ = L.gauss_integrate(lambda tt: float(np.sum(MM * state(tt)[1] * dpsi(state(tt)[0]))), t0, t1)
    jump = L.pairing(MM, state(t1)[0], psi) - L.pairing(MM, state(t0)[0], psi)
    r_int = L.rel_err(integ, jump)
    # mean-value form, per shell
    r0, _ = state(t0)
    r1v, _ = state(t1)
    tot_l, tot_r, nst = 0.0, 0.0, 0
    for i in range(NSH + 1):
        a, b = float(r0[i]), float(r1v[i])
        if a == b:
            continue
        slope = (float(psi(np.array([b]))[0]) - float(psi(np.array([a]))[0])) / (b - a)
        lo, hi = min(a, b), max(a, b)
        grid = np.linspace(lo, hi, 4001)
        vals = dpsi(grid) - slope
        xi = None
        for k in range(len(grid) - 1):
            if vals[k] == 0.0:
                xi = float(grid[k]); break
            if vals[k] * vals[k + 1] < 0.0:
                aa, bb, fa = float(grid[k]), float(grid[k + 1]), float(vals[k])
                for _ in range(200):
                    mid = 0.5 * (aa + bb)
                    fm = float(dpsi(np.array([mid]))[0]) - slope
                    if fa * fm <= 0.0:
                        bb = mid
                    else:
                        aa, fa = mid, fm
                xi = 0.5 * (aa + bb); break
        if xi is None:
            continue
        nst += 1
        tot_l += MM[i] * (float(psi(np.array([b]))[0]) - float(psi(np.array([a]))[0]))
        tot_r += MM[i] * float(dpsi(np.array([xi]))[0]) * (b - a)
    r_mvt = L.rel_err(tot_l, tot_r)
    ok = (worst <= 1e-8) and (r_int <= 1e-8) and (r_mvt <= 1e-10) and ((order >= 1.8) or exact_poly)
    p1_ok = p1_ok and ok
    p1_rows.append(dict(test=tname, deriv_worst=worst, order=order, exact_poly=bool(exact_poly),
                        integrated=r_int, mvt=r_mvt, n_shells_mvt=nst, pass_=bool(ok)))
    P(f"  psi = {tname:12s}: d/dt worst rel {worst:.3e} (order {order:.2f}"
      f"{', polynomial-exact' if exact_poly else ''}); "
      f"integrated {r_int:.3e}; MVT {r_mvt:.3e} over {nst} shells -> {'PASS' if ok else 'FAIL'}")
p1 = check("P1 S1 smooth-test witness on the analytic fold flow",
           f"worst d/dt rel {max(r['deriv_worst'] for r in p1_rows):.2e}; worst integrated "
           f"{max(r['integrated'] for r in p1_rows):.2e}; worst MVT {max(r['mvt'] for r in p1_rows):.2e}; "
           f"min order {min((r['order'] for r in p1_rows if r['order'] == r['order']), default=float('nan')):.2f}"
           f"{' (a polynomial test is exact; no order)' if any(r['exact_poly'] for r in p1_rows) else ''}",
           "d/dt <= 1e-8 with order >= 1.8; integrated <= 1e-8; MVT <= 1e-10", p1_ok)
RES["P1_rows"] = p1_rows

# ================================================================ P2: S3a in exact arithmetic
P("")
P("== P2: S3a (the count ledger) in exact rational arithmetic — the residual is zero, not small")
rng = random.Random(20261212)
p2_rows, p2_ok = [], True


def frac_draw(seed_i):
    n = 9
    m = [Fraction(rng.randint(1, 40), rng.choice([1, 3, 7, 11])) for _ in range(n)]
    r0 = [Fraction(rng.randint(1, 30), rng.choice([1, 2, 5])) for _ in range(n)]
    R0 = Fraction(rng.randint(2, 20), rng.choice([1, 2, 3]))
    r1 = [Fraction(rng.randint(1, 30), rng.choice([1, 2, 5])) for _ in range(n)]
    R1 = Fraction(rng.randint(2, 20), rng.choice([1, 2, 3]))
    if seed_i % 3 == 0:                     # an exact tie on the surface at t0
        r0[3] = R0
    if seed_i % 4 == 0:                     # an exact tie on the surface at t1
        r1[5] = R1
    return m, r0, r1, R0, R1


for i in range(12):
    m, r0, r1, R0, R1 = frac_draw(i)
    Q0 = sum(m[j] for j in range(len(m)) if r0[j] <= R0)
    Q1 = sum(m[j] for j in range(len(m)) if r1[j] <= R1)
    q_in = sum(m[j] for j in range(len(m)) if r0[j] > R0 and r1[j] <= R1)
    q_out = sum(m[j] for j in range(len(m)) if r0[j] <= R0 and r1[j] > R1)
    resid = (Q1 - Q0) - (q_in - q_out)
    ok = (resid == 0)
    p2_ok = p2_ok and ok
    p2_rows.append(dict(draw=i, n=len(m), residual=str(resid), exact=bool(ok)))
    if i < 3:
        P(f"  draw {i}: Q1-Q0 = {Q1 - Q0}, q_in-q_out = {q_in - q_out}, residual = {resid} (exact)")
# a shell that leaves and returns within one step: the side sets see zero, the event
# ledger sees +m and -m; the two agree.
i = 99
m, r0, r1, R0, R1 = frac_draw(i)
m = m[:3]
R, Rm = Fraction(10), Fraction(10)
m2 = [Fraction(5), Fraction(7), Fraction(11)]
Q0 = sum(m2[j] for j in range(3) if [Fraction(9), Fraction(11), Fraction(12)][j] <= R)
sub = [([Fraction(9), Fraction(11), Fraction(12)], Fraction(10)),
       ([Fraction(9), Fraction(12), Fraction(12)], Fraction(10)),   # shell 1 leaves
       ([Fraction(9), Fraction(12), Fraction(9)], Fraction(10))]    # shell 2 leaves and returns? (see below)
# explicit hand-built event test: shell A inside->outside->inside, shell B inside throughout
mA, mB = Fraction(3), Fraction(4)
states = [(Fraction(9), R), (Fraction(11), R), (Fraction(9), R)]
telesc, ev_in, ev_out = Fraction(0), Fraction(0), Fraction(0)
for k in range(len(states) - 1):
    a0, b0 = states[k]
    a1, b1 = states[k + 1]
    Qk = (mA if a0 <= b0 else 0) + (mB if Fraction(5) <= b0 else 0)
    Qk1 = (mA if a1 <= b1 else 0) + (mB if Fraction(5) <= b1 else 0)
    telescopes = Qk1 - Qk
    qi = (mA if (a0 > b0 and a1 <= b1) else 0) + (mB if (Fraction(5) > b0 and Fraction(5) <= b1) else 0)
    qo = (mA if (a0 <= b0 and a1 > b1) else 0) + (mB if (Fraction(5) <= b0 and Fraction(5) > b1) else 0)
    telesc += telescopes
    ev_in += qi
    ev_out += qo
ok_event = (telesc == ev_in - ev_out) and (telesc == 0)
P(f"  the leave-and-return shell: sum of per-step (q_in-q_out) = {ev_in - ev_out}, total "
  f"Delta Q = {telesc}; exact equality = {ok_event}")
p2_ok = p2_ok and ok_event
p2 = check("P2 S3a exact ledger in rational arithmetic (12 random draws + one leave-and-return)",
           f"max |residual| = {max(abs(Fraction(r['residual'])) for r in p2_rows)}; "
           f"12/12 exact; leave-and-return telescopes to 0 exactly = {ok_event}",
           "residual exactly 0 (bit-exact in Fraction arithmetic)", p2_ok)
RES["P2_rows"] = p2_rows

# ================================================================ P4: S4b/S4c exact algebra
P("")
P("== P4: S4b/S4c — no finite density at a fold, and the one-shell band law")
dm, dl = sp.symbols("dm dl", nonzero=True)      # dm != 0, dl != 0
J, N = sp.symbols("J N", real=True)
sol = sp.solve(sp.Eq(N * (J * dl), dm), N)
P(f"  sympy: the solutions of N*(J*dl) = dm in N are {sol}; at J = 0 the equation reads "
  f"0 = dm, which has no solution for dm != 0 (the residual is {-dm}).")
no_sol = (len(sol) == 1 and sp.simplify(sol[0] * J) == dm / dl)   # N = dm/(J dl) needs J != 0
P(f"  residual of the candidate at J = 0: N*(0*dl) - dm = {-dm} != 0 for every finite N")
scan = []
for k in range(13):
    Jk = 10.0 ** (-k)
    Nreq = float(sp.Rational(3) / (sp.Rational(-Jk) * sp.Rational(7)))   # dm = 3, dl = 7, J = -10^-k
    scan.append((Jk, Nreq))
P("  required density N = dm/(J dl) as J -> 0: " +
  ", ".join(f"J={Jv:.0e}->N={Nv:.1e}" for Jv, Nv in scan[:7]))
grow = all(abs(scan[k + 1][1]) > 9.99 * abs(scan[k][1]) for k in range(len(scan) - 1))
p4a_ok = no_sol and grow and abs(scan[-1][1]) > 1e9
# (b1) the exact one-shell band law
R0, m0 = 0.25, 0.001
wgrid = np.array([1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, 1e-1, 0.5, 1.0])
rows_b1, ok_b1 = [], True
for w in wgrid:
    Nout, vout, Mband, V = L.band_of(np.array([R0]), np.array([0.0]), np.array([m0]), R0, w)
    ratio_law = Nout * V / m0
    ratio_w = Nout * w * 4.0 * math.pi * R0 ** 3 / m0
    exact_w = 3.0 * w / ((1.0 + w) ** 3 - 1.0)
    ok = abs(ratio_law - 1.0) <= 1e-12 and abs(ratio_w - exact_w) <= 1e-12 and (3.0 / 7.0 - 1e-12) <= ratio_w <= (1.0 + 1e-12)
    ok_b1 = ok_b1 and ok
    rows_b1.append(dict(w=float(w), Nout=Nout * m0 / m0, Nout_times_V_over_m=ratio_law,
                        Nout_w_4piR3_over_m=ratio_w, exact_3w=exact_w, pass_=bool(ok)))
P(f"  (b1) N_out*V/m: {min(r['Nout_times_V_over_m'] for r in rows_b1):.15f}.."
  f"{max(r['Nout_times_V_over_m'] for r in rows_b1):.15f}; N_out*w*4piR^3/m: "
  f"{min(r['Nout_w_4piR3_over_m'] for r in rows_b1):.6f}..{max(r['Nout_w_4piR3_over_m'] for r in rows_b1):.6f} "
  f"against the exact 3w/((1+w)^3-1); range [3/7, 1] = [{3/7:.6f}, 1]")
# (b2) the local exponent
s1 = L.loglog_slope([1e-3], [1.0]) if False else None
N1 = L.band_of(np.array([R0]), np.array([0.0]), np.array([m0]), R0, 1e-3)[0]
N2 = L.band_of(np.array([R0]), np.array([0.0]), np.array([m0]), R0, 2e-3)[0]
exp_local = math.log(N2 / N1) / math.log(2.0)
ok_b2 = -1.01 <= exp_local <= -0.99
# diagnostic: the global secant over two decades
N3 = L.band_of(np.array([R0]), np.array([0.0]), np.array([m0]), R0, 1e-1)[0]
exp_global = math.log(N3 / N1) / math.log(100.0)
P(f"  (b2) local secant exponent w: 1e-3 -> 2e-3 = {exp_local:.6f} (frozen band [-1.01,-0.99]); "
  f"diagnostic global exponent 1e-3 -> 1e-1 = {exp_global:.6f} (the cubic term; no threshold)")
p4_ok = p4a_ok and ok_b1 and ok_b2
p4 = check("P4 S4b/S4c no density at a fold + the one-shell band law",
           f"no solution at J=0 (residual -dm); N_out*V/m = 1 to machine; N_out*w*4piR^3/m in "
           f"[{3/7:.6f},1]; local exponent {exp_local:.6f}",
           "no finite N at J=0; relative 1e-12; range [3/7,1]; exponent in [-1.01,-0.99]", p4_ok,
           extra=f"global diagnostic exponent {exp_global:.6f}")
RES["P4_rows"] = rows_b1

# ================================================================ P5: S4d continuum cusp
P("")
P("== P5: S4d — the continuum fold density rho ~ C (r-r*)^(-1/2), exact coefficient")
p5_rows, p5_ok = [], True
for A_val, wfun, wname in ((-1.0, lambda x: 1.0, "w=1"), (-1.0, lambda x: 1.0 + x, "w=1+lambda"),
                           (-1.5, lambda x: 1.0, "w=1 (A=-3/2)"), (-1.5, lambda x: 1.0 + x, "w=1+lambda (A=-3/2)")):
    lam_star = -1.0 / (2.0 * A_val)
    r_star = -1.0 / (4.0 * A_val)
    pred = wfun(lam_star) / (4.0 * math.pi * r_star ** 2 * math.sqrt(abs(A_val)))
    deltas = np.array([1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10])
    vals = np.array([L.continuum_fold_density(r_star - d, A_val, wfun, lam_star) for d in deltas])
    slope = L.loglog_slope(deltas, vals)
    ratio0 = float(vals[-1] * math.sqrt(deltas[-1]) / pred)
    ok = (abs(slope + 0.5) <= 0.01) and (0.99 <= ratio0 <= 1.01)
    p5_ok = p5_ok and ok
    p5_rows.append(dict(A=A_val, wfun=wname, r_star=r_star, lam_star=lam_star, pred_coeff=pred,
                        slope=float(slope), ratio_smallest_delta=ratio0, pass_=bool(ok)))
    P(f"  {wname:22s} A={A_val:+.2f}: r* {r_star:.6f}, lambda* {lam_star:.6f}; log-log slope "
      f"{slope:+.6f}; measured/predicted coefficient at delta=1e-10: {ratio0:.9f} -> "
      f"{'PASS' if ok else 'FAIL'}")
p5 = check("P5 S4d continuum fold density exponent and coefficient",
           f"slopes {[round(r['slope'], 6) for r in p5_rows]}; coefficient ratios "
           f"{[round(r['ratio_smallest_delta'], 9) for r in p5_rows]}",
           "slope -0.5 +- 0.01; coefficient ratio in [0.99,1.01]", p5_ok)
RES["P5_rows"] = p5_rows

# ================================================================ P6: the smooth-band failure
P("")
P("== P6: the band estimator at a fold (configuration C1 of AMENDMENT A2; C0 removes the exterior shell)")
TF = 2.0
LAM_F = 0.5
NK = 600
lamk = 0.20 + 0.60 * np.arange(NK + 1) / NK
mk = np.full(NK + 1, 0.001)
assert abs(lamk[300] - LAM_F) < 1e-15, "the fold shell must be exactly at lambda = 0.5"


def config_C1(t):
    r = np.concatenate([FLOW.r(lamk, t), [0.253 + 1.0 * (t - TF), 0.2425 + 0.05 * (t - TF)]])
    v = np.concatenate([FLOW.v(lamk, t), [1.0, 0.05]])
    mm = np.concatenate([mk, [0.20, 0.03]])
    return mm, r, v


def config_C0(t):
    r = np.concatenate([FLOW.r(lamk, t), [0.2425 + 0.05 * (t - TF)]])
    v = np.concatenate([FLOW.v(lamk, t), [0.05]])
    mm = np.concatenate([mk, [0.03]])
    return mm, r, v


def surface(t):
    return 0.5 - t / 8.0, -0.125


def exact_dQ(cfg, t0, t1):
    m, r0, v0 = cfg(t0)
    m1, r1, v1 = cfg(t1)
    R0, _ = surface(t0)
    R1, _ = surface(t1)
    return L.enclosed(m, r1, R1) - L.enclosed(m, r0, R0)


def flux_at(cfg, t, w):
    """D8's integrand at the instant: 4 pi R^2 N_out (Rdot - v_out), Msun/Gyr.  v is in
    kpc/Gyr here, so D8's KMS conversion is the identity in these units."""
    m, r, v = cfg(t)
    R, Rd = surface(t)
    Nout, vout, Mb, V = L.band_of(r, v, m, R, w)
    return 4.0 * math.pi * R * R * Nout * (Rd - vout), Nout, vout, Mb, V


def estimator_over_step(cfg, t0, dt, w):
    def f(tt):
        m, r, v = cfg(tt)
        R, Rd = surface(tt)
        Nout, vout, Mb, V = L.band_of(r, v, m, R, w)
        return 4.0 * math.pi * R * R * Nout * (Rd - vout)
    return L.gauss_integrate(f, t0, t0 + dt, n=20)


DT = 0.02
F1, N1, vo1, Mb1, V1 = flux_at(config_C1, TF, 0.05)
F0, N0, vo0, Mb0, V0 = flux_at(config_C0, TF, 0.05)
dQ1 = exact_dQ(config_C1, TF, TF + DT)
dQ0 = exact_dQ(config_C0, TF, TF + DT)
pred1 = F1 * DT
pred0 = F0 * DT
I1_int = estimator_over_step(config_C1, TF, DT, 0.05)
I0_int = estimator_over_step(config_C0, TF, DT, 0.05)
P(f"  at t_k = {TF}: R = {surface(TF)[0]:.6f}, Rdot = {surface(TF)[1]:.6f}; fold shell at r = "
  f"{FLOW.r(LAM_F, TF):.6f} with v = {FLOW.v(LAM_F, TF):.6f} (tangent: S3c)")
P(f"  C1 band w=0.05: M_band = {Mb1:.6f}, N_out = {N1:.6e}, v_out = {vo1:.6f}; flux "
  f"F = {F1:.6e} Msun/Gyr -> F*DeltaT = {pred1:.6e} Msun")
P(f"  C1 exact ledger over the cadence: Delta Q = {dQ1:.6e} Msun -> quotient "
  f"F*DeltaT/DeltaQ = {pred1/dQ1:.3f}")
P(f"  C0 (exterior shell removed) at the same instant: N_out = {N0:.6e}, v_out = {vo0:.6f} "
  f"(== Rdot to the last bit), F = {F0:.6e}, quotient = {pred0/dQ0 if dQ0 else float('nan'):.3e}")
P(f"  beside, not graded: the cadence-INTEGRATED quotient (A2's reading) C1 = {I1_int/dQ1:.3f}, "
  f"C0 = {I0_int/dQ0 if dQ0 else float('nan'):.3e}")
# the w ladder of the instantaneous flux at t_k
wl = np.array([0.02, 0.03, 0.05, 0.08, 0.10, 0.15, 0.20])
Fw = np.array([abs(flux_at(config_C1, TF, float(w))[0]) for w in wl])
exp_band = L.loglog_slope(wl, Fw)
P(f"  |F_w| ladder at t_k: " + ", ".join(f"w={w:.2f}:{f:.3e}" for w, f in zip(wl, Fw)) +
  f"; log-log exponent {exp_band:+.4f}")
# diagnostics: the same instantaneous quotient at every output of [2.0, 2.2]
diag = []
for k in range(11):
    t = TF + 0.02 * k
    dq = exact_dQ(config_C1, t, t + DT)
    ff = flux_at(config_C1, t, 0.05)[0]
    diag.append(dict(t=float(t), F=float(ff), dQ=float(dq),
                     ratio=(float(ff * DT / dq) if dq else None)))
P("  diagnostic: instantaneous quotient at every output of [2.0, 2.2]: " +
  ", ".join(f"{d['t']:.2f}:{('%+.2f' % d['ratio']) if d['ratio'] is not None else 'nan'}" for d in diag))
p6a_ok = (-1.1 <= exp_band <= -0.9)
p6b_ok = abs(pred1 / dQ1) >= 10.0
p6c_ok = abs(F0) <= 1e-12
p6_ok = p6a_ok and p6b_ok and p6c_ok
p6 = check("P6 the band estimator at a fold diverges and reads the exterior shell",
           f"(a) |F_w| exponent over w in [0.02,0.2] = {exp_band:.4f}; (b) |F*DeltaT/DeltaQ| at "
           f"w=0.05 = {abs(pred1/dQ1):.3f} (cadence-integrated reading {abs(I1_int/dQ1):.3f}); "
           f"(c) exterior shell removed: |F| = {abs(F0):.3e}",
           "exponent in [-1.1,-0.9]; >= 10 (both readings); clean fold |F| <= 1e-12", p6_ok)
RES["P6_rows"] = dict(F_C1=F1, pred_C1=pred1, dQ_C1=dQ1, ratio_C1=pred1 / dQ1,
                      I_int_C1=I1_int, ratio_int_C1=I1_int / dQ1, F_C0=F0, dQ_C0=dQ0,
                      ratio_C0=(pred0 / dQ0 if dQ0 else None), I_int_C0=I0_int,
                      w_ladder=[float(x) for x in wl], F_ladder=[float(x) for x in Fw],
                      exponent=float(exp_band), diagnostic=diag,
                      M_band_C1=Mb1, N_out_C1=N1, v_out_C1=vo1)

# ================================================================ P9: the a.c. control
P("")
P("== P9: the smooth (absolutely continuous) control — the Reynolds identity it replaces")
AA = 0.3


def f0(s):
    return math.exp(-s * s)


def rho_smooth(r, t):
    return f0(r * math.exp(AA * t)) * math.exp(3.0 * AA * t)


def Q_smooth(t, R):
    Aup = R * math.exp(AA * t)
    return 4.0 * math.pi * (math.sqrt(math.pi) / 4.0 * math.erf(Aup) - 0.5 * Aup * math.exp(-Aup * Aup))


def Rsm(t):
    return 1.0 + 0.2 * t


def Rsmdot(t):
    return 0.2


p9_rows, p9_ok = [], True
for t in (0.5, 1.0, 1.5):
    lhs = L.five_point_deriv(lambda tt: Q_smooth(tt, Rsm(tt)), t, 1e-3)
    rhs = 4.0 * math.pi * Rsm(t) ** 2 * rho_smooth(Rsm(t), t) * (Rsmdot(t) + AA * Rsm(t))
    r_fin = L.rel_err(lhs, rhs)
    c1 = L.rel_err(L.five_point_deriv(lambda tt: Q_smooth(tt, Rsm(tt)), t, 1e-1), rhs)
    c2 = L.rel_err(L.five_point_deriv(lambda tt: Q_smooth(tt, Rsm(tt)), t, 5e-2), rhs)
    p9_rows.append(dict(t=t, residual=r_fin, order=(math.log(c1 / c2) / math.log(2.0) if c2 > 0 else None)))
P("  Reynolds dQ/dt = 4 pi R^2 rho(R,t)(Rdot + a R), exact solution rho = f(r e^{at}) e^{3at}, v = -a r:")
for r in p9_rows:
    P(f"    t = {r['t']:.1f}: rel residual {r['residual']:.3e}, order {r['order']:.2f}")
p9_deriv_ok = max(r["residual"] for r in p9_rows) <= 1e-9 and min(r["order"] for r in p9_rows) >= 1.9
# shell discretisation of the same Q at t = 1
ts = 1.0
Rs = Rsm(ts)
conv = []
for Nsh in (50, 100, 200, 400, 800):
    rr = (np.arange(Nsh) + 0.5) * Rs / Nsh
    dr = Rs / Nsh
    mm = 4.0 * math.pi * rr ** 2 * np.array([rho_smooth(x, ts) for x in rr]) * dr
    conv.append((Nsh, L.enclosed(mm, rr, Rs) - Q_smooth(ts, Rs)))
errs = np.array([abs(c[1]) for c in conv])
order_conv = math.log(errs[0] / errs[-1]) / math.log(conv[-1][0] / conv[0][0])
P(f"  shell discretisation at t=1, R={Rs:.2f}: |Q_N - Q| = " +
  ", ".join(f"{c[0]}:{abs(c[1]):.2e}" for c in conv) + f"; order {order_conv:.2f}")
p9_conv_ok = order_conv >= 1.9 and errs[-1] <= 1e-3
p9_ok = p9_deriv_ok and p9_conv_ok
p9 = check("P9 the a.c. control: Reynolds holds and its shell discretisation converges",
           f"worst rel residual {max(r['residual'] for r in p9_rows):.2e} (min order "
           f"{min(r['order'] for r in p9_rows):.2f}); discretisation order {order_conv:.2f}",
           "residual <= 1e-9 with order >= 1.9; discretisation order >= 1.9 with finest <= 1e-3", p9_ok)
RES["P9_rows"] = dict(rows=p9_rows, conv=[(int(c[0]), float(c[1])) for c in conv], order=float(order_conv))

# ================================================================ verdict inputs
P("")
P("== summary of the theory checks")
RES["checks"] = dict(P1=bool(p1), P2=bool(p2), P4=bool(p4), P5=bool(p5), P6=bool(p6), P9=bool(p9))
P(f"  P1 {'PASS' if p1 else 'FAIL'}; P2 {'PASS' if p2 else 'FAIL'}; P4 {'PASS' if p4 else 'FAIL'}; "
  f"P5 {'PASS' if p5 else 'FAIL'}; P6 {'PASS' if p6 else 'FAIL'}; P9 {'PASS' if p9 else 'FAIL'}")
P("")
P(L.TERMINATION)
open(os.path.join(HERE, "qw5_ct_theory.out"), "w").write("\n".join(OUT) + "\n")
os.makedirs(os.path.join(HERE, "_scratch"), exist_ok=True)
json.dump(RES, open(os.path.join(HERE, "_scratch", "qw5_ct_theory.json"), "w"), indent=1, default=str)
sys.exit(0 if all(RES["checks"].values()) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
