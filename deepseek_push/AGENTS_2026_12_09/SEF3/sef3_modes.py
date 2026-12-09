#!/usr/bin/env python3
"""SEF3 stage C: kinetic symbols per mode, ghost test, dispersion and the negative-charge growth with the floor.

Uses SFR1's own band minima (rho~ < 0) and JPK1's stiffness lambda_s.  Answers three of the four targets:
  no ghost, no unbounded negative-charge growth, static law exact (stage A).
    python3 sef3_modes.py   ->  sef3_modes.out / sef3_modes.json
Information only. Adopts nothing, changes no gate word. Footings never pooled.
"""
import os, json, math
import numpy as np
import sympy as sy

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
C = 2.99792458e8
KAU = 1.495978707e14
ELL = {"canonical": 6.49, "alt": 7.50}              # SFA1/SFR1's health points, kAU
# SFR1 RESULT, B2 band minima (s^-2) at those ell
RHOM = {"canonical": -3.22e-28, "alt": -2.35e-28}
W = {"canonical": 0.3083694742483487, "alt": 0.3588283919949036}   # SFR1 a2.json band w
SFR1_TGROW = {"canonical": 1.0, "alt": 1.11}        # Myr, unfiltered C5 at the band minimum
YR = 3.15576e7
out, RES = [], {}


def P(s=""):
    print(s, flush=True)
    out.append(str(s))


def K0_of(u):
    k = 2 * u - u ** 2
    return k / (1 - k) if abs(1 - k) > 0 else float('inf')


P("== A. The kinetic symbol of each mode (sef3_derive.out, section A) ==")
P("  L/k^2 = -Phi^2 + (Phi - a - chi)^2 + w F^2 chi^2 + 2 u (Phi - a) chi,   a = xidot")
P("  M (Phi, a, chi) = [[0, -1, u-1], [-1, 1, 1-u], [u-1, 1-u, 1 + w F^2]]")
P("  det M = -(w F^2 + kappa),  kappa = 2u - u^2")
P("  mode table:")
P("    Phi (lapse)      : M_PhiPhi = 0, a constraint. No kinetic term, no ghost, no new DOF.")
P("    a = xidot (clock): K_kin/k^2 = K0 + (1+K0) w F^2,  K0 = kappa/(1-kappa).")
P("    chi (C5 field)   : no d/dt in the khronon frame; its spatial symbol is lambda_s k^2 + rho~/k^2 ...")
P("                       (JPK1: V = rho~ k^2 + lambda_s c^2 k^4). It inherits the clock's K_kin.")
P("    T (screen key)   : auxiliary. Kinetic term zero; its potential is (1/2) S''(T) (delta T)^2.")
P("    tensor           : GR, unchanged by the cross term.")
RES['modes'] = dict(Phi='constraint (M_PhiPhi=0)', a='K0 + (1+K0) w F^2', chi='no d/dt, spatial only',
                    T='auxiliary, (1/2) S\'\' dT^2', tensor='GR unchanged')

P("\n== B. Ghost test ==")
P("  K_kin > 0 on F^2 in [0,1] and w > 0  <=>  kappa > 0  <=>  0 < u < 2, u != 1 (with K0 > 0 for kappa < 1).")
P("  the physical (fitted) branch is 0 < u << 1: kappa = 2u - u^2 ~ 2u, K0 ~ 2u.")
tab = []
for u in (-0.1, -1e-6, 0.0, 1e-6, 5e-6, 1.25e-5, 0.1, 0.5, 0.9, 1.2):
    k0 = K0_of(u)
    Kmin = k0
    Km = k0 + (1 + k0) * W['canonical'] * 1.0
    tab.append(dict(u=u, kappa=2 * u - u ** 2, K0=k0, K_at_F0=k0, K_at_F1=Km,
                    ghost=bool(k0 < 0), inertia_neg=(2 if k0 < 0 else 1)))
    P(f"  u = {u:+.7g}: kappa {2*u-u**2:+.6g}, K0 {k0:+.6g}, K_kin(F=0) {k0:+.3e}, K_kin(F=1) {Km:+.3e} -> "
      f"{'GHOST' if k0 < 0 else 'no ghost'}")
RES['ghost_table'] = tab
P("  the full 3x3 inertia (sef3_derive.out): 1 negative eigenvalue for every 0 < u < 2, 2 for u < 0.")
P("  u = 0 gives det M = -w F^2 (one negative), the record's own QUMOND structure: the cross term adds no ghost.")

P("\n== C. Dispersion and negative-charge growth ==")
P("  omega^2(k) = (rho~ + lambda_s c^2 k^2) / (K0 + (1+K0) w F^2(k)),   F^2 = exp(-k^2 ell^2)  (GA)")
P("  rho~ < 0 at SFR1's band minima. Without the floor (K0 = 0) omega^2 -> rho~/(w F^2) -> -inf: SFR1.")
P("  With the floor every k gives a finite rate: Gamma(k) = sqrt((|rho~| - lambda_s c^2 k^2)/(K0 + (1+K0)wF^2)).")
RES['growth'] = {}
for f in ("canonical", "alt"):
    ell = ELL[f] * KAU
    k = np.geomspace(1e-22, 1e-10, 4001)          # m^-1; covers k*ell from 1e-7 to ~1e4
    F2 = np.exp(-(k * ell) ** 2)
    RES['growth'][f] = {}
    for kp in (1e-5, 1e-6, 1e-7, 1e-9, 1e-12):
        K0 = kp / (1 - kp)
        row = {}
        for ls in (0.0, 1e-14, 1e-12, 1e-9, 1e-6):
            num = RHOM[f] + ls * C ** 2 * k ** 2
            gam2 = -num / (K0 + (1 + K0) * W[f] * F2)
            g = np.sqrt(np.clip(gam2, 0, None))
            gmax = g.max()
            tMyr = 1.0 / gmax / YR / 1e6
            row[f"ls_{ls:.0e}"] = dict(Gamma_max_s=gmax, t_grow_Myr=tMyr,
                                       k_at_max=float(k[int(np.argmax(g))]),
                                       bounded=bool(np.isfinite(gmax)))
        RES['growth'][f][f"kappa_{kp:.0e}"] = row
        P(f"  [{f}] kappa {kp:.0e}: max growth time (Myr) for lambda_s = 0, 1e-14, 1e-12, 1e-9, 1e-6: " +
          ", ".join(f"{row[f'ls_{ls:.0e}']['t_grow_Myr']:.3g}" for ls in (0.0, 1e-14, 1e-12, 1e-9, 1e-6)))
    # the no-floor comparison
    num0 = RHOM[f]
    g0 = np.sqrt(np.clip(-num0 / (W[f] * F2), 0, None))
    P(f"  [{f}] no floor (K0 = 0, lambda_s = 0): Gamma_max {g0.max():.3e} s^-1 at k ell = {k[int(np.argmax(g0))]*ell:.3g} "
      f"-> t {1/g0.max()/YR/1e6:.3e} Myr  (SFR1's unbounded exp(k^2 ell^2/2); grid-limited here)")
    RES['growth'][f]['no_floor'] = dict(Gamma_max_s=float(g0.max()), k_ell_at_max=float(k[int(np.argmax(g0))] * ell),
                                        t_grow_Myr=float(1 / g0.max() / YR / 1e6))

P("\n  reading: with lambda_s > 0 the numerator dies at k ell = sqrt(|rho~|/(lambda_s c^2))/ell, before F^2 falls,")
P("  so the maximum rate sits at k = 0 and equals the UNFILTERED C5 rate. The floor restores SFR1's bounded")
P("  rate and removes the exp(k^2 ell^2/2). With lambda_s = 0 the bound is |rho~|/K0, finite but k-independent.")
for f in ("canonical", "alt"):
    ell = ELL[f] * KAU
    kel = np.sqrt(abs(RHOM[f]) / (1e-12 * C ** 2)) / ell
    P(f"  [{f}] lambda_s = 1e-12: numerator dies at k ell = {kel:.4f}; F^2 there = {np.exp(-kel**2):.6f}")

P("\n== D. Propagation speed at large k (JPK1's H3) ==")
P("  omega^2 -> lambda_s c^2 k^2 / K0  =>  c_chi^2 = lambda_s c^2 / K0, independent of k (the floor makes it finite)")
P("  without the floor c_chi^2 = lambda_s c^2/(w F^2) -> infinity.")
sp = {}
for kp in (1e-5, 1e-7, 1e-9, 1e-12):
    K0 = kp / (1 - kp)
    for ls in (1e-12, 1e-6, 1.8e-4):
        c2 = ls / K0
        sp[f"kappa_{kp:.0e}_ls_{ls:.0e}"] = dict(c2_over_c2=c2, c_over_c=math.sqrt(c2))
        P(f"  kappa {kp:.0e}, lambda_s {ls:.0e}: c_chi/c = {math.sqrt(c2):.3e}")
RES['speed'] = sp

P("\n== E. The screen's own fourth-order sector: S''(T) ==")
P("  S(T) as a field: L_T = S(T) W_Q + lambda (T - K(chi)).  Hessian in (dT, dlambda) = [[S'',1],[1,0]], det -1:")
P("  both auxiliary, no ghost and no new DOF. The effective spatial operator carries S''(T)(X^TF_ij d_i d_j)^2.")
P("  S = 1/(1+x^n), x = T/T*:   S'' = Ts^-2 [ -n(n-1) x^(n-2)/(1+x^n)^2 + 2 n^2 x^(2n-2)/(1+x^n)^3 ]")
P("  and, multiplied by (1+x^n)^3 / (n x^(n-2)), the sign of S'' is the sign of")
P("      (n+1) x^n - (n-1).")
P("  -> n <= 1: positive for every x, S'' > 0, the fourth-order term is positive semidefinite, elliptic.")
P("  -> n > 1 : changes sign at x = ((n-1)/(n+1))^(1/n).")
sgn = {}


def S2fun(x, nv, Ts):
    f = x ** nv
    return (-nv * (nv - 1) * x ** (nv - 2) / (1 + f) ** 2 + 2 * nv ** 2 * x ** (2 * nv - 2) / (1 + f) ** 3) / Ts ** 2


for nv in (0.5, 0.7, 1.0, 1.5, 2.0, 3.0):
    xs = np.logspace(-4, 4, 8001)
    S2v = S2fun(xs, nv, 10 ** (-203 / 8))
    dd = np.diff(np.sign(S2v))
    sc = [float(xs[i]) for i in np.where(dd != 0)[0]]
    pred = float(((nv - 1) / (nv + 1)) ** (1 / nv)) if nv > 1 else None
    sgn[str(nv)] = dict(min_norm=float(np.min(S2v) / np.max(np.abs(S2v))),
                        max_norm=float(np.max(S2v) / np.max(np.abs(S2v))),
                        sign_changes_at_T_over_Tstar=sc, predicted=pred)
    P(f"  n = {nv}: S''/max|S''| in [{np.min(S2v)/np.max(np.abs(S2v)):+.4f}, {np.max(S2v)/np.max(np.abs(S2v)):+.4f}]; "
      f"sign changes at T/T* = {['%.4f' % s for s in sc] if sc else 'none'}"
      + (f"; formula {pred:.4f}" if pred is not None else ""))
RES['screen_S2'] = dict(n_values=list(sgn.keys()), by_n=sgn,
                        note="S'' > 0 for n <= 1 (TSS1's n = 0.7 is convex): TWA1's both-signs lemma is for the C^2 step, not this screen")
P("  TSS1's frozen screen is n = 0.7 -> S'' > 0 everywhere.  TWA1's both-signs lemma (s''(1/4) = -9.217,")
P("  s''(3/4) = +9.217) was proved for a C^2 step and does NOT apply to the record's power-law screen: the")
P("  screen's own fourth-order sector is elliptic for n <= 1.  This is information; G8's word is not changed here.")
P("  the cross term is a two-derivative mixing term and cannot change S''(T) at all.")

json.dump(RES, open(os.path.join(HERE, "sef3_modes.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "sef3_modes.out"), "w").write("\n".join(out) + "\n")
