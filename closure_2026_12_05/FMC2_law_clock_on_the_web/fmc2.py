#!/usr/bin/env python3
"""FMC2 (FROZEN_CRITERIA.md, origin f055f831fa): W-C1, is form C's law-clock geodesic on the cosmic web?
L1 the reduced linear Lagrangian about FRW (sympy, from the metric), L2 the exact geodesic state substituted into E1-E3
and S_bar (sympy), H v0's barrier coefficient kappa_U(z), twins, numeric second route.
  nice -n 17 python3 -I -B fmc2.py   -> fmc2.json / fmc2.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. Adopts nothing. No download."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="FMC2", criteria="f055f831fa", checks={}, L1={}, L2={}, H={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "fmc2.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else (str(o) if isinstance(o, sp.Basic) else float(o))))
    open(os.path.join(HERE, "fmc2.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True

# ================= KA-metric: delta Q and A from the metric (1+1, a(t), Phi(t,x), tau = t + eps chi)
t, x, eps = sp.symbols("t x epsilon")
a = sp.Function("a")(t); Phi = sp.Function("Phi")(t, x); chi = sp.Function("chi")(t, x)
coords = (t, x); g = sp.diag(-(1 + 2 * eps * Phi), a ** 2 * (1 - 2 * eps * Phi)); gi = g.inv()
tau = t + eps * chi; dtau = [sp.diff(tau, c) for c in coords]
Q = sp.sqrt(-sum(gi[i, j] * dtau[i] * dtau[j] for i in range(2) for j in range(2)))
dQ = sp.simplify(sp.series(Q, eps, 0, 2).removeO().coeff(eps, 1))
okQ = sp.simplify(dQ - (sp.diff(chi, t) - Phi)) == 0
n_lo = [-d / Q for d in dtau]; n_up = [sum(gi[i, j] * n_lo[j] for j in range(2)) for i in range(2)]
Gam = [[[sum(gi[k, l] * (sp.diff(g[l, i], coords[j]) + sp.diff(g[l, j], coords[i]) - sp.diff(g[i, j], coords[l])) / 2 for l in range(2))
         for j in range(2)] for i in range(2)] for k in range(2)]
def A_lo(m): return sum(n_up[nn] * (sp.diff(n_lo[m], coords[nn]) - sum(Gam[kk][nn][m] * n_lo[kk] for kk in range(2))) for nn in range(2))
Ax1 = sp.simplify(sp.series(A_lo(1), eps, 0, 2).removeO().coeff(eps, 1))
okA = sp.simplify(Ax1 + sp.diff(sp.diff(chi, t) - Phi, x)) == 0
At1 = sp.simplify(sp.series(A_lo(0), eps, 0, 2).removeO().coeff(eps, 1))
RES["checks"]["KA_metric"] = dict(deltaQ=str(dQ), A_x=str(Ax1), A_t=str(At1), pass_=bool(okQ and okA)); ok_all &= okQ and okA
P(f"FMC2. KA-metric: delta Q = {dQ} -> {'PASS' if okQ else 'FAIL'}; A_x (first order) = {Ax1} = -d_x(chi_t - Phi): {'PASS' if okA else 'FAIL'}; A_t = {At1}")

# ================= KA-W: PAPER70's W at small p, and the P-sector maximum at small A
p, A, a0, K = sp.symbols("p A a_0 K", positive=True)
W = (a0 ** 2 / K) * (-p / a0 - sp.log(1 - p / a0))
Ws = sp.series(W, p, 0, 3).removeO(); okW1 = sp.simplify(Ws - p ** 2 / (2 * K)) == 0
Pm = sp.symbols("P_m", positive=True); Lp = Pm * A - W.subs(p, K * Pm)
Pst = sp.solve(sp.diff(Lp, Pm), Pm); val = sp.simplify(Lp.subs(Pm, Pst[0])); vs = sp.series(val, A, 0, 3).removeO()
okW2 = len(Pst) == 1 and sp.simplify(vs - A ** 2 / (2 * K)) == 0
RES["checks"]["KA_W"] = dict(W_series=str(Ws), P_star=str(Pst), max_series=str(vs), pass_=bool(okW1 and okW2)); ok_all &= okW1 and okW2
P(f"KA-W: W(p) = {Ws} + O(p^3) -> {'PASS' if okW1 else 'FAIL'}; P* = {Pst}; max [P A - W] = {vs} + O(A^3) -> {'PASS' if okW2 else 'FAIL'}")

# ================= L1: the reduced linear Lagrangian and its Euler-Lagrange equation in chi
mu, kap = sp.symbols("mu_K kappa_U", nonnegative=True)
dQf = sp.diff(chi, t) - Phi
Lred = a ** 3 * (mu ** 2 * dQf ** 2 / (2 * K) + (1 - kap) * sp.diff(dQf, x) ** 2 / (a ** 2 * 2 * K))   # sqrt(-g) ~ a^3; A^2 = (d_x dQ)^2 / a^2
EL = sp.euler_equations(Lred, [chi], [t, x])[0].lhs
rhoQ = mu ** 2 * dQf / K - (1 - kap) * sp.diff(dQf, x, 2) / (a ** 2 * K)
okEL = sp.simplify(sp.expand(EL + sp.diff(a ** 3 * rhoQ, t))) == 0 or sp.simplify(sp.expand(EL - sp.diff(a ** 3 * rhoQ, t))) == 0
kk = sp.symbols("k", positive=True); bracket = mu ** 2 + (1 - kap) * kk ** 2 / a ** 2
RES["L1"]["EL_is_dt_a3_rhoQ"] = bool(okEL); RES["L1"]["bracket"] = str(bracket)
P(f"L1: the Euler-Lagrange equation in chi is d_t(a^3 rho_Q) = 0 with rho_Q = mu^2 dQ/K - (1 - kappa_U) lap(dQ)/(a^2 K): {okEL}; Fourier bracket {bracket}")
def L1_word(kv, sign=1):
    br = sign * mu ** 2 + (1 - kv) * kk ** 2 / a ** 2
    sols = [s for s in sp.solve(sp.Eq(br.subs(a, 1), 0), kk) if s.is_positive is not False]
    nonzero_all = all(sp.simplify(br.subs({a: 1, mu: mv, kk: kv_})) != 0 for mv in (0, sp.Rational(1, 10), 1) for kv_ in (sp.Rational(1, 100), sp.Rational(1, 10), 1, 10)) and (kv < 1 and sign == 1)
    return ("GEODESIC AT LINEAR ORDER FOR EVERY mu_K >= 0" if nonzero_all else ("DEGENERATE AT k_0" if sols else "NOT GEODESIC")), [str(s) for s in sols]

# ================= H: v0's barrier coefficient kappa_U(z) (footing-free: v_b / a_b = 100 v*(0) / a0)
G = 6.6743e-11; MPC = 3.0857e22; H0 = 67.4e3 / MPC; OM = 1 - 0.6847; X = 5.41; OC = X / (1 + X) * OM
rho_c = 3 * H0 ** 2 / (8 * math.pi * G); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def vstar(a0v): return a0v / (10 * (1 + X) * H0)
for f in ("canonical", "alt"):
    rows = {}
    for lab, div in (("a0/10", 10), ("a0/100", 100), ("a0/1000", 1000)):
        ab = A0[f] / div; k0 = 4 * math.pi * G * OC * rho_c * vstar(A0[f]) ** 2 / ab ** 2
        z1 = k0 ** (-1 / 3) - 1
        rows[lab] = dict(kappa_U_z0=k0, z_1=z1, flips_before_1100=bool(z1 < 1100))
    RES["H"][f] = rows
    r = rows["a0/100"]; wH = f"V0'S BARRIER FLIPS THE CLOCK'S A^2 SIGN AT z = {r['z_1']:.4f}" if r["flips_before_1100"] else "V0'S BARRIER KEEPS THE CLOCK'S A^2 SIGN"
    RES["H"][f]["word"] = wH
    P(f"H [{f}]: kappa_U(0) = 4 pi G rho_s v_b^2 / a_b^2 = " + ", ".join(f"{lab} {rows[lab]['kappa_U_z0']:.4g} (z_1 {rows[lab]['z_1']:.4g})" for lab in ("a0/10", "a0/100", "a0/1000")) + f" -> {wH}")
kappa_closed = 150 * OC / (1 + X) ** 2
RES["H"]["closed_form_a0_100"] = kappa_closed; P(f"  closed form at a_b = a0/100: kappa_U(0) = 150 Omega_c / (1 + X)^2 = {kappa_closed:.4f} (footing-free, since v*(0) / a0 = 1 / (10 (1 + X) H0))")

# L1 words: quartic-onset barrier (kappa_U = 0) and v0 (kappa_U(z) crosses 1 at z_1)
w_q, s_q = L1_word(0); w_v0, s_v0 = L1_word(2)                  # v0 above z_1: kappa_U > 1 (2 stands for any value above 1)
RES["L1"]["quartic_onset"] = dict(word=w_q, zeros=s_q); RES["L1"]["v0_above_z1"] = dict(word=w_v0, zeros=s_v0)
P(f"  L1 word, quartic-onset barrier (S = y^4/(1+y^4), kappa_U = 0): {w_q}")
P(f"  L1 word, v0 (S = y^2/(1+y^2)) at z > z_1 where kappa_U > 1: {w_v0}, bracket zero at k_0 = {s_v0} (a = 1 units)")

# ================= Twins
wt1, s1 = L1_word(0, sign=-1); wt2, s2 = L1_word(2)
okt = wt1 == "DEGENERATE AT k_0" and wt2 == "DEGENERATE AT k_0"
RES["checks"]["twins"] = dict(T_sign=dict(word=wt1, zeros=s1), T_kappa=dict(word=wt2, zeros=s2), pass_=bool(okt)); ok_all &= okt
P(f"Twins: T-sign (mu^2 -> -mu^2) {wt1} at k = {s1}; T-kappa (kappa_U = 2) {wt2} at k = {s2} -> {'PASS (both bite)' if okt else 'FAIL'}")

# ================= L2: the exact geodesic state substituted into E1-E3 and S_bar
Pi, lam, gam, Qs, Nl, rho_s_, vb, ab_, Amag, Pmag = sp.symbols("Pi lambda gamma_L Q N rho_s v_b a_b Amag Pmag")
b = sp.symbols("b", positive=True); q = sp.symbols("q")
f6 = sp.Rational(122363904, 44610575) * q ** 6                     # PAPER70's blend on its pure-power branch near 0
Fp = sp.diff(b ** 2 * f6.subs(q, Pi / b), Pi)                       # F'(Pi)
Wp = sp.diff(W, p)                                                  # W'(p)
S2 = Amag ** 2 / (ab_ ** 2 + Amag ** 2)
state = {Amag: 0, Pmag: 0, Pi: 0, Qs: 1}
E1 = 0                                                              # n.P = 0 with P = 0
E2_lhs = (1 + gam * Fp) * Amag + gam * 0                            # D_m F'(Pi) = 0 when Pi = 0 everywhere
E2_rhs = K * Wp.subs(p, K * Pmag)                                   # times P-hat, bounded
lam_e = (1 + gam * Fp) * 0 + gam * 0                                # Q = 1 -> N = 1 in unitary gauge -> d ln N = 0; F'(Pi) constant (0)
rhoQ_e = 0 / Qs + mu ** 2 * (Qs - 1) / K                            # div[(1 + gamma F') P] = 0 with P = 0
TQ = mu ** 2 * (Qs - 1) ** 2 / (2 * K) + mu ** 2 / K * Qs * (Qs - 1)
TW = -W.subs(p, K * Pmag) + K * Wp.subs(p, K * Pmag) * Pmag
F0 = b ** 2 * f6.subs(q, Pi / b)
TP_scal = Pi * Fp + F0                                              # the gamma_L pieces that do not carry P, A or lambda explicitly
U = vb ** 2 / 2 * S2; dU = sp.diff(U, Amag)
vals = {"E2_lhs": E2_lhs, "E2_rhs": E2_rhs, "lambda": lam_e, "rho_Q": rhoQ_e, "T^Q": TQ, "T^W": TW, "T^P (gamma part)": TP_scal,
        "U (barrier)": U, "dU/d|A| (barrier force on the clock and on sigma)": dU}
res2 = {}
for nm, ex in vals.items():
    v = sp.simplify(sp.limit(ex.subs({Qs: 1, Pi: 0}), Pmag, 0) if ex.has(Pmag) else ex.subs({Qs: 1, Pi: 0}))
    v = sp.simplify(sp.limit(v, Amag, 0)) if v.has(Amag) else v
    res2[nm] = str(v)
okL2 = all(r == "0" for r in res2.values())
RES["L2"] = dict(substitutions=res2, word="THE GEODESIC STATE IS EXACT WHILE SINGLE-VALUED" if okL2 else "NOT EXACT")
P("L2: substituting Q = 1, P = 0, lambda = 0 (A = 0): " + "; ".join(f"{k} -> {v}" for k, v in res2.items()) + f" -> {RES['L2']['word']}")

# ================= Second route (numeric, double precision, kappa_U = 0; DEPARTURES D1 / D2)
c_kms = 299792.458; H0M = 67.4 / c_kms; OL = 1 - OM                  # 1/Mpc
def Ha(av): return H0M * math.sqrt(OM / av ** 3 + OL)
gD = lambda av: quad(lambda s_: 1 / (s_ * Ha(s_) / H0M) ** 3, 0, av, limit=200, epsabs=0, epsrel=1e-13)[0]
lna = np.linspace(math.log(1e-3), 0, 4001); Dg = np.array([Ha(math.exp(l)) / H0M * gD(math.exp(l)) for l in lna]); Phig = Dg / np.exp(lna); Phig /= Phig[0]
from scipy.interpolate import CubicSpline                                           # D1: one spline and its exact derivative
_PS = CubicSpline(lna, Phig); _dPS = _PS.derivative()
def Phi_of(l): return float(_PS(l))
def dPhi_of(l): return float(_dPS(l))
rows = []; ok2 = True; ok2w = True
for kv in (0.01, 0.1, 1.0, 10.0):
    for mv in (0.0, 0.1, 1.0):
        def B(l): av = math.exp(l); return av ** 3 * mv ** 2 + av * kv ** 2           # kappa_U = 0
        def dB(l): av = math.exp(l); return 3 * av ** 3 * mv ** 2 + av * kv ** 2        # dB/dln a
        for init in (0.0, 1e-6):
            # the chi equation in ln a: d chi_t / dln a = Phi' + (Phi - chi_t) B'/B  (d_t = a H d/dln a; H cancels)
            sol = solve_ivp(lambda l, y: [dPhi_of(l) + (Phi_of(l) - y[0]) * dB(l) / B(l)], (lna[0], 0.0), [Phi_of(lna[0]) * (1 + init)],
                            method="DOP853", rtol=1e-13, atol=1e-20, dense_output=True)
            ls = np.linspace(lna[0], 0, 400); vs = sol.sol(ls)[0]; ph = np.array([Phi_of(l) for l in ls]); dQs = vs - ph; Bs = np.array([B(l) for l in ls])
            if init == 0.0:
                m = float(np.max(np.abs(dQs) / np.abs(ph))); okr = m <= 1e-10
                rows.append(dict(k=kv, mu=mv, init=0, max_dQ_over_Phi=m, pass_=bool(okr))); ok2 &= okr; ok2w &= okr
            else:
                C = Bs * dQs; drift = float(np.max(np.abs(C / C[0] - 1))); okr = drift <= 1e-8
                win = np.abs(dQs) >= 1e-4 * abs(dQs[0]); dw = float(np.max(np.abs(C[win] / C[0] - 1))); okw = dw <= 1e-8 * 1e4 * 0 + 1e-4
                rows.append(dict(k=kv, mu=mv, init=1e-6, a3rhoQ_drift_frozen=drift, decay=float(dQs[-1] / dQs[0]), window_points=int(win.sum()),
                                 a3rhoQ_drift_in_window=dw, pass_frozen=bool(okr), pass_window=bool(okw)))
                ok2 &= okr; ok2w &= okw
# D2's well-conditioned form: the sympy Euler-Lagrange equation, lambdified, in the variable u = chi_t - Phi (no cancellation)
uu = sp.Function("u")(t); ELu = sp.simplify(EL.subs(sp.Derivative(chi, t), Phi + uu).doit())
rowsd = []; okd = True
for kv in (0.01, 0.1, 1.0, 10.0):
    for mv in (0.0, 0.1, 1.0):
        def B(l): av = math.exp(l); return av ** 3 * mv ** 2 + av * kv ** 2
        def dB(l): av = math.exp(l); return 3 * av ** 3 * mv ** 2 + av * kv ** 2
        for u0 in (0.0, 1e-6):
            sol = solve_ivp(lambda l, y: [-y[0] * dB(l) / B(l)], (lna[0], 0.0), [u0], method="DOP853", rtol=1e-13, atol=1e-30, dense_output=True)
            ls = np.linspace(lna[0], 0, 400); us = sol.sol(ls)[0]; Bs = np.array([B(l) for l in ls])
            if u0 == 0.0: m = float(np.max(np.abs(us))); okr = m == 0.0; rowsd.append(dict(k=kv, mu=mv, u0=0, max_u=m, pass_=bool(okr)))
            else: dr = float(np.max(np.abs(Bs * us / (Bs[0] * us[0]) - 1))); okr = dr <= 1e-8; rowsd.append(dict(k=kv, mu=mv, u0=1e-6, a3rhoQ_drift=dr, pass_=bool(okr)))
            okd &= okr
RES["checks"]["second_route"] = dict(rows=rows, kappa_U=0, pass_=bool(ok2), pass_under_D2_window=bool(ok2w),
                                     D2_well_conditioned=dict(EL_in_u=str(ELu), rows=rowsd, pass_=bool(okd))); ok_all &= ok2
P(f"  D2 well-conditioned form (the same Euler-Lagrange equation in u = chi_t - Phi; {ELu} = 0): u = 0 start stays exactly 0 in every mode: "
  f"{all(r['max_u'] == 0.0 for r in rowsd if r['u0'] == 0)}; u = 1e-6 start: max drift of a^3 rho_Q {max(r['a3rhoQ_drift'] for r in rowsd if r['u0'] != 0):.1e} (line 1e-8) -> {'PASS' if okd else 'FAIL'}")
P(f"Second route (double precision, DOP853 rtol 1e-13, kappa_U = 0, a 1e-3 -> 1, matter + Lambda growth):")
P(f"  delta Q = 0 start: max |dQ|/|Phi| {max(r['max_dQ_over_Phi'] for r in rows if r['init'] == 0):.1e} (line 1e-10)")
P(f"  delta Q = 1e-6 Phi start, as frozen: max drift of a^3 rho_Q {max(r['a3rhoQ_drift_frozen'] for r in rows if r['init'] != 0):.1e} (line 1e-8); delta Q decays by "
  f"{min(r['decay'] for r in rows if r['init'] != 0):.1e} to {max(r['decay'] for r in rows if r['init'] != 0):.1e}, below double precision's resolution of chi_t - Phi (D2)")
P(f"  under D2, inside the resolvable window |dQ| >= 1e-4 |dQ_0|: max drift {max(r['a3rhoQ_drift_in_window'] for r in rows if r['init'] != 0):.1e} (line 1e-4 there)")
P(f"  -> as frozen {'PASS' if ok2 else 'FAIL'}; under D2 {'PASS' if ok2w else 'FAIL'}")

# ================= words
lane = ("W-C1 CLOSES AT LINEAR ORDER: THE WEB STAYS LAW-FREE AND BARRIER-FREE; THE LAW CAN SWITCH ON ONLY WHERE THE CLOCK'S CONGRUENCE FOLDS "
        "(for the quartic-onset barrier; v0's quadratic barrier makes the clock's linear equation DEGENERATE above z_1)"
        if (w_q.startswith("GEODESIC") and okL2) else "W-C1 STAYS OPEN")
for f in ("canonical", "alt"):
    RES["words"][f] = dict(L1_quartic=w_q, L1_v0_above_z1=w_v0, L2=RES["L2"]["word"], H=RES["H"][f]["word"], lane=lane)
P(f"\nLANE WORD (both footings): {lane}")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    P("A check failed: NO VERDICT on the words above."); RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {f: "NO VERDICT" for f in ("canonical", "alt")}; finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
