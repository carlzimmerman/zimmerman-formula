#!/usr/bin/env python3
"""FQ1: the f(Q) (symmetric teleparallel, coincident gauge) route graded at items 1-5.
Criteria: FROZEN_CRITERIA.md (origin 61997d6a42), committed alone before any number. kappa = 1/2 FITTED.
Footings never pooled. E1 / E2 moot after D1 (Q < 0 on FRW). Adopts nothing.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/FQ1_fq_route/fq1.py            -> fq1.out / fq1.json
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/FQ1_fq_route/fq1.py --mutate   -> fq1_MUTATE.*; exit 1 if bites
"""
import os, sys, json, math, time
import numpy as np
import sympy as sp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
OUT, LOG = {"lane": "FQ1", "criteria": "61997d6a42", "departure_D1": "54bdb74c77", "mutate": MUT}, []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

C = 2.99792458e8; G = 6.674e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H0S = {"67.4": 67.4e3 / MPC, "73": 73.0e3 / MPC}
nu = lambda y: 0.5 + np.sqrt(0.25 + 1.0 / y)
t0 = time.time()
P("FQ1: f(Q) route, items 1-5" + (" -- MUTATE (M1 mu_2 in item 1; M2 H = 0 in item 5b; M3 drop Q.Qtilde in the static K0 line)" if MUT else ""))
P("kappa = 1/2 FITTED; footings never pooled; E1/E2 moot (D1); adopts nothing.")

# ============================================================ K0: full nonlinear Q, coincident gauge, diagonal metrics
t, x, y, z = sp.symbols("t x y z", real=True); X4 = [t, x, y, z]
def Qfull(gd, drop_tilde=False):
    """Q for a diagonal metric gd (list of 4 entries), Gamma = 0, Q_amn = d_a g_mn."""
    gi = [1 / e for e in gd]
    Ql = lambda a, m, n: sp.diff(gd[m], X4[a]) if m == n else 0
    T1 = sum(Ql(a, m, m)**2 * gi[a] * gi[m]**2 for a in range(4) for m in range(4))
    # T2 = Q_amn Q^man: nonzero needs m = n (first) and a = n (second) -> a = m = n
    T2 = sum(Ql(a, a, a)**2 * gi[a]**3 for a in range(4))
    Qv = [sum(gi[m] * Ql(a, m, m) for m in range(4)) for a in range(4)]           # Q_a = g^mn Q_amn
    Qt = [gi[a] * Ql(a, a, a) for a in range(4)]                                    # Qt_a = g^mn Q_m n a -> m = n = a
    T3 = sum(gi[a] * Qv[a]**2 for a in range(4))
    T4 = sum(gi[a] * Qv[a] * Qt[a] for a in range(4))
    return -T1 / 4 + T2 / 2 + T3 / 4 - (0 if drop_tilde else T4 / 2)

aF = sp.Function("a")(t); N = sp.Function("N")(t); H_ = sp.diff(aF, t) / aF
Q_frw = sp.simplify(Qfull([-N**2, aF**2, aF**2, aF**2]))
k0_frw = sp.simplify(Q_frw + 6 * H_**2 / N**2) == 0
P(f"K0 FRW (lapse N, Cartesian comoving): Q = {Q_frw}; equals -6 H^2/N^2 (D1): {k0_frw}")
eps = sp.Symbol("eps"); Ph = sp.Function("Phi")(x, y, z)
Q_st = Qfull([-(1 + 2 * eps * Ph), 1 - 2 * eps * Ph, 1 - 2 * eps * Ph, 1 - 2 * eps * Ph], drop_tilde=MUT)
Q_st2 = sp.simplify(sp.series(Q_st, eps, 0, 3).removeO())
grad2 = sum(sp.diff(Ph, v)**2 for v in (x, y, z))
k0_st = sp.simplify(Q_st2 + 2 * eps**2 * grad2) == 0
P(f"K0 static weak field Phi = Psi: Q to O(eps^2) = {Q_st2}; equals -2 |grad Phi|^2: {k0_st}" + (" [M3: Q.Qtilde dropped]" if MUT else ""))
Q_em = Qfull([-(1 + 2 * eps * Ph), aF**2 * (1 - 2 * eps * Ph), aF**2 * (1 - 2 * eps * Ph), aF**2 * (1 - 2 * eps * Ph)])
Q_em2 = sp.expand(sp.series(Q_em, eps, 0, 3).removeO())
rest = sp.simplify(Q_em2 + 6 * H_**2 + 2 * eps**2 * grad2 / aF**2)
k0_em = sp.simplify(rest.subs(sp.Derivative(aF, t), 0)) == 0
P(f"K0 embedded (comoving, a(t), Phi(x)): Q - [-6 H^2 - 2 |grad_x Phi|^2/a^2] to O(eps^2) = {sp.factor(rest)}")
P(f"   every leftover term carries H and a power of Phi: {k0_em}  -> Q_tot = -(6 H^2/c^2 + 2 g^2/c^4)(1 + O(Phi))")
# Friedmann from minisuperspace, L = N a^3 f(Q)/(2 kap) - N a^3 rho, chain rule written out
rho, kap, f0s_, fps_ = sp.symbols("rho kappa f0 fp"); Hs = sp.Symbol("H", positive=True)
dQdN = sp.diff(Q_frw, N)
EN = aF**3 * f0s_ / (2 * kap) + N * aF**3 * fps_ * dQdN / (2 * kap) - aF**3 * rho
fr = sp.simplify((EN / aF**3).subs(N, 1).subs(sp.Derivative(aF, t), Hs * aF))
P(f"K0 Friedmann (dL/dN at N = 1, /a^3; f0 = f, fp = f' at Q = -6H^2): {sp.expand(fr)} = 0")
fr_gr = sp.simplify(fr.subs({fps_: 1, f0s_: -6 * Hs**2}))
k0_fr = sp.simplify(fr_gr - (3 * Hs**2 / kap - rho)) == 0
P(f"K0 f = Q gives {fr_gr} = 0, i.e. GR 3H^2 = kappa rho: {k0_fr}")
OUT["K0"] = dict(frw=bool(k0_frw), static=bool(k0_st), embed=bool(k0_em), friedmann_GR=bool(k0_fr))

# ============================================================ the law's f
Qq = sp.Symbol("Q", negative=True); ell = sp.Symbol("ell", positive=True)
uq = ell * sp.sqrt(-Qq / 2)
f_law = -(4 / ell**2) * (uq**2 / 2 - uq + sp.log(1 + uq))
fp_law = sp.simplify(sp.diff(f_law, Qq))
uu = sp.Symbol("u", positive=True)
fp_u = sp.simplify(fp_law.subs(Qq, -2 * uu**2 / ell**2))
ok_fp = sp.simplify(fp_u - uu / (1 + uu)) == 0
lim_ratio = sp.limit((f_law / Qq).subs(Qq, -2 * uu**2 / ell**2), uu, sp.oo)
ser = sp.series(f_law.subs(Qq, -2 * uu**2 / ell**2), uu, 0, 5)
P("\n=== ITEM 1: static weak limit (asymptotically Minkowski)")
P(f"f(Q) = -(4/l^2)[u^2/2 - u + ln(1+u)], u = l sqrt(-Q/2), l = c^2/a0")
P(f"1a: f'(Q) = {fp_u} ; equals u/(1+u): {ok_fp}; f/Q -> {lim_ratio} at large |Q|; small u: f = {ser}")
mu_law = sp.lambdify(uu, fp_u, "numpy")
mu_use = (lambda X: X / np.sqrt(1 + X**2)) if MUT else mu_law
it1 = {}
for fo, a0 in FOOT.items():
    # 1b Plummer
    M = 1e10 * MSUN; b = KPC; worst = 0.0
    for r in np.logspace(math.log10(0.1), math.log10(300), 400) * KPC:
        gN = G * M * r / (r**2 + b**2)**1.5
        g = a0 * brentq(lambda X: X * mu_use(X) - gN / a0, 1e-14, 1e14, xtol=1e-300, rtol=1e-15, maxiter=500)
        worst = max(worst, abs(g / (nu(gN / a0) * gN) - 1))
    # 1c Kuzmin, z > 0: point mass at (0, 0, -h)
    Mk = 5e10 * MSUN; h = 3 * KPC; dx = 1e-3 * KPC
    def gvec(p):
        d = p - np.array([0, 0, -h]); rr = np.linalg.norm(d); gn = -G * Mk * d / rr**3
        return nu(np.linalg.norm(gn) / a0) * gn
    def Fvec(p):
        gg = gvec(p); X = np.linalg.norm(gg) / a0
        return mu_use(X) * gg
    cmax = dmax = 0.0
    for R in (1, 3, 6, 15, 30, 60):
        for zz in (0.5, 2, 5):
            p = np.array([R * KPC * 0.6, R * KPC * 0.8, zz * KPC])
            J = np.zeros((3, 3)); JF = np.zeros((3, 3))
            for k in range(3):
                e = np.zeros(3); e[k] = dx
                J[:, k] = (gvec(p + e) - gvec(p - e)) / (2 * dx)
                JF[:, k] = (Fvec(p + e) - Fvec(p - e)) / (2 * dx)
            scale = np.linalg.norm(gvec(p)) / np.linalg.norm(p - np.array([0, 0, -h]))
            curl = np.array([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]])
            cmax = max(cmax, np.linalg.norm(curl) / scale)
            dmax = max(dmax, abs(np.trace(JF)) / (np.linalg.norm(Fvec(p)) / np.linalg.norm(p - np.array([0, 0, -h]))))
    w = "PASSES" if (worst <= 1e-8 and cmax <= 1e-5 and dmax <= 1e-5) else "FAILS"
    it1[fo] = dict(plummer_max_rel=worst, kuzmin_curl=cmax, kuzmin_div=dmax, word=w)
    P(f"1 [{fo}] Plummer max |g/(nu g_N) - 1| = {worst:.2e} (<= 1e-8); Kuzmin curl {cmax:.2e}, div(mu g) {dmax:.2e} (<= 1e-5) -> {w}")
OUT["item1"] = dict(fprime_is_mu=bool(ok_fp), **it1)

# ============================================================ ITEM 2: Cassini (CQ2X1 primary solver) + lensing
P("\n=== ITEM 2: Solar System and lensing")
it2 = {}
if not MUT:
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_03", "ARA2_bare_law_relativistic_action"))
    import q2_aqual_new as SA
    GD = SA.Grid()
    mu_np = lambda X: mu_law(np.asarray(X, float))
    u_, *_ = SA.solve(GD, lambda X: np.ones_like(np.asarray(X, float)), 2.0); qn, _ = SA.quadrupole(GD, u_)
    P(f"K1 Newton |q_zz| = {abs(qn):.2e} (<= 1e-6): {abs(qn) <= 1e-6}")
    GPRIM, LINE = 1.778e-10, 9.0e-27
    for fo, a0 in FOOT.items():
        u_, *_ = SA.solve(GD, mu_np, GPRIM / a0); q, _ = SA.quadrupole(GD, u_); q = abs(q)
        ref = {"canonical": 0.2642, "alt": 0.2221}[fo]; Q2 = SA.q2_si(q, a0)
        w = "FAILS (CASSINI)" if Q2 > LINE else "PASSES"
        it2[fo] = dict(q=q, K1_rel=abs(q / ref - 1), Q2=Q2, over_line=Q2 / LINE, word=w)
        P(f"2 [{fo}] f(Q) static = AQUAL(mu = f'): |q_zz| {q:.4f} (CQ2X1 {ref}, rel {abs(q/ref-1):.1e}); Q2 {Q2:.3e} s^-2 = {Q2/LINE:.2f}x the 9.0e-27 line -> {w}")
    P("2 static freedom beyond AQUAL: none in this gauge (FPP2: E00 exactly AQUAL, Phi = Psi solves nn and delta; f enters only via f'(Q))")
    P("2 lensing: gamma = 1 -> MGMI1 eta = 0 row, inside the KiDS lensing-RAR window (eta = 1 would be +694.2 / +719.1): HOLDS (carried)")
    OUT["K1_newton"] = abs(qn)
OUT["item2"] = it2

# ============================================================ ITEM 3: Minkowski strong coupling
P("\n=== ITEM 3: DOF / strong coupling")
fp0 = sp.limit(fp_u, uu, 0); f0 = sp.limit(f_law.subs(Qq, -2 * uu**2 / ell**2), uu, 0)
w3 = "STRONGLY COUPLED (FAILS)" if fp0 == 0 else "NOT STRONGLY COUPLED AT THIS ORDER"
P(f"Q = O(h^2) around Minkowski, so S_2 = f'(0) x S_STEGR + f(0) x (sqrt(-g))_2. Law's f: f(0) = {f0}, f'(0) = {fp0}")
P(f"-> the quadratic action of every mode (tensors included) vanishes; leading term ~ -(4/3) l (-Q/2)^(3/2), O(|dh|^3) -> {w3}")
P("info: tensor kinetic coefficient on the static galactic background f'(Qbar) = mu(x): " +
  ", ".join(f"x={X}: {mu_law(X):.4f}" for X in (0.01, 0.1, 1.0)))
P("info (PROVISIONAL, literature): FRW branches infinitely strongly coupled or ghostly for nonlinear f (arXiv:2311.04201)")
OUT["item3"] = dict(f0=str(f0), fprime0=str(fp0), word=w3)

# ============================================================ ITEM 4: tensor speed on FRW
P("\n=== ITEM 4: GW speed on flat FRW")
hh = sp.Function("h")(t, z)
f0s, f1s, f2s = sp.symbols("f0 f1 f2")
def tensor_coeffs(gr=False):
    Qt_ = Qfull([-1, aF**2 * (1 + eps * hh), aF**2 * (1 - eps * hh), aF**2])
    Qser = sp.series(Qt_, eps, 0, 3).removeO()
    Qb = sp.simplify(Qser.subs(eps, 0)); Q1 = sp.simplify(Qser.coeff(eps, 1)); Q2_ = sp.simplify(Qser.coeff(eps, 2))
    sq = aF**3 * sp.sqrt(1 - eps**2 * hh**2)
    if gr:
        L2 = sp.series(sq * Qt_, eps, 0, 3).removeO().coeff(eps, 2)
    else:
        fexp = f0s + f1s * (eps * Q1 + eps**2 * Q2_) + f2s * (eps * Q1)**2 / 2
        L2 = sp.expand(sp.series(sq * fexp, eps, 0, 3).removeO().coeff(eps, 2))
    L2 = sp.expand(L2)
    ht, hz = sp.Derivative(hh, t), sp.Derivative(hh, z)
    A = L2.coeff(ht, 2); B = L2.coeff(hz, 2)
    return Qb, Q1, A, B
Qb, Q1, A, B = tensor_coeffs()
cT2 = sp.simplify(-B * aF**2 / A)
Qb_g, _, Ag, Bg = tensor_coeffs(gr=True)
cT2_gr = sp.simplify(-Bg * aF**2 / Ag)
P(f"background Q = {Qb}; first-order delta Q = {Q1}; L2 coefficients: (h_t)^2: {sp.factor(A)}, (h_z)^2: {sp.factor(B)}")
P(f"c_T^2 = {cT2}; K2 (f = Q): c_T^2 = {cT2_gr}, (h_t)^2 coefficient {sp.factor(Ag)}")
it4 = {}
for fo, a0 in FOOT.items():
    l = C**2 / a0; uF = math.sqrt(3) * l * H0S["67.4"] / C
    fpF = uF / (1 + uF)
    ok = (sp.simplify(cT2 - 1) == 0) and fpF > 0
    w = "PASSES" if ok else "FAILS"
    it4[fo] = dict(cT2=str(cT2), uF=uF, fprime_FRW=fpF, dcT=0.0 if ok else None, word=w)
    P(f"4 [{fo}] |c_T - 1| = 0 (sympy) vs 7e-16; effective Planck mass^2 x f'(Q_FRW) = mu(u_F) = {fpF:.4f} (u_F {uF:.3f}) -> {w}")
OUT["item4"] = dict(K2_cT2_GR=str(cT2_gr), **it4)

# ============================================================ ITEM 5: cosmology
P("\n=== ITEM 5: cosmology")
# 5a: F = f - Q = (4/l^2)(u - ln(1+u)), u = l sqrt(-Q/2), Q = -6 H^2/c^2; Omega_f = -(12 H^2 F' + F)/(6 H^2) (D1)
Qn = sp.Symbol("Qn", negative=True); un = ell * sp.sqrt(-Qn / 2)
Fsq = (4 / ell**2) * un; Flog = -(4 / ell**2) * sp.log(1 + un)
drop_sqrt = sp.simplify(-2 * Qn * sp.diff(Fsq, Qn) + Fsq) == 0          # 12 H^2 = -2 Q
P(f"5a the sqrt(-Q) term drops out of Friedmann (12 H^2 F' + F = 0 at Q = -6H^2): {drop_sqrt}")
Fc = Fsq + Flog
OmF = sp.lambdify((Qn, ell), -(-2 * Qn * sp.diff(Fc, Qn) + Fc) / (-Qn), "numpy")
it5 = {}
for fo, a0 in FOOT.items():
    l = C**2 / a0; row = {}
    for hk, H0 in H0S.items():
        Qv = -6 * H0**2 / C**2; uF = math.sqrt(3) * l * H0 / C
        om = float(OmF(Qv, l)); fpv = uF / (1 + uF)
        row[hk] = dict(uF=uF, Omega_f=om, Omega_hand=2 * (math.log(1 + uF) - uF / (1 + uF)) / uF**2, fprime=fpv)
        P(f"5a [{fo}] H0 {hk}: u_F {uF:.3f}; Omega_f {om:+.5f} (hand formula {row[hk]['Omega_hand']:+.5f}); f' = mu(u_F) {fpv:.4f}")
    sane = all(abs(v["Omega_f"]) <= 0.1 and v["fprime"] > 0 for v in row.values())
    w5a = "SANE" if sane else "NOT SANE"
    def nu_eff(yv, H0):
        uF = math.sqrt(3) * l * H0 / C
        Fn = lambda X: X * mu_law(math.sqrt(uF**2 + X**2)) - yv
        return brentq(Fn, 1e-14, 1e14, xtol=1e-300, rtol=1e-15, maxiter=500) / yv
    Huse = 0.0 if MUT else H0S["67.4"]
    k3 = max(abs(nu_eff(yv, 0.0) / nu(yv) - 1) for yv in (0.01, 0.1, 1.0))
    emb = {f"y={yv}": dict(nu_eff=nu_eff(yv, Huse), nu_law=float(nu(yv)), dex=math.log10(nu_eff(yv, Huse) / nu(yv)))
           for yv in (0.01, 0.1, 1.0)}
    emb["info_H73_y0.1"] = math.log10(nu_eff(0.1, 0.0 if MUT else H0S["73"]) / nu(0.1))
    lost = abs(emb["y=0.1"]["dex"]) > 0.1
    w5b = "LAW LOST IN COSMOLOGY (FAILS)" if lost else "LAW KEPT"
    P(f"5b [{fo}] (H0 {'0 MUTATE' if MUT else '67.4'}): " + "; ".join(
        f"{k}: nu_eff {v['nu_eff']:.4f} vs nu {v['nu_law']:.4f} ({v['dex']:+.3f} dex)" for k, v in emb.items() if k.startswith("y=")) +
      f"; info H0 73 at y = 0.1: {emb['info_H73_y0.1']:+.3f} dex")
    P(f"5 [{fo}] K3 (H = 0 returns the law): max rel {k3:.1e} (<= 1e-8): {k3 <= 1e-8}; Q_FRW/Q_static(g = a0) = u_F^2 = {(math.sqrt(3)*l*H0S['67.4']/C)**2:.1f}")
    P(f"5 [{fo}] background: {w5a}; embedding: {w5b}")
    it5[fo] = dict(background=row, word_5a=w5a, embedding=emb, K3=k3, word_5b=w5b)
OUT["item5"] = dict(sqrt_drops_out=bool(drop_sqrt), **it5)

# ============================================================ final words
P("\n=== WORDS")
if not MUT:
    for fo in FOOT:
        words = [("1", it1[fo]["word"]), ("2", it2[fo]["word"]), ("3", w3), ("4", it4[fo]["word"]), ("5b", it5[fo]["word_5b"])]
        fails = [k for k, w in words if "FAIL" in w]
        fin = f"FAILS AT {fails[0]}" if fails else "SURVIVES ITEMS 1-5"
        OUT[f"final_{fo}"] = dict(final=fin, failing=fails)
        P(f"[{fo}] " + "; ".join(f"{k}: {w}" for k, w in words) + f"; 5a: {it5[fo]['word_5a']} -> FINAL: {fin} (failing {fails})")
    ctrl = all(OUT["K0"].values()) and OUT["K1_newton"] <= 1e-6 and all(v["K1_rel"] <= 1e-3 for v in it2.values()) \
        and sp.simplify(cT2_gr - 1) == 0 and all(v["K3"] <= 1e-8 for v in it5.values())
    P(f"controls K0-K3 all pass: {ctrl}"); OUT["controls_pass"] = bool(ctrl)
    rc = 0
else:
    b1 = all(it1[fo]["word"] == "FAILS" for fo in FOOT)
    b2 = all(it5[fo]["word_5b"] == "LAW KEPT" for fo in FOOT)
    b3 = not OUT["K0"]["static"]
    P(f"MUTATE M1 item 1 -> FAILS: {b1}; M2 item 5b -> LAW KEPT: {b2}; M3 static Q != -2|grad Phi|^2: {b3}")
    OUT["bites"] = dict(M1=b1, M2=b2, M3=b3)
    rc = 1 if (b1 and b2 and b3) else 0
P(f"runtime {time.time() - t0:.0f} s")
with open(os.path.join(HERE, f"fq1{TAG}.json"), "w") as fh:
    json.dump(OUT, fh, indent=1, default=str)
with open(os.path.join(HERE, f"fq1{TAG}.out"), "w") as fh:
    fh.write("\n".join(LOG) + "\n")
sys.exit(rc)
