#!/usr/bin/env python3
"""KFR1: in which frame is the khronon (clock) at rest at the Sun, from the action itself.

Criteria: FROZEN_CRITERIA.md (2ed41bbd0e). Own sympy derivation (G9P1's code is not imported).
Action (record's linear P sector at beta = 0, as G9P1 writes it):
    L_P = P.a - K P^2/2 - s (D.P)^2/2 + (mu^2/2K)(Q - 1)^2,  K = 4 pi G,  clock phi = t + chi.
a and Q are computed here from their covariant definitions (u = -N dphi, a_mu = u^nu nabla_nu u_mu).
Parts: KA4 / E1 (exact kinematics), L (linear, Minkowski, Newtonian limit of the metric), F (perturbed FRW),
N (numbers from the record's constants), twins T1-T3.
Run: caffeinate -i nice -n 17 python3 -I -B kfr1_derive.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED; adopts nothing.
"""
import os, sys, json, time, math
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {"lane": "KFR1", "criteria": "2ed41bbd0e", "checks": {}, "numbers": {}}
T0 = time.time()


def say(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    say(f"{name} {'PASS' if ok else 'FAIL'}  {detail}")


eps = sp.Symbol("epsilon")


def trunc(e, n=1):
    e = sp.expand(e)
    return sum(e.coeff(eps, j) * eps ** j for j in range(n + 1))


def christoffel(g, ginv, X):
    n = len(X)
    return [[[trunc(sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                        for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]


def accel_lower(u_lo, u_up, Gam, X):
    """a_m = u^n nabla_n u_m, to first order in eps."""
    n = len(X)
    return [trunc(sum(u_up[k] * (sp.diff(u_lo[m], X[k]) - sum(Gam[l][k][m] * u_lo[l] for l in range(n)))
                      for k in range(n))) for m in range(n)]


def clock_congruence(g, ginv, phi, X):
    dphi = [sp.diff(phi, c) for c in X]
    Q2 = trunc(-sum(ginv[m, n] * dphi[m] * dphi[n] for m in range(4) for n in range(4)))
    Q = trunc(sp.series(sp.sqrt(Q2), eps, 0, 2).removeO())
    u_lo = [trunc(sp.series(-dphi[m] / sp.sqrt(Q2), eps, 0, 2).removeO()) for m in range(4)]
    u_up = [trunc(sum(ginv[m, n] * u_lo[n] for n in range(4))) for m in range(4)]
    return Q, u_lo, u_up


# =====================================================================================================  KA4 / E1
say("== KA4 / E1: kinematics of a gradient congruence (exact, all orders) ==")
t, x, y, z = sp.symbols("t x y z", real=True)
X4 = (t, x, y, z)
etaM = sp.diag(-1, 1, 1, 1)
phig = sp.Function("phi")(*X4)
dph = [sp.diff(phig, c) for c in X4]
Nn = 1 / sp.sqrt(-sum(etaM[m, m] * dph[m] ** 2 for m in range(4)))
u_g = [-Nn * dph[m] for m in range(4)]


def omega3(u):
    """totally antisymmetric u_[a d_b u_c] (Frobenius: zero iff hypersurface-orthogonal)."""
    vals = []
    for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        e = 0
        for (p, q, r), sg in [((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1), ((b, a, c), -1), ((a, c, b), -1),
                              ((c, b, a), -1)]:
            e += sg * u[p] * sp.diff(u[r], X4[q])
        vals.append(sp.simplify(e))
    return vals


w_g = omega3(u_g)
Om = sp.Symbol("Omega", positive=True)
gam = 1 / sp.sqrt(1 - Om ** 2 * (x ** 2 + y ** 2))
u_rot_up = [gam, -Om * y * gam, Om * x * gam, 0]
u_rot = [etaM[m, m] * u_rot_up[m] for m in range(4)]
w_rot = omega3(u_rot)
check("KA4_gradient_vorticity_zero", all(v == 0 for v in w_g), f"u_[a d_b u_c] for u = -N dphi, generic phi: {w_g}")
check("KA4_rigid_rotation_control", any(sp.simplify(v) != 0 for v in w_rot),
      f"rigidly rotating congruence: {[sp.simplify(v) for v in w_rot]}")
# E1: stationary axisymmetric host, cylindrical (t, R, psi, z): phi = T(t + f(R, z)) single-valued -> u_psi = 0.
tc, Rc, psc, zc, mw = sp.symbols("t R psi z m", real=True)
fR = sp.Function("f")(Rc, zc)
Tf = sp.Function("T")
phi_ax = Tf(tc + fR)
phi_hel = tc + fR + mw * psc
u_psi_ax = sp.simplify(-sp.diff(phi_ax, psc))
u_psi_hel = sp.simplify(-sp.diff(phi_hel, psc))
circ_hel = sp.integrate(sp.diff(phi_hel, psc), (psc, 0, 2 * sp.pi))
check("E1_no_corotation", u_psi_ax == 0 and circ_hel != 0,
      f"stationary axisymmetric single-valued clock: u_psi / N = {u_psi_ax}; helical clock t + f + m psi: "
      f"u_psi / N = {u_psi_hel}, loop integral of d_psi phi = {circ_hel} (not single-valued unless m = 0)")
RES["E1"] = dict(u_psi_axisymmetric=str(u_psi_ax), u_psi_helical=str(u_psi_hel), loop=str(circ_hel))

# =====================================================================================================  L
say("\n== L: linear, Minkowski background, Newtonian limit of the metric ==")
G, M = sp.symbols("G M", positive=True)
K = 4 * sp.pi * G
s, mu, Lst, w = sp.symbols("s mu L_star w", positive=True)
Phi = sp.Function("Phi")(*X4)
chi = sp.Function("chi")(*X4)
Pf = [sp.Function(f"P{i}")(*X4) for i in (1, 2, 3)]
rho = sp.Function("rho")(*X4)
gN = sp.diag(-(1 + 2 * eps * Phi), 1 - 2 * eps * Phi, 1 - 2 * eps * Phi, 1 - 2 * eps * Phi)
gNinv = sp.diag(-(1 - 2 * eps * Phi), 1 + 2 * eps * Phi, 1 + 2 * eps * Phi, 1 + 2 * eps * Phi)
QN, uN_lo, uN_up = clock_congruence(gN, gNinv, t + eps * chi, X4)
GamN = christoffel(gN, gNinv, X4)
aN = accel_lower(uN_lo, uN_up, GamN, X4)
a1 = [sp.expand(aN[i]).coeff(eps, 1) for i in (1, 2, 3)]
Qm1 = sp.expand(QN - 1).coeff(eps, 1)
Xc = Phi - sp.diff(chi, t)
check("L0_a_and_Q", all(sp.simplify(a1[i] - sp.diff(Xc, X4[i + 1])) == 0 for i in range(3))
      and sp.simplify(Qm1 + Xc) == 0,
      f"a_i = {[sp.simplify(e) for e in a1]}; Q - 1 = {sp.simplify(Qm1)}  (expect a_i = d_i(Phi - chi_t), Q - 1 = -(Phi - chi_t))")
divP = sum(sp.diff(Pf[i], X4[i + 1]) for i in range(3))
gradPhi2 = sum(sp.diff(Phi, c) ** 2 for c in (x, y, z))


def lagr(sgn_s=1, twin_T2=False):
    Qterm = (chi - Phi) if twin_T2 else (sp.diff(chi, t) - Phi)
    return (-gradPhi2 / (8 * sp.pi * G) - rho * Phi + sum(Pf[i] * a1[i] for i in range(3))
            - K * sum(p ** 2 for p in Pf) / 2 - sgn_s * s * divP ** 2 / 2 + mu ** 2 * Qterm ** 2 / (2 * K))


FIELDS = [Phi, chi] + Pf


def el_eqs(L):
    return {f: sp.expand(sp.euler_equations(L, [f], X4)[0].lhs) for f in FIELDS}


L_main = lagr()
EL = el_eqs(L_main)
J = -divP + mu ** 2 * Xc / K
# L1: clock equation = d_t J (up to sign); P equation = a - K P + s grad divP
r_plus = sp.simplify(EL[chi] - sp.diff(J, t))
r_minus = sp.simplify(EL[chi] + sp.diff(J, t))
Peq_res = [sp.simplify(EL[Pf[i]] - (sp.diff(Xc, X4[i + 1]) - K * Pf[i] + s * sp.diff(divP, X4[i + 1]))) for i in range(3)]
check("L1_clock_eq_is_conservation", r_plus == 0 or r_minus == 0,
      f"EL_chi - d_t J = {r_plus}; EL_chi + d_t J = {r_minus}  (J = -div P + (mu^2/K)(Phi - chi_t))")
check("L1_P_equation", all(r == 0 for r in Peq_res), f"EL_P - (a - K P + s grad div P) = {Peq_res}")
say(f"  EL_Phi (Poisson, read as lap Phi = 4 pi G (rho + rho_P)): {sp.simplify(EL[Phi])}")
RES["L1"] = dict(EL_chi=str(sp.simplify(EL[chi])), EL_Phi=str(sp.simplify(EL[Phi])))

# Fourier, general (omega, k) in the frame where the clock is at rest at infinity
kx, kz, om = sp.symbols("k_x k_z omega", real=True)
k2 = kx ** 2 + kz ** 2
E = sp.exp(sp.I * (kx * x + kz * z - om * t))
amp = {f: sp.Symbol("A_" + str(f.func)) for f in FIELDS}


def fourier(ELd):
    subs = {f: amp[f] * E for f in FIELDS}
    subs[rho] = M * E
    return {f: sp.expand(ELd[f].subs(subs).doit().subs({t: 0, x: 0, y: 0, z: 0})) for f in FIELDS}


FE = fourier(EL)
Jt = sp.expand((J.subs({f: amp[f] * E for f in FIELDS}).doit()).subs({t: 0, x: 0, y: 0, z: 0}))
ratio = sp.simplify(FE[chi] / Jt)
check("L2_omega_J_zero", sp.simplify(ratio - sp.I * om) == 0 or sp.simplify(ratio + sp.I * om) == 0,
      f"Fourier clock equation / J~ = {ratio}  -> omega J~ = 0: charge only where static in the clock's frame")
unk = [amp[f] for f in FIELDS]


def solve_lin(FEd, extra=()):
    eqs = [e for e in list(FEd.values()) + list(extra) if e != 0]
    return sp.solve(eqs, unk, dict=True)


# general omega != 0
solw = solve_lin(FE)
say(f"  omega != 0 solutions: {len(solw)}")
Sg = solw[0]
Pg = [sp.simplify(Sg[amp[p]]) for p in Pf]
Phig = sp.simplify(Sg[amp[Phi]])
chig = sp.simplify(Sg[amp[chi]])
Xg = sp.simplify(Phig + sp.I * om * chig)
say(f"  omega != 0: P~ = {Pg}, Phi~ = {Phig}, chi~ = {chig}, X~ = {Xg}")
# KA2: moving source, omega = k.w  (source moves along +z at w through the clock's rest frame)
SgW = {k_: sp.simplify(v.subs(om, kz * w)) for k_, v in Sg.items()}
PW = [sp.simplify(SgW[amp[p]]) for p in Pf]
PhiW = sp.simplify(SgW[amp[Phi]])
XW = sp.simplify(PhiW + sp.I * kz * w * SgW[amp[chi]])
JW = sp.simplify(Jt.subs({amp[f]: SgW[amp[f]] for f in FIELDS}).subs(om, kz * w))
ka2 = all(p == 0 for p in PW) and XW == 0 and JW == 0 and sp.simplify(PhiW + 4 * sp.pi * G * M / k2) == 0
check("KA2_moving_source", ka2, f"P~ = {PW}, X~ = {XW}, J~ = {JW}, Phi~ + 4 pi G M/k^2 = {sp.simplify(PhiW + 4*sp.pi*G*M/k2)}")
RES["KA2"] = dict(P=[str(p) for p in PW], X=str(XW), J=str(JW), Phi=str(PhiW), chi=str(SgW[amp[chi]]))

# L3 / KA1: omega = 0 Fourier mode (no linear-in-t drift): chi drops out; fix its amplitude
FE0 = {f: sp.expand(e.subs(om, 0)) for f, e in FE.items()}
say(f"  omega = 0: clock equation becomes {FE0[chi]} (no condition)")
sol0 = solve_lin(FE0, extra=[amp[chi]])
S0 = sol0[0]
Phi0 = sp.simplify(S0[amp[Phi]])
target = -4 * sp.pi * G * M / k2 - 8 * sp.pi * G * M / (Lst ** 2 * k2 ** 2)
r_ka1 = sp.simplify(Phi0.subs({s: K * Lst ** 2 / 2, mu: 0}) - target)
check("KA1_static_hedgehog", r_ka1 == 0, f"Phi~(mu=0, s=K L*^2/2) - record hedgehog = {r_ka1}")
say(f"  static, mu and s symbolic: Phi~ = {sp.factor(Phi0)}")
RES["KA1"] = dict(Phi_static_general=str(sp.factor(Phi0)), residual=str(r_ka1))
# L3: the general static family: chi = t f(x) + g(x); charge is a free function of the drift f
fdr = sp.Function("f")(x, y, z)
gst = sp.Function("g")(x, y, z)
Phis = sp.Function("Phis")(x, y, z)
Ps = [sp.Function(f"Ps{i}")(x, y, z) for i in (1, 2, 3)]
sub_st = {chi: t * fdr + gst, Phi: Phis}
sub_st.update({Pf[i]: Ps[i] for i in range(3)})
EL_st = {f: sp.simplify(EL[f].subs(sub_st).doit()) for f in FIELDS}
J_st = sp.simplify(J.subs(sub_st).doit())
say(f"  static family chi = t f(x) + g(x): clock equation -> {EL_st[chi]}; J = {J_st}")
say(f"  P equation x-component: {EL_st[Pf[0]]}")
check("L3_static_charge_is_initial_data", EL_st[chi] == 0 and J_st.has(fdr) and not any(e.has(gst) for e in EL_st.values()),
      "static fields: the clock equation is empty; J depends on the free drift rate f(x) (f = 0, a stationary clock, "
      "gives KA1); g(x) (a steady O(GM) tilt of the leaves) is not fixed at linear order")

# L4: position space, point mass, wind along +z in the source frame, clock undisturbed upstream (z -> -inf)
say("\n== L4: the clock's velocity near a moving point mass (X = 0: chi_t = Phi in the clock frame) ==")
Rr, zz, ww, GM_ = sp.symbols("R z w GM", positive=True)
zp = sp.Symbol("zp", real=True)
Phi_pt = -GM_ / sp.sqrt(Rr ** 2 + zp ** 2)
# in the clock frame the pattern is f(R, z + w t): d_t = w d_z, so w d_z chi = Phi
dchi_dR = sp.integrate(sp.diff(Phi_pt, Rr), (zp, -sp.oo, zz)) / ww
dchi_dR = sp.simplify(dchi_dR)
dVz = sp.simplify(-Phi_pt.subs(zp, zz) / ww)
dVR = sp.simplify(-dchi_dR)
rr = sp.sqrt(Rr ** 2 + zz ** 2)
dVR_target = -(GM_ / (ww * Rr)) * (1 + zz / rr)
check("L4_clock_velocity", sp.simplify(dVR - dVR_target) == 0 and sp.simplify(dVz - GM_ / (ww * rr)) == 0,
      f"delta V_R = {dVR}; delta V_z = {dVz}  (= (R_A/2r) w [-cot(theta/2), 1], theta from the downstream axis)")
RES["L4"] = dict(dVR=str(dVR), dVz=str(dVz))

# =====================================================================================================  F
say("\n== F: perturbed FRW, conformal Newtonian gauge ==")
eta_, a_ = sp.symbols("eta a")
aF = sp.Function("a")(t)
PhF = sp.Function("PhiF")(*X4)
PsF = sp.Function("PsiF")(*X4)
chF = sp.Function("chiF")(*X4)
gF = sp.diag(-aF ** 2 * (1 + 2 * eps * PhF), aF ** 2 * (1 - 2 * eps * PsF), aF ** 2 * (1 - 2 * eps * PsF),
             aF ** 2 * (1 - 2 * eps * PsF))
gFinv = sp.diag(-(1 - 2 * eps * PhF) / aF ** 2, (1 + 2 * eps * PsF) / aF ** 2, (1 + 2 * eps * PsF) / aF ** 2,
                (1 + 2 * eps * PsF) / aF ** 2)
GamF = christoffel(gF, gFinv, X4)
QF, uF_lo, uF_up = clock_congruence(gF, gFinv, t + eps * chF, X4)
aF_clock = [sp.expand(e).coeff(eps, 1) for e in accel_lower(uF_lo, uF_up, GamF, X4)]
Hc = sp.diff(aF, t) / aF
vk = [-sp.diff(chF, c) for c in (x, y, z)]                       # clock peculiar velocity dx/deta
F1_target = [sp.diff(PhF, X4[i + 1]) + sp.diff(vk[i], t) + Hc * vk[i] for i in range(3)]
# a_i is covariant; with u_i = a v_i the comparison is a_i = (d_i Phi + v_i' + H v_i)
F1_res = [sp.simplify(aF_clock[i + 1] - F1_target[i]) for i in range(3)]
check("F1_clock_accel_FRW", all(r == 0 for r in F1_res),
      f"a_i(clock) - (d_i Phi + v_i' + H v_i), v = -grad chi: {F1_res}")
# KA3: a dust congruence u^mu = (1/a)(1 - Phi, v), its geodesic acceleration
vF = [sp.Function(f"v{i}")(*X4) for i in (1, 2, 3)]
uD_up = [(1 - eps * PhF) / aF] + [eps * vF[i] / aF for i in range(3)]
uD_lo = [trunc(sum(gF[m, n] * uD_up[n] for n in range(4))) for m in range(4)]
aD = [sp.expand(e).coeff(eps, 1) for e in accel_lower(uD_lo, uD_up, GamF, X4)]
KA3_res = [sp.simplify(aD[i + 1] - (sp.diff(vF[i], t) + Hc * vF[i] + sp.diff(PhF, X4[i + 1]))) for i in range(3)]
check("KA3_dust_geodesic", all(r == 0 for r in KA3_res),
      f"a_i(dust) - (v_i' + H v_i + d_i Phi) = {KA3_res}  (geodesic <=> v' + H v + grad Phi = 0)")
# relative velocity D = v_clock - v_dust obeys D' + H D = grad X_clock (X_clock = Phi - chi' + ...): decays as 1/a
Dsym = sp.Function("D")(t)
sol_D = sp.dsolve(sp.Eq(sp.diff(Dsym, t) + Hc * Dsym, 0), Dsym)
say(f"  where both accelerations vanish: D' + H D = 0 -> {sol_D}")
RES["F"] = dict(F1_residual=[str(r) for r in F1_res], KA3_residual=[str(r) for r in KA3_res], D=str(sol_D))

# =====================================================================================================  twins
say("\n== twins ==")
EL_T1 = el_eqs(lagr(sgn_s=-1))
FE_T1 = fourier(EL_T1)
S_T1 = solve_lin({f: e.subs(om, 0) for f, e in FE_T1.items()}, extra=[amp[chi]])[0]
r_T1 = sp.simplify(sp.simplify(S_T1[amp[Phi]]).subs({s: K * Lst ** 2 / 2, mu: 0}) - target)
check("T1_bites_KA1", r_T1 != 0, f"s -> -s: Phi~ - hedgehog = {r_T1}")
EL_T2 = el_eqs(lagr(twin_T2=True))
FE_T2 = fourier(EL_T2)
sol_T2 = solve_lin({f: sp.expand(e.subs(om, kz * w)) for f, e in FE_T2.items()})
if not sol_T2:
    check("T2_bites_KA2", True, "chi for chi_t in the mu term: no solution of the moving-source system")
else:
    PT2 = [sp.simplify(sol_T2[0][amp[p]]) for p in Pf]
    check("T2_bites_KA2", any(p != 0 for p in PT2), f"chi for chi_t in the mu term: moving source P~ = {PT2}")
# T3: the Hubble term u_i (u.d ln N) dropped: a_i = d_i ln N only (N = 1/Q)
aF_T3 = [sp.expand(trunc(-sp.diff(sp.series(sp.log(QF * aF), eps, 0, 2).removeO(), X4[m]))).coeff(eps, 1) for m in range(4)]
T3_res = [sp.simplify(aF_T3[i + 1] - F1_target[i]) for i in range(3)]
check("T3_bites_F1", any(r != 0 for r in T3_res), f"Christoffel (Hubble) terms dropped: residual {T3_res}")

# =====================================================================================================  numbers
say("\n== N: numbers from the record's constants (stated, not data) ==")
GMs = 1.32712440018e20        # m^3/s^2
AU = 1.495978707e11
c_light = 2.99792458e8
num = {}
for lab, wk in (("galactic_229.8", 229.8), ("cmb_369", 369.0)):
    wv = wk * 1e3
    RA = 2 * GMs / wv ** 2
    row = {"w_kms": wk, "R_A_AU": RA / AU}
    for pl, rA in (("Mercury", 0.387), ("Earth", 1.0), ("Mars", 1.524), ("Jupiter", 5.203), ("Saturn", 9.537)):
        r = rA * AU
        base = RA / (2 * r)
        row[pl] = {"RA_over_2r": base}
        if lab.startswith("galactic"):
            th = math.radians(59.6 - 7.0)          # MVS2 REVIEW:60 wind latitude 59.6 deg, inclinations <= 7 deg
            row[pl]["max_dV_over_w"] = base * math.sqrt(1 + (1 / math.tan(th / 2)) ** 2)
    num[lab] = row
    say(f"  w = {wk} km/s: R_A = {RA / AU:.4f} AU; " + "; ".join(
        f"{pl} R_A/2r {row[pl]['RA_over_2r']:.3g}" + (f", max |dV|/w {row[pl]['max_dV_over_w']:.3g}" if 'max_dV_over_w' in row[pl] else "")
        for pl in ("Mercury", "Earth", "Mars", "Jupiter", "Saturn")))
# clock sound speeds from the record's Mach numbers (MVS2 REVIEW:17, :34-35), u = 229.8 km/s
cs = {"mu0_L24_canonical": 229.8 / 275.5, "mu0_L24_alt": 229.8 / 256.9, "P9_canonical": 229.8 / 4.675e6,
      "P9_alt": 229.8 / 4.360e6}
num["clock_sound_speed_kms"] = cs
say("  clock sound speed c_s = u / Mach (km/s): " + ", ".join(f"{k_} {v:.3g}" for k_, v in cs.items()))
say("  F-own needs the Sun's speed through the clock below c_s; the stated speeds are 229.8 (galactic) and 369 (CMB):"
    f" ratios {229.8 / cs['mu0_L24_canonical']:.3g} / {229.8 / cs['mu0_L24_alt']:.3g} (mu_K = 0) and "
    f"{229.8 / cs['P9_canonical']:.3g} / {229.8 / cs['P9_alt']:.3g} (P9)")
# frame dragging estimate (not graded): omega_drag R ~ 4 (v_c/c)^2 v_c
vc = 229.8e3
num["frame_drag_kms_estimate"] = 4 * (vc / c_light) ** 2 * vc / 1e3
say(f"  frame-dragging azimuthal speed of the clock, estimate 4 (v_c/c)^2 v_c = {num['frame_drag_kms_estimate']:.2g} km/s")
RES["numbers"] = num

n_ok = sum(1 for c_ in RES["checks"].values() if c_["ok"])
say(f"\n{n_ok}/{len(RES['checks'])} checks pass; {time.time() - T0:.0f} s")
try:
    import resource
    RES["maxrss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    say(f"max RSS {RES['maxrss_MB']:.0f} MB")
except Exception:
    pass
with open(os.path.join(HERE, "kfr1_derive.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, "kfr1_derive.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(0 if n_ok == len(RES["checks"]) else 1)
