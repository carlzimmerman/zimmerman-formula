#!/usr/bin/env python3
"""MVS1: moving sources at P9 (criteria FROZEN_CRITERIA.md, 2dfb60217b, committed alone first).

Part A (sympy): the record's quadratic action (KSC1 ksc1_symbolic.py lines 126-137, plane-wave Hermitian form in
(dphi, dsig, dP_long)) with a point source -rho_b dphi, solved at omega = k.u; known answers KA1-KA4.
Part B (numbers): phase speeds, Mach numbers, linear validity, the wake at the rows' separations, the nonlinear-core
bound (AC15 cap / Hoyle-Lyttleton supply), KA5, KA6, C-CONE, and the cell / row words of FROZEN_CRITERIA section 7.

  caffeinate -i nice -n 17 python3 -I -B mvs1.py OUT.json            # main
  MVS1_TWIN=T1 ... (sign of the omega^2 term flipped)  MVS1_TWIN=T2 ... (mu_K x 1e3)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os, sys
import numpy as np
import sympy as sp

TWIN = os.environ.get("MVS1_TWIN", "")
OUT = {"lane": "MVS1_moving_sources_at_p9", "criteria": "2dfb60217b", "twin": TWIN or None, "checks": {}}
LOG = []


def P(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def check(name, ok, detail):
    OUT["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    P(f"{name} {'PASS' if ok else 'FAIL'} :: {detail}")
    return ok


SGN = -1 if TWIN == "T1" else +1          # T1: sign of the omega^2 term flipped in the response used for numbers
MUF = 1e3 if TWIN == "T2" else 1.0        # T2: mu_K x 1e3

# =============================================================================================== Part A (sympy)
P("=" * 100)
P("MVS1 Part A: the record's L2 with a moving point source (sympy)")
K, G, M, rho, mu, k = sp.symbols("K G M rho mu k", positive=True)
w2 = sp.Symbol("omega2", positive=True)      # omega = k.u != 0 for the moving modes; omega = 0 is KA2's limit
rb = sp.Symbol("rho_b", positive=True)
w = sp.sqrt(w2)
I = sp.I
xi = sp.Matrix([1, I * w, 0])        # dXi1 = dphi - d_t dsig -> dphi + i omega dsig  (e^{i(kx - omega t)})
dd = sp.Matrix([0, 0, I * k])        # dD = i k dP_long
Q = sp.zeros(3, 3)
Q[0, 0] += -k ** 2 / K
Q[1, 1] += -rho * k ** 2
Q[2, 2] += -K * M - G * k ** 2
Q += -(xi.conjugate() * dd.T + dd.conjugate() * xi.T)
Q += mu ** 2 / K * (xi.conjugate() * xi.T)
# L = z^dag Q z / 2 - Re(rho_b^* dphi)  ->  Q z = rho_b e0  (Newton check: Q00 = -k^2/K gives dphi = -K rho_b / k^2)
z = Q.LUsolve(sp.Matrix([rb, 0, 0]))
dphi = sp.simplify(z[0])
chi = (k ** 2 / (K * M)) / (1 + G * k ** 2 / (K * M)) + mu ** 2 / K
fluid = -(K * rb / k ** 2) * (w2 - rho * k ** 2 / chi) / (w2 - rho * k ** 2 / chi + K * rho)
res1 = sp.simplify(dphi - fluid)
disp = sp.solve(sp.Eq(sp.denom(sp.together(fluid)), 0), w2)
disp_ok = any(sp.simplify(d - rho * (k ** 2 / chi - K)) == 0 for d in disp)
Vk = 1 / chi - K / k ** 2
xpart = K ** 2 * rb * rho / (k ** 2 * (w2 - rho * Vk * k ** 2))
res1b = sp.simplify(fluid - (-K * rb / k ** 2) - xpart)
check("KA1", res1 == 0 and disp_ok and res1b == 0,
      f"dphi(record L2) - fluid form = {res1}; pole = rho(k^2/chi - K): {disp_ok}; non-Newtonian part "
      f"K^2 rho_b rho/(k^2(omega^2 - rho V k^2)) residual {res1b}")
OUT["A"] = dict(dphi_fluid=str(fluid), dphi_x=str(xpart))

# KA2 (static): (a) X15 S0-5 at mu = 0, M = 1, G = K L^2/2
L = sp.Symbol("L", positive=True)
stat = sp.simplify(fluid.subs(w2, 0))
x15 = -K * rb * (L ** 2 * k ** 2 + 2) / (L ** 2 * k ** 4)
r2a = sp.simplify(stat.subs({mu: 0, M: 1, G: K * L ** 2 / 2}) - x15)
# static, general: -K rho_b/(k^2 - K chi)
r2a2 = sp.simplify(stat - (-K * rb / (k ** 2 - K * chi)))
# P9, M = 1: k^2 - K chi = k^2 - mu^2 - 2/L^2 + O(k^-2)
den9 = sp.simplify((k ** 2 - K * chi).subs({M: 1, G: K * L ** 2 / 2}))
ser9 = sp.series(den9, k, sp.oo, 3).removeO()
r2c_sym = sp.limit(den9 - (k ** 2 - mu ** 2 - 2 / L ** 2), k, sp.oo)      # = 0: agreement through O(k^0)
# (b) A2 closed forms: perpendicular kernel and axis kernel (V constant)
a, p, q, kpar, x = sp.symbols("a p q k_par x", positive=True)
Ik = sp.integrate(1 / ((p + kpar ** 2) * (p + a ** 2 * kpar ** 2)), (kpar, -sp.oo, sp.oo)) / (2 * sp.pi)
Ik = sp.simplify(Ik)
Ik_ok = sp.simplify(Ik - 1 / (2 * p ** sp.Rational(3, 2) * (1 + a))) == 0
J1int = sp.integrate(sp.besselj(1, x) / x, (x, 0, sp.oo))
Amp, Vc, Mb = sp.symbols("A V M_b", positive=True)
g_perp = Amp / (2 * (1 + a)) / (2 * sp.pi) * J1int          # |g_perp| = A/(4 pi (1 + a)), A = K^2 M_b / V
g_stat = sp.simplify(g_perp.subs(a, 1).subs(Amp, K ** 2 * Mb / Vc))
gs_ok = sp.simplify(g_stat - (K / (4 * sp.pi)) * K * Mb / (2 * Vc)) == 0
hh = sp.simplify(g_stat.subs(Vc, K * L ** 2 / 2).subs(K, 4 * sp.pi * sp.Symbol("G_N", positive=True)))
hh_ok = sp.simplify(hh - sp.Symbol("G_N", positive=True) * Mb / L ** 2) == 0
Jax = sp.integrate(1 / ((x + q) * (x + a ** 2 * q)), (x, 0, sp.oo))
Jax_ok = all(abs(float(sp.Integral(1 / ((x + 1) * (x + av ** 2)), (x, 0, sp.oo)).evalf(30)) - float(sp.log(1 / av ** 2) / (1 - av ** 2))) < 1e-12
             for av in (sp.Rational(3, 10), sp.Rational(7, 10), sp.Rational(19, 20)))      # sympy returns a Meijer G; checked numerically at q = 1
check("KA2", r2a == 0 and r2a2 == 0 and r2c_sym == 0 and Ik_ok and J1int == 1 and gs_ok and hh_ok and Jax_ok,
      f"(a) omega = 0, mu = 0, M = 1, G = K L^2/2 equals X15 S0-5 U_N: residual {r2a}; static = -K rho_b/(k^2 - K chi): "
      f"{r2a2}; (c) P9 static denominator = k^2 - mu^2 - 2/L^2 + O(k^-2): residual {r2c_sym}; (b) perpendicular kernel "
      f"1/(2 k_perp^3 (1+a)) {Ik_ok}, int J1/x = {J1int}, Mach 0 gives G M_b/L^2: {hh_ok}; axis kernel {Jax_ok}")

# KA3 (X15 / CQ2 moving): rho -> 0 at fixed omega != 0 gives Newton for every mu; omega -> 0 first keeps the hedgehog
lim_move = sp.limit(fluid, rho, 0)
lim_stat = sp.limit(sp.limit(fluid, w2, 0), rho, 0)
ka3_move = sp.simplify(lim_move - (-K * rb / k ** 2)) == 0
ka3_stat = sp.simplify(lim_stat - (-K * rb / k ** 2)) != 0
check("KA3", ka3_move and ka3_stat,
      f"rho -> 0 at omega != 0: dphi = {sp.simplify(lim_move)} (Newton, mu_K symbolic: no hedgehog); omega -> 0 first: "
      f"{sp.simplify(lim_stat)} (hedgehog kept); limits do not commute")

# KA4 (pressureless limit, sign, drag) with the response used for numbers: delta rho = K rho_b rho/(rho V k^2 - SGN w^2)
u, v, T = sp.symbols("u v T", positive=True)
Mach = sp.Symbol("Mach", positive=True)
coef_par2 = 1 - SGN * Mach ** 2          # operator rho V (k_perp^2 + coef_par2 k_par^2) for delta rho
hyper = bool(sp.simplify(coef_par2.subs(Mach, 10)) < 0)
alpha_line = sp.simplify(Mb * K * rho / (SGN * u ** 2 - v ** 2))          # lambda(T) = alpha T, retarded, if hyperbolic
lim_alpha = sp.limit(alpha_line, v, 0)
target = 4 * sp.pi * sp.Symbol("G_N", positive=True) * Mb * rho / u ** 2
ka4_val = sp.simplify(lim_alpha.subs(K, 4 * sp.pi * sp.Symbol("G_N", positive=True)) - target) == 0
drag = sp.Symbol("G_N", positive=True) * lim_alpha.subs(K, 4 * sp.pi * sp.Symbol("G_N", positive=True)) * sp.Symbol("lnLambda")
drag_x15 = 4 * sp.pi * sp.Symbol("G_N", positive=True) * (sp.Symbol("G_N", positive=True) * Mb) * rho * sp.Symbol("lnLambda") / u ** 2
ka4_drag = sp.simplify(drag - drag_x15) == 0
check("KA4", hyper and ka4_val and ka4_drag,
      f"Mach 10: cone (hyperbolic) {hyper}, none upstream; lambda(T)/T = {alpha_line} -> {lim_alpha} as v -> 0 "
      f"(target +4 pi G M rho / u^2: {ka4_val}); drag on the source = X15 3c 4 pi G GM rho lnLambda / w^2: {ka4_drag}")
OUT["A"]["perp_subsonic"] = "2/(1 + sqrt(1 - Mach^2))"
OUT["A"]["perp_supersonic"] = str(sp.simplify(sp.re(2 / (1 - I * sp.sqrt(Mach ** 2 - 1)))))
OUT["A"]["axis_subsonic"] = "-ln(1 - Mach^2)/Mach^2"

# =============================================================================================== Part B (numbers)
P("=" * 100)
P("MVS1 Part B: numbers")
Gn = 6.67430e-11; cl = 2.99792458e8; AU = 1.495978707e11; PC = 3.0856775814913673e16; KPC = 1e3 * PC
MSUN = 1.98847e30; GMS = 1.32712440018e20; Kn = 4 * math.pi * Gn; YR = 3.15576e7
MS_ = GMS / Gn                     # the Sun, G M = GMS exactly
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
MU9 = 1e9 / (1e6 * PC) * MUF
FOOT = {"canonical": dict(a0=9.3603e-11, rho0=0.0447, rho0min=0.0055, Lfloor=21.68, xe={"Pal 4": 0.0923, "Pal 14": 0.1411, "NGC 2419": 0.1002},
                          ac15_L=(21.68, 24.0, 27.0)),
        "alt": dict(a0=1.1312e-10, rho0=0.0514, rho0min=0.0062, Lfloor=22.85, xe={"Pal 4": 0.0836, "Pal 14": 0.1276, "NGC 2419": 0.0908},
                    ac15_L=(22.85, 24.0, 24.60))}
RHO_UNIT = MSUN / PC ** 3
L24 = 24.0
PLAN = {"Earth": (1.0, 8.7e-15), "Mars": (1.524, 1.4e-15), "Saturn": (9.58, 7.0e-15)}
Q2_PARK = 5.2e-27; ALPHA2_LINE = 2.4e-7
USUN, USUN_B = 229.8e3, (220e3, 369e3)
UGC = (50e3, 100e3, 200e3, 300e3)
GC = {"Pal 4": dict(LV=1.838e4, rh=15.88, RGC=104.05, sN=0.97, s24=1.28), "Pal 14": dict(LV=1.156e4, rh=27.63, RGC=68.55, sN=0.56, s24=0.90),
      "NGC 2419": dict(LV=5.021e5, rh=19.76, RGC=95.93, sN=4.36, s24=5.54)}
UPS = 1.67; MB_MW = 6.0e10; A_H = 3.0 * KPC
T_AGE, T_ORB = 4.57e9 * YR, 230e6 * YR
STATIC = dict(G1={"canonical": 1.86e-34, "alt": 1.58e-34}, G2=8.1e-6, G3_Mars=0.173, G9=4.1e-14)
G2_BAND_LO = {"canonical": 0.1614, "alt": 0.1917}


def gammaL(Lpc):
    return Kn * (Lpc * PC) ** 2 / 2


def Vofk(kk, Lpc, mu_, Mfac=1.0):
    chi_ = kk ** 2 / (Kn * Mfac + gammaL(Lpc) * kk ** 2) + mu_ ** 2 / Kn
    return 1 / chi_ - Kn / kk ** 2


def vphase(rho_, kk, Lpc, mu_, Mfac=1.0):
    V = Vofk(kk, Lpc, mu_, Mfac)
    return math.sqrt(rho_ * V) if V > 0 else float("nan")       # nan = dust (Jeans) branch


# ---------------------------------------------------------------- KA5: KSC1's phase speeds on the Sun's own hedgehog
def rho_hedgehog(r, Lpc):
    return GMS / r / gammaL(Lpc)


ka5 = {}
for lab, r, mu_ in (("1AU_mu0", AU, 0.0), ("1AU_P9", AU, MU9), ("30AU_P9", 30 * AU, MU9)):
    ka5[lab] = vphase(rho_hedgehog(r, L24), 1 / r, L24, mu_)
ka5_ok = (abs(ka5["1AU_mu0"] / 29.8e3 - 1) < 0.1 and abs(ka5["1AU_P9"] / 1.8 - 1) < 0.1 and abs(ka5["30AU_P9"] / 0.32 - 1) < 0.1)
check("KA5", ka5_ok, f"v(1 AU, mu 0) {ka5['1AU_mu0']:.4g} m/s (29.8e3); v(1 AU, P9) {ka5['1AU_P9']:.4g} (1.8); "
      f"v(30 AU, P9) {ka5['30AU_P9']:.4g} (0.32); lines 10 %")
OUT["KA5"] = ka5

# ---------------------------------------------------------------- KA2(c) numeric: JDB1's G M mu^2 / 2
mup2 = MU9 ** 2 + 2 / (L24 * PC) ** 2
rM = 1.524 * AU
gx = GMS * (math.cos(math.sqrt(mup2) * rM) + math.sqrt(mup2) * rM * math.sin(math.sqrt(mup2) * rM) - 1) / rM ** 2
check("KA2c", abs(gx / 6.97e-8 - 1) < 0.01, f"static P9 (Case A) extra acceleration at Mars from -GM cos(mu' r)/r: {gx:.4e} m/s^2 "
      f"(JDB1 6.97e-8; line 1 %)")


# ---------------------------------------------------------------- KA6: AC15's core cap (mu_K = 0)
def cap_mass(Msrc, u_, rho_, Lpc, mu_):
    chi_inf = 1 / gammaL(Lpc) + mu_ ** 2 / Kn
    c2 = rho_ / chi_inf
    RA = 2 * Gn * Msrc / u_ ** 2
    rin = 2.0
    return 4 * math.pi * (u_ ** 2 / c2) * (rin ** 2 / 4 + rin ** 3 / 6) * rho_ * RA ** 3


ka6 = {"Earth": 0.0, "Mars": 0.0}
for f, p_ in FOOT.items():
    for Lp in p_["ac15_L"]:
        for V in (220e3, 369e3):
            m = cap_mass(MS_, V, p_["rho0"] * RHO_UNIT, Lp, 0.0)
            for pl in ka6:
                ka6[pl] = max(ka6[pl], Gn * m / (PLAN[pl][0] * AU) ** 2 / PLAN[pl][1])
r6e, r6m = ka6["Earth"] / 4.2e-4, ka6["Mars"] / 1.2e-3
check("KA6", 0.80 <= r6e <= 1.05 and 0.80 <= r6m <= 1.05,
      f"core cap alone, max over AC15's 12 cells: G1 Earth {ka6['Earth']:.3e} ({r6e:.3f} of 4.2e-4), G1 Mars {ka6['Mars']:.3e} "
      f"({r6m:.3f} of 1.2e-3); window [0.80, 1.05]")
OUT["KA6"] = ka6


# ---------------------------------------------------------------- C-CONE: cone quadrature vs 2/Mach^2 (abeam)
def cone_perp(Mach_, Lw=1e4, nT=2400, npsi=48, nphi=96):
    ce = 1 / math.sqrt(Mach_ ** 2 - 1)
    lT = np.linspace(math.log(1e-5), math.log(Lw), nT)
    Tg = np.exp(lT); dlT = lT[1] - lT[0]
    xg, wg = np.polynomial.legendre.leggauss(npsi)
    psi = 0.25 * math.pi * (xg + 1); wpsi = 0.25 * math.pi * wg
    phi = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi; dphi_ = 2 * math.pi / nphi
    tot = 0.0
    for i0 in range(0, nT, 200):
        Tc = Tg[i0:i0 + 200][:, None, None]
        r = ce * Tc * np.sin(psi)[None, :, None]
        dens = (ce ** 2 * Tc / (2 * math.pi)) * np.sin(psi)[None, :, None]      # rho r dr dphi -> this x dpsi dphi
        dx = 1.0 - r * np.cos(phi)[None, None, :]
        dy = -r * np.sin(phi)[None, None, :]
        d3 = (dx ** 2 + dy ** 2 + Tc ** 2) ** 1.5
        integ = (dens * dx / d3 * wpsi[None, :, None]).sum(axis=(1, 2)) * dphi_
        tot += float((integ * Tc[:, 0, 0]).sum() * dlT)
    return tot          # units: G = 1, K M_b / V = 1, s = 1; static hedgehog g_s = 1/2


cc = {}
for Mc in (2.0, 10.0):
    num = cone_perp(Mc)
    ref = (2 / Mc ** 2) * 0.5
    cc[Mc] = (num, ref, num / ref - 1)
check("C-CONE", all(abs(v_[2]) < 0.01 for v_ in cc.values()),
      "; ".join(f"Mach {m_:g}: quadrature {v_[0]:.6f}, closed form 2/Mach^2 x g_s {v_[1]:.6f}, rel {v_[2]:+.2e}" for m_, v_ in cc.items())
      + "; line 1 %")
OUT["C_CONE"] = {str(m_): list(v_) for m_, v_ in cc.items()}

# ---------------------------------------------------------------- Mach scan (closed forms, units of the static hedgehog)
P("-" * 100)
P("Mach scan: abeam and on-axis non-Newtonian acceleration / static hedgehog (V constant)")
scan = []
for Mc in (0.0, 0.3, 0.9, 0.99, 1.01, 2.0, 10.0, 1e2, 1e4, 1e6, 1e7):
    if Mc < 1:
        perp = 2 / (1 + math.sqrt(1 - Mc ** 2))
        axis = 1.0 if Mc == 0 else -math.log(1 - Mc ** 2) / Mc ** 2
        far = "elliptic: squashed hedgehog on both sides, no wake"
        cone = None
    else:
        perp = 2 / Mc ** 2
        axis = None
        cone = math.degrees(math.asin(1 / Mc))
        far = f"Mach cone half-angle {cone:.3g} deg downstream; nothing upstream; axis field ~ ln(L_w / s)"
    scan.append(dict(Mach=Mc, perp=perp, axis=axis, cone_deg=cone, far=far))
    P(f"  Mach {Mc:<8g} abeam {perp:.4g}   axis {('%.4g' % axis) if axis is not None else 'wake (line mass, ln L_w)':>24s}   {far}")
OUT["mach_scan"] = scan


# ---------------------------------------------------------------- the wake at a body (line mass behind the source)
def wake_field(Msrc, rho_, u_, v_, s, Rc, Lw, nth=181, nT=4000):
    """relative acceleration (body minus source) on a sphere of radius s from lambda(T) = alpha T on [Rc, Lw] behind.
    returns max |a_rel|, max |a_l2|, alpha.  SGN enters alpha (T1 twin)."""
    den = SGN * u_ ** 2 - (v_ ** 2 if v_ == v_ else 0.0)
    alpha_ = Kn * Msrc * rho_ / den
    th = np.linspace(0, math.pi, nth)
    Mach_ = u_ / v_ if (v_ == v_ and v_ > 0) else float("inf")
    cone = math.asin(1 / Mach_) if Mach_ > 1 else 0.0
    keep = np.abs(math.pi - th) > max(cone, 1e-3)
    lT = np.linspace(math.log(Rc), math.log(Lw), nT); Tg = np.exp(lT); dlT = lT[1] - lT[0]
    lam = alpha_ * Tg
    bx = s * np.sin(th)[:, None]; bz = s * np.cos(th)[:, None]
    dx = -bx; dz = -Tg[None, :] - bz
    d3 = (dx ** 2 + dz ** 2) ** 1.5
    ax = Gn * (lam[None, :] * dx / d3 * Tg[None, :]).sum(axis=1) * dlT
    az = Gn * (lam[None, :] * dz / d3 * Tg[None, :]).sum(axis=1) * dlT
    a_src_z = -Gn * alpha_ * math.log(Lw / Rc)
    rx, rz = ax, az - a_src_z
    mag = np.hypot(rx, rz)
    ar = rx * np.sin(th) + rz * np.cos(th); at = rx * np.cos(th) - rz * np.sin(th)
    c = np.cos(th); P2 = 0.5 * (3 * c ** 2 - 1); dP2 = -3 * c * np.sin(th)
    wts = np.sin(th) * keep
    c2r = 2.5 * TRAPZ(ar * P2 * wts, th)
    c2t = TRAPZ(at * dP2 * wts, th) / TRAPZ(dP2 ** 2 * np.sin(th), th)
    a2 = np.hypot(c2r * P2, c2t * dP2).max()
    return float(mag[keep].max()), float(a2), alpha_


def core_bound(Msrc, u_, rho_, Lpc, mu_, t):
    RA = 2 * Gn * Msrc / u_ ** 2
    cap = cap_mass(Msrc, u_, rho_, Lpc, mu_)
    sup = 4 * math.pi * Gn ** 2 * Msrc ** 2 * rho_ * t / u_ ** 3
    return dict(RA=RA, Rc=2 * RA, cap=cap, supply=sup, m=min(cap, sup))


def mw_phantom(Rkpc, a0):
    def gtot(R):
        gN = Gn * MB_MW * MSUN / (R + A_H) ** 2
        return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))
    R = Rkpc * KPC; h = 1e-4 * R
    div = ((R + h) ** 2 * gtot(R + h) - (R - h) ** 2 * gtot(R - h)) / (2 * h) / R ** 2 / Kn
    rhob = MB_MW * MSUN * A_H / (2 * math.pi * R * (R + A_H) ** 3)
    return div - rhob, gtot(R) / a0


ROWS = {}
CELLS = {}
for f, p_ in FOOT.items():
    P("=" * 100)
    P(f"[{f}] a0 {p_['a0']:.4e}; ambient at the Sun {p_['rho0']} Msun/pc^3 (box min {p_['rho0min']} beside); L* floor {p_['Lfloor']} pc")
    rho0 = p_["rho0"] * RHO_UNIT
    Lf = p_["Lfloor"]
    cell = {}
    # ----------------------------------------------------------------- phase speeds and Mach numbers (information)
    P("  phase speeds v(k = 1/s) and Mach numbers")
    tab = []
    for lab, s in (("1 AU", AU), ("1.524 AU", 1.524 * AU), ("9.58 AU", 9.58 * AU), ("30 AU", 30 * AU), ("20 kAU", 2e4 * AU), ("0.1 pc", 0.1 * PC)):
        for bg, rr in (("own hedgehog", rho_hedgehog(s, L24)), ("Galactic ambient", rho0)):
            for mlab, mu_ in (("mu0", 0.0), ("P9", MU9)):
                vv = vphase(rr, 1 / s, L24, mu_)
                speeds = dict(u_sun=USUN, u_orb=math.sqrt(GMS / s), u_wb_rel=math.sqrt(1.5 * GMS / s))
                mach = {kk_: (vv_ / vv if vv == vv else float("inf")) for kk_, vv_ in speeds.items()}
                tab.append(dict(s=lab, bg=bg, mu=mlab, v=vv, mach=mach))
                P(f"    {lab:9s} {bg:17s} {mlab:4s} v {('%.3e m/s' % vv) if vv == vv else 'dust branch':>14s}   "
                  f"Mach: Sun {mach['u_sun']:.3g}, orbit {mach['u_orb']:.3g}, WB relative {mach['u_wb_rel']:.3g}")
    OUT.setdefault("phase_speeds", {})[f] = tab
    # ----------------------------------------------------------------- Sun through the Milky Way clock (F-R3)
    sun = {}
    for ulab, u_ in (("229.8", USUN), ("220", USUN_B[0]), ("369", USUN_B[1])):
        for mlab, mu_ in (("free", 0.0), ("op", MU9)):
            vv = math.sqrt(rho0 / (1 / gammaL(L24) + mu_ ** 2 / Kn))      # ambient sound speed, k >> mu_K
            cb = core_bound(MS_, u_, rho0, L24, mu_, T_AGE)
            cb_orb = core_bound(MS_, u_, rho0, L24, mu_, T_ORB)
            Lw = u_ * T_ORB
            res = {}
            for pl, (dAU, line) in PLAN.items():
                s = dAU * AU
                mag, a2, alpha_ = wake_field(MS_, rho0, u_, vv, s, cb["Rc"], Lw)
                valid = GMS / (s * u_ ** 2)
                res[pl] = dict(s_AU=dAU, valid_ratio=valid, wake_rel=mag, wake_rel_over_line=mag / line,
                               wake_Qeff=a2 / s, core_mono_over_line=Gn * cb["m"] / s ** 2 / line,
                               core_l2_over_line=3 * Gn * cb["m"] * cb["Rc"] ** 2 / s ** 4 / line,
                               core_Qeff=3 * Gn * cb["m"] * cb["Rc"] ** 2 / s ** 5,
                               core_mono_over_line_230Myr=Gn * cb_orb["m"] / s ** 2 / line)
            # alpha2-equivalent at 1 AU
            s1 = AU
            mag1, a21, _ = wake_field(MS_, rho0, u_, vv, s1, cb["Rc"], Lw)
            norm = GMS / s1 ** 2 * (u_ / cl) ** 2
            res["alpha2_eq"] = dict(wake=a21 / norm, core=3 * Gn * cb["m"] * cb["Rc"] ** 2 / s1 ** 4 / norm,
                                    core_230Myr=3 * Gn * cb_orb["m"] * cb_orb["Rc"] ** 2 / s1 ** 4 / norm)
            res["core"] = cb; res["core_230Myr"] = cb_orb; res["v_ambient"] = vv; res["Mach"] = u_ / vv
            res["r_nl_AU"] = GMS / max(u_ ** 2, vv ** 2) / AU
            sun[(ulab, mlab)] = res
            P(f"  Sun F-R3 u {ulab} km/s, {mlab}: v_amb {vv:.3e} m/s, Mach {u_ / vv:.3e}, r_nl {res['r_nl_AU']:.3e} AU, "
              f"R_A {cb['RA'] / AU:.4f} AU; core cap {cb['cap']:.3e} kg, supply(4.57 Gyr) {cb['supply']:.3e} kg -> m {cb['m']:.3e} kg")
            for pl in PLAN:
                r_ = res[pl]
                P(f"      {pl:6s} validity {r_['valid_ratio']:.2e}; wake |a_rel| {r_['wake_rel']:.3e} m/s^2 = {r_['wake_rel_over_line']:.3e} "
                  f"of line; wake Q_eff {r_['wake_Qeff']:.3e} s^-2; core monopole {r_['core_mono_over_line']:.3e} of line "
                  f"(230 Myr {r_['core_mono_over_line_230Myr']:.3e}), core l>=2 {r_['core_l2_over_line']:.3e}; core Q_eff {r_['core_Qeff']:.3e}")
            P(f"      alpha2-eq at 1 AU: wake {res['alpha2_eq']['wake']:.3e}, core {res['alpha2_eq']['core']:.3e} "
              f"(230 Myr {res['alpha2_eq']['core_230Myr']:.3e}); line {ALPHA2_LINE}")
    # ----------------------------------------------------------------- F-own: planets' own wakes in the row's static background
    own = {}
    for pl, (dAU, line) in PLAN.items():
        s = dAU * AU
        Mp = {"Earth": 5.972e24, "Mars": 6.417e23, "Saturn": 5.683e26}[pl]
        uo = math.sqrt(GMS / s)
        rh = rho_hedgehog(s, L24)
        drag = 4 * math.pi * Gn ** 2 * Mp * rh / uo ** 2 * math.log(s / max(2 * Gn * Mp / uo ** 2, 6.4e6))
        own[pl] = dict(own_drag=drag, over_line=drag / line, RA_body_m=2 * Gn * Mp / uo ** 2,
                       valid_outside_body=Gn * Mp / ({"Earth": 6.371e6, "Mars": 3.39e6, "Saturn": 5.82e7}[pl] * uo ** 2))
        P(f"  F-own {pl}: own wake drag in the Sun's static hedgehog {drag:.3e} m/s^2 = {drag / line:.3e} of line; "
          f"validity at the body's surface {own[pl]['valid_outside_body']:.2e}")
    # ----------------------------------------------------------------- F-own, rule 2: moving bodies' own cores (D3)
    BOD = {"Earth": (1.0, 5.972e24, 6.371e6), "Mars": (1.524, 6.417e23, 3.39e6), "Jupiter": (5.203, 1.898e27, 6.99e7),
           "Saturn": (9.58, 5.683e26, 5.82e7)}
    fown = {}
    for mlab, mu_ in (("free", 0.0), ("op", MU9)):
        bodies = {}
        for b, (rAU, Mb_, Rb) in BOD.items():
            r_ = rAU * AU; ub = math.sqrt(GMS / r_); rh = rho_hedgehog(r_, L24)
            cb = core_bound(Mb_, ub, rh, L24, mu_, T_AGE)
            ext = cb["Rc"] > Rb
            m_ext = cb["m"] if ext else 0.0
            near = min((abs(rAU - PLAN[g][0]) * AU, g) for g in PLAN if g != b)
            bodies[b] = dict(u=ub, rho=rh, Mach=ub / math.sqrt(rh / (1 / gammaL(L24) + mu_ ** 2 / Kn)), RA=cb["RA"], exterior=ext,
                             m_core=cb["m"], cap=cb["cap"], supply=cb["supply"], nearest=near[1], d=near[0],
                             valid_at_nearest=Gn * Mb_ / (near[0] * ub ** 2),
                             mono_over_line=Gn * m_ext / near[0] ** 2 / PLAN[near[1]][1],
                             Qeff_at_Saturn=(Gn * m_ext / max(abs(rAU - 9.58) * AU, 1e9) ** 2) / (9.58 * AU) if b != "Saturn" else
                             Gn * m_ext / (9.58 * AU) ** 3)
        fown[mlab] = bodies
        worst = max(bodies.values(), key=lambda z_: z_["mono_over_line"])
        P(f"  F-own {mlab}: planets through the Sun's static hedgehog: " + "; ".join(
            f"{b} Mach {d_['Mach']:.3g}, R_A {d_['RA'] / 1e3:.3g} km, exterior core {d_['exterior']}, m {d_['m_core']:.2e} kg, "
            f"at {d_['nearest']} {d_['mono_over_line']:.2e} of line, Q_eff@Saturn {d_['Qeff_at_Saturn'] / Q2_PARK:.2e} of Park, "
            f"validity at {d_['nearest']} {d_['valid_at_nearest']:.1e}" for b, d_ in bodies.items()))
    # globular F-own: stars at sigma_obs through the cluster's own static phantom
    gown = {}
    for name in ("Pal 4", "Pal 14"):
        g = GC[name]; Mcl = UPS * g["LV"] * MSUN; rh_ = g["rh"] * PC
        boost2 = (g["s24"] / g["sN"]) ** 2 - 1
        rho_ph = boost2 * (Mcl / 2) / (4 / 3 * math.pi * rh_ ** 3)
        sig = {"Pal 4": 0.880e3, "Pal 14": 0.710e3}[name]
        for mlab, mu_ in (("free", 0.0), ("op", MU9)):
            c_ = math.sqrt(rho_ph / (1 / gammaL(L24) + mu_ ** 2 / Kn))
            cb = core_bound(0.5 * MSUN, sig, rho_ph, L24, mu_, T_AGE)
            frac = cb["m"] / (boost2 * 0.5 * MSUN)          # share of the cluster's phantom collected onto stellar cores
            gown[(name, mlab)] = dict(rho_ph=rho_ph, c=c_, Mach=sig / c_, m=cb["m"], frac=frac, valid_rh=Gn * 0.5 * MSUN / (rh_ * max(sig, c_) ** 2))
            P(f"  F-own GC {name} {mlab}: own phantom {rho_ph:.2e} kg/m^3, c {c_:.3g} m/s, star Mach {sig / c_:.3g}, star core {cb['m']:.2e} kg, "
              f"phantom share collected onto stars {frac:.2e}")
    # Milky Way F-own: stars at 229.8 km/s through its own clock
    cbmw = {mlab: core_bound(MS_, USUN, rho0, L24, mu_, T_AGE) for mlab, mu_ in (("free", 0.0), ("op", MU9))}
    mwown = {mlab: dict(m=cb_["m"], frac=cb_["m"] / MS_) for mlab, cb_ in cbmw.items()}
    P(f"  F-own MW: a 1 Msun star at 229.8 km/s through the Milky Way's clock collects {mwown['free']['frac']:.2e} (free) / "
      f"{mwown['op']['frac']:.2e} (op) of its mass in 4.57 Gyr")
    # ----------------------------------------------------------------- wide binary
    wb = {}
    s_wb = 2e4 * AU; Mtot = 1.5 * MSUN; Mst = 0.75 * MSUN
    for ulab, u_ in (("229.8", USUN), ("220", USUN_B[0]), ("369", USUN_B[1])):
        for mlab, mu_ in (("free", 0.0), ("op", MU9)):
            vv = math.sqrt(rho0 / (1 / gammaL(L24) + mu_ ** 2 / Kn))
            cb = core_bound(Mst, u_, rho0, L24, mu_, T_AGE)
            mag, a2, _ = wake_field(Mtot, rho0, u_, vv, s_wb, 2 * 2 * Gn * Mtot / u_ ** 2, u_ * T_ORB)
            gN = Gn * Mtot / s_wb ** 2
            wb[(ulab, mlab)] = dict(valid=Gn * Mtot / (s_wb * u_ ** 2), wake_gamma=mag / gN, core_gamma=cb["m"] / Mst,
                                    moving_gamma=mag / gN + cb["m"] / Mst, Mach=u_ / vv)
            P(f"  WB F-R3 u {ulab}, {mlab}: validity {wb[(ulab, mlab)]['valid']:.2e}; wake gamma_v - 1 {mag / gN:.3e}; "
              f"core (10 Gyr supply / star mass) {cb['m'] / Mst:.3e}; moving total {wb[(ulab, mlab)]['moving_gamma']:.3e} "
              f"(static 8.1e-6; band low edge {G2_BAND_LO[f]})")
    u_rel = math.sqrt(Gn * Mtot / s_wb)
    wb_own_valid = Gn * Mst / (s_wb * (u_rel / 2) ** 2)
    P(f"  WB F-own: relative orbit {u_rel:.1f} m/s; each star at {u_rel / 2:.1f} m/s through its partner's static configuration: "
      f"validity ratio G M_star / (s (u_rel/2)^2) = {wb_own_valid:.2f} (KSC1's 0.5 for the relative orbit)")
    # ----------------------------------------------------------------- outer globulars
    gcs = {}
    for name, g in GC.items():
        rph, xe = mw_phantom(g["RGC"], p_["a0"])
        Mcl = UPS * g["LV"] * MSUN; rh_ = g["rh"] * PC
        Mbr = (1 + 1 / xe) ** 2
        rows_u = {}
        for u_ in UGC:
            for mlab, mu_ in (("free", 0.0), ("op", MU9)):
                vs_ = [vphase(rph, 1 / rh_, L24, mu_, Mf) for Mf in (1.0, Mbr)]
                vs_ = [z_ for z_ in vs_ if z_ == z_]
                vv = max(vs_) if vs_ else float("nan")          # nan = dust branch
                mag, a2, _ = wake_field(Mcl, rph, u_, vv, rh_, 0.01 * rh_, u_ * T_ORB)
                gN = Gn * Mcl / rh_ ** 2
                star_core = core_bound(0.5 * MSUN, u_, rph, L24, mu_, T_AGE)
                rows_u[(int(u_ / 1e3), mlab)] = dict(v=vv, Mach=(u_ / vv if vv == vv else float("inf")), valid=Gn * Mcl / (rh_ * u_ ** 2),
                                                     moving_dev=mag / gN, star_core_frac=star_core["m"] / (0.5 * MSUN))
        dev_static = g["s24"] / g["sN"] - 1
        gcs[name] = dict(rho_amb=rph, x_e_here=xe, x_e_D10=p_["xe"][name], M=Mcl, rh_pc=g["rh"], static_dev_24pc=dev_static, cells=rows_u)
        worst = max(rows_u.values(), key=lambda z_: z_["moving_dev"])
        P(f"  GC {name:8s} ambient phantom {rph:.3e} kg/m^3 (x_e here {xe:.4f}, D10 {p_['xe'][name]}); M {Mcl / MSUN:.3e} Msun; "
          f"static sigma boost at 24 pc {dev_static:+.3f} (canonical D10); moving: max deviation {worst['moving_dev']:.3e}, "
          f"min Mach {min(z_['Mach'] for z_ in rows_u.values()):.3g}, max validity {max(z_['valid'] for z_ in rows_u.values()):.2e}, "
          f"star-core fraction <= {max(z_['star_core_frac'] for z_ in rows_u.values()):.2e}")
    ROWS[f] = dict(sun=sun, own=own, wb=wb, wb_own_valid=wb_own_valid, gc=gcs, fown=fown, gown=gown, mwown=mwown)

# =============================================================================================== words (section 7)
P("=" * 100)
ALL_KA = all(OUT["checks"][c]["ok"] for c in ("KA1", "KA2", "KA2c", "KA3", "KA4", "KA5", "KA6", "C-CONE"))
P(f"all known answers pass: {ALL_KA}")
ORDER = ["CHANGED BY MOTION", "STATIC ONLY, MOTION NOT TESTED", "ALREADY MOVING", "STATIC ONLY, UNCHANGED BY MOTION"]


def row_word(cells):
    for w_ in ORDER:
        if any(c_["word"] == w_ for c_ in cells.values()):
            return w_


WORDS = {}
for f in FOOT:
    R = ROWS[f]
    W = {}
    sunP = {u_: R["sun"][(u_, "op")] for u_ in ("229.8", "220", "369")}
    sunF = {u_: R["sun"][(u_, "free")] for u_ in ("229.8", "220", "369")}
    own_ok = all(R["own"][pl]["over_line"] < 1e-2 and R["own"][pl]["valid_outside_body"] <= 0.1 for pl in PLAN)
    own_fail = [pl for pl in PLAN if not (R["own"][pl]["over_line"] < 1e-2 and R["own"][pl]["valid_outside_body"] <= 0.1)]
    own_why = ("Sun at rest; planets' own wakes below 1e-2 of their lines" if own_ok else
               "Sun at rest; but " + ", ".join(f"{pl} (validity {R['own'][pl]['valid_outside_body']:.2f} at its surface: its own core, "
                                               f"R_A = {R['own'][pl]['RA_body_m'] / 1e3:.3g} km)" for pl in own_fail)
               + " moves through the hedgehog with a nonlinear core of its own (rule 3 needs <= 0.1)")

    # ---- G1: Q2 (Park), Q_eff at Saturn
    def g1_op(r):
        sat = r["Saturn"]
        if sat["valid_ratio"] > 0.1 or sat["core_Qeff"] > 1e-2 * Q2_PARK:
            return "STATIC ONLY, MOTION NOT TESTED", f"core Q_eff bound {sat['core_Qeff'] / Q2_PARK:.3e} of Park's line (> 1e-2)"
        mov = sat["wake_Qeff"] * np.array([0.5, 2.0])
        st = STATIC["G1"][f]
        changed = (mov.min() > 2 * st) or (mov.max() < st / 2) or (mov.max() + sat["core_Qeff"] > Q2_PARK)
        return ("CHANGED BY MOTION" if changed else "STATIC ONLY, UNCHANGED BY MOTION",
                f"moving Q_eff {sat['wake_Qeff']:.3e} s^-2 [x0.5, x2] + core <= {sat['core_Qeff']:.3e} against static {st:.3e}; "
                f"{(sat['wake_Qeff'] * 2 + sat['core_Qeff']) / Q2_PARK:.3e} of Park's line at most: the row's PASSES would not change")
    c = {}
    for mlab in ("free", "op"):
        B = R["fown"][mlab]
        vmax = max(d_["valid_at_nearest"] for d_ in B.values())
        q_ = sum(d_["Qeff_at_Saturn"] for d_ in B.values()) / Q2_PARK
        ok_ = vmax <= 0.1 and q_ <= 1e-2
        c[f"F-own x {mlab}"] = dict(word="STATIC ONLY, UNCHANGED BY MOTION" if ok_ else "STATIC ONLY, MOTION NOT TESTED",
                                    why=f"Sun at rest: Q2 is the static one; planets' own exterior cores (rule 2, monopole counted) give "
                                        f"Q_eff at Saturn <= {q_:.2e} of Park's line; validity at the nearest planet <= {vmax:.1e}")
    c["F-R3 x free"] = dict(word="ALREADY MOVING", why="MS3 (mu_K = 0, nonlinear): Cassini [1.6e-7, 0.063] of Park's line, PASS (moving Sun, scoped)")
    w0, why0 = g1_op(sunP["229.8"])
    frag = len({g1_op(sunP[u_])[0] for u_ in sunP}) > 1
    c["F-R3 x op"] = dict(word=w0, why=why0 + ("; FRAGILE (220 / 369 km/s differ)" if frag else ""))
    W["G1"] = c

    # ---- G2
    c = {}
    vown = R["wb_own_valid"]
    c["F-own x free"] = dict(word="STATIC ONLY, MOTION NOT TESTED",
                             why=f"each star moves through its partner's static configuration with validity ratio {vown:.2f} > 0.1 "
                                 f"(transonic at mu_K = 0, supersonic at op); the row's FAILS could move only if gamma_v - 1 rose x2e4 to the band")
    c["F-own x op"] = dict(c["F-own x free"])
    for mlab in ("free", "op"):
        wbv = R["wb"][("229.8", mlab)]
        ok_ = wbv["valid"] <= 0.1 and wbv["moving_gamma"] * 2 <= 1e-2 * G2_BAND_LO[f]
        c[f"F-R3 x {mlab}"] = dict(word="ALREADY MOVING" if ok_ else "STATIC ONLY, MOTION NOT TESTED",
                                   why=f"CQ2 V3S-MOVE (X15 linear; mu_K-free by KA3): gamma_r = 1; uncovered ambient wake + cores "
                                       f"{wbv['moving_gamma']:.2e} (x2 bracket) <= 1e-2 of the band edge; moving number replaces the static 8.1e-6")
    W["G2"] = c

    # ---- G3: PPN (V3W, X15 moving, mu_K-free) and the planetary anomaly
    c = {}
    for mlab in ("free", "op"):
        B = R["fown"][mlab]
        vmax = max(d_["valid_at_nearest"] for d_ in B.values())
        wst = max(B.values(), key=lambda z_: z_["mono_over_line"])
        ok_ = vmax <= 0.1 and wst["mono_over_line"] <= 1e-2
        c[f"F-own x {mlab}"] = dict(word="STATIC ONLY, UNCHANGED BY MOTION" if ok_ else "STATIC ONLY, MOTION NOT TESTED",
                                    why=f"Sun at rest; planets' own exterior cores (rule 2, monopole counted): worst {wst['mono_over_line']:.2e} of "
                                        f"{wst['nearest']}'s line; validity at the nearest planet <= {vmax:.1e}")
    c["F-R3 x free"] = dict(word="ALREADY MOVING", why="MS3: Mars [0, 0.617], Saturn [5.2e-6, 0.221], Earth [0, 0.040] of the lines; PPN gamma = 1 for a moving source (X15, G9P1)")

    def g3_op(r):
        worst = max(r[pl]["core_mono_over_line"] for pl in PLAN)
        worst2 = max(r[pl]["core_l2_over_line"] for pl in PLAN)
        if worst > 1e-2:
            return "STATIC ONLY, MOTION NOT TESTED", (f"core bound (monopole counted, record's grader) up to {worst:.3e} of a planet's line; "
                                                       f"l >= 2 only {worst2:.3e}; MS3's cap at op is {r['core']['cap'] / sunF['229.8']['core']['cap']:.3e} x its mu_K = 0 value")
        mov = max(r[pl]["wake_rel_over_line"] for pl in PLAN)
        return "CHANGED BY MOTION", f"wake {mov:.3e} of line"
    w0, why0 = g3_op(sunP["229.8"])
    frag = len({g3_op(sunP[u_])[0] for u_ in sunP}) > 1
    c["F-R3 x op"] = dict(word=w0, why=why0 + ("; FRAGILE" if frag else ""))
    W["G3"] = c

    # ---- G6
    c = {}
    for mlab in ("free", "op"):
        fr = max(R["gown"][(n_, mlab)]["frac"] for n_ in ("Pal 4", "Pal 14"))
        vv_ = max(R["gown"][(n_, mlab)]["valid_rh"] for n_ in ("Pal 4", "Pal 14"))
        mach_ = max(R["gown"][(n_, mlab)]["Mach"] for n_ in ("Pal 4", "Pal 14"))
        ok_ = fr <= 1e-2 and vv_ <= 0.1
        c[f"F-own x {mlab}"] = dict(word="STATIC ONLY, UNCHANGED BY MOTION" if ok_ else "STATIC ONLY, MOTION NOT TESTED",
                                    why=f"cluster at rest; stars at sigma through its own phantom (star Mach <= {mach_:.3g}) collect <= {fr:.2e} of "
                                        f"the phantom onto their own cores in 4.57 Gyr (rule 2 line 1e-2; a larger share redistributes the boost)")
    for mlab in ("free", "op"):
        words_u = set(); devs = []; vmax = 0.0
        stat_devs = [R["gc"][n_]["static_dev_24pc"] for n_ in ("Pal 4", "Pal 14")]
        for name in ("Pal 4", "Pal 14"):
            gg = R["gc"][name]
            for u_ in UGC:
                ce = gg["cells"][(int(u_ / 1e3), mlab)]
                vmax = max(vmax, ce["valid"])
                devs.append(ce["moving_dev"])
                ok_ = ce["valid"] <= 0.1 and ce["star_core_frac"] <= 1e-2
                if not ok_:
                    words_u.add("STATIC ONLY, MOTION NOT TESTED")
                elif max(ce["moving_dev"] * 2, 0) < min(stat_devs) / 2:
                    words_u.add("CHANGED BY MOTION")
                else:
                    words_u.add("STATIC ONLY, UNCHANGED BY MOTION")
        wd = row_word({i_: {"word": w_} for i_, w_ in enumerate(words_u)})
        c[f"F-R3 x {mlab}"] = dict(word=wd, why=f"sigma boost over Newton: static +{min(stat_devs):.2f} to +{max(stat_devs):.2f} at L* 24 pc "
                                                f"-> moving <= {2 * max(devs):.2e} (x2 bracket); validity <= {vmax:.1e}; the row's PASSES would not "
                                                f"change (Newton fits: D10 'No finite L* beats Newton'), but its L* floor no longer follows"
                                                + ("; FRAGILE over speeds" if len(words_u) > 1 else ""))
    W["G6"] = c

    # ---- G9
    c = {}
    for mlab in ("free", "op"):
        B = R["fown"][mlab]
        c[f"F-own x {mlab}"] = dict(word="STATIC ONLY, UNCHANGED BY MOTION",
                                    why="Sun at rest in the clock: w = 0, so the Sun's field has no preferred-frame term; Earth's core lies inside "
                                        f"the Earth (exterior {B['Earth']['exterior']}); the exterior cores of Jupiter and Saturn co-move with "
                                        "them and enter neither LLR's alpha1 nor the solar-spin alpha2 (argument, rule 3)")
    for mlab, src in (("free", sunF), ("op", sunP)):
        r = src["229.8"]["alpha2_eq"]
        tot = 2 * r["wake"] + r["core"]
        ok_ = tot <= 1e-2 * ALPHA2_LINE
        c[f"F-R3 x {mlab}"] = dict(word="ALREADY MOVING" if ok_ else "STATIC ONLY, MOTION NOT TESTED",
                                   why=f"X15 S0-5 / G9P1: alpha1 = alpha2 = 0 for a moving source, mu_K-free (KA3); uncovered: wake "
                                       f"{r['wake']:.2e} and core {r['core']:.2e} (230 Myr {r['core_230Myr']:.2e}) in alpha2-equivalent "
                                       f"at 1 AU, line {ALPHA2_LINE}")
    W["G9"] = c

    # ---- G12
    c = {}
    c["own = R3 x free"] = dict(word="STATIC ONLY, UNCHANGED BY MOTION" if R["mwown"]["free"]["frac"] <= 1e-2 else "STATIC ONLY, MOTION NOT TESTED",
                                why=f"stars at 229.8 km/s collect <= {R['mwown']['free']['frac']:.1e} of their mass as core charge (rule 2); the Milky Way's source is stationary in its own clock (axisymmetric disc; stars are test bodies); the rows "
                                    "(<= 27 kpc) lie inside its own R_3 (99.49 / 99.45 kpc); its motion through the cosmic clock acts outside R_3")
    c["own = R3 x op"] = dict(word="STATIC ONLY, UNCHANGED BY MOTION" if R["mwown"]["op"]["frac"] <= 1e-2 else "STATIC ONLY, MOTION NOT TESTED",
                              why=c["own = R3 x free"]["why"].replace(f"{R['mwown']['free']['frac']:.1e}", f"{R['mwown']['op']['frac']:.1e}"))
    W["G12"] = c

    WORDS[f] = {row: dict(word=row_word(cs) if ALL_KA else "NO VERDICT", cells=cs, beside="UNCHANGED BY RULE (rule-held reading)")
                for row, cs in W.items()}

for f in FOOT:
    P(f"[{f}] ROW WORDS")
    for row, d in WORDS[f].items():
        P(f"  {row:4s} {d['word']}")
        for cn, ce in d["cells"].items():
            P(f"        {cn:16s} {ce['word']:34s} {ce['why']}")
        P(f"        beside: {d['beside']}")

OUT["words"] = WORDS
OUT["rows"] = {f: dict(sun={f"{a_}|{b_}": v_ for (a_, b_), v_ in R["sun"].items()}, own=R["own"],
                       wb={f"{a_}|{b_}": v_ for (a_, b_), v_ in R["wb"].items()}, wb_own_valid=R["wb_own_valid"],
                       gc={n_: dict({k_: v_ for k_, v_ in g_.items() if k_ != "cells"},
                                    cells={f"{a_}|{b_}": v_ for (a_, b_), v_ in g_["cells"].items()}) for n_, g_ in R["gc"].items()})
               for f, R in ROWS.items()}
OUT["all_known_answers_pass"] = ALL_KA
if not ALL_KA:
    P("NO VERDICT: a known answer failed")
json.dump(OUT, open(sys.argv[1], "w"), indent=1, default=lambda o: None if (isinstance(o, float) and o != o) else str(o))
P("done")
