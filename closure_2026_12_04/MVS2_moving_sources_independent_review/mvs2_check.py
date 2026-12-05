#!/usr/bin/env python3
"""MVS2: independent checks of MVS1 (criteria FROZEN_CRITERIA.md, committed alone first).

Own code; mvs1.py is neither imported nor copied.
  C1 sympy: the record's L2 (KSC1 ksc1_symbolic.py L2rec, lines 112-113) as a real-space Lagrangian density, my own
     Euler-Lagrange equations, plane wave, compare with MVS1's fluid form.
  C2 abeam factor in real space: subsonic by the heterogeneous-ellipsoid force formula, supersonic by ring potentials
     (complete elliptic integrals) over the Mach cone.
  C3 Mach numbers in SI.   C4 wake: l = 2 closed form, and the max |a_rel| angular-grid diagnosis.
  C5 core arithmetic from each ingredient's source.   C6 hydrostatic-core estimate (no pass line).

  caffeinate -i nice -n 17 python3 -I -B mvs2_check.py OUT.json        MVS2_TWIN=C1|C2|C3|C4|C5 for the twins

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os, sys
import numpy as np
import sympy as sp
from scipy import integrate, special

TW = os.environ.get("MVS2_TWIN", "")
OUT = {"lane": "MVS2_moving_sources_independent_review", "twin": TW or None, "checks": {}, "numbers": {}}


def say(s=""):
    print(s, flush=True)


def check(name, ok, detail):
    OUT["checks"][name] = dict(ok=bool(ok), detail=detail)
    say(f"{name}: {'PASS' if ok else 'FAIL'} :: {detail}")


# ================================================================ C1: Euler-Lagrange from the record's L2
t, x = sp.symbols("t x", real=True)
K, G, M, rho, mu, k, w, A = sp.symbols("K G M rho mu k omega A", positive=True)
ph, sg, Pl = sp.Function("phi")(t, x), sp.Function("sigma")(t, x), sp.Function("P")(t, x)
rb = sp.Function("rho_b")(t, x)
musq = -mu ** 2 if TW == "C1" else mu ** 2                      # T-C1: sign of the mu_K^2 term flipped
Xi = ph - sp.diff(sg, t)                                         # dXi1 = dphi - d_t dsigma
D = sp.diff(Pl, x)                                               # dD = div dP (longitudinal)
Lag = (-sp.diff(ph, x) ** 2 / (2 * K) - Xi * D - rho * sp.diff(sg, x) ** 2 / 2 - K * M * Pl ** 2 / 2
       - G * D ** 2 / 2 + musq * Xi ** 2 / (2 * K) - rb * ph)
from sympy.calculus.euler import euler_equations
eqs = euler_equations(Lag, [ph, sg, Pl], [t, x])
a_ph, a_sg, a_P = sp.symbols("a_phi a_sigma a_P")
E = sp.exp(sp.I * (k * x - w * t))
subs = {ph: a_ph * E, sg: a_sg * E, Pl: a_P * E, rb: A * E}
lin = []
for e in eqs:
    ex = e.lhs - e.rhs
    ex = ex.subs(subs).doit()
    lin.append(sp.simplify(ex / E))
sol = sp.solve(lin, [a_ph, a_sg, a_P], dict=True)[0]
dphi = sp.simplify(sol[a_ph] / A)
chi = k ** 2 / (K * M + G * k ** 2) + mu ** 2 / K
fluid = -(K / k ** 2) * (w ** 2 - rho * k ** 2 / chi) / (w ** 2 - rho * k ** 2 / chi + K * rho)
res = sp.simplify(dphi - fluid)
pole = sp.solve(sp.denom(sp.together(dphi)), w)
pole_ok = any(sp.simplify(p_ ** 2 - rho * (k ** 2 / chi - K)) == 0 for p_ in pole)
newton = sp.simplify(sp.limit(dphi, rho, 0))                     # rho -> 0 at omega != 0
check("C1", res == 0 and pole_ok,
      f"my EL solution minus MVS1's fluid form = {res}; pole^2 = rho(k^2/chi - K): {pole_ok}; rho -> 0 at omega != 0: {newton}")
OUT["numbers"]["C1_dphi"] = str(dphi)

# ================================================================ SI constants and inputs
Gn = 6.67430e-11; c_l = 2.99792458e8; AU = 1.495978707e11; PC = 3.0856775814913673e16
MSUN = 1.98847e30; GMS = 1.32712440018e20; Kn = 4 * math.pi * Gn; YR = 3.15576e7
MU9 = 1e9 / (1e6 * PC)
FOOT = {"canonical": dict(rho=0.0447, rho_min=0.0055, line_park=5.2e-27, Q2s=1.86e-34),
        "alt": dict(rho=0.0514, rho_min=0.0062, line_park=5.2e-27, Q2s=1.58e-34)}
RHO_U = MSUN / PC ** 3
U = 229.8e3
T_AGE, T_ORB = 4.57e9 * YR, 230e6 * YR
MARS_LINE, MARS_AU = 1.4e-15, 1.524
ALPHA2_LINE = 2.4e-7
LPC = 24.0
if TW == "C3":
    LPC_used = 24.0e3                                            # T-C3: L* in kpc read as pc
else:
    LPC_used = 24.0


def gamL(Lpc):
    return Kn * (Lpc * PC) ** 2 / 2


def chi_inf(Lpc, mu_):
    return 1 / gamL(Lpc) + mu_ ** 2 / Kn


# barotropic part: k-dependence of chi
bt = {}
for lab, kk in (("1 AU", 1 / AU), ("100 AU", 1 / (100 * AU)), ("1 pc", 1 / PC)):
    for mlab, mu_ in (("mu0", 0.0), ("P9", MU9)):
        chik = kk ** 2 / (Kn * 1.0 + gamL(LPC) * kk ** 2) + mu_ ** 2 / Kn
        bt[f"{lab}|{mlab}"] = abs(chik / chi_inf(LPC, mu_) - 1)
say("C1 info: |chi(k)/chi(inf) - 1| (M = 1): " + "; ".join(f"{k_} {v_:.2e}" for k_, v_ in bt.items()))
OUT["numbers"]["chi_k_dependence"] = bt

# ================================================================ C2: abeam factor in real space
# units: G = 1, (source strength S / v^2) = 1, abeam distance b = 1; static hedgehog field = 1/2.


def abeam_subsonic(Mach):
    """heterogeneous ellipsoid rho(m^2), m^2 = r^2 + xi^2/c^2, rho = 1/(4 pi c m) (= 1/(4 pi sqrt(xi^2 + c^2 r^2))).
    Force at (1, 0, 0): g = 2 pi c * Int_0^inf rho(m^2(u)) du / ((1 + u) Delta(u)), Delta = (1+u) sqrt(c^2 + u)."""
    c = (1 - Mach) if TW == "C2" else math.sqrt(1 - Mach ** 2)        # T-C2
    f = lambda u: (1 / (4 * math.pi * c) * math.sqrt(1 + u)) / ((1 + u) * (1 + u) * math.sqrt(c ** 2 + u))
    val, err = integrate.quad(f, 0, np.inf, limit=400, epsabs=0, epsrel=1e-12)
    return 2 * math.pi * c * val


def ring_phi(a, b, z):
    """potential (G = 1) at cylindrical radius b, axial offset z, of a unit ring of radius a."""
    s2 = (a + b) ** 2 + z ** 2
    m = 4 * a * b / s2
    return -(2 / math.pi) * special.ellipk(m) / np.sqrt(s2)


def abeam_supersonic(Mach, Tmax=1e4, nT=6000, npsi=96, h=1e-4):
    """cone density 1/(2 pi sqrt(T^2 - b2 r^2)) inside r < T / sqrt(b2), T behind the source; r = T sin(psi)/sqrt(b2).
    mass element (T / b2) sin(psi) dpsi dT.  Radial field at (b = 1, z = 0) by central difference of ring potentials."""
    if TW == "C2":
        ce = 1 / Mach                                                  # T-C2: wrong cone half-width
    else:
        ce = 1 / math.sqrt(Mach ** 2 - 1)
    b2 = 1 / ce ** 2
    lT = np.linspace(math.log(1e-6), math.log(Tmax), nT)
    T = np.exp(lT); dl = lT[1] - lT[0]
    xg, wg = np.polynomial.legendre.leggauss(npsi)
    psi = 0.25 * math.pi * (xg + 1); wpsi = 0.25 * math.pi * wg
    TT, PP = np.meshgrid(T, psi, indexing="ij")
    rr = TT * np.sin(PP) / math.sqrt(b2)
    dm = (TT / b2) * np.sin(PP) * wpsi[None, :] * (TT * dl)          # dT = T dlnT
    gp = (ring_phi(rr, 1 + h, -TT) - ring_phi(rr, 1 - h, -TT)) / (2 * h)
    g = -(dm * gp).sum()                                               # radial component, positive = toward axis
    tail = (1 / b2) / Tmax                                             # line alpha T beyond Tmax, alpha = 1/b2: G alpha b/T
    return abs(g) + tail


c2 = {}
for Mc in (0.6,):
    c2[Mc] = (abeam_subsonic(Mc) / 0.5, 2 / (1 + math.sqrt(1 - Mc ** 2)))
for Mc in (3.0, 1.5):
    c2[Mc] = (abeam_supersonic(Mc) / 0.5, 2 / Mc ** 2)
ok2 = all(abs(c2[m][0] / c2[m][1] - 1) < 0.01 for m in (0.6, 3.0))
check("C2", ok2, "; ".join(f"Mach {m}: quadrature {v[0]:.6f} x static, closed form {v[1]:.6f}, rel {v[0] / v[1] - 1:+.2e}"
                           for m, v in c2.items()) + " (pass on Mach 0.6 and 3, 1 %; Mach 1.5 information)")
OUT["numbers"]["C2"] = {str(m): v for m, v in c2.items()}
# static sanity in the same units (Mach 0 in the ellipsoid formula must give 1/2)
say(f"   C2 sanity: Mach 0 ellipsoid formula -> {abeam_subsonic(0.0):.6f} (1/2 expected)")

# ================================================================ C3: Mach numbers in SI
c3 = {}
for f, p in FOOT.items():
    rho0 = p["rho"] * RHO_U
    for mlab, mu_ in (("mu0", 0.0), ("P9", MU9)):
        for Lp in (LPC_used, 25.0):
            v = math.sqrt(rho0 / chi_inf(Lp, mu_))
            c3[f"{f}|{mlab}|L{Lp:g}"] = dict(v=v, Mach=U / v)
v_hh = math.sqrt((GMS / AU / gamL(LPC_used)) * gamL(LPC_used))        # Sun's hedgehog, 1 AU, mu_K = 0 (high k): sqrt(GM/r)
tgt = {"canonical|mu0": 276, "alt|mu0": 257, "canonical|P9": 4.7e6, "alt|P9": 4.4e6}
ok3 = all(abs(c3[f"{k_}|L{LPC_used:g}"]["Mach"] / v_ - 1) < 0.01 for k_, v_ in tgt.items()) and abs(v_hh / 29.8e3 - 1) < 0.02
check("C3", ok3, "; ".join(f"{k_}: v {c3[k_]['v']:.4g} m/s, Mach {c3[k_]['Mach']:.4g}" for k_ in c3)
      + f"; KSC1 KA v(1 AU, hedgehog, mu 0) {v_hh:.4g} m/s")
OUT["numbers"]["C3"] = c3
ratio_op_free = chi_inf(LPC, MU9) / chi_inf(LPC, 0.0)

# ================================================================ C4: the wake
# Galactic rotation direction (l = 90, b = 0) -> ecliptic latitude
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
               [+0.4941094279, -0.4448296300, +0.7469822445],
               [-0.8676661490, -0.1980763734, +0.4559837762]])
e_eq = AG.T @ np.array([0.0, 1.0, 0.0])
eps = math.radians(23.4392911)
z_ecl = -e_eq[1] * math.sin(eps) + e_eq[2] * math.cos(eps)
beta_apex = math.degrees(math.asin(z_ecl))
incl = 7.0                                                         # largest planetary inclination (Mercury), degrees
th_min = math.radians(90 - beta_apex - incl)                       # angle from the upstream axis, planets' range
th_max = math.radians(90 + beta_apex + incl)
say(f"C4 info: wind (Galactic rotation) at ecliptic latitude {beta_apex:.2f} deg; planets' polar angle from the upstream "
    f"axis in [{math.degrees(th_min):.1f}, {math.degrees(th_max):.1f}] deg")
kmax = math.sqrt(7 / 3)                                            # max_theta sqrt(P2^2 + (dP2/dtheta)^2)


def Galpha(rho0, u_):
    uu = u_ / 1e3 if TW == "C4" else u_                              # T-C4: u in km/s
    return Gn * 4 * math.pi * GMS * rho0 / uu ** 2   # G alpha = 4 pi G (G M) rho / u^2


def line_rel_field(Ga, s, Rc, Lw, th, nT=20000):
    """relative acceleration (body at (s, th) minus the source) of the line lambda = alpha T on [Rc, Lw] along th = pi."""
    lT = np.linspace(math.log(Rc), math.log(Lw), nT); T = np.exp(lT); dl = lT[1] - lT[0]
    wgt = (Ga * T) * T * dl                                         # G lambda dT, dT = T dlnT
    az_src = -Ga * math.log(Lw / Rc)
    out = np.empty(len(th))
    for i0 in range(0, len(th), 50):                                # chunked: memory under 1.5 GB
        tc = th[i0:i0 + 50]
        bx = s * np.sin(tc)[:, None]; bz = s * np.cos(tc)[:, None]
        dx = -bx; dz = -T[None, :] - bz
        d3 = (dx ** 2 + dz ** 2) ** 1.5
        ax = (wgt[None, :] * dx / d3).sum(1); az = (wgt[None, :] * dz / d3).sum(1)
        out[i0:i0 + 50] = np.hypot(ax, az - az_src)
    return out


c4 = {}
for f, p in FOOT.items():
    rho0 = p["rho"] * RHO_U
    Ga = Galpha(rho0, U)
    Rc = 2 * 2 * GMS / U ** 2
    Lw = U * T_ORB
    s_sat, s_mars = 9.58 * AU, MARS_AU * AU
    Qeff = 1.25 * kmax * Ga / s_sat
    th_all = np.radians(np.linspace(0, 179, 180))                    # MVS1-like 1-degree grid, axis cell excluded
    th_fine = np.radians(np.linspace(0, 179.99, 18000))
    th_geo = np.linspace(th_min, th_max, 2000)
    m1 = line_rel_field(Ga, s_mars, Rc, Lw, th_all).max()
    mf = line_rel_field(Ga, s_mars, Rc, Lw, th_fine).max()
    mg = line_rel_field(Ga, s_mars, Rc, Lw, th_geo).max()
    c4[f] = dict(G_alpha=Ga, Qeff_closed=Qeff, Qeff_over_static=Qeff / p["Q2s"], Qeff_over_park=Qeff / p["line_park"],
                 axis_model_1deg=2 * Ga / math.radians(1.0), max_rel_1deg_grid=m1, max_rel_fine_grid=mf,
                 max_rel_planet_geometry=mg, mars_ratio_1deg=m1 / MARS_LINE, mars_ratio_geometry=mg / MARS_LINE,
                 alpha2_eq_closed=1.25 * kmax * Ga / (GMS / AU ** 2 * (U / c_l) ** 2))
tg4 = {"canonical": 8.5e-33, "alt": 9.8e-33}
ok4a = all(abs(c4[f]["Qeff_closed"] / tg4[f] - 1) < 0.05 for f in FOOT)
diag = all(abs(c4[f]["axis_model_1deg"] / {"canonical": 7.3e-19, "alt": 8.4e-19}[f] - 1) < 0.05
           and c4[f]["max_rel_1deg_grid"] / c4[f]["max_rel_planet_geometry"] > 3 for f in FOOT)
check("C4a", ok4a, "; ".join(f"{f}: G alpha {c4[f]['G_alpha']:.3e} m/s^2, Q_eff = (5/4) sqrt(7/3) G alpha / s_Saturn = "
                             f"{c4[f]['Qeff_closed']:.3e} s^-2 ({c4[f]['Qeff_over_static']:.0f} x static, "
                             f"{c4[f]['Qeff_over_park']:.2e} of Park)" for f in FOOT))
check("C4b", diag, "; ".join(f"{f}: 2 G alpha / 1 deg = {c4[f]['axis_model_1deg']:.3e}; max |a_rel| at Mars on a 1-deg grid "
                             f"{c4[f]['max_rel_1deg_grid']:.3e}, on a 0.01-deg grid {c4[f]['max_rel_fine_grid']:.3e}, over the "
                             f"planets' real geometry {c4[f]['max_rel_planet_geometry']:.3e} m/s^2 ({c4[f]['mars_ratio_geometry']:.2e} "
                             f"of Mars's line, against MVS1's {c4[f]['mars_ratio_1deg']:.2e})" for f in FOOT)
      + " (DIAGNOSED = PASS)")
OUT["numbers"]["C4"] = c4
OUT["numbers"]["beta_apex_deg"] = beta_apex

# ================================================================ C5: core arithmetic
def supply(GM, rho0, u_, tt):
    p_ = 2 if TW == "C5" else 3                                       # T-C5
    return 4 * math.pi * GM ** 2 * rho0 * tt / u_ ** p_              # Hoyle-Lyttleton: 4 pi (G M)^2 rho t / u^3


def cap(GM, rho0, u_, Lp, mu_):
    """AC15 grade.py:82, h = q / chi_inf: q <= chi_inf (GM/r + u^2/2) + rho0 inside r_in = 2 R_A
    -> 4 pi Mach^2 (r_in^2/4 + r_in^3/6) rho0 R_A^3, Mach^2 = u^2 chi_inf / rho0."""
    RA = 2 * GM / u_ ** 2
    return 4 * math.pi * (u_ ** 2 * chi_inf(Lp, mu_) / rho0) * (1.0 + 8.0 / 6.0) * rho0 * RA ** 3


# the cap from the Bernoulli bound by direct radial quadrature (second route for the cap's form)
def cap_quad(GM, rho0, u_, Lp, mu_):
    RA = 2 * GM / u_ ** 2; ch = chi_inf(Lp, mu_)
    f_ = lambda r: 4 * math.pi * r ** 2 * ch * (GM / r + u_ ** 2 / 2)
    return integrate.quad(f_, 0, 2 * RA, epsrel=1e-12)[0]


c5 = {}
for f, p in FOOT.items():
    rho0 = p["rho"] * RHO_U
    RA = 2 * GMS / U ** 2; Rc = 2 * RA
    sup = supply(GMS, rho0, U, T_AGE)
    capP9 = cap(GMS, rho0, U, LPC, MU9); cap0 = cap(GMS, rho0, U, LPC, 0.0)
    m = min(sup, capP9)
    sM = MARS_AU * AU
    mono = Gn * m / sM ** 2 / MARS_LINE
    l2 = 3 * Gn * m * Rc ** 2 / sM ** 4 / MARS_LINE
    a2eq = 3 * Gn * m * Rc ** 2 / AU ** 4 / (GMS / AU ** 2 * (U / c_l) ** 2) / ALPHA2_LINE
    # Jupiter's own core (F-own x op): the Sun's mu_K = 0 hedgehog at L* 24 pc as background, as MVS1 states
    GMJ = 1.26686534e17; rJ = 5.203 * AU; uJ = math.sqrt(GMS / rJ); rhoJ = GMS / rJ / gamL(LPC)
    mJ = min(supply(GMJ, rhoJ, uJ, T_AGE), cap(GMJ, rhoJ, uJ, LPC, MU9))
    dJM = (5.203 - MARS_AU) * AU
    c5[f] = dict(R_A_AU=RA / AU, supply=sup, cap_P9=capP9, cap_mu0=cap0, cap_quad_P9=cap_quad(GMS, rho0, U, LPC, MU9),
                 cap_ratio=capP9 / cap0, m=m, mono_mars=mono, l2_mars=l2, alpha2eq_over_line=a2eq,
                 jupiter_core=mJ, jupiter_mono_mars=Gn * mJ / dJM ** 2 / MARS_LINE,
                 jupiter_core_over_MJ=mJ / (GMJ / Gn))
tg5 = {"canonical": dict(supply=8.0e21, mono_mars=7.3e3, l2_mars=43, alpha2eq_over_line=380),
       "alt": dict(supply=9.2e21, mono_mars=8.4e3, l2_mars=49, alpha2eq_over_line=440)}
ok5 = (all(abs(c5[f][k_] / v_ - 1) < 0.03 for f in FOOT for k_, v_ in tg5[f].items())
       and abs(c5["canonical"]["cap_ratio"] / 2.9e8 - 1) < 0.03
       and abs(c5["canonical"]["jupiter_core"] / 2.0e19 - 1) < 0.03 and abs(c5["canonical"]["jupiter_mono_mars"] / 3.2 - 1) < 0.03
       and abs(c5["canonical"]["cap_quad_P9"] / c5["canonical"]["cap_P9"] - 1) < 1e-6)
check("C5", ok5, "; ".join(
    f"{f}: supply {c5[f]['supply']:.3e} kg, cap P9 {c5[f]['cap_P9']:.3e} (quadrature {c5[f]['cap_quad_P9']:.3e}), cap mu0 "
    f"{c5[f]['cap_mu0']:.3e}, ratio {c5[f]['cap_ratio']:.3e}; Mars monopole {c5[f]['mono_mars']:.3e}, l>=2 (lopsided at R_c) "
    f"{c5[f]['l2_mars']:.3g}, alpha2-eq {c5[f]['alpha2eq_over_line']:.3g} x line; Jupiter core {c5[f]['jupiter_core']:.3e} kg "
    f"({c5[f]['jupiter_core_over_MJ']:.1e} of M_J), {c5[f]['jupiter_mono_mars']:.3g} x Mars's line at 3.68 AU" for f in FOOT))
OUT["numbers"]["C5"] = c5

# ================================================================ C6: hydrostatic core (estimate, no pass line)
c6 = {}
for f, p in FOOT.items():
    for dlab, rhoS in (("Sun", p["rho"]), ("box_min", p["rho_min"])):
        rho0 = rhoS * RHO_U
        for tlab, tt in (("4.57Gyr", T_AGE), ("230Myr", T_ORB)):
            ch = chi_inf(LPC, MU9)
            m = min(supply(GMS, rho0, U, tt), cap(GMS, rho0, U, LPC, MU9))
            r_out = math.sqrt(3 * m / (2 * math.pi * ch * GMS))          # q = chi GM (1/r - 1/r_out)
            q_mid = ch * GMS / r_out
            P_core = q_mid ** 2 / (2 * ch)                                # at r_out / 2
            P_ram = rho0 * U ** 2
            delta = r_out ** 2 * math.sqrt(2 * P_ram / ch) / GMS         # depth where P_core = P_ram
            dm = 2 * math.pi * ch * GMS * delta ** 2                     # mass in the compressed skin
            sM = MARS_AU * AU
            l2_hydro = 3 * Gn * dm * r_out ** 2 / sM ** 4 / MARS_LINE    # skin fully lopsided, l >= 2 at Mars
            l2_lops = 3 * Gn * m * (4 * GMS / U ** 2) ** 2 / sM ** 4 / MARS_LINE
            tsc = r_out / math.sqrt(GMS / r_out)
            dMM = (m / tt) * YR / (GMS / Gn)
            a_ram = P_ram * math.pi * r_out ** 2 / (GMS / Gn)           # ram force on the core, passed to the Sun
            a_mom = (m / tt) * U / (GMS / Gn)                             # momentum of the accreted charge
            c6[f"{f}|{dlab}|{tlab}"] = dict(m=m, r_out_AU=r_out / AU, r_out_Rsun=r_out / 6.957e8, self_grav=m * Gn / GMS,
                                            P_ram_over_P_core=P_ram / P_core, skin_over_r=delta / r_out, skin_mass_frac=dm / m,
                                            l2_mars_hydrostatic=l2_hydro, l2_mars_lopsided_Rc=l2_lops, t_sound_hr=tsc / 3600,
                                            dM_over_M_per_yr=dMM, drag_ram_over_mars_line=a_ram / MARS_LINE,
                                            drag_accretion_over_mars_line=a_mom / MARS_LINE)
for f in FOOT:
    rho0 = FOOT[f]["rho"] * RHO_U
    Ga = c4[f]["G_alpha"]
    c6[f"{f}|wake_geometry_mars"] = c4[f]["mars_ratio_geometry"]
    # collisionless lower bracket: no capture; the ambient focused inside Mars's orbit, uniform -> harmonic field
    m_amb = 4 / 3 * math.pi * (MARS_AU * AU) ** 3 * rho0 * (1 + GMS / (MARS_AU * AU * U ** 2))
    c6[f"{f}|ambient_inside_mars_over_line"] = Gn * m_amb / (MARS_AU * AU) ** 2 / MARS_LINE
for k_, v_ in c6.items():
    say(f"C6 {k_}: " + (", ".join(f"{a}={b:.3g}" for a, b in v_.items()) if isinstance(v_, dict) else f"{v_:.3g}"))
OUT["numbers"]["C6"] = c6

core_checks = ("C1", "C2", "C3", "C4a", "C4b", "C5")
OUT["all_pass"] = all(OUT["checks"][c]["ok"] for c in core_checks)
say(f"all checks pass: {OUT['all_pass']}")
json.dump(OUT, open(sys.argv[1], "w"), indent=1, default=str)
say("done")
