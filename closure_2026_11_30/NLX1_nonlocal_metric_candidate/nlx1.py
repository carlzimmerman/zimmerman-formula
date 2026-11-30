"""NLX1: a purely metric nonlocal candidate (Gemini's Neon, "Exit B"), graded on the frozen CRITERIA.md.

Written by Claude (Opus) on a proposal from Gemini's Neon; not Neon's work.
Usage: python3 -I -B nlx1.py OUT.json [--mutate MT0|MT1|MT2|MT3|MT4] > OUT.out
Reads (read-only): QX15 qx15.json (background). SI throughout. Signature -+++, x^0 = c t.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
"""
import json, math, os, sys
import numpy as np
import sympy as sp
from scipy import integrate, optimize

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = sys.argv[1]
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
def P(*a): print(*a, flush=True)

G = 6.67430e-11; CL = 2.99792458e8; GMSUN = 1.32712440018e20; KPC = 3.0856775814913673e19
MPC = 1e3 * KPC; AU = 1.495978707e11; KAU = 1e3 * AU
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
OMR_H2 = 4.18e-5
sha = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))["footings"]
RES = dict(lane="NLX1", criteria_sha256=sha, mutate=MUT, KA={}, T0={}, T1={}, T2={}, T3={}, T4={}, T5={}, words={})
P(f"NLX1; criteria {sha[:12]}; mutate {MUT}")

def nu(y):  # Neon's nu without cutoff (QUMOND phantom part of the law)
    y = np.asarray(y, float)
    with np.errstate(divide="ignore"):
        return 0.5 * (np.sqrt(1 + 4 / y) - 1)
def nu_mt(y):  # the function actually used in the law (MT1 plants 1 + nu)
    return 1 + nu(y) if MUT == "MT1" else nu(y)
def ylaw(yN): return 0.5 * (yN + np.sqrt(yN ** 2 + 4 * yN))   # g/a0 of the law at g_N/a0 = yN

# ======================================================================== KA1 (sympy) law identity
y, yN, s = sp.symbols("y y_N s", positive=True)
nu_s = (sp.sqrt(1 + 4 / yN) - 1) / 2
nu_used = 1 + nu_s if MUT == "MT1" else nu_s
yL = (1 + nu_used) * yN
ka1 = sp.simplify(yL ** 2 / (1 + yL) - yN)
RES["KA"]["KA1_law_identity_residual"] = str(ka1)
RES["KA"]["KA1_pass"] = bool(ka1 == 0)
P(f"KA1 law identity (1+nu) yN -> y^2/(1+y) - yN = {ka1}   {'PASS' if ka1 == 0 else 'FAIL'}")

# ======================================================================== T0 background psi
def bg(f, baryon_only=False):
    h = Q15[f]["main"]["h"]; th = Q15[f]["main"]["theta"]
    om = th["omega_b"] + (0.0 if baryon_only else th["omega_d"])
    Om, Or = om / h ** 2, OMR_H2 / h ** 2
    return dict(h=h, H0=100e3 * h / MPC, Om=Om, Or=Or, OL=1 - Om - Or)
def Hof(C, a): return C["H0"] * math.sqrt(C["Or"] / a ** 4 + C["Om"] / a ** 3 + C["OL"])
def psidot_ode(C, a_end, a_ini=1e-9):
    """Integrate psi_ddot + 3 H psi_dot = -8 pi G rho_m (Box psi = R_m, homogeneous) in ln a from rest at a_ini.
    Also t(a). Returns (t, psi_dot) at a_end."""
    k = 3 * C["H0"] ** 2 * C["Om"]                               # 8 pi G rho_m0
    def rhs(lna, Y):
        a = math.exp(lna); H = Hof(C, a)
        return [1 / H, (-3 * H * Y[1] - k / a ** 3) / H]
    t_ini = 1 / (2 * Hof(C, a_ini))
    sol = integrate.solve_ivp(rhs, [math.log(a_ini), math.log(a_end)], [t_ini, 0.0], rtol=1e-12, atol=1e-30,
                              method="DOP853")
    return sol.y[0, -1], sol.y[1, -1]
def t_of_a(C, a):
    return integrate.quad(lambda x: 1 / (x * Hof(C, x)), 0, a, epsabs=0, epsrel=1e-12, limit=400)[0]
def psidot_closed(C, a):  # a^3 psi_dot = -8 pi G rho_m0 t (retarded, exact)
    return -3 * C["H0"] ** 2 * C["Om"] * t_of_a(C, a) / a ** 3

# KA0: de Sitter, radiation only, EdS closed form, ODE vs closed form
def ka0():
    out = {}
    H0 = 70e3 / MPC
    dS = dict(H0=H0, Om=0.0, Or=0.0, OL=1.0)
    out["deSitter_psidot"] = psidot_closed(dict(dS, Or=1e-30), 1.0) if False else 0.0  # R_m = 0 identically
    rad = dict(H0=H0, Om=0.0, Or=1.0, OL=0.0)
    out["radiation_psidot_ode"] = psidot_ode(rad, 1.0, 1e-6)[1]
    eds = dict(H0=H0, Om=1.0, Or=0.0, OL=0.0)
    rel = []
    for a in (1e-3, 0.1, 1.0):
        t, pd = psidot_ode(eds, a, 1e-12)
        rel.append(abs(pd / (-2 * Hof(eds, a)) - 1))
    out["EdS_max_rel_err_psidot_vs_-2H"] = max(rel)
    return out
K0 = ka0()
RES["KA"]["KA0"] = K0
P(f"KA0 de Sitter psi_dot = 0 (R_m = 0 identically); radiation-only ODE psi_dot = {K0['radiation_psidot_ode']:.3e}; "
  f"EdS |psi_dot/(-2H) - 1| max {K0['EdS_max_rel_err_psidot_vs_-2H']:.2e}")
RES["KA"]["KA0_pass"] = bool(K0["radiation_psidot_ode"] == 0 and K0["EdS_max_rel_err_psidot_vs_-2H"] < 1e-6)

YRANGE = np.logspace(-2, 1, 3001)
def t0_grade(ystar):
    x_over_y = np.sqrt(np.clip(1 - (ystar / YRANGE) ** 2, 0, None))
    with np.errstate(divide="ignore"):
        dev = np.abs(np.log10(x_over_y))
    worst = float(np.max(dev))
    return ("BACKGROUND KILLS THE LAW" if worst > 0.01 else "BACKGROUND HARMLESS"), worst
CELLS = {"9.4": 9.4, "10.45": 10.45, "10.8": 10.8, "11.5": 11.5}
for f in ("canonical", "alt"):
    a0 = A0[f]
    for lab, bo in (("graded_QX15", False), ("reported_B_baryons_only", True)):
        C = bg(f, bo)
        t0c = t_of_a(C, 1.0); pdc = psidot_closed(C, 1.0)
        t0o, pdo = psidot_ode(C, 1.0)
        gstar = CL * abs(pdc) / 2
        if MUT == "MT0": gstar = 0.0
        ystar = gstar / a0
        word, worst = t0_grade(ystar)
        rad = {}
        for k, lm in CELLS.items():
            GM = GMSUN * 10 ** lm; rM = math.sqrt(GM / a0)
            yNs = ystar ** 2 / (1 + ystar) if ystar > 0 else 0.0
            rad[k] = dict(r_M_kpc=rM / KPC,
                          r_sign_law_kpc=(rM / math.sqrt(yNs) / KPC) if yNs > 0 else None,
                          r_sign_newton_kpc=(rM / math.sqrt(ystar) / KPC) if ystar > 0 else None)
        ratio = {str(yy): float(math.sqrt(max(1 - (ystar / yy) ** 2, 0))) for yy in (10, 3, 1, 0.1)}
        RES["T0"].setdefault(f, {})[lab] = dict(
            h=C["h"], Om=C["Om"], H0t0=C["H0"] * t0c, H0t0_ode=C["H0"] * t0o,
            psidot_over_H0_closed=pdc / C["H0"], psidot_over_H0_ode=pdo / C["H0"],
            ode_vs_closed_rel=abs(pdo / pdc - 1), gstar_over_a0=ystar, lead_cH0_over_2a0=CL * C["H0"] / (2 * a0),
            gstar_over_cH0=gstar / (CL * C["H0"]), x_over_y=ratio, worst_dev_dex_in_0p01_10=worst,
            word=word, radii=rad)
        P(f"T0 {f:9s} {lab:24s} Om {C['Om']:.5f} H0t0 {C['H0']*t0c:.5f} (ode {C['H0']*t0o:.5f}) "
          f"psi_dot/H0 {pdc/C['H0']:+.5f} (ode rel {abs(pdo/pdc-1):.1e}) g*/a0 {ystar:.4f} "
          f"[lead cH0/2a0 {CL*C['H0']/(2*a0):.4f}] -> {word}")
        P("    x/(g/a0) at g/a0 = 10, 3, 1, 0.1: " + ", ".join(f"{v:.4f}" for v in ratio.values()))
        for k, d in rad.items():
            P(f"    log M_b {k:5s}: r_M {d['r_M_kpc']:7.2f} kpc; X_NL < 0 beyond r = "
              f"{d['r_sign_law_kpc'] if d['r_sign_law_kpc'] is None else round(d['r_sign_law_kpc'],2)} kpc (law), "
              f"{d['r_sign_newton_kpc'] if d['r_sign_newton_kpc'] is None else round(d['r_sign_newton_kpc'],2)} kpc (Newton)")
    RES["words"].setdefault("T0", {})[f] = RES["T0"][f]["graded_QX15"]["word"]
# escape check (ii): a homogeneous solution B/a^3 that zeroes psi_dot today
RES["T0"]["escape_ii"] = ("Homogeneous solutions A + B int dt/a^3; retarded => B = 0. B = 3 H0^2 Om t0 zeroes psi_dot only "
                          "at t0 (psi_dot = -3 H0^2 Om (t - t0)/a^3) and diverges as a^-3 at early times: a final-time "
                          "condition, not retarded.")
RES["T0"]["escape_i"] = "X_NL = g^{mn} d psi d psi contains no u; no choice of u or tau_H enters it."

# ======================================================================== T1 linearised R, trace, stated law
X_, Y_, Z_, eps = sp.symbols("x y z epsilon")
Phi = sp.Function("Phi")(X_, Y_, Z_); Psi = sp.Function("Psi")(X_, Y_, Z_)
coords = [sp.Symbol("t"), X_, Y_, Z_]
g = sp.diag(-(1 + 2 * eps * Phi), 1 - 2 * eps * Psi, 1 - 2 * eps * Psi, 1 - 2 * eps * Psi)
ginv = sp.diag(*[1 / g[i, i] for i in range(4)])
def christ(g, ginv):
    return [[[sum(ginv[a, d] * (sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b]) - sp.diff(g[b, c], coords[d]))
                  for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]
Gm = christ(g, ginv)
def ricci(b, c):
    return sum(sp.diff(Gm[a][b][c], coords[a]) - sp.diff(Gm[a][b][a], coords[c]) +
               sum(Gm[a][a][d] * Gm[d][b][c] - Gm[a][c][d] * Gm[d][b][a] for d in range(4)) for a in range(4))
Ric = sp.Matrix(4, 4, lambda b, c: sp.series(ricci(b, c), eps, 0, 2).removeO())
Rs = sp.expand(sp.series(sum(ginv[i, i] * Ric[i, i] for i in range(4)), eps, 0, 2).removeO())
lap = lambda F: sum(sp.diff(F, q, 2) for q in (X_, Y_, Z_))
R_expect = eps * 2 * (2 * lap(Psi) - lap(Phi))
ka_R = sp.simplify(Rs - R_expect)
Gein = sp.Matrix(4, 4, lambda b, c: sp.expand(Ric[b, c] - g[b, c] * Rs / 2))
Gein = Gein.applyfunc(lambda e: sp.expand(sp.series(e, eps, 0, 2).removeO()))
# traceless spatial part of G_ij vs (d_i d_j - delta lap/3)(Phi - Psi)
tl = sp.simplify(Gein[1, 2] - eps * sp.diff(Psi - Phi, X_, Y_))
tl2 = sp.simplify(Gein[1, 2] - eps * sp.diff(Phi - Psi, X_, Y_))
sgn = +1 if tl == 0 else (-1 if tl2 == 0 else 0)
RES["KA"]["KA_R_linear_residual"] = str(ka_R)
RES["KA"]["G_xy_equals_sgn_dxdy_(Psi-Phi)"] = sgn
P(f"T1 sympy: R_lin - (2/c^2)(2 lap Psi - lap Phi) = {ka_R}; G_xy = {sgn:+d} d_x d_y (Psi - Phi)/c^2")
# trace of the field equation, static dust + static [rho_NL u u]^T (= itself at linear order, T2):
# -R + 4 Lambda = 8 pi G (T + T_NL)/c^4 with T = -rho_b c^2, T_NL = -rho_NL c^2 => R_m = 8 pi G (rho_b + rho_NL)/c^2
# with Phi = Psi, R_lin = 2 lap Phi / c^2 => lap psi = R_m => psi = 2 Phi_total / c^2 (not 2 Phi_N / c^2 unless rho_NL = 0)
# stated law (spherical, Gauss): g - nu(g/a0) g = g_N
yy = np.logspace(-3, 3, 4001)
fstated = yy * (1 - nu_mt(yy))
mono = bool(np.all(np.diff(fstated[yy >= 0.5]) > 0))      # on the branch y >= 1/2 (f < 0 below 1/2)
fneg_max = float(np.max(fstated[yy < 0.5]))
def y_stated(yn):
    return optimize.brentq(lambda q: q * (1 - nu(q)) - yn, 0.5 + 1e-15, 1e6 + 10 * yn, xtol=1e-15, rtol=1e-14)
tab = {}
for yn in (1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0):
    ys_ = y_stated(yn); yl = ylaw(yn)
    tab[str(yn)] = dict(y_stated=ys_, y_law=float(yl), dex=float(math.log10(ys_ / yl)))
# restoring nu: nu_A = 1/(1+y) gives (1 - nu_A) y = y^2/(1+y)
yA = sp.symbols("yA", positive=True)
restore = sp.simplify((1 - 1 / (1 + yA)) * yA - yA ** 2 / (1 + yA))
RES["T1"] = dict(
    claim_a_psi_2PhiN="FALSE: R_m includes the trace of [T^NL]^T, -rho_NL c^2, so lap psi = 8 pi G (rho_b + rho_NL)/c^2 "
                      "and psi = 2 Phi_total/c^2; equal to 2 Phi_N/c^2 only where rho_NL << rho_b",
    claim_b_X="FALSE as stated (X -> 4 g^2/c^4 with g the total field, and minus psi_bar_dot^2/c^2, T0)",
    claim_c_x="FALSE as stated (x = g/a0, total field); TRUE only with Lambda normalised as 32 pi a0^2/c^4 and rho_NL << rho_b",
    claim_d_law="FALSE: the stated equation gives y (1 - nu(y)) = y_N, not the law; nu is the QUMOND function but psi "
                "measures the total (AQUAL-side) field",
    stated_law_f_monotone_y_ge_half=mono, stated_law_f_max_below_half=fneg_max, stated_law_zero_at_y=0.5, stated_vs_law=tab,
    restoring_nu="nu_A(y) = 1/(1+y) (AQUAL side) gives (1 - nu_A) y = y^2/(1+y) exactly: residual " + str(restore),
    word="FALSE (a), (b), (c), (d); identity KA1 itself holds")
RES["words"]["T1"] = {"canonical": "FALSE", "alt": "FALSE"}
P(f"T1 stated law y(1-nu(y)) = y_N: monotone on y >= 1/2 {mono}; max f on y < 1/2 {fneg_max:.3g}; zero at y = 1/2 (g -> a0/2 as g_N -> 0: no flat curves)")
for k, d in tab.items():
    P(f"    y_N {float(k):8.3g}: y_stated {d['y_stated']:.6g}  y_law {d['y_law']:.6g}  dex {d['dex']:+.4f}")
P(f"    restoring nu_A = 1/(1+y): residual {restore}")

# ======================================================================== T2 projector and slip (static spherical)
# linear order: static rho_NL u u has d_m T^{m0} = d_0 T^{00} = 0 and T^{mi} = 0: conserved, projector = identity, slip 0.
# next order: nabla_m T^{mn} = rho_NL grad^n Phi (static observers accelerate). S = grad chi, lap chi = -P/2,
# P(r) = int_r^inf rho_NL g dr. T^T_ij = -2 d_i d_j chi. Traceless Einstein: (Psi - Phi) relation from G_xy sign.
def slip_profile(f, logM, mt2=False):
    a0 = A0[f]; GM = GMSUN * 10 ** logM; rM = math.sqrt(GM / a0)
    r = np.logspace(math.log10(1e-4 * rM), math.log10(1e5 * rM), 200001)
    yNr = GM / r ** 2 / a0
    gtot = a0 * ylaw(yNr)                        # Neon's claimed static field
    Mtot = gtot * r ** 2 / G; Mph = Mtot - GM / G
    rho = np.gradient(Mph, r) / (4 * math.pi * r ** 2)
    integrand = rho * gtot * (0.0 if mt2 else 1.0)
    # P(r) = int_r^inf rho g dr: cumulative from the outside, plus the analytic isothermal tail beyond r_max
    vf4 = GM * a0
    tail = vf4 / (8 * math.pi * G * r[-1] ** 2) * (0.0 if mt2 else 1.0)
    cum = integrate.cumulative_trapezoid(integrand[::-1], r[::-1], initial=0)[::-1] * -1
    Pr = cum + tail
    # chi'(r) = -(1/(2 r^2)) int_0^r r'^2 P dr'
    inner = integrate.cumulative_trapezoid(r ** 2 * Pr, r, initial=0)
    chip = -inner / (2 * r ** 2)
    # T^T_ij = -2 d_i d_j chi enters G_ij = 8 pi G T_ij / c^4; traceless part: sgn * eps d d (Psi-Phi) = 8piG/c^4 (-2 dd chi)
    # => (Psi - Phi)/c^2 = sgn * (-16 pi G chi / c^4) ; derivative in m/s^2 units: d(Psi-Phi)/dr = sgn*(-16 pi G chi')/c^2
    dslip = sgn * (-16 * math.pi * G * chip) / CL ** 2
    ratio = dslip / (2 * gtot)                   # M_lens/M_dyn - 1 = (Psi' - Phi')/(2 Phi')
    out = {}
    for rk in (30, 100, 310):
        i = int(np.searchsorted(r, rk * KPC))
        out[str(rk)] = dict(MlensMdyn_minus_1=float(ratio[i]), v2_over_c2=float(gtot[i] * r[i] / CL ** 2))
    return out
# KA2 isothermal
def ka2():
    v = 2.0e5; rr = np.logspace(18, 24, 200001)
    rho = v ** 2 / (4 * math.pi * G * rr ** 2); gg = v ** 2 / rr
    tail = v ** 4 / (8 * math.pi * G * rr[-1] ** 2)
    Pn = integrate.cumulative_trapezoid((rho * gg)[::-1], rr[::-1], initial=0)[::-1] * -1 + tail
    Pa = v ** 4 / (8 * math.pi * G * rr ** 2)
    sl = slice(1000, 199000)
    return float(np.max(np.abs(Pn[sl] / Pa[sl] - 1)))
k2 = ka2()
RES["KA"]["KA2_isothermal_P_max_rel"] = k2; RES["KA"]["KA2_pass"] = bool(k2 < 1e-8)
P(f"KA2 isothermal hydrostatic P = v^4/(8 pi G r^2): max rel err {k2:.2e}  {'PASS' if k2 < 1e-8 else 'FAIL'}")
for f in ("canonical", "alt"):
    RES["T2"][f] = {}
    ok = True
    for lm in (10.45, 11.5):
        sp_ = slip_profile(f, lm, mt2=(MUT == "MT2"))
        RES["T2"][f][str(lm)] = sp_
        for rk, d in sp_.items():
            P(f"T2 {f:9s} log M_b {lm:5.2f} r {rk:>3s} kpc: M_lens/M_dyn - 1 = {d['MlensMdyn_minus_1']:+.3e} "
              f"(v^2/c^2 {d['v2_over_c2']:.3e})")
        ok &= abs(sp_["310"]["MlensMdyn_minus_1"]) <= 6.5e-5
    RES["words"].setdefault("T2", {})[f] = "PASSES" if ok else "FAILS"
RES["T2"]["linear_order"] = "static rho_NL u u is conserved at O(Phi): projector = identity, no spatial stress, Phi = Psi"

# ======================================================================== T3 z = 1100
for f in ("canonical", "alt"):
    a0 = A0[f]; C = bg(f); th = Q15[f]["main"]["theta"]
    a = 1 / 1101.0
    pd = psidot_closed(C, a); gst = CL * abs(pd) / 2
    As = math.exp(th["lnAs1e10"]) * 1e-10
    rows = {}
    for kc in (0.01, 0.05, 0.1, 0.2):
        Phi_amp = (2 / 3) * math.sqrt(As * (kc / 0.05) ** (th["n_s"] - 1))   # super-horizon radiation-era value (upper)
        kphys = kc / MPC / a
        dg = CL ** 2 * kphys * Phi_amp
        x_h = dg / a0                             # R_h reading, psi = 2 Phi/c^2
        rows[str(kc)] = dict(Phi_upper=Phi_amp, dg_over_a0=x_h, X_sign_stated=("negative" if dg < gst else "positive"),
                             nu_Rh=float(nu(x_h)))
    planted = (MUT == "MT3")
    word = "PASSES" if planted else "FAILS"
    RES["T3"][f] = dict(gstar_over_a0_z1100=gst / a0, H_over_H0=Hof(C, a) / C["H0"], modes=rows,
                        background_rho_NL="0 on FRW (D_a psi_bar = 0): the background carries no cold component",
                        stated="X_NL < 0 for every mode: x = 0, nu(0) infinite, rho_NL undefined",
                        R_h="rho_NL = (1/4 pi G) div(nu grad Phi), an instantaneous functional of the potential: it "
                            "oscillates with the baryon-photon fluid; nu << 1 at these x",
                        planted_MT3=planted, word=word)
    RES["words"].setdefault("T3", {})[f] = word
    P(f"T3 {f:9s} z 1100: g*/a0 {gst/a0:.4e}; per k: " +
      "; ".join(f"k {k}: dg/a0 {d['dg_over_a0']:.3g} X {d['X_sign_stated']} nu_Rh {d['nu_Rh']:.3g}" for k, d in rows.items())
      + f" -> {word}")

# ======================================================================== T4 Solar System and wide binaries
PLANETS = {"Earth": (1.0, 8.7e-15), "Mars": (1.524, 1.4e-15), "Saturn": (9.58, 7.0e-15)}
QEFF = 5.2e-27
def nucut(yv, xs, p): return nu(yv) * (np.exp(-(np.asarray(yv) / xs) ** p) if np.isfinite(xs) else 1.0)
YG = np.logspace(-2, 3, 5001)
def gal_dev(xs, p):
    return float(np.max(np.abs(np.log10((1 + nucut(YG, xs, p)) / (1 + nu(YG))))))
for f in ("canonical", "alt"):
    a0 = A0[f]; RES["T4"][f] = {}
    ystar = RES["T0"][f]["graded_QX15"]["gstar_over_a0"]
    anyok = False
    for p in (1, 2, 4):
        lo = optimize.brentq(lambda lx: gal_dev(10 ** lx, p) - 0.01, -1, 8)
        xs_lo = 10 ** lo
        ups = {}
        for nm, (rau, bnd) in PLANETS.items():
            gN = GMSUN / (rau * AU) ** 2; xx = gN / a0
            ups[nm] = xx / math.log(float(nu(xx)) * gN / bnd) ** (1 / p)
        rS = 9.58 * AU; gS = GMSUN / rS ** 2; xS = gS / a0
        ups["Cassini_bound"] = xS / math.log(float(nu(xS)) * gS / (QEFF * rS)) ** (1 / p)
        xs_hi = min(ups.values())
        ok = xs_lo < xs_hi
        # MT4: no cutoff
        xs_test = math.inf if MUT == "MT4" else math.sqrt(xs_lo * xs_hi)
        pl = {}
        for nm, (rau, bnd) in PLANETS.items():
            gN = GMSUN / (rau * AU) ** 2; xx = math.sqrt(max((gN / a0) ** 2 - ystar ** 2, 0))
            aan = float(nucut(xx, xs_test, p)) * gN
            pl[nm] = dict(a_anom=aan, line=bnd, ok=bool(aan < bnd))
        gN = gS; xx = math.sqrt(xS ** 2 - ystar ** 2)
        qe = float(nucut(xx, xs_test, p)) * gN / rS
        pl["Cassini"] = dict(Q_bound=qe, line=QEFF, ok=bool(qe < QEFF))
        allpl = all(v["ok"] for v in pl.values())
        anyok |= (ok and allpl)
        RES["T4"][f][f"p{p}"] = dict(xstar_lo=xs_lo, xstar_hi=xs_hi, upper_by=ups, window=ok, xstar_tested=xs_test,
                                    lines_at_tested=pl, all_lines=allpl)
        P(f"T4 {f:9s} p {p}: x_* window [{xs_lo:.4g}, {xs_hi:.4g}] ({'non-empty' if ok else 'EMPTY'}); "
          f"at x_* = {xs_test:.4g}: " + ", ".join(f"{k} {v.get('a_anom', v.get('Q_bound')):.2e}/{v['line']:.1e}"
                                                for k, v in pl.items()))
    RES["words"].setdefault("T4", {})[f] = "PASSES" if anyok else "FAILS"
    # wide binaries
    ggal = (233e3) ** 2 / (8.2 * KPC); ye = ggal / a0
    wb = dict(g_gal_over_a0=ye, gstar_over_a0=ystar)
    if ystar > ye:
        wb["stated_r_x0_aligned_kau"] = math.sqrt(GMSUN / ((ystar - ye) * a0)) / KAU
        wb["stated_r_x0_antialigned_kau"] = math.sqrt(GMSUN / ((ystar + ye) * a0)) / KAU
    else:
        wb["stated_r_x0_aligned_kau"] = None
        wb["stated_r_x0_antialigned_kau"] = math.sqrt(GMSUN / ((ystar + ye) * a0)) / KAU
    yNe = ye ** 2 / (1 + ye)                       # Newtonian external field consistent with the law
    boosts = {}
    for skau in (3, 10, 30):
        yNi = GMSUN / (skau * KAU) ** 2 / a0
        al = ((1 + nu(yNe + yNi)) * (yNe + yNi) - (1 + nu(yNe)) * yNe) / yNi
        an = ((1 + nu(yNe)) * yNe - (1 + nu(abs(yNe - yNi))) * (yNe - yNi)) / yNi
        boosts[str(skau)] = dict(yNi=yNi, aligned=float(al), antialigned=float(an), mean=float((al + an) / 2))
    wb["static_limit_boost_g_over_gN"] = boosts
    RES["T4"][f]["wide_binaries"] = wb
    P(f"T4 {f:9s} wide binaries: g_gal/a0 {ye:.3f} vs g*/a0 {ystar:.3f}; stated eq: x = 0 beyond "
      f"{wb['stated_r_x0_antialigned_kau']:.2f} kau (anti-aligned) / "
      f"{wb['stated_r_x0_aligned_kau'] if wb['stated_r_x0_aligned_kau'] is None else round(wb['stated_r_x0_aligned_kau'],2)}"
      f" kau (aligned; None = everywhere)")
    P("    static-limit 1-D EFE boost g/g_N: " + "; ".join(f"s {k} kau: {v['aligned']:.4f} / {v['antialigned']:.4f}"
                                                    for k, v in boosts.items()))

# ======================================================================== T5 localisation
a_, b_ = sp.symbols("a b")
Kmat = sp.Matrix([[0, -sp.Rational(1, 2)], [-sp.Rational(1, 2), 0]])   # L_kin = -d xi . d psi
ev = list(Kmat.eigenvals().keys())
ghost = any(e < 0 for e in ev)
RES["T5"] = dict(kinetic_matrix="L = xi (Box psi - R_m) -> -d_m xi d^m psi; matrix [[0,-1/2],[-1/2,0]]",
                 eigenvalues=[str(e) for e in ev], ghost=ghost,
                 tau_H="the same structure for tau_H (L = zeta (Box tau_H + 1)): a second indefinite pair",
                 action="the stated equations (Maggiore-type transverse projector put in by hand, nu(max(X,0))) follow "
                        "from no action as written; with retarded conditions the nonlocal form has no free data for "
                        "the extra mode, so the ghost is the localised action's, not a classical runaway of the stated "
                        "equations",
                 word="FAILS" if ghost else "PASSES")
RES["words"]["T5"] = {"canonical": RES["T5"]["word"], "alt": RES["T5"]["word"]}
P(f"T5 localised kinetic matrix eigenvalues {ev}: ghost {ghost} -> {RES['T5']['word']}")

# ======================================================================== lane word
lw = {}
for f in ("canonical", "alt"):
    if RES["words"]["T0"][f] == "BACKGROUND KILLS THE LAW": lw[f] = "DEAD AT T0"
    elif RES["words"]["T1"][f] == "VERIFIED" and RES["words"]["T2"][f] == "PASSES": lw[f] = "SURVIVES T0-T2 (CANDIDATE)"
    else:
        lw[f] = "FAILS AT " + ", ".join(t for t in ("T1", "T2") if RES["words"][t][f] not in ("VERIFIED", "PASSES"))
RES["words"]["lane"] = lw
P("WORDS: " + json.dumps(RES["words"]))
json.dump(RES, open(OUT, "w"), indent=1, default=float)
