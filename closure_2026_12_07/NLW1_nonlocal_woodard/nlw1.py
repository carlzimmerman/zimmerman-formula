#!/usr/bin/env python3
"""NLW1: the Ricci-tensor nonlocal cell (Deffayet-Woodard arXiv:2512.10513) graded at stage-1 gates (i)-(iii) + controls.

Criteria: FROZEN_CRITERIA.md (committed alone before any number); DEPARTURE_D1.md (method, before any number).
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
Usage (repo root): OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/NLW1_nonlocal_woodard/nlw1.py [--mutate]
--mutate: M1 Zc = 0 in (ii); M2 sign of the MOND term flipped in (i)(b); M3 mu_2 for the law in (iii). Exit 1 = bites.
"""
import os, sys, json, math, time
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_03", "ARA2_bare_law_relativistic_action"))
import q2_aqual_new as SA  # noqa: E402  CQ2X1's primary solver (read-only)

FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
C_SI = 2.99792458e8
MPC = 3.0856775814913673e22
GPRIM, LINE = 1.778e-10, 9.0e-27
OM_M, OM_R = 0.315, 9.1e-5

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

def nu_law(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)

# ------------------------------------------------------------------ f' branches (Z = 4 x^2 - Zc)
def fp_dw(Z):
    s = np.sqrt(np.abs(Z)); return 0.5 * np.exp(-s / 3.0) * (1.0 - s / 6.0)
def fp_e1(Z):
    Z = np.asarray(Z, float); s = np.sqrt(np.abs(Z))
    return np.where(Z >= 0, 1.0 / (2.0 + s), 0.5 * np.exp(-s / 3.0) * (1.0 - s / 6.0))
def fp_e2(Z):
    return 1.0 / (2.0 + np.sqrt(np.abs(Z)))
BR = dict(DW=fp_dw, E1=fp_e1, E2=fp_e2)

def mu_eff(fp, Zc, sign=1.0):
    return lambda x: 1.0 - sign * 2.0 * fp(4.0 * np.asarray(x, float) ** 2 - Zc)

XG = np.logspace(-8, 6, 140001)
def well_posed(mu):
    m = mu(XG); xm = XG * m
    return bool(np.all(m > 0) and np.all(np.diff(xm) > 0))

def roots(mu, y):
    """all roots of x mu(x) = y on the log grid, refined by brentq."""
    h = XG * mu(XG) - y; idx = np.where(np.sign(h[:-1]) != np.sign(h[1:]))[0]
    return [brentq(lambda x: x * mu(x) - y, XG[i], XG[i + 1], xtol=1e-300, rtol=1e-15, maxiter=500) for i in idx]

# ------------------------------------------------------------------ cosmology: Zc(z)
def integrand(z, om_m, om_r):
    om_l = 1.0 - om_m - om_r; zp = 1.0 + z
    E = math.sqrt(om_r * zp ** 4 + om_m * zp ** 3 + om_l)
    return (om_r * zp ** 4 + 0.5 * om_m * zp ** 3 - om_l) / (zp ** 4 * E)
def I_of_z(z, om_m=OM_M, om_r=OM_R):
    a, _ = quad(integrand, z, 50.0, args=(om_m, om_r), epsabs=1e-14, epsrel=1e-12, limit=400)
    b, _ = quad(integrand, 50.0, np.inf, args=(om_m, om_r), epsabs=1e-14, epsrel=1e-12, limit=400)
    return a + b
def Zc_of_z(z, a0, H0kms=67.4, om_m=OM_M, om_r=OM_R):
    pref = 6.0 * C_SI * (H0kms * 1e3 / MPC) / a0
    return (pref * (1 + z) ** 3 * I_of_z(z, om_m, om_r)) ** 2
def Zc_t_ode(z_end, a0, H0kms=67.4, om_m=OM_M, om_r=OM_R):
    """Eq. 47 in the scale factor: J = int a^2 (addot/a)/H da from a_i = 1e-8, ODE integrator (control K1)."""
    H0 = H0kms * 1e3 / MPC; om_l = 1.0 - om_m - om_r
    def rhs(a, J):
        H = H0 * math.sqrt(om_r * a ** -4 + om_m * a ** -3 + om_l)
        acc = -H0 ** 2 * (om_r * a ** -4 + 0.5 * om_m * a ** -3 - om_l)
        return [a ** 2 * acc / H]
    a_end = 1.0 / (1.0 + z_end)
    sol = solve_ivp(rhs, (1e-8, a_end), [0.0], rtol=1e-12, atol=1e-30, method="DOP853")
    J = sol.y[0, -1]
    return (6.0 * C_SI / (a0 * a_end ** 3) * J) ** 2

# ------------------------------------------------------------------ main
def main():
    t0 = time.time()
    R = dict(lane="NLW1", mutate=MUTATE, controls={}, items={}, words={})
    P(f"NLW1 Deffayet-Woodard (arXiv:2512.10513) stage 1{' -- MUTATE' if MUTATE else ''}. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    sgn = -1.0 if MUTATE else 1.0   # M2

    # ---------------- K0: FRW reductions (sympy)
    t, c = sp.symbols("t c", positive=True); a = sp.Function("a")(t); F = sp.Function("F")(t)
    X = [t, sp.Symbol("x"), sp.Symbol("y"), sp.Symbol("z")]
    g = sp.diag(-c ** 2, a ** 2, a ** 2, a ** 2); gi = g.inv(); n = 4
    Gam = [[[sum(gi[l, s] * (sp.diff(g[s, m], X[nn]) + sp.diff(g[s, nn], X[m]) - sp.diff(g[m, nn], X[s])) for s in range(n)) / 2
             for nn in range(n)] for m in range(n)] for l in range(n)]
    def Ric(m, nn):
        return sp.simplify(sum(sp.diff(Gam[l][m][nn], X[l]) - sp.diff(Gam[l][m][l], X[nn])
                               + sum(Gam[l][l][s] * Gam[s][m][nn] - Gam[l][nn][s] * Gam[s][m][l] for s in range(n)) for l in range(n)))
    H = sp.diff(a, t) / a
    Ruu = Ric(0, 0) / c ** 2                     # u^0 = 1/c
    k0a = sp.simplify(Ruu - (-(3 / c ** 2) * (H ** 2 + sp.diff(H, t))))
    sqg = c * a ** 3
    boxF = sp.diff(sqg * gi[0, 0] * sp.diff(F, t), t) / sqg
    k0b = sp.simplify(boxF - (-(1 / (c ** 2 * a ** 3)) * sp.diff(a ** 3 * sp.diff(F, t), t)))
    R["controls"]["K0"] = bool(k0a == 0 and k0b == 0)
    P(f"K0 FRW: R_ab u^a u^b + (3/c^2)(H^2 + Hdot) = {k0a}; box F - [-(1/(c^2 a^3)) d_t(a^3 Fdot)] = {k0b} -> {'PASS' if R['controls']['K0'] else 'FAIL'}")

    # ---------------- K2 / (i)(b)(c): static reduction (sympy, spherical)
    r, cc, Gs, a0s = sp.symbols("r c G a_0", positive=True)
    Ph = sp.Function("Phi")(r); Ps = sp.Function("Psi")(r); rho = sp.Function("rho")(r)
    fZ = sp.Function("f")
    def static_eqs(fexpr_of_Z, sign):
        Zs = 4 * cc ** 4 * sp.diff(Ph, r) ** 2 / a0s ** 2
        L = r ** 2 * (cc ** 4 / (8 * sp.pi * Gs) * (sp.diff(Ps, r) ** 2 - 2 * sp.diff(Ph, r) * sp.diff(Ps, r))
                      - rho * cc ** 2 * Ph + sign * a0s ** 2 / (16 * sp.pi * Gs) * fexpr_of_Z(Zs))
        EL = sp.euler_equations(L, [Ph, Ps], r)
        return EL
    # the first integral form: d/dr[r^2 * flux] = source; read the Phi-flux and Psi-flux directly
    def fluxes(fexpr_of_Z, sign):
        p, q = sp.symbols("p q")  # p = Phi', q = Psi'
        Zs = 4 * cc ** 4 * p ** 2 / a0s ** 2
        L = (cc ** 4 / (8 * sp.pi * Gs) * (q ** 2 - 2 * p * q) + sign * a0s ** 2 / (16 * sp.pi * Gs) * fexpr_of_Z(Zs))
        return sp.diff(L, p), sp.diff(L, q), p, q
    # Psi flux: dL/dq = (c^4/4piG)(q - p) = const/r^2 -> regular at 0 -> q = p (Phi = Psi): lensing gamma = 1
    xs = sp.symbols("x", positive=True)
    def mu_from(fexpr_of_Z, sign):
        dLp, dLq, p, q = fluxes(fexpr_of_Z, sign)
        dLp = dLp.subs(q, p)                          # impose Phi = Psi
        # Phi-equation: d/dr[r^2 dLp] = r^2 rho c^2 ; Newton: dLp = -(c^4/4piG) p  -> mu_eff = dLp / (-(c^4/4piG) p)
        mu = sp.simplify(dLp / (-(cc ** 4 / (4 * sp.pi * Gs)) * p))
        return sp.simplify(mu.subs(p, xs * a0s / cc ** 2)), sp.simplify(dLq)
    mu0, psiflux = mu_from(lambda Z: 0, 1)
    muZ2, _ = mu_from(lambda Z: Z / 2, 1)
    k2 = bool(sp.simplify(mu0 - 1) == 0 and sp.simplify(muZ2) == 0)
    R["controls"]["K2"] = k2
    P(f"K2 static: f = 0 -> mu_eff = {mu0}; f = Z/2 -> mu_eff = {muZ2}; Psi-flux = {psiflux} (zero iff Psi' = Phi') -> {'PASS' if k2 else 'FAIL'}")
    Zsym = sp.symbols("Z", positive=True)
    f_law = 2 * sp.sqrt(Zsym) - 4 * sp.log(1 + sp.sqrt(Zsym) / 2)
    f_dw = Zsym / 2 * sp.exp(-sp.sqrt(Zsym) / 3)
    fl_prime_ok = sp.simplify(sp.diff(f_law, Zsym) - 1 / (2 + sp.sqrt(Zsym))) == 0
    mu_law_sym, _ = mu_from(lambda Z: f_law.subs(Zsym, Z), sgn)
    mu_law_ok = sp.simplify(mu_law_sym - xs / (1 + xs)) == 0
    sZ = sp.symbols("s", positive=True)
    ser_law = sp.series(f_law.subs(Zsym, sZ ** 2), sZ, 0, 4).removeO()
    ser_dw = sp.series(f_dw.subs(Zsym, sZ ** 2), sZ, 0, 4).removeO()
    ser_ok = sp.simplify(ser_law - (sZ ** 2 / 2 - sZ ** 3 / 6)) == 0 and sp.simplify(ser_dw - (sZ ** 2 / 2 - sZ ** 3 / 6)) == 0
    mu_dw_sym, _ = mu_from(lambda Z: f_dw.subs(Zsym, Z), 1)
    P(f"(i)(b) sympy: f_law' = 1/(2 + sqrt Z): {fl_prime_ok}; mu_eff(f_law){' [M2 sign flipped]' if MUTATE else ''} = {sp.simplify(mu_law_sym)} == x/(1+x): {mu_law_ok}")
    P(f"       series in s = sqrt Z: f_law = {ser_law}; f_DW = {ser_dw}; both = s^2/2 - s^3/6 (paper Eq. 29): {ser_ok}")
    P(f"       mu_DW(x) = {sp.simplify(mu_dw_sym)}")
    # Plummer residual (law, Zc = 0) through the generic root finder
    Gn, Msun, kpc = 6.67430e-11, 1.98892e30, 3.0856775814913673e19
    worst = {}
    for foot, a0 in FOOT.items():
        mu = mu_eff(fp_e2, 0.0, sgn)
        rr = np.logspace(np.log10(0.1), np.log10(300), 400) * kpc
        gN = Gn * 1e10 * Msun * rr / (rr ** 2 + kpc ** 2) ** 1.5
        res = 0.0; ok_root = True
        for gn in gN:
            yv = gn / a0; rt = roots(mu, yv)
            if len(rt) != 1: ok_root = False; res = float("inf"); break
            res = max(res, abs(rt[0] / yv / nu_law(yv) - 1))
        worst[foot] = res
    plum_ok = all(v <= 1e-8 for v in worst.values())
    P(f"       Plummer (1e10 Msun, b 1 kpc, 0.1-300 kpc), law's mu solved by root: max rel residual canonical {worst['canonical']:.2e}, alt {worst['alt']:.2e} (line 1e-8)")
    ib = bool(fl_prime_ok and mu_law_ok and ser_ok and plum_ok)
    lens_hold = sp.simplify(psiflux.subs(sp.Symbol("q"), sp.Symbol("p"))) == 0
    P(f"(i)(c) Psi-equation flux (c^4/4 pi G)(Psi' - Phi') with no MOND term in it -> Phi = Psi, gamma = 1 -> MGMI1 eta = 0 row: {'HOLDS' if lens_hold else 'NOT HOLD'}")
    # (i)(a) paper's f vs the law
    yy = np.logspace(-2, 2, 801); dmax = {}
    wp_dw = well_posed(mu_eff(fp_dw, 0.0))
    for foot in FOOT:
        mu = mu_eff(fp_dw, 0.0); d = []
        for yv in yy:
            rt = roots(mu, yv); d.append(math.log10(rt[-1] / yv / nu_law(yv)))
        d = np.array(d); i = int(np.argmax(np.abs(d))); dmax[foot] = (float(abs(d[i])), float(yy[i]))
    xs_tab = [0.3, 1, 3, 6, 10]
    mtab = ", ".join(f"x {xv}: {float(mu_eff(fp_dw, 0.0)(xv)):.4f} vs {xv/(1+xv):.4f}" for xv in xs_tab)
    P(f"(i)(a) paper's f: well-posed {wp_dw}; mu_DW vs law: {mtab}")
    P(f"       max |log10(nu_DW/nu)| over y 0.01-100: {dmax['canonical'][0]:.4f} dex at y = {dmax['canonical'][1]:.3f} (dimensionless: same both footings)")
    ia_word = "OTHER INTERPOLATION" if dmax["canonical"][0] > 0.05 else "THE LAW"
    i_word = "PASSES" if (ib and lens_hold) else "FAILS"
    R["items"]["i"] = dict(a_maxdex=dmax["canonical"][0], a_y=dmax["canonical"][1], a_word=ia_word, b=ib, plummer=worst,
                           lensing="HOLDS" if lens_hold else "NOT HOLD", word=i_word)
    P(f"(i) word: {i_word} (law admissible {ib}, lensing {'HOLDS' if lens_hold else 'NOT HOLD'}); paper's f: {ia_word}")

    # ---------------- K1: paper's cosmology numbers
    zpap = brentq(lambda z: I_of_z(z, 0.3, 1e-4), 0.01, 0.3, xtol=1e-10)
    pref_pap = 6 * 6.6e-10 / 1.2e-10 * math.sqrt(1e-4)
    k1a = abs(zpap - 0.0880) <= 0.003; k1b = abs(pref_pap / (1 / 3) - 1) <= 0.05
    zt = {zz: (Zc_of_z(zz, FOOT["canonical"]), Zc_t_ode(zz, FOOT["canonical"])) for zz in (0.0, 1.0)}
    k1c = all(abs(v[0] / v[1] - 1) <= 1e-6 for v in zt.values())
    R["controls"]["K1"] = bool(k1a and k1b and k1c)
    P(f"K1 paper's Om (1e-4, 0.3, 0.7): zero of I at z = {zpap:.4f} (0.0880 +- 0.003) {k1a}; (6 cH0/a0) sqrt(Om_r) = {pref_pap:.4f} (1/3 +- 5 %) {k1b}")
    P(f"   Eq. 47 (ODE in a) vs Eq. 51 (z-integral), canonical: z 0 {zt[0.0][0]:.8e} / {zt[0.0][1]:.8e}; z 1 {zt[1.0][0]:.8e} / {zt[1.0][1]:.8e} -> {k1c}")
    P(f"K1 -> {'PASS' if R['controls']['K1'] else 'FAIL'}")

    # ---------------- (ii) embedding
    z0 = brentq(lambda z: I_of_z(z), 0.01, 0.3, xtol=1e-10)
    P(f"(ii) cosmology H0 67.4, Om_m {OM_M}, Om_r {OM_R}: zero of Zc at z = {z0:.4f}")
    zl = [0.0, 0.0880, z0, 0.1, 0.25, 0.5, 1.0, 2.0]
    R["items"]["ii"] = dict(z0=z0, Zc={}, rows=[], words={})
    for foot, a0 in FOOT.items():
        Zcs = {zz: (0.0 if MUTATE else Zc_of_z(zz, a0)) for zz in zl}
        R["items"]["ii"]["Zc"][foot] = {f"{k:.4f}": v for k, v in Zcs.items()}
        P(f"  [{foot}] Zc(z): " + "; ".join(f"z {k:.4f}: {v:.4g}" for k, v in Zcs.items())
          + f"; Zc(0) at H0 73: {0.0 if MUTATE else Zc_of_z(0.0, a0, 73.0):.4g}")
        # cross term estimate at 50 kpc, x = 0.37
        Hr_c = (67.4e3 / MPC) * 50 * kpc / C_SI
        P(f"  [{foot}] comoving-drift cross term at r = 50 kpc, x = 0.37: 2 sqrt(Zc(0)) (2x)(H r/c) = {2*math.sqrt(Zcs[0.0])*0.74*Hr_c:.2e} (vs 4x^2 = 0.55)")
        for zz in (0.0, 0.5, 0.0880, z0, 0.1, 0.25, 1.0, 2.0):
            for bn, fp in BR.items():
                mu = mu_eff(fp, Zcs[zz]); wp = well_posed(mu)
                cells = []
                for yv in (0.01, 0.1, 1.0):
                    rt = roots(mu, yv)
                    dl = math.log10(rt[-1] / yv / nu_law(yv)); ds = math.log10(rt[0] / yv / nu_law(yv))
                    cells.append((yv, len(rt), dl, ds))
                    R["items"]["ii"]["rows"].append(dict(footing=foot, z=zz, branch=bn, y=yv, Zc=Zcs[zz], well_posed=wp,
                                                         nroots=len(rt), dex_largest=dl, dex_smallest=ds))
                P(f"  [{foot}] z {zz:.4f} {bn}: well-posed {str(wp):5s} | " +
                  " | ".join(f"y {c_[0]}: {c_[1]} root(s), dex {c_[2]:+.3f} (largest) {c_[3]:+.3f} (smallest)" for c_ in cells))
        # words
        def word_at(zz):
            ok = []
            for bn in ("E1", "E2"):
                row = [x for x in R["items"]["ii"]["rows"] if x["footing"] == foot and x["z"] == zz and x["branch"] == bn and x["y"] == 0.1][0]
                kept = row["well_posed"] and row["nroots"] == 1 and abs(row["dex_largest"]) <= 0.1
                ok.append(kept)
            return any(ok)
        wa = "LAW KEPT TODAY" if word_at(0.0) else "LAW LOST TODAY (FAILS)"
        wb = "NO DRIFT AT z = 0.5" if word_at(0.5) else "a0 DRIFTS (FAILS)"
        wi = "PASSES" if (word_at(0.0) and word_at(0.5)) else "FAILS"
        R["items"]["ii"]["words"][foot] = dict(a=wa, b=wb, word=wi)
        P(f"  [{foot}] (ii-a) {wa}; (ii-b) {wb}; (ii) word: {wi}")
    # K3: Zc = 0 returns the law for E1, E2
    k3 = 0.0
    for bn in ("E1", "E2"):
        mu = mu_eff(BR[bn], 0.0)
        for yv in (0.01, 0.1, 1.0):
            rt = roots(mu, yv); k3 = max(k3, abs(rt[-1] / yv / nu_law(yv) - 1))
    R["controls"]["K3"] = bool(k3 <= 1e-8)
    P(f"K3 Zc = 0: max |nu_eff/nu - 1| for E1, E2 = {k3:.2e} (line 1e-8) -> {'PASS' if R['controls']['K3'] else 'FAIL'}")

    # ---------------- (iii) Cassini
    GD = SA.Grid()
    def qA(mu, eta):
        u, it, du, _, _ = SA.solve(GD, mu, eta)
        q, spd = SA.quadrupole(GD, u); return abs(q), it, du
    q, *_ = qA(lambda x: np.ones_like(np.asarray(x, float)), 2.0)
    k4n = q <= 1e-6
    mu_law = (lambda x: np.asarray(x, float) / np.sqrt(1 + np.asarray(x, float) ** 2)) if MUTATE else mu_eff(fp_e2, 0.0)
    R["items"]["iii"] = dict(rows=[], words={})
    k4c = True
    for foot, a0 in FOOT.items():
        eta = GPRIM / a0
        ql, it, du = qA(mu_law, eta); Q = SA.q2_si(ql, a0)
        ref = dict(canonical=0.2642, alt=0.2221)[foot]
        if not MUTATE: k4c &= abs(ql / ref - 1) <= 1e-3
        w = "FAILS (CASSINI)" if Q > LINE else "PASSES"
        R["items"]["iii"]["words"][foot] = w
        R["items"]["iii"]["rows"].append(dict(footing=foot, kernel="law mu_1 (Zc = 0)" + (" [M3 mu_2]" if MUTATE else ""), q=ql, Q2=Q, word=w))
        P(f"(iii) [{foot}] law (Zc = 0){' [M3: mu_2]' if MUTATE else ''}: q_zz {ql:.4f} (CQ2X1 {ref}), Q2 {Q:.3e} vs {LINE:.1e} -> {w}")
        Zc0 = 0.0 if MUTATE else Zc_of_z(0.0, a0)
        for name, mu in ((f"DW Zc = 0", mu_eff(fp_dw, 0.0)), (f"DW Zc(0) = {Zc0:.3g}", mu_eff(fp_dw, Zc0)),
                         (f"E1 Zc(0)", mu_eff(fp_e1, Zc0)), (f"E2 Zc(0)", mu_eff(fp_e2, Zc0))):
            if not well_posed(mu):
                P(f"      [{foot}] info {name}: NOT WELL-POSED (x mu not increasing or mu <= 0): solver not run")
                R["items"]["iii"]["rows"].append(dict(footing=foot, kernel=name, well_posed=False)); continue
            qq, it, du = qA(mu, eta); QQ = SA.q2_si(qq, a0)
            P(f"      [{foot}] info {name}: q_zz {qq:.4e}, Q2 {QQ:.3e} ({'below' if QQ <= LINE else 'above'} the line; it {it}, change {du:.1e})")
            R["items"]["iii"]["rows"].append(dict(footing=foot, kernel=name, well_posed=True, q=qq, Q2=QQ))
    R["controls"]["K4"] = bool(k4n and k4c)
    P(f"K4 Newton |q| {q:.2e} (<= 1e-6) {k4n}; CQ2X1 mu_1 reproduced within 1e-3: {k4c} -> {'PASS' if R['controls']['K4'] else 'FAIL'}")

    # ---------------- words
    fin = {}
    for foot in FOOT:
        order = [("i", R["items"]["i"]["word"]), ("ii", R["items"]["ii"]["words"][foot]["word"]), ("iii", R["items"]["iii"]["words"][foot])]
        fails = [k for k, w in order if "FAIL" in w]
        fin[foot] = (f"FAILS AT ({fails[0]})" + (f"; also {', '.join('(' + k + ')' for k in fails[1:])}" if len(fails) > 1 else "")) if fails else "SURVIVES STAGE 1"
        P(f"FINAL [{foot}]: {fin[foot]}")
    R["final"] = fin
    R["runtime_s"] = time.time() - t0
    if MUTATE:
        bites = dict(M1=all(R["items"]["ii"]["words"][f]["word"] == "PASSES" for f in FOOT),
                     M2=not R["items"]["i"]["b"],
                     M3=all(abs(r_["Q2"] / {"canonical": 3.114e-26, "alt": 3.480e-26}[r_["footing"]] - 1) > 0.5
                            for r_ in R["items"]["iii"]["rows"] if "M3" in r_.get("kernel", "")))
        R["mutate_bites"] = bites
        P(f"MUTATE bites: {bites}")
    with open(os.path.join(HERE, f"nlw1{TAG}.json"), "w") as fh:
        json.dump(R, fh, indent=1, default=float)
    with open(os.path.join(HERE, f"nlw1{TAG}.out"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    P(f"runtime {R['runtime_s']:.1f} s")
    if MUTATE:
        sys.exit(1 if all(R["mutate_bites"].values()) else 0)

if __name__ == "__main__":
    main()
