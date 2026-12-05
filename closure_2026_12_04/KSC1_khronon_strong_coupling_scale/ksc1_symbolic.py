#!/usr/bin/env python3
"""KSC1 symbolic part (criteria FROZEN_CRITERIA.md, committed alone first).

KA1  k-essence toy P(X): the generic canonical-vertex pipeline must return Lambda^2 = 2 sqrt(w c_s)/(1 - c_s^2).
TW1  the same pipeline with the normalisation power +3/2 (planted) must FAIL KA1.
KA3  third-order expansion of the record's PN Lagrangian (V3X FROZEN_CRITERIA.md lines 91-93, stiffness of H2N1 line
     24): the quadratic part must equal the record's L2 (residual 0) and its plane-wave determinant must give
     omega^2 = rho (k^2/chi - K) (H2N1 S2 / V3X b0). The cubic part is read off (vertices V1, V2, W3).
TW2  Xi without |grad sigma|^2/2: the V1 vertex must vanish, and B1's cubic must vanish with it.
B1   Minkowski: quadratic action of sigma after eliminating dP, dphi, and the cubic on that background.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, sys
import sympy as sp

OUT = {}
LOG = []


def log(s):
    LOG.append(s)
    print(s)


# ----------------------------------------------------------------------------------------------- generic pipeline
def canonical(a, b, c1, c2, power=sp.Rational(-3, 2)):
    """L2 = (a/2) s_t^2 - (b/2)|grad s|^2, L3 = c1 s_t |grad s|^2 + c2 s_t^3.
    tau = v t, pi = sqrt(a v) s. Returns v, g1 (coefficient of d_tau pi |grad pi|^2), g2 (of (d_tau pi)^3)."""
    v = sp.sqrt(b / a)
    g1 = c1 * (a * v) ** power
    g2 = c2 * v ** 2 * (a * v) ** power
    return v, g1, g2


# ----------------------------------------------------------------------------------------------- KA1 / TW1
def ka1(power):
    t, x = sp.symbols("t x", real=True)
    pd0, eps = sp.symbols("phidot0 epsilon", positive=True)
    p1, p2, p3 = sp.symbols("P_X P_XX P_XXX", positive=True)
    pit, pix = sp.symbols("pi_t pi_x", real=True)      # jet variables of the perturbation (1-D gradient suffices)
    X0 = pd0 ** 2 / 2
    dX = pd0 * pit + (pit ** 2 - pix ** 2) / 2
    P = p1 * dX + p2 * dX ** 2 / 2 + p3 * dX ** 3 / 6   # P(X0 + dX) - P(X0), to third order
    Pe = sp.expand(P.subs({pit: eps * pit, pix: eps * pix}))
    L2 = Pe.coeff(eps, 2)
    L3 = Pe.coeff(eps, 3)
    a = sp.simplify(2 * L2.coeff(pit, 2))
    b = sp.simplify(-2 * L2.coeff(pix, 2))
    c1 = sp.simplify(L3.coeff(pit, 1).coeff(pix, 2))
    c2 = sp.simplify(L3.coeff(pit, 3))
    v, g1, g2 = canonical(a, b, c1, c2, power)
    cs2 = sp.simplify(b / a)
    w = 2 * X0 * p1                                       # rho + p
    Lam2_expected = 2 * sp.sqrt(w * sp.sqrt(cs2)) / (1 - cs2)
    res = sp.simplify((1 / g1) ** 2 - Lam2_expected ** 2)
    sign_ok = bool(sp.simplify(c1) .is_negative)          # c1 = -P_XX phidot0 / 2 < 0
    cs2_ok = sp.simplify(cs2 - p1 / (p1 + 2 * X0 * p2)) == 0
    # P = X^n instance (n = 3): numbers
    n = 3
    X0v = sp.Rational(1, 2) * 3 ** 2                        # phidot0 = 3
    subsn = {p1: n * X0v ** (n - 1), p2: n * (n - 1) * X0v ** (n - 2), p3: n * (n - 1) * (n - 2) * X0v ** (n - 3), pd0: 3}
    inst = sp.nsimplify(sp.simplify(((1 / g1) ** 2 - Lam2_expected ** 2).subs(subsn)))
    ok = (res == 0) and cs2_ok and sign_ok and inst == 0
    return dict(a=str(a), b=str(b), c1=str(c1), c2=str(c2), cs2=str(cs2), residual=str(res),
                residual_Xn3=str(inst), cs2_ok=bool(cs2_ok), c1_negative=sign_ok, PASS=bool(ok))


# ----------------------------------------------------------------------------------------------- KA3 / TW2 / B1
def pn_expansion(galilean=True):
    K, gam, b, mu = sp.symbols("K gamma_L b mu_K", positive=True)
    eps = sp.Symbol("epsilon")
    # background (generic point): phi-bar value and gradient, P-bar along x, D-bar = div P-bar, sigma-bar = 0
    ph0, Dbar = sp.symbols("phibar Dbar", real=True)
    Pb = sp.Symbol("Pbar", positive=True)   # |P-bar| > 0 along x (the B1 case P-bar = 0 is treated in minkowski())
    gph = sp.symbols("gphi_x gphi_y gphi_z", real=True)
    # perturbation jets
    dph = sp.Symbol("dphi"); dgph = sp.symbols("dgphi_x dgphi_y dgphi_z")
    dst = sp.Symbol("dsig_t"); dgs = sp.symbols("dgsig_x dgsig_y dgsig_z")
    dP = sp.symbols("dP_x dP_y dP_z"); dD = sp.Symbol("dD")
    Wf = sp.Function("W"); f = sp.Function("f")
    phi = ph0 + eps * dph
    gphi = [gph[i] + eps * dgph[i] for i in range(3)]
    st = eps * dst
    gs = [eps * dgs[i] for i in range(3)]
    Pv = [Pb + eps * dP[0], eps * dP[1], eps * dP[2]]
    D = Dbar + eps * dD
    Xi = phi - st + (sum(g ** 2 for g in gs) / 2 if galilean else 0)
    Pmag = sp.sqrt(sum(p ** 2 for p in Pv))
    L = (-sum(g ** 2 for g in gphi) / (2 * K) - D * Xi - Wf(K * Pmag) - gam * b ** 2 * f(D / b)
         + mu ** 2 * Xi ** 2 / (2 * K))
    ser = sp.series(L, eps, 0, 4).removeO()
    L2 = sp.expand(ser.coeff(eps, 2))
    L3 = sp.expand(ser.coeff(eps, 3))
    return dict(sym=dict(K=K, gam=gam, b=b, mu=mu, ph0=ph0, Dbar=Dbar, Pb=Pb, dph=dph, dgph=dgph, dst=dst, dgs=dgs,
                         dP=dP, dD=dD, Wf=Wf, f=f), L2=L2, L3=L3)


def ka3(E):
    s = E["sym"]
    K, gam, b, mu, ph0, Dbar, Pb = s["K"], s["gam"], s["b"], s["mu"], s["ph0"], s["Dbar"], s["Pb"]
    dph, dgph, dst, dgs, dP, dD = s["dph"], s["dgph"], s["dst"], s["dgs"], s["dP"], s["dD"]
    q0 = Dbar / b
    Theta = sp.Subs(sp.Derivative(s["f"](sp.Symbol("u")), sp.Symbol("u"), 2), sp.Symbol("u"), q0).doit()
    Xibar = ph0
    rho = Dbar - mu ** 2 * Xibar / K
    dXi1 = dph - dst
    # H: Hessian of W(K|P|) at P-bar = (Pb, 0, 0): longitudinal K^2 W''(K Pb), transverse K W'(K Pb)/Pb
    u = sp.Symbol("u")
    W1 = sp.Subs(sp.Derivative(s["Wf"](u), u, 1), u, K * Pb).doit()
    W2 = sp.Subs(sp.Derivative(s["Wf"](u), u, 2), u, K * Pb).doit()
    PHP = K ** 2 * W2 * dP[0] ** 2 + K * W1 / Pb * (dP[1] ** 2 + dP[2] ** 2)
    L2rec = (-sum(g ** 2 for g in dgph) / (2 * K) - dXi1 * dD - rho * sum(g ** 2 for g in dgs) / 2 - PHP / 2
             - gam / 2 * Theta * dD ** 2 + mu ** 2 * dXi1 ** 2 / (2 * K))
    # the expansion has -D Xi with a background phi-bar: term -Dbar*... linear pieces are at order 1, not 2.
    resid = sp.simplify(sp.expand(E["L2"] - L2rec))
    return resid, Theta, rho


def dispersion_check():
    """1-D plane wave e^{i(k x - w t)} along a principal direction with H eigenvalue K M; fields (dphi, dsig, dP_long).
    Hermitian form of the record's L2; det = 0 must give w^2 = rho (k^2/chi - K)."""
    K, G, M, rho, mu, k, w2 = sp.symbols("K G M rho mu k omega2", positive=True)
    w = sp.sqrt(w2)
    I = sp.I
    # amplitudes: z = (phi, sig, P). dXi1 = phi + i w sig ; dD = i k P ; grad -> i k ; d_t -> -i w
    # L2 = -k^2|phi|^2/2K - Re[dXi1^* dD] - rho k^2|sig|^2/2 - K M |P|^2/2 - G k^2 |P|^2/2 + mu^2 |dXi1|^2/2K
    # write L2 = z^dagger Q z / 2 with Q Hermitian
    e = sp.symbols("e0:3")
    xi = sp.Matrix([1, I * w, 0])       # dXi1 = xi . z
    dd = sp.Matrix([0, 0, I * k])       # dD = dd . z
    Q = sp.zeros(3, 3)
    Q[0, 0] += -k ** 2 / K
    Q[1, 1] += -rho * k ** 2
    Q[2, 2] += -K * M - G * k ** 2
    # -Re[(xi.z)^* (dd.z)] = -(1/2)[ z^dag xi^* dd^T z + z^dag dd^* xi^T z ]  -> contributes -(xi^* dd^T + dd^* xi^T) to Q
    Q += -(xi.conjugate() * dd.T + dd.conjugate() * xi.T)
    Q += mu ** 2 / K * (xi.conjugate() * xi.T)
    det = sp.simplify(sp.expand(Q.det()))
    chi = (k ** 2 / (K * M)) / (1 + G * k ** 2 / (K * M)) + mu ** 2 / K
    target = rho * (k ** 2 / chi - K)
    sol = sp.solve(sp.Eq(det, 0), w2)
    ok = any(sp.simplify(si - target) == 0 for si in sol)
    # mu = 0 closed form V = G + K (M - 1)/k^2
    V0 = sp.simplify((1 / chi - K / k ** 2).subs(mu, 0))
    okV = sp.simplify(V0 - (G + K * (M - 1) / k ** 2)) == 0
    return dict(det=str(det), roots=[str(sp.simplify(si)) for si in sol], target=str(target), PASS=bool(ok),
                V_mu0=str(V0), V_mu0_closed_form_ok=bool(okV))


def vertices(E):
    s = E["sym"]
    K, gam, b, mu = s["K"], s["gam"], s["b"], s["mu"]
    dph, dst, dgs, dD, dP = s["dph"], s["dst"], s["dgs"], s["dD"], s["dP"]
    L3 = E["L3"]
    G2 = sum(g ** 2 for g in dgs)
    # V1: terms with |grad dsig|^2 times a field
    v1_dD = sp.simplify(sp.diff(L3, dD).subs({dD: 0}).coeff(dgs[0], 2).subs({d: 0 for d in dP}))
    v1_dXi = sp.simplify(sp.diff(L3, dph).coeff(dgs[0], 2))
    v1_dst = sp.simplify(sp.diff(L3, dst).coeff(dgs[0], 2))
    # V2: dD^3
    v2 = sp.simplify(L3.coeff(dD, 3))
    # W cubic: terms cubic in dP only
    LW = L3.subs({dD: 0, dph: 0, dst: 0, **{g: 0 for g in dgs}})
    return dict(V1_coeff_dD_gradsig2=str(v1_dD), V1_coeff_dphi_gradsig2=str(v1_dXi),
                V1_coeff_dsigt_gradsig2=str(v1_dst), V2_coeff_dD3=str(v2), W3_terms=str(sp.simplify(LW))), \
        (v1_dD, v1_dXi, v1_dst, v2)


def minkowski(galilean=True):
    """B1: P-bar = 0, D-bar = 0, rho_tau = 0, Theta = f''(0) = 0 (blend: f = 0 for q <= 0, A q^4 near 0), W(u) = u^2/2K
    near u = 0 (W = (a0^2/K)[-u/a0 - ln(1 - u/a0)] -> u^2/(2K)), so H = K. Plane wave: eliminate dP and dphi."""
    K, k, w2, mu = sp.symbols("K k omega2 mu", positive=True)
    w = sp.sqrt(w2)
    I = sp.I
    xi = sp.Matrix([1, I * w, 0])
    dd = sp.Matrix([0, 0, I * k])
    Q = sp.zeros(3, 3)
    Q[0, 0] += -k ** 2 / K
    Q[1, 1] += 0            # rho = 0
    Q[2, 2] += -K           # H = K, Theta = 0
    Q += -(xi.conjugate() * dd.T + dd.conjugate() * xi.T)
    det0 = sp.simplify(Q.det())
    Qm = Q + mu ** 2 / K * (xi.conjugate() * xi.T)
    detm = sp.simplify(Qm.det())
    return dict(det_mu0=str(det0), det_mu=str(detm),
                identically_zero_mu0=bool(sp.simplify(det0) == 0), identically_zero_mu=bool(sp.simplify(detm) == 0))


def main():
    log("KSC1 symbolic part")
    r = ka1(sp.Rational(-3, 2))
    OUT["KA1"] = r
    log(f"KA1 k-essence: a = {r['a']}, b = {r['b']}, c1 = {r['c1']}, c2 = {r['c2']}")
    log(f"KA1 residual (1/g1)^2 - [2 sqrt(w c_s)/(1-c_s^2)]^2 = {r['residual']}; X^3 instance {r['residual_Xn3']}; "
        f"c_s^2 ok {r['cs2_ok']}; PASS {r['PASS']}")
    t = ka1(sp.Rational(3, 2))
    OUT["TW1"] = dict(residual=t["residual"], KA1_PASS_under_planted_error=t["PASS"], BITES=not t["PASS"])
    log(f"TW1 (power +3/2): KA1 PASS = {t['PASS']} -> twin bites: {not t['PASS']}")

    E = pn_expansion(True)
    resid, Theta, rho = ka3(E)
    disp = dispersion_check()
    OUT["KA3"] = dict(L2_residual_vs_record=str(resid), L2_PASS=bool(resid == 0), dispersion=disp,
                      PASS=bool(resid == 0 and disp["PASS"] and disp["V_mu0_closed_form_ok"]))
    log(f"KA3 L2 vs record residual = {resid}; dispersion root = rho(k^2/chi - K): {disp['PASS']}; "
        f"V(mu=0) = {disp['V_mu0']} closed form ok {disp['V_mu0_closed_form_ok']}")
    vt, raw = vertices(E)
    OUT["vertices"] = vt
    log(f"V1: coefficient of dD |grad dsig|^2 (x-component) = {vt['V1_coeff_dD_gradsig2']}; of dphi = "
        f"{vt['V1_coeff_dphi_gradsig2']}; of dsig_t = {vt['V1_coeff_dsigt_gradsig2']}")
    log(f"V2: coefficient of dD^3 = {vt['V2_coeff_dD3']}")
    log(f"W3 (cubic in dP alone) = {vt['W3_terms'][:300]}")
    s = E["sym"]
    K, mu = s["K"], s["mu"]
    # check V1 = -(dD - mu^2 dXi1/K)|grad dsig|^2/2 exactly
    v1_dD, v1_dph, v1_dst, v2 = raw
    okV1 = (sp.simplify(v1_dD + sp.Rational(1, 2)) == 0 and sp.simplify(v1_dph - mu ** 2 / (2 * K)) == 0
            and sp.simplify(v1_dst + mu ** 2 / (2 * K)) == 0)
    OUT["V1_is_minus_drho_tot_gradsig2_over_2"] = bool(okV1)
    log(f"V1 == -(dD - mu^2 dXi1/K)|grad dsig|^2/2 exactly: {okV1}")

    E2 = pn_expansion(False)
    vt2, raw2 = vertices(E2)
    z = all(sp.simplify(x) == 0 for x in raw2[:3])
    OUT["TW2"] = dict(vertices=vt2, V1_vanishes=bool(z), BITES=bool(z and okV1))
    log(f"TW2 (no |grad sigma|^2/2 in Xi): V1 coefficients {vt2['V1_coeff_dD_gradsig2']}, "
        f"{vt2['V1_coeff_dphi_gradsig2']}, {vt2['V1_coeff_dsigt_gradsig2']} -> vanishes {z}; bites {z and okV1}")

    m = minkowski()
    OUT["B1"] = m
    log(f"B1 Minkowski: plane-wave determinant (mu = 0) = {m['det_mu0']}; identically zero: {m['identically_zero_mu0']}")
    log(f"B1 Minkowski: with mu_K: det = {m['det_mu']}; identically zero: {m['identically_zero_mu']}")
    # cubic on B1: V1 at Dbar = 0 is unchanged (it does not involve the background): -dD |grad dsig|^2 / 2
    OUT["B1"]["cubic_V1_on_B1"] = "-(dD - mu_K^2 dXi1/K) |grad dsig|^2 / 2 (background-independent; non-zero)"
    OUT["ALL_KA_PASS"] = bool(r["PASS"] and OUT["KA3"]["PASS"])
    OUT["ALL_TWINS_BITE"] = bool(OUT["TW1"]["BITES"] and OUT["TW2"]["BITES"])
    log(f"ALL KA PASS (KA1, KA3): {OUT['ALL_KA_PASS']}; ALL TWINS BITE: {OUT['ALL_TWINS_BITE']}")
    json.dump(OUT, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
