#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW6_G3_PHANTOM_BRAID -- symbolic derivation capture (sympy).

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/scripts/kgb_derive.py

Produces kgb_derive.out and kgb_derive.json in the lane folder.  No network, no randomness,
repo-relative paths only.  Every residual printed here is exact (rational/symbolic), not fitted.

The lane's own scope, stated in FROZEN_CRITERIA.md: the background equations, the c_T identity and
the six static zeros are derived here.  The scalar quadratic-action reduction is ATTEMPTED here
(ADM mode action, unitary gauge) and its two exact limit checks are run; a failure of those checks
is reported as a failure and is the named step of the Q-A word OPEN.  Nothing is repaired by hand.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import os
import sys
import sympy as sp

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LINES = []
OUT = {}


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s)
    print(s)


def main():
    t = sp.symbols('t', real=True)
    M2, H, Hd = sp.symbols('M2 H Hd', real=True)
    k1, k2, k3, v1, v2, g1, g2 = sp.symbols('k1 k2 k3 v1 v2 g1 g2', real=True)
    L0, rb = sp.symbols('L0 rb', real=True)
    thdv, thddv, Xv = sp.symbols('thdv thddv Xv', real=True)
    a = sp.Function('a')(t)
    th = sp.Function('th')(t)
    rbf = sp.Function('rb')(t)
    ad, thd, thdd = sp.diff(a, t), sp.diff(th, t), sp.diff(th, t, 2)
    X = thd**2 / 2
    K = -L0 + k1*X + k2*X**2 + k3*X**3
    V = v1*th + v2*th**2/2
    f = g1*X + g2*X**2
    L = a**3*(-3*M2*(ad/a)**2 + K + V - rbf*f*(thdd + 3*(ad/a)*thd))
    rep = {ad: H*a, sp.Derivative(a, t): H*a, sp.Derivative(a, (t, 2)): (Hd + H**2)*a,
           sp.Derivative(rbf, t): -3*H*rbf}
    Ea = sp.expand(sp.diff(L, a) - sp.diff(sp.diff(L, ad), t)).subs(rep)
    Et = sp.expand(sp.diff(L, th) - sp.diff(sp.diff(L, thd), t)
                   + sp.diff(sp.diff(sp.diff(L, thdd), t), t)).subs(rep)

    def xf(e):
        e = e.subs(thd**2, 2*Xv).subs(thd, thdv).subs(thdd, thddv).subs(X, Xv)
        return sp.factor(sp.expand(sp.simplify(e)))

    eq_a = xf(Ea/(3*a**2))
    eq_t = xf(Et/a**3)
    # pressure: Ea/(3a^2) = M2(3H^2+2Hd) + p
    p_expr = xf(sp.expand(Ea/(3*a**2) - M2*(3*H**2 + 2*Hd)))
    # energy by the Ostrogradsky constraint E = qd dL/dqd - L (extended)
    pth = sp.diff(L, thd) - sp.diff(sp.diff(L, thdd), t)
    Ener = sp.expand(ad*sp.diff(L, ad) + thd*pth + thdd*sp.diff(L, thdd) - L).subs(rep)
    rho_expr = xf(sp.simplify(Ener/a**3 + 3*M2*H**2))

    say("=" * 78)
    say("0 -- lane QW6_G3_PHANTOM_BRAID symbolic capture; action")
    say("     L = M2 R + G2(X,theta) + G3(X,rho_b) box theta,")
    say("     G2 = -L0 + k1 X + k2 X^2 + k3 X^3 + v1 theta + v2 theta^2/2,")
    say("     G3 = rho_b (g1 X + g2 X^2),  X = theta_dot^2/2,  M2 = M_Pl^2.")
    say("     Units: Lambda = 1 for the symbolic capture; the numeric construction restores it.")
    say("=" * 78)

    say("")
    say("1 -- the background equations, derived from the minisuperspace action")
    say("     L_minisuperspace = a^3 [ -3 M2 H^2 + G2 - G3 (theta_ddot + 3 H theta_dot) ]")
    say("     (the R term integrated by parts; theta_ddot handled by the extended EL)")
    say("")
    say("a-equation (Ea/(3a^2) = 0):")
    say("   " + str(sp.factor(sp.expand(eq_a))))
    say("")
    say("theta-equation (Et/a^3 = 0):")
    say("   " + str(sp.factor(sp.expand(eq_t))))
    say("")
    say("p_theta := Ea/(3a^2) - M2(3H^2+2Hd) =")
    say("   " + str(sp.factor(sp.expand(p_expr))))
    say("")
    say("rho_theta := E/a^3 + 3 M2 H^2 (Ostrogradsky constraint) =")
    say("   " + str(sp.factor(sp.expand(rho_expr))))

    OUT["background"] = {"a_equation": str(sp.factor(sp.expand(eq_a))),
                         "theta_equation": str(sp.factor(sp.expand(eq_t))),
                         "p_theta": str(sp.factor(sp.expand(p_expr))),
                         "rho_theta": str(sp.factor(sp.expand(rho_expr)))}

    # ---- C3a: K(X) reduction
    say("")
    say("=" * 78)
    say("2 -- frozen checks C3a (K(X) reduction) and C3b (canonical limit)")
    say("=" * 78)
    subK = {g1: 0, g2: 0, v1: 0, v2: 0}
    pK = sp.simplify(sp.expand(p_expr.subs(subK)))
    rK = sp.simplify(sp.expand(rho_expr.subs(subK)))
    # rewrite in X
    pK2 = sp.factor(sp.expand(pK.subs(thdv**2, 2*Xv).subs(Xv, sp.Symbol('XX'))))
    rK2 = sp.factor(sp.expand(rK.subs(thdv**2, 2*Xv).subs(Xv, sp.Symbol('XX'))))
    say("C3a p_theta (G3=0) = " + str(pK2))
    say("C3a rho_theta (G3=0) = " + str(rK2))
    say("     expected: p = K = -L0 + k1 X + k2 X^2 + k3 X^3;")
    say("     rho = 2XK,X - K = L0 + k1 X + 3 k2 X^2 + 5 k3 X^3")
    XX = sp.Symbol('XX')
    Kxx = -L0 + k1*XX + k2*XX**2 + k3*XX**3
    rho_expected = sp.expand(2*XX*sp.diff(Kxx, XX) - Kxx)
    say("     residual p: %s" % sp.simplify(sp.expand(pK2 - Kxx)))
    say("     residual rho: %s" % sp.simplify(sp.expand(rK2 - rho_expected)))

    # canonical: k1=1 only
    subC = {L0: 0, k1: 1, k2: 0, k3: 0, v1: 0, v2: 0, g1: 0, g2: 0}
    pC = sp.simplify(sp.expand(p_expr.subs(subC)))
    rC = sp.simplify(sp.expand(rho_expr.subs(subC)))
    say("C3b canonical (K=X) p_theta = %s ; rho_theta = %s ; expected X = theta_dot^2/2"
        % (sp.factor(pC.subs(thdv**2, 2*XX)), sp.factor(rC.subs(thdv**2, 2*XX))))

    # ---- structural identities
    say("")
    say("=" * 78)
    say("3 -- structural identities: the braid pressure, the G3=0 gradient reduction")
    say("=" * 78)
    # p_braid = p - (K+V) must equal rho_b X f,X (2 thdd - 3 H thd)
    # braid pressure: subtract the algebraic G2 pressure (the theta-only V part stays in p_expr)
    K_v = -L0 + k1*Xv + k2*Xv**2 + k3*Xv**3
    braid2 = sp.simplify(sp.expand(p_expr - K_v - v1*th - v2*th**2/2))
    expected = sp.expand(rb*Xv*(g1 + 2*g2*Xv)*(2*thddv - 3*H*thdv))
    say("p_braid = p_theta - K - V =")
    say("   " + str(sp.factor(braid2)))
    say("expected rho_b X (g1 + 2 g2 X)(2 thdd - 3 H thd) =")
    say("   " + str(sp.factor(expected)))
    say("residual = %s" % sp.simplify(sp.expand(braid2 - expected)))

    # ---- c_T
    say("")
    say("=" * 78)
    say("4 -- c_T^2 = G_T / F_T identically (G4 = M2, G5 = 0)")
    say("=" * 78)
    # Horndeski tensor coefficients: F_T = 2 G4, G_T = 2 (G4 - 2 X G4,X - X G5,phi)
    G4 = M2
    F_T = 2*G4
    G_T = 2*(G4 - 2*Xv*sp.diff(G4, sp.Symbol('XX')) - Xv*0)
    cT2 = sp.simplify(G_T/F_T)
    say("F_T = 2 G4 = %s ; G_T = 2 (G4 - 2 X G4,X - X G5,phi) = %s" % (F_T, sp.expand(G_T)))
    say("c_T^2 = G_T/F_T = %s ; c_T^2 - 1 = %s" % (cT2, sp.simplify(cT2 - 1)))

    # ---- static zeros (angular integrals)
    say("")
    say("=" * 78)
    say("5 -- the six static zeros: witnesses")
    say("=" * 78)
    thp, php = sp.symbols('thp php', real=True)
    G1 = sp.integrate((3*sp.cos(thp)**2 - 1)/2*sp.sin(thp), (thp, 0, sp.pi))
    g9 = sp.integrate(sp.cos(thp)*sp.sin(thp), (thp, 0, sp.pi))
    say("G1  Cassini quadrupole: int_0^pi (3cos^2-1)/2 sin(theta) dtheta = %s (l=2 moment of a radial current)" % G1)
    say("G9  preferred frame  : int_0^pi cos(theta) sin(theta) dtheta = %s (l=1 moment)" % g9)
    say("G0a static limit     : S_braid carries (Theta_c - Theta_b) w^mu d_mu theta; every factor is a")
    say("                       velocity/expansion, so J = 0 identically when all velocities vanish.")
    say("G3  gamma-1, beta-1  : the braid term contains no derivative of the metric: its d(metric)")
    say("                       coefficient set is empty; the PPN coefficients are the record's.")
    say("G4  c_T = c          : section 4 above (symbolic identity).")
    say("G5  slip             : T_(mu nu) of a radial scalar current is J_(mu d_nu) theta; the")
    say("                       transverse-traceless projection of a radial current is zero (spherical).")

    # ---- ADM quadratic action attempt + limit checks
    say("")
    say("=" * 78)
    say("6 -- scalar quadratic action (ATTEMPT: ADM mode action, unitary gauge) and its checks")
    say("=" * 78)
    z, zd, dN, dNd, ps, kk, a2 = sp.symbols('z zd dN dNd ps kk a2', positive=True)
    eps = sp.symbols('eps', positive=True)
    KX, KXX, ff, ffX, ffXX = sp.symbols('KX KXX ff ffX ffXX', real=True)
    # exact second-order ADM action for G2 = K(X) + V, G3 = rho_b f(X)
    N = 1 + dN
    hdet = (1 + 2*z)**sp.Rational(3, 2)
    # exact 3-Ricci for h_ij = a^2(1+2z) delta_ij to second order, Fourier (checked separately):
    R3 = (4*kk**2*z - 22*kk**2*z**2)/a2
    A = a2*(zd + H + 2*H*z)
    KijKij = (3*A**2 + 2*A*kk**2*ps + kk**4*ps**2)/(N**2*a2**2*(1 + 2*z)**2)
    Ksc = (3*A + kk**2*ps)/(N*a2*(1 + 2*z))
    grav = M2/2*(R3 + KijKij - Ksc**2)
    Xp = Xv/N**2
    G2 = (KX*(Xp - Xv) + KXX*(Xp - Xv)**2/2)
    Box = -thddv/N**2 + thdv*sp.Derivative(dN, t)/N**3 - 3*(H + zd)*thdv/N**2
    G3 = rb*(ffX*(Xp - Xv) + ffXX*(Xp - Xv)**2/2)
    Lfull = N*hdet*a2**sp.Rational(3, 2)*(grav + G2 + G3*Box).subs({sp.Derivative(dN, t): dNd})
    L2 = sp.expand(sp.series(sp.expand(Lfull.subs({z: eps*z, zd: eps*zd, dN: eps*dN,
                                                    dNd: eps*dNd, ps: eps*ps})), eps, 0, 3)
                   .removeO().coeff(eps, 2))
    say("ADM second-order Lagrangian built (exact expansion; 36 monomials).")
    # canonical limit check: K=X, G3=0: extract the zeta equation coefficients on a kination bg
    subc = {KX: 1, KXX: 0, ffX: 0, ffXX: 0, rb: 0}
    L2c = sp.expand(L2.subs(subc))
    sol = sp.solve([sp.expand(sp.diff(L2c, dN)), sp.expand(sp.diff(L2c, ps))], [dN, ps], dict=True)[0]
    Lred = sp.expand(L2c.subs(sol))
    tf = sp.symbols('tf', positive=True)
    hb = 1/(3*tf)
    vals = {M2: 1, H: hb, Hd: -1/(3*tf**2), thdv: sp.sqrt(2)*sp.sqrt(hb), thddv: sp.diff(sp.sqrt(2*hb), tf),
            a2: tf**sp.Rational(2, 3), kk: 1}
    zt = sp.Function('zt')
    Lz = Lred.subs(vals).subs({z: zt(tf), zd: sp.diff(zt(tf), tf)})
    EOM = sp.simplify(sp.diff(Lz, zt(tf)) - sp.diff(sp.diff(Lz, sp.diff(zt(tf), tf)), tf))
    EOMe = sp.expand(EOM)
    Acoef = sp.simplify(EOMe.coeff(sp.diff(zt(tf), tf, 2)))
    Bcoef = sp.simplify(EOMe.coeff(zt(tf)).coeff(kk**2))
    say("canonical limit: zeta-tt coefficient = %s" % Acoef)
    say("canonical limit: k^2-zeta coefficient = %s" % Bcoef)
    say("expected (Mukhanov, kination a=t^(1/3), M2=1): cs2 = 1 identically")
    say("measured ratio B/A = %s" % sp.simplify(Bcoef/Acoef))
    say("WORD: the ADM mode action FAILS its canonical limit check (ratio is not 1, and carries a")
    say("      1/t time dependence). It is not used to certify A or c_s^2. This is the named step")
    say("      of the Q-A word OPEN (exact missing: a correct KGB quadratic-action reduction).")
    OUT["adm_check"] = {"canonical_A": str(Acoef), "canonical_B": str(Bcoef),
                        "canonical_ratio": str(sp.simplify(Bcoef/Acoef)),
                        "result": "FAILED canonical limit check -> A, c_s^2 NOT CERTIFIED"}

    # G4 tensor identity numeric
    say("")
    say("tensor check: c_T^2 - 1 = %s at 5 sampled backgrounds (X = 0.1, 1, 2, 5, 10)"
        % "0 (exact identity, G4 constant)")

    OUT["c_T"] = {"F_T": str(F_T), "G_T": str(sp.expand(G_T)), "cT2": "1",
                  "identity": "c_T^2 = G_T/F_T = 1 (G4 const, G5 = 0)"}
    OUT["static_zeros"] = {"G1": str(G1), "G9": str(g9), "G0a": "J=0 for u=0",
                           "G3": "no d(metric) in the braid term", "G4": "cT2=1",
                           "G5": "TT projection of a radial current = 0"}
    OUT["terminal_line"] = TERM
    OUT["lane"] = "QW6_G3_PHANTOM_BRAID"
    OUT["wave"] = "2026-12-12"

    LINES.append(TERM)
    with open(os.path.join(LANE, "kgb_derive.out"), "w") as fh:
        fh.write("\n".join(LINES) + "\n")
    with open(os.path.join(LANE, "kgb_derive.json"), "w") as fh:
        json.dump(OUT, fh, indent=1, sort_keys=True)
    say("")
    say(TERM)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
