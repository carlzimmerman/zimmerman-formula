"""DOF1 case (e): form C version 0 (FMC1 FROZEN_CRITERIA section 1), a construction programme; information only.
DEPARTURES D2 (83e836d598).  Also the dust-sector (case d) decoupled khronon spectrum and twin TW2 on it.
Usage: python3 dof1_formc.py [--mutate]   (--mutate = TW5: S(y) = y instead of y^2/(1+y^2); E4 must then show a first-order term)
Units c = 1, K = 4 pi G inside the symbolic parts; SI only for the densities quoted at the end."""
import json, sys
import sympy as sp

MUT = "--mutate" in sys.argv
out = {"mutate": MUT}
K, mu, mus, k, Qb, a0, ab, vb, rho, U0 = sp.symbols("K mu_K mu_s k Qbar a0 a_b v_b rho_s U", positive=True)
w2 = sp.Symbol("omega2")
y = sp.Symbol("y", positive=True)
S = (lambda q: q) if MUT else (lambda q: q ** 2 / (1 + q ** 2))


def log(*a):
    print(*a, flush=True)


# ---------- (d) dust sector, decoupled khronon (flat metric, gravity off): tau = Qbar t + pi ----------
# L = Pk(Q) + J(|A|) with J ~ |A|^2/(2K) at P = 0 (A = 0 background); Q = sqrt((Qbar + pid)^2 - piz^2); A_z = -d_z pid/Qbar
s_ = sp.Symbol("s")                                    # s = +1 adopted, -1 twin TW2
pid, piz, pidz = sp.symbols("pid piz pidz")
Qx = sp.sqrt((Qb + pid) ** 2 - piz ** 2)
Pk = s_ * mu ** 2 * (Qx - 1) ** 2 / (2 * K)
L = Pk + (pidz / Qb) ** 2 / (2 * K)
L2 = sp.expand(sp.series(sp.series(L, pid, 0, 3).removeO(), piz, 0, 3).removeO())
kin = sp.simplify(2 * L2.coeff(pid, 2).subs(piz, 0) + 2 * L2.coeff(pidz, 2) * k ** 2)     # coefficient of omega^2 |pi|^2
grad = sp.simplify(-2 * L2.coeff(piz, 2).subs(pid, 0))                                     # coefficient of k^2 |pi|^2
om2 = sp.simplify(grad * k ** 2 / kin)
log("(d) dust, decoupled: kinetic", kin, " gradient", grad, " omega^2 =", om2)
cs2_lowk = sp.simplify(sp.limit(om2.subs(s_, 1) / k ** 2, k, 0))
om2_highk = sp.simplify(sp.limit(om2.subs(s_, 1), k, sp.oo))
log("   adopted: c_s^2(k -> 0) =", cs2_lowk, "; omega^2(k -> oo) =", om2_highk, "; Qbar = 1 gives omega^2 =", sp.simplify(om2.subs({s_: 1, Qb: 1})))
rhoQ = mu ** 2 * (Qb - 1) / K
chi = sp.simplify(rhoQ * k ** 2 / om2.subs(s_, 1))
log("   omega^2 = rho_Q k^2 / chi with chi =", chi, "(the record's form rho (k^2/chi - K) without the Jeans term)")
kin_tw2 = sp.simplify(kin.subs(s_, -1))
log("   TW2 (mu_K^2 -> -mu_K^2): kinetic", kin_tw2, "-> negative for k < mu_K Qbar (GHOST); zero at k = mu_K Qbar")
out["d_dust"] = {"kinetic": str(kin), "gradient": str(grad), "omega2": str(om2), "cs2_lowk": str(cs2_lowk),
                 "omega2_highk": str(om2_highk), "chi": str(chi), "TW2_kinetic": str(kin_tw2),
                 "TW2_bites": bool(sp.simplify(kin_tw2.subs({k: mu * Qb / 2})) < 0)}

# ---------- (e) form C ----------
# E1: sigma's kinetic coefficient in tau's unitary gauge, general (non-aligned) gradient g2 = h^ij d_i sigma d_j sigma
sd, N, g2, Usym = sp.symbols("sigmadot N g2 Ub", positive=True)
Qs = sp.sqrt(sd ** 2 / N ** 2 - g2)
Peff = (mus ** 2 / K) * ((Qs - 1) ** 2 / 2 - (Qs - 1) * Usym)          # K_s/(2K)-normalised sigma sector + barrier
kin_s = sp.simplify(sp.diff(Peff, sd, 2))
Qsym = sp.Symbol("Q_s", positive=True)
kin_s_Q = sp.simplify(kin_s.subs(sd, N * sp.sqrt(Qsym ** 2 + g2)))
log("(e)1 sigma kinetic coefficient d2L/dsigmadot^2 =", kin_s_Q)
log("     aligned (g2 = 0):", sp.simplify(kin_s_Q.subs(g2, 0)))
Pp_ = sp.diff((mus ** 2 / K) * ((Qsym - 1) ** 2 / 2 - (Qsym - 1) * Usym), Qsym)
log("     P_eff'(Q_s) =", sp.factor(Pp_), "; P_eff'' =", sp.diff(Pp_, Qsym), "; conserved charge density = P_eff' =",
    "mu_s^2 (Q_s - 1 - U)/K (not rho_s where U != 0)")
cs2_sig = sp.simplify(Pp_ / (Qsym * sp.diff(Pp_, Qsym)))
log("     sigma c_s^2 = P'/(Q P'') =", cs2_sig)
out["e1"] = {"kin_sigma": str(kin_s_Q), "kin_aligned": str(sp.simplify(kin_s_Q.subs(g2, 0))), "cs2_sigma": str(cs2_sig)}

# E2: the law-clock's acceleration sector J_eff(a) = J(a) - rho_s U(a), a = |A|; Hessian eigenvalues
a = sp.Symbol("a", positive=True)
J = (a0 ** 2 / K) * (a / a0 - sp.log(1 + a / a0))
Ub = (vb ** 2 / 2) * S(a / ab)
Jeff = J - rho * Ub
long_ = sp.simplify(sp.diff(Jeff, a, 2)); trans = sp.simplify(sp.diff(Jeff, a) / a)
log("(e)2 J_eff'' =", long_, ";  J_eff'/a =", trans)
lim0 = sp.simplify(sp.limit(long_, a, 0))
log("     at A = 0 (FRW): both eigenvalues ->", lim0, " -> sign change at K rho_s v_b^2 / a_b^2 = 1" if not MUT else "")
out["e2"] = {"Jeff_long": str(long_), "Jeff_trans": str(trans), "at_A0": str(lim0)}
# critical K rho_s v_b^2/a_b^2 at which each eigenvalue vanishes, as a function of y = a/a_b, with a_b = a0/100
r = sp.Symbol("r", positive=True)                        # r = K rho_s v_b^2 / a_b^2
subs_ab = {ab: a0 / 100}
crit = {}
for name_, ex in [("longitudinal", long_), ("transverse", trans)]:
    exy = sp.simplify((ex * K).subs(rho, r * ab ** 2 / (K * vb ** 2)).subs(a, y * ab).subs(subs_ab))
    rc = sp.solve(sp.Eq(exy, 0), r)
    crit[name_] = rc
    vals = {}
    for yv in [sp.Rational(1, 10), sp.Rational(1, 2), 1, 2, 10, 100]:
        vv = [sp.N(rr.subs(y, yv), 6) for rr in rc]
        vals[str(yv)] = [str(v_) for v_ in vv]
    log(f"     {name_}: eigenvalue zero at r = K rho_s v_b^2/a_b^2 =", vals, "(r above this -> negative; none listed -> no zero)")
    out["e2"][f"rcrit_{name_}"] = vals
# FRW numbers: rho* = a_b^2/(4 pi G v_b^2) = ((1+X) H0 / 10)^2 / (4 pi G) for a_b = a0/100; footing-independent
G = 6.6743e-11; H0 = 67.4e3 / 3.0856775814913673e22; X = 5.41
Ob = 0.0224 / 0.674 ** 2; Oc = X * Ob
rho_crit = 3 * H0 ** 2 / (8 * 3.141592653589793 * G)
frw = {}
for lab, fac in [("a0/10", 10), ("a0/100", 100), ("a0/1000", 1000)]:
    ratio_ab_vb = (1 + X) * H0 * 10 / fac           # a_b / v_b = (a0/fac) / (a0/(10 (1+X) H0))
    rho_star = ratio_ab_vb ** 2 / (4 * 3.141592653589793 * G)
    today = Oc * rho_crit / rho_star
    zc = (1 / today) ** (1 / 3) - 1 if today < 1 else None
    frw[lab] = {"rho_star_kg_m3": rho_star, "rho_star_over_rho_crit": rho_star / rho_crit, "rho_c_today_over_rho_star": today,
                "z_cross": zc}
    log(f"     FRW, a_b = {lab}: rho* = {rho_star:.3e} kg/m^3 = {rho_star/rho_crit:.4f} rho_crit; cold share today / rho* = {today:.4f};"
        f" coefficient negative for z > {zc if zc is None else round(zc, 4)} (both footings: a_b/v_b does not depend on a0)")
out["e2"]["FRW"] = frw
# (N, P) second-class block at P = 0 with the barrier: S_eff = mu^2/(K N0^3) + k^2/N0 [1/K - rho_s U''(0)]  (F'' = 0 at Pi = 0)
N0 = sp.Symbol("N0", positive=True)
Upp0 = sp.limit(sp.diff(Ub, a, 2), a, 0)
Seff = mu ** 2 / (K * N0 ** 3) + k ** 2 / N0 * (1 / K - rho * Upp0)
kstar = sp.solve(sp.Eq(Seff, 0), k)
log("     S_eff(P = 0) =", sp.simplify(Seff), "; zero at k* =", kstar, "(exists iff K rho_s U''(0) > 1)")
out["e2"]["Seff"] = str(Seff); out["e2"]["kstar"] = str(kstar)
# sigma's gradient sign about an unrelaxed background (Q_s - 1 = K rho_c / mu_s^2) where U is on
mus_SI = 1e9 / 3.0856775814913673e22; c = 299792458.0
vb_c = {"canonical": 668.5e3 / c, "alt": 807.9e3 / c}
for foot, v_ in vb_c.items():
    Uplat = v_ ** 2 / 2
    for rho_c in [2.2e-27, 1e-24, 1e-21]:
        Qm1 = 4 * 3.141592653589793 * G * rho_c / c ** 2 / mus_SI ** 2
        log(f"     sigma, {foot}: rho_c {rho_c:.1e} kg/m^3 -> Q_s - 1 = {Qm1:.3e} vs plateau U = {Uplat:.3e}:"
            f" c_s^2 = {(Qm1 - Uplat):.3e} ({'GRADIENT-UNSTABLE' if Qm1 < Uplat else 'stable'}); |c_s| = {abs(Qm1 - Uplat) ** 0.5 * c / 1e3:.1f} km/s")
        out.setdefault("e2_sigma", []).append({"footing": foot, "rho_c": rho_c, "Qs_minus_1": Qm1, "U_plateau": Uplat,
                                               "cs2": Qm1 - Uplat})
    rho_extra = mus_SI ** 2 * c ** 2 * Uplat / (4 * 3.141592653589793 * G)
    log(f"     relaxed reading (Q_s - 1 = U + K rho_c/mu_s^2): rho_s = mu_s^2 (Q_s - 1)/K exceeds the charge by {rho_extra:.2e} kg/m^3 ({foot})")
    out.setdefault("e2_relaxed_extra", {})[foot] = rho_extra

# E3: static weak equation sign from the action (plane-symmetric static field, quadratic order), and the total charge
z_ = sp.Symbol("z", real=True)
Phi, Psi, rh = sp.Function("Phi")(z_), sp.Function("Psi")(z_), sp.Function("rho")(z_)
# static, h = (1 - 2 Psi) delta, N = 1 + Phi:  N sqrt(h) R3/(4K) to quadratic order (sympy below), + mu^2 Phi^2/(2K) + J + matter -rho N sqrt(h)
e = sp.Symbol("e")
hfac = 1 - 2 * e * Psi
Nf = 1 + e * Phi
# conformally flat 3-metric h = hfac delta, fields of z only: R3 = -(2/hfac^2)[2 hfac'' - (3/2) hfac'^2/hfac] (sympy-derived below)
hm = sp.diag(hfac, hfac, hfac)
crd = [sp.Symbol("xx"), sp.Symbol("yy"), z_]
hinv = hm.inv()
Gam = [[[sum(hinv[kq, l] * (sp.diff(hm[j, l], crd[i]) + sp.diff(hm[i, l], crd[j]) - sp.diff(hm[i, j], crd[l])) for l in range(3)) / 2
         for j in range(3)] for i in range(3)] for kq in range(3)]
Ric = sp.Matrix(3, 3, lambda i, j: sum(sp.diff(Gam[kq][i][j], crd[kq]) for kq in range(3)) - sum(sp.diff(Gam[kq][i][kq], crd[j]) for kq in range(3))
                + sum(Gam[kq][kq][l] * Gam[l][i][j] for kq in range(3) for l in range(3))
                - sum(Gam[kq][j][l] * Gam[l][i][kq] for kq in range(3) for l in range(3)))
R3 = sum(hinv[i, j] * Ric[i, j] for i in range(3) for j in range(3))
sqh = hfac ** sp.Rational(3, 2)
Ast = sp.diff(sp.log(Nf), z_)
Lst = Nf * sqh * (R3 / (4 * K) + mu ** 2 * (1 / Nf - 1) ** 2 / (2 * K)) + Nf * sqh * Ast ** 2 / (2 * K) * sp.Symbol("jJ") - e * rh * Nf      # dust at rest: -rho_* N, rho_* = rho sqrt(h) fixed
from sympy.calculus.euler import euler_equations
L2s = sp.expand(sp.series(Lst, e, 0, 3).removeO())
L2s = L2s.coeff(e, 2) + L2s.coeff(e, 1) * 0
eqs = euler_equations(L2s, [Phi, Psi], z_)
sol = sp.solve([eq.lhs for eq in eqs], [sp.diff(Phi, z_, 2), sp.diff(Psi, z_, 2)], dict=True)
log("(e)3 static weak field, J-term weight jJ (jJ = 0: GR + mu_K only; jJ = 1: J ~ |A|^2/2K at small A):")
for sl in sol:
    for kq, v in sl.items():
        log("     ", kq, "=", sp.simplify(v))
out["e3"] = {"solution": str(sol)}
# total clock charge, regularised: Phi-tilde(k) = K rho-tilde / (mu^2 - k^2 mu_eff) -> at k = 0, int Phi dV = K M / mu^2
Mtot = sp.Symbol("M", positive=True)
charge = -mu ** 2 * (K * Mtot / mu ** 2) / K
log("     total K(Q) charge int mu^2 (Q - 1)/K dV, Q - 1 = -Phi, k -> 0 (regularised):", charge, "(not zero; not absolutely convergent)")
out["e3"]["total_charge_regularised"] = str(charge)

# E4: first variation of U(|A|) about A = 0, and the twin TW5
dA = sp.Symbol("dA", positive=True)                       # |delta A|
Ue = sp.series(Ub.subs(a, e * dA), e, 0, 3).removeO()
first = sp.simplify(Ue.coeff(e, 1)); second = sp.simplify(Ue.coeff(e, 2))
log("(e)4 U(|e dA|) =", sp.simplify(Ue), "; first-order coefficient", first, "; second-order", second)
out["e4"] = {"first_order": str(first), "second_order": str(second), "first_order_vanishes": bool(first == 0)}
log("     ->", "first variation vanishes (no linear change to sigma's dust; tau gets -rho_s U''(0)|dA|^2/2)" if first == 0
    else "FIRST-ORDER term present: rho_s U'(0) |dA| enters the linear equations (non-analytic in dA)")
json.dump(out, open("dof1_formc_MUTATE.json" if MUT else "dof1_formc.json", "w"), indent=1, default=str)
