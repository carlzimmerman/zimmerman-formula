"""DEX1 sympy: energy conservation of the candidate dark-energy exchange forms for ACT2's switch (criteria sha256 5f73ad81...).
Usage: python3 -I -B dex1_derive.py OUT.json [MUTATE]
Toy model (one element, Newtonian order): the clock's held mode q with momentum N = m(t) qdot (m = mu^2/K, stepped by
the count rule n(t)), energy H_c = N^2/(2 m) + U(q). The step's work per unit time is -dm/dt qdot^2/2 (Noether for an
explicit time dependence) = ACT2's E2 integrand; its integral across the step is W_sw.
"""
import sys, json
import sympy as sp

MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
t = sp.symbols("t", real=True)
out = {"mutate": MUT}

q = sp.Function("q")(t)
m = sp.Function("m", positive=True)(t)       # m(t) = mu_K(n(t))^2 / K, a rule (explicit t)
U = sp.Function("U")
qd = q.diff(t)

# clock: L_c = m qdot^2/2 - U(q); EL: d/dt(m qdot) = -U'(q)
Lc = m * qd**2 / 2 - U(q)
EL_c = sp.Eq((m * qd).diff(t), -sp.Derivative(U(q), q).doit())
qdd = sp.solve(EL_c, q.diff(t, 2))[0]
Hc = m * qd**2 / 2 + U(q)                    # = N qdot - L_c
dHc = sp.simplify(Hc.diff(t).subs(q.diff(t, 2), qdd))
out["T0_dHc_dt"] = str(dHc)
out["T0_equals_minus_dLdt_explicit"] = bool(sp.simplify(dHc - (-(sp.diff(Lc, m) * m.diff(t)))) == 0)

# ---------- form (i): rho_DE (constant b, or V(psi) of a DE scalar) enters mu_K / W ----------
psi = sp.Function("psi")(t)
V = sp.Function("V")
mm = sp.Function("M2")                          # m = M2(t, psi): count rule (explicit t) times a psi dependence
Li = mm(t, psi) * qd**2 / 2 - U(q) + psi.diff(t)**2 / 2 - V(psi)
# Euler-Lagrange for q and psi
eqs = [sp.diff(Li, f.diff(t)).diff(t) - sp.diff(Li, f) for f in (q, psi)]
sol = sp.solve(eqs, [q.diff(t, 2), psi.diff(t, 2)], dict=True)[0]
Ei = sum(f.diff(t) * sp.diff(Li, f.diff(t)) for f in (q, psi)) - Li
dEi = sp.simplify(Ei.diff(t).subs(sol))
# compare with -dL/dt|explicit = -(d_1 M2) qdot^2/2
d1M2 = sp.Subs(sp.Derivative(mm(sp.Symbol("tt"), psi), sp.Symbol("tt")), sp.Symbol("tt"), t).doit()
res_i = sp.simplify(dEi + d1M2 * qd**2 / 2)
out["form_i"] = dict(dE_total_dt=str(dEi), residual_vs_minus_explicit=str(res_i),
                     explicit_step_survives=bool(res_i == 0 and dEi != 0),
                     note="total energy changes by exactly -d_t M2|explicit qdot^2/2: the count step is not paid by psi; "
                          "with constant rho_DE there is no psi at all (the term does no work)")

# ---------- form (ii-b): rolling DE scalar with exchange along d phi ----------
phi = sp.Function("phi")(t)
a = sp.Function("a", positive=True)(t)
Vp = sp.Function("Vp")
Hh = a.diff(t) / a
sgn = +1 if MUT else -1                      # correct: DE loses what the clock gains
# per comoving volume a^3: clock energy E_c = a^3 Hc_density; DE eq: phidd + 3 H phid + V' = sgn * qdens / phid
qdens = sp.Symbol("qdens")                   # injection density rate = dHc/dt per volume (from the clock's own step)
phid = phi.diff(t)
phidd_sol = -3 * Hh * phid - sp.Derivative(Vp(phi), phi).doit() + sgn * qdens / phid
rho_phi = phid**2 / 2 + Vp(phi); p_phi = phid**2 / 2 - Vp(phi)
# held clock energy density e_c obeys (non-relativistic, held with the galaxy): d(a^3 e_c)/dt = a^3 qdens
Ec = sp.Function("Ec")(t)
dEc = a**3 * qdens
dEphi = (a**3 * rho_phi).diff(t).subs(phi.diff(t, 2), phidd_sol) + p_phi * (a**3).diff(t)
res_iib = sp.simplify(dEc + dEphi)
out["form_iib"] = dict(dE_clock_plus_dE_phi_plus_pdV=str(res_iib), conserved=bool(res_iib == 0),
                       phi_equation="phidd + 3 H phid + V'(phi) = %s q / phid" % ("+" if MUT else "-"),
                       needs_phid_nonzero=True)
# covariant: d_mu T^mu_nu(phi) = (Box phi - V') d_nu phi  (canonical scalar; sympy check in 1+1 flat)
x = sp.symbols("x", real=True)
f = sp.Function("f")(t, x)
eta = sp.diag(-1, 1)
X = [t, x]
dphi = [f.diff(v) for v in X]
dphi_up = [sum(eta[i, j] * dphi[j] for j in range(2)) for i in range(2)]
Lf = -sp.Rational(1, 2) * sum(dphi_up[i] * dphi[i] for i in range(2)) - Vp(f)
T = [[dphi_up[mu] * dphi[nu] + (Lf if mu == nu else 0) for nu in range(2)] for mu in range(2)]  # T^mu_nu
boxf = sum(eta[i, i] * f.diff(X[i], 2) for i in range(2))
cov_res = [sp.simplify(sum(T[mu][nu].diff(X[mu]) for mu in range(2)) - (boxf - sp.Derivative(Vp(f), f).doit()) * dphi[nu]) for nu in range(2)]
out["scalar_divergence_identity_residual"] = [str(r) for r in cov_res]
out["scalar_exchange_is_along_dphi"] = all(r == 0 for r in cov_res)

# ---------- form (ii-a): interacting vacuum V(t, x) ----------
Vv = sp.Function("Vvac")(t, x)
Tvac = [[-Vv if mu == nu else sp.Integer(0) for nu in range(2)] for mu in range(2)]  # T^mu_nu = -V delta
div_vac = [sp.simplify(sum(Tvac[mu][nu].diff(X[mu]) for mu in range(2))) for nu in range(2)]
out["form_iia"] = dict(div_T_vac=[str(d) for d in div_vac],
                       note="d_mu T^mu_nu(vac) = -d_nu V: energy exchange Vdot = -q pays the step locally (box toy below), "
                            "but a pinned depletion V(x) exerts the spatial force +d_i V on the receiving sector forever")
Vt = sp.Function("Vt")(t)
res_iia = sp.simplify(qdens + (Vt.diff(t)).subs(Vt.diff(t), (-qdens if not MUT else qdens)))
out["form_iia"]["box_energy_residual"] = str(res_iia)
out["form_iia"]["conserved"] = bool(res_iia == 0)

# ---------- form (iii): AC2q, clock = DE scalar; restore a K(Q) step on it; payer V(phi) on the same field ----------
mu2 = sp.Function("mu2", positive=True)(t)
th = sp.Function("th")(t)
Liii = mu2 * (th.diff(t) - 1)**2 / 2 - Vp(th)
ELiii = sp.diff(Liii, th.diff(t)).diff(t) - sp.diff(Liii, th)
charge = sp.diff(Liii, th.diff(t))
out["form_iii"] = dict(charge_equation="d/dt[%s] = %s" % (charge, sp.simplify(-sp.Derivative(Vp(th), th).doit())),
                       )
sol3 = sp.solve(ELiii, th.diff(t, 2))[0]
E3 = th.diff(t) * charge - Liii
dE3 = sp.simplify(E3.diff(t).subs(th.diff(t, 2), sol3))
res3 = sp.simplify(dE3 + mu2.diff(t) * (th.diff(t) - 1)**2 / 2)
out["form_iii"]["dE_dt"] = str(dE3)
out["form_iii"]["residual_vs_minus_explicit_step"] = str(res3)
out["form_iii"]["explicit_step_survives"] = bool(res3 == 0 and dE3 != 0)
out["form_iii"]["note"] = ("one shift-symmetric field: the only reservoir besides the stepped h-term is V(phi), which makes charge "
                           "(R541B's dC/dt = -a^3 V'), acts wherever phidot != 1 (not only at the switch), and leaves the "
                           "explicit step's work unpaid")

# ---------- words from K-CONS (structural part) ----------
out["K_CONS"] = {"i": "explicit step survives" if out["form_i"]["explicit_step_survives"] else "?",
                 "iia": "PASS" if out["form_iia"]["conserved"] else "FAIL",
                 "iib": "PASS" if out["form_iib"]["conserved"] else "FAIL",
                 "iii": "explicit step survives" if out["form_iii"]["explicit_step_survives"] else "?"}
json.dump(out, open(sys.argv[1], "w"), indent=1)
for k, v in out.items():
    print(k, ":", v)
