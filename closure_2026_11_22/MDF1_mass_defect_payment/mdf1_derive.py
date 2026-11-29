"""MDF1 derivations (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): sympy identities for the mass-defect payment of the
count switch. M1(a) canonical energy-momentum identity of ACT2's Lagrangian with a gate m(t, x), the gate source as a
four-vector; M1(b) KA-SKIN closed form + numerical shooting; M1(c) held-stress equilibrium; M1(d) energy ledger with a
rest-mass decrement; M1(e1) a decrement (timelike) cannot equal a spacelike source; M4(a, b) action-level realisations.
Usage: nice -n 19 python3 -I -B mdf1_derive.py OUT.json [MUTATE]
MUTATE: MT1 wrong-sign decrement, MT2 decrement displaced from the event (both must make the ledger fail).
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, time, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import sympy as sp

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
OUT = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
HERE = os.path.dirname(os.path.abspath(__file__))
res = {"lane": "MDF1", "mode": "MUTATE" if MUT else "main",
       "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], "checks": {}}
def chk(name, expr, note=""):
    r = sp.simplify(expr); ok = (r == 0)
    res["checks"][name] = dict(residual=str(r), zero=bool(ok), note=note)
    P(f"  {name}: residual {r} -> {'0' if ok else 'NONZERO'}  {note}")
    return ok

t, x = sp.symbols("t x", real=True)
K = sp.symbols("K", positive=True)
m = sp.Function("m")(t, x); rb = sp.Function("rho_b")(t, x)
Wf = sp.Function("W")
# ---------------------------------------------------------------- M1(a) canonical identity, 1+1D
P("M1(a) canonical energy-momentum identity of L_ACT2 with gate m(t, x) (1+1D, fields phi, P, Phi)")
names = ["phi", "P", "Phi"]
q = {n: sp.Function(n)(t, x) for n in names}
qs = {n: sp.symbols(n + "_s") for n in names}; qts = {n: sp.symbols(n + "_t") for n in names}; qxs = {n: sp.symbols(n + "_x") for n in names}
hS = -(qts["phi"] + qxs["phi"]**2 / 2 + qs["Phi"])
LS = (m / 2) * hS**2 + hS * qxs["P"] - Wf(qs["P"]) - qxs["Phi"]**2 / (2 * K) - rb * qs["Phi"]
sub = {}
for n in names:
    sub[qs[n]] = q[n]; sub[qts[n]] = sp.diff(q[n], t); sub[qxs[n]] = sp.diff(q[n], x)
def onf(e): return e.subs(sub)
L = onf(LS)
EL = {n: onf(sp.diff(LS, qs[n])) - sp.diff(onf(sp.diff(LS, qts[n])), t) - sp.diff(onf(sp.diff(LS, qxs[n])), x) for n in names}
dL_dqt = {n: onf(sp.diff(LS, qts[n])) for n in names}; dL_dqx = {n: onf(sp.diff(LS, qxs[n])) for n in names}
def Tmn(mu, nu):  # T^mu_nu, mu, nu in {t, x}
    dmu = dL_dqt if mu == "t" else dL_dqx
    return sum(dmu[n] * sp.diff(q[n], t if nu == "t" else x) for n in names) - (L if mu == nu else 0)
expl_t = onf(sp.diff(LS, t)); expl_x = onf(sp.diff(LS, x))       # explicit derivative: only through m and rho_b
ok_a = True
for nu, expl in (("t", expl_t), ("x", expl_x)):
    lhs = sp.diff(Tmn("t", nu), t) + sp.diff(Tmn("x", nu), x) + expl + sum(EL[n] * sp.diff(q[n], t if nu == "t" else x) for n in names)
    ok_a &= chk(f"identity_nu_{nu}", sp.expand(lhs), "d_mu T^mu_nu + d_nu L|explicit + Sum EL_q d_nu q = 0 (off shell)")
h_on = onf(hS)
ok_a &= chk("explicit_t_is_gate_plus_baryons", sp.expand(expl_t - (h_on**2 / 2) * sp.diff(m, t) + q["Phi"] * sp.diff(rb, t)))
ok_a &= chk("explicit_x_is_gate_plus_baryons", sp.expand(expl_x - (h_on**2 / 2) * sp.diff(m, x) + q["Phi"] * sp.diff(rb, x)))
N_on = sp.expand(-dL_dqt["phi"])
ok_a &= chk("charge_is_m_h_plus_divP", sp.expand(N_on - (m * h_on + sp.diff(q["P"], x))))
ok_a &= chk("momentum_density_is_N_v", sp.expand(-Tmn("t", "x") - N_on * sp.diff(q["phi"], x)), "g = -T^t_x = N v")
# front: m = M(x - X(t)); gate four-vector f_nu = -(h^2/2) d_nu m
Mf = sp.Function("M"); Xf = sp.Function("X")(t); Hs = sp.symbols("h", real=True)
mfront = Mf(x - Xf)
f_t = -(Hs**2 / 2) * sp.diff(mfront, t); f_x = -(Hs**2 / 2) * sp.diff(mfront, x)
ok_a &= chk("front_energy_equals_V_times_momentum", sp.simplify(f_t + sp.diff(Xf, t) * f_x), "f_t + Xdot f_x = 0")
P("  gate source four-vector at a front moving at V: (energy, momentum) per area per time = (V, 1) x (h^2/2) Delta m")
res["M1a"] = dict(ok=bool(ok_a), statement="d_mu T^mu_nu = -(h^2/2) d_nu m + Phi d_nu rho_b on shell; front: energy source = V x momentum source")

# ---------------------------------------------------------------- M1(b) KA-SKIN
P("M1(b) KA-SKIN: static skin; dust side P' = N - m h, h' = -W'(P) (N const); held side m_in -> 0")
Pp, hh, Nn, mm, Px = sp.symbols("P h N m P_X", positive=True)
# first integral I = W(P) + N h - m h^2/2 is constant along the ODE
Pfun = sp.Function("Pq")(x); hfun = sp.Function("hq")(x)
Iexpr = Wf(Pfun) + Nn * hfun - mm * hfun**2 / 2
dI = sp.diff(Iexpr, x).subs({sp.Derivative(Pfun, x): Nn - mm * hfun, sp.Derivative(hfun, x): -sp.diff(Wf(Pfun), Pfun)})
ok_b = chk("first_integral_conserved", sp.simplify(dI.doit()), "d/dx [W(P) + N h - m h^2/2] = 0 on the dust-side ODE")
# far field: P -> 0, h -> N/m, W(0) = 0 -> I = N^2/(2m); at the front: (m/2)(h_X - N/m)^2 = W(P_X); gate force = m h_X^2/2 (m_in -> 0)
WX = sp.symbols("W_X", positive=True)
hX = Nn / mm + sp.sqrt(2 * WX / mm)
ok_b &= chk("front_h_solves_first_integral", sp.simplify(WX + Nn * hX - mm * hX**2 / 2 - Nn**2 / (2 * mm)))
gate = sp.expand(mm * hX**2 / 2)
ok_b &= chk("gate_force_closed_form", sp.simplify(gate - (WX + Nn * sp.sqrt(2 * WX / mm) + Nn**2 / (2 * mm))),
            "gate force = W(P_X) + N sqrt(2 W/m) + N^2/(2m); = W(P_X) exactly at N = 0")
P("  force on the skin's own charge: N Int W'(P) dx = N (h_X - N/m) = N sqrt(2 W/m) (0 at N = 0)")
# numerical shooting with nonlinear w (K = a0 = 1: W(P) = w(P), W'(P) = P/(1-P)), m = 1e4
import numpy as np
from scipy.integrate import solve_ivp
def wn(s): return -s - math.log1p(-s)
mnum = 1.0e4; skin_rows = []
for sX in (0.05, 0.5, 0.9):
    for nrat in (0.0, 1e-3):
        Nv = nrat * math.sqrt(mnum) * sX
        eps0 = 1e-10
        # stable manifold at the far field (P = 0, h = N/m): dP = eps e^{-sqrt(m) x}, dh = dP/sqrt(m); integrate toward smaller x
        y0 = [eps0, Nv / mnum + eps0 / math.sqrt(mnum)]
        def rhs(xx, Y): return [-(Nv - mnum * Y[1]), Y[0] / (1 - Y[0])]       # d/d(-x)
        ev = lambda xx, Y: Y[0] - sX; ev.terminal = True; ev.direction = 1
        sol = solve_ivp(rhs, [0, 1.0], y0, events=ev, rtol=1e-12, atol=1e-16, max_step=1e-3)
        hXn = sol.y_events[0][0][1]
        gate_num = mnum * hXn**2 / 2; Wx = wn(sX)
        closed = Wx + Nv * math.sqrt(2 * Wx / mnum) + Nv**2 / (2 * mnum)
        skin_rows.append(dict(s_X=sX, N_over_muP=nrat, gate_over_W=gate_num / Wx, closed_over_W=closed / Wx,
                              num_vs_closed=gate_num / closed - 1))
        P(f"  s_X {sX:4.2f} N/(mu P_X) {nrat:5.0e}: gate/W(P_X) = {gate_num / Wx:.8f} (closed {closed / Wx:.8f}; num/closed - 1 = {gate_num / closed - 1:+.1e})")
ka_skin = all((abs(r["gate_over_W"] - 1) <= 1e-3 if r["N_over_muP"] == 0 else abs(r["gate_over_W"] - 1) <= 1e-2) for r in skin_rows)
P(f"  KA-SKIN -> {'PASS' if ka_skin and ok_b else 'FAIL'}")
res["M1b_KA_SKIN"] = dict(rows=skin_rows, sympy_ok=bool(ok_b), passed=bool(ka_skin and ok_b))

# ---------------------------------------------------------------- M1(c) held stress
P("M1(c) held stress sigma_ij = P_i A_j - delta_ij W*(A): spherical equilibrium")
r = sp.symbols("r", positive=True); Pr = sp.Function("Pr")(r)
A = sp.diff(Wf(Pr), Pr)                       # A = W'(P)
Wstar = Pr * A - Wf(Pr)
s_rr = Pr * A - Wstar; s_tt = -Wstar; Nr = sp.diff(r**2 * Pr, r) / r**2
ok_c = chk("sigma_rr_equals_W", sp.simplify(s_rr - Wf(Pr)))
ok_c &= chk("spherical_equilibrium", sp.simplify(sp.diff(s_rr, r) + 2 * (s_rr - s_tt) / r - Nr * A), "d_r s_rr + 2(s_rr - s_tt)/r = N A")
res["M1c"] = dict(ok=bool(ok_c), radial_tension="W(P)", transverse="-W*(A) (pressure W*)")

# ---------------------------------------------------------------- M1(d) energy ledger with decrement
P("M1(d) energy ledger with a rest-mass decrement (1D Eulerian; pressureless charge in a static potential; field energy with source s)")
c = sp.symbols("c", positive=True)
rho = sp.Function("rho")(t, x); v = sp.Function("v")(t, x); Phi_e = sp.Function("Phi_e")(x)
ef = sp.Function("e_f")(t, x); Sf = sp.Function("S_f")(t, x); s = sp.Function("s")(t, x)
J = sp.Function("J")(t, x)
eps_ = c**2 + v**2 / 2 + Phi_e
e_tot = rho * eps_ + ef; S_tot = rho * v * eps_ + Sf
expr = sp.diff(e_tot, t) + sp.diff(S_tot, x)
rules = {sp.Derivative(rho, t): -sp.diff(rho * v, x) - J,
         sp.Derivative(v, t): -v * sp.diff(v, x) - sp.diff(Phi_e, x),
         sp.Derivative(ef, t): -sp.diff(Sf, x) + s}
led = sp.expand(expr.subs(rules).doit())
ok_d = chk("ledger_general", sp.simplify(led - (s - J * eps_)), "d_t e + d_x S = s - J (c^2 + v^2/2 + Phi)")
Jexact = s / eps_; J0 = s / c**2
if not MUT:
    ok_d &= chk("ledger_exact_J", sp.simplify(led.subs(J, Jexact)), "J = s/(c^2 + v^2/2 + Phi): total energy conserved exactly")
    rel = sp.simplify(led.subs(J, J0))
    ok_d &= chk("ledger_J_rest_only_minus_expected", sp.simplify(rel + s * (v**2 / 2 + Phi_e) / c**2),
                "J = s/c^2 leaves -s (v^2/2 + Phi)/c^2: O(v^2/c^2) of the O(v^2) source (beyond 1PN)")
    res["M1d"] = dict(ok=bool(ok_d))
else:
    P("MUTATE MT1: wrong-sign decrement J (c^2 + v^2/2 + Phi) = -s")
    r1 = sp.simplify(led.subs(J, -Jexact))
    mt1 = (sp.simplify(r1 - 2 * s) == 0)
    P(f"  MT1 residual = {r1} -> {'BITES (2 s, ledger fails)' if mt1 else 'does not bite'}")
    P("MUTATE MT2: decrement displaced from the event, J(x, t) = s(x - D, t - tau_d)/(c^2 + v^2/2 + Phi)")
    D_, td = sp.symbols("D tau_d", positive=True)
    sdisp = s.subs({x: x - D_, t: t - td})
    r2 = sp.simplify(led.subs(J, sdisp / eps_))
    # concrete moving pulse s = exp(-(x - V t)^2/w^2): residual at the front (x = V t) with D = 3 w
    Vv, ww = sp.symbols("V w", positive=True)
    pulse = sp.exp(-(x - Vv * t)**2 / ww**2)
    r2c = pulse - pulse.subs({x: x - D_, t: t - td})            # residual s(x,t) - s(x-D,t-tau_d) for this s
    val = sp.N(r2c.subs({x: 0, t: 0, Vv: 1, ww: 1, D_: 3, td: 0}))
    mt2 = (abs(float(val)) > 0.1)
    P(f"  MT2 local residual = s(x, t) - s(x - D, t - tau_d); at the front with D = 3 widths: {float(val):.4f} of s -> {'BITES' if mt2 else 'does not bite'}")
    res["MUTATE"] = dict(MT1_residual=str(r1), MT1_bites=bool(mt1), MT2_residual=str(r2), MT2_front_value=float(val), MT2_bites=bool(mt2))

# ---------------------------------------------------------------- M1(e1) four-vector algebra
P("M1(e1) can a rest-mass decrement (J u, u unit timelike) equal the gate's four-vector f = F (V, 1) (c = 1)?")
Jv, F, V, beta = sp.symbols("J F V beta", real=True)
gam = 1 / sp.sqrt(1 - beta**2)
solb = sp.solve([sp.Eq(Jv * gam, F * V), sp.Eq(Jv * gam * beta, F)], [Jv, beta], dict=True)
P(f"  solutions of J gamma = F V, J gamma beta = F: {solb}")
beta_needed = [sp.simplify(sl[beta]) for sl in solb]
ok_e = all(sp.simplify(b - 1 / V) == 0 for b in beta_needed) and len(beta_needed) > 0
P(f"  beta needed = 1/V: |beta| < 1 requires |V| > 1 (a superluminal / simultaneous switch surface) -> {'as stated' if ok_e else 'CHECK'}")
norm_f = sp.expand(-(F * V)**2 + F**2)          # signature (-, +)
norm_Ju = sp.simplify(-(Jv * gam)**2 + (Jv * gam * beta)**2)
ok_e &= chk("norm_f", norm_f - F**2 * (1 - V**2), "f.f = F^2 (1 - V^2) > 0 (spacelike) for V^2 < 1")
ok_e &= chk("norm_Ju", norm_Ju + Jv**2, "(J u).(J u) = -J^2 <= 0")
P("  charge rest frame u = (1, 0): f_parallel = (F V, 0) is the energy a decrement can pay; f_perp = (0, F) is a force (Newtonian order)")
res["M1e1"] = dict(ok=bool(ok_e), beta_needed="1/V", spacelike_iff="V^2 < 1",
                   decomposition="rest frame: energy F V (payable by J = F V / c^2), momentum F (not payable by any rest-mass change)")

# ---------------------------------------------------------------- M4 action-level realisation
P("M4(a) one element, H = N^2/(2 m(t)) + eps Theta(t - t_k) V(tau): explicit step")
tau, Nq, mi, mo, epsv, eta, tk = sp.symbols("tau N m_in m_out epsilon eta t_k", positive=True)
Vf = sp.Function("V")
dH = sp.simplify((Nq**2 / (2 * mi) + epsv * Vf(tau)) - Nq**2 / (2 * mo))
cS = sp.simplify(sp.diff(dH, Nq, 2) / 2); dS = sp.simplify(dH - cS * Nq**2)
ok_4 = chk("step_form_c", sp.simplify(cS - (1 / (2 * mi) - 1 / (2 * mo))), "Delta H = c N^2 + d")
ok_4 &= chk("step_form_d", sp.simplify(dS - epsv * Vf(tau)), "d = eps V(tau_k), N-independent")
# Delta N over [t_k - eta, t_k + eta]: Ndot = -eps Theta V'(tau(t)) is bounded, so |Delta N| <= eps max|V'| eta -> 0
Vp = sp.symbols("Vprime_max", positive=True)
lim = sp.limit(epsv * Vp * eta, eta, 0)
ok_4 &= chk("Delta_N_across_step_vanishes", lim, "N continuous at the event: no event-localized decrement")
need = (Nq**2 * cS) / c**2                       # decrement needed to pay the step: Delta H / c^2
P(f"  needed decrement d(Delta N)/dN = {sp.simplify(sp.diff(need, Nq))} (N-dependent); after-event rate -eps V'(tau) has d/dN = 0")
P("M4(b) impulsive delta(t - t_k) G(tau, N): Delta N = -dG/dtau, Delta tau = dG/dN")
g = sp.Function("g")
G = tau * need + g(Nq)                          # general solution of dG/dtau = Delta H(N)/c^2
dtau = sp.simplify(sp.diff(G, Nq))
ok_4 &= chk("generator_solves_requirement", sp.simplify(sp.diff(G, tau) - need))
P(f"  Delta tau = dG/dN = {dtau}: tau-dependent unless c = 0; Delta tau / tau = 2 Delta H/(N c^2) = 2 (delta N/N)")
ok_4 &= chk("clock_jump_ratio", sp.simplify((dtau - sp.diff(g(Nq), Nq)) / tau - 2 * need / Nq))
res["M4"] = dict(ok=bool(ok_4), a="explicit Theta gate: N continuous across the step (Delta N -> 0); post-event decrement rate eps V'(tau) is N-independent",
                 b="impulsive generator must be G = tau Delta H(N)/c^2 + g(N); the clock jumps by Delta tau = 2 tau delta N/N")

allok = ok_a and ok_b and ok_c and ok_e and ok_4 and (ok_d if not MUT else True)
res["all_sympy_zero"] = bool(allok)
res["seconds"] = round(time.time() - T0, 2); res["log"] = LOG
P(f"ALL sympy identities zero: {allok}  [{res['seconds']} s]")
json.dump(res, open(OUT, "w"), indent=1, default=str)
