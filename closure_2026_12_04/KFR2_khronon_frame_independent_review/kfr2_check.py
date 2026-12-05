#!/usr/bin/env python3
"""KFR2: independent, hostile review of KFR1 (the clock's frame at the Sun). Own sympy; kfr1_derive.py not imported.

Criteria: FROZEN_CRITERIA.md (dc2ecbe789). Checks C1-C8, twins T1-T7 (run with --twin Tn; each must fail its own check).
Run: caffeinate -i nice -n 17 python3 -I -B kfr2_check.py [--twin T1..T7]
kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED; adopts nothing.
"""
import os, sys, json, time, math, re
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
TAG = f"_TWIN_{TWIN}" if TWIN else ""
OUT, RES = [], {"lane": "KFR2", "criteria": "dc2ecbe789", "twin": TWIN, "checks": {}, "numbers": {}}
T0 = time.time()


def say(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    say(f"{name} {'PASS' if ok else 'FAIL'}  {detail}")


# constants (SI; stated, not data)
G_SI, c_SI = 6.67430e-11, 2.99792458e8
GMsun, AU, pc = 1.32712440018e20, 1.495978707e11, 3.0856775814913673e16
Msun, Myr, kpc, Mpc = 1.98847e30, 3.15576e13, 3.0856775814913673e19, 3.0856775814913673e22

# ============================================================================ C1 exact kinematics, frame-dragging metric
say("== C1: twist of u = -N d tau; u_psi and the clock's angular velocity in a stationary axisymmetric metric ==")
t, R, ps, z = sp.symbols("t R psi z", real=True)
X = (t, R, ps, z)
Nf = sp.Function("N")(*X)            # any scalar: the twist form does not need N = 1/|d tau|
tau = sp.Function("tau")(*X)
u = [-Nf * sp.diff(tau, c_) for c_ in X]
if TWIN == "T1":
    eps_, Om = sp.symbols("epsilon Omega", positive=True)
    u[2] = u[2] + eps_ * Om * R ** 2


def twist(u):
    comps = []
    for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        e = (u[a] * (sp.diff(u[c], X[b]) - sp.diff(u[b], X[c])) + u[b] * (sp.diff(u[a], X[c]) - sp.diff(u[c], X[a]))
             + u[c] * (sp.diff(u[b], X[a]) - sp.diff(u[a], X[b])))
        comps.append(sp.simplify(sp.expand(e)))
    return comps


tw = twist(u)
check("C1a_no_twist", all(e == 0 for e in tw), f"(u ^ du)_[abc] for u = -N d tau, generic N and tau: {tw}")
# stationary axisymmetric metric with frame dragging
A_, B_, C_, D_, E_ = [sp.Function(n)(R, z) for n in ("A", "B", "C", "D", "E")]
g = sp.Matrix([[-A_, 0, B_, 0], [0, C_, 0, 0], [B_, 0, D_, 0], [0, 0, 0, E_]])
gi = sp.simplify(g.inv())
f_ = sp.Function("f")(R, z)
tau_s = t + f_
dts = [sp.diff(tau_s, c_) for c_ in X]
Ns = sp.Symbol("N_s", positive=True)
u_s = [-Ns * d for d in dts]
u_up = [sp.simplify(sum(gi[a, b] * u_s[b] for b in range(4))) for a in range(4)]
upsi_low = u_s[2]
omega_clock = sp.simplify(u_up[2] / u_up[0])
omega_zamo = -B_ / D_
r_om = sp.simplify(omega_clock - omega_zamo)
if TWIN == "T2":
    check("C1b_upsi_zero_and_zamo", sp.simplify(u_up[2]) == 0 and r_om == 0,
          f"TWIN: contravariant u^psi = {sp.simplify(u_up[2])}")
else:
    check("C1b_upsi_zero_and_zamo", upsi_low == 0 and r_om == 0,
          f"tau = t + f(R, z): u_psi = {upsi_low}; d psi/d t of the clock - (-g_tpsi / g_psipsi) = {r_om} "
          f"(the clock turns only at the frame-dragging rate)")

# ============================================================================ C2 winding clock
say("\n== C2: a winding clock tau = t + f + m psi, static axisymmetric weak field g = diag(-c^2 al^2, 1, R^2, 1) ==")
m, cc, al, V, R0 = sp.symbols("m c alpha V R_0", positive=True)
gs = sp.diag(-cc ** 2 * al ** 2, 1, R ** 2, 1)
gsi = gs.inv()
tau_w = t + m * ps
dw = [sp.diff(tau_w, c_) for c_ in X]
norm = sp.simplify(sum(gsi[a, b] * dw[a] * dw[b] for a in range(4) for b in range(4)))
at_edge = sp.simplify(norm.subs(R, m * cc * al))
inside = sp.simplify(norm.subs(R, m * cc * al / 2))
Nw = 1 / sp.sqrt(-norm)
uw = [-Nw * d for d in dw]
uw_up = [sp.simplify(sum(gsi[a, b] * uw[b] for b in range(4))) for a in range(4)]
v_proper = sp.simplify(R * (uw_up[2] / uw_up[0]) / al)          # proper azimuthal speed seen by static observers
m_needed = sp.solve(sp.Eq(-v_proper, V), m)
tube = sp.simplify(m_needed[0] * cc * al) if m_needed else None
mR = sp.Function("m")(R)
tau_m = t + mR * ps
u_mR = -sp.diff(tau_m, R)                                      # u_R / N
dpsi_uR = sp.simplify(sp.diff(u_mR, ps))
ok_c2 = (at_edge == 0) and sp.simplify(inside - 3 / (cc ** 2 * al ** 2)) == 0 and dpsi_uR != 0
check("C2_winding_clock", ok_c2,
      f"g^ab d tau d tau = {norm}; at R = m c alpha: {at_edge}; at R = m c alpha / 2: {inside} (> 0: spacelike); "
      f"non-constant m(R): d(u_R/N)/d psi = {dpsi_uR}; tube radius for co-motion at speed V at R_0: {tube}")
tube_pc = float(tube.subs({V: 229.8e3, R: 8.178 * kpc, R0: 8.178 * kpc, cc: c_SI}).subs(R, 8.178 * kpc)) / pc if tube is not None else None
say(f"  tube radius, V_c(R0) 229.8 km/s at 8.178 kpc: {tube_pc:.3f} pc (the clock is not timelike inside it)")
RES["numbers"]["winding_tube_pc"] = tube_pc

# ============================================================================ C3 Raychaudhuri for a falling clock co-moving with the Sun
say("\n== C3: falling (geodesic, irrotational) clock whose flow line is the Sun's orbit: focusing time ==")
tt = sp.Symbol("t", positive=True)
aR = sp.Symbol("a_R", positive=True)                            # 4 pi G rho
th = sp.Function("theta")
ode = sp.Eq(th(tt).diff(tt), -aR - (0 if TWIN == "T3" else th(tt) ** 2 / 3))
sol = sp.dsolve(ode, th(tt), ics={th(0): 0})
thsol = sol.rhs
res_ode = sp.simplify(thsol.diff(tt) - ode.rhs.subs(th(tt), thsol))
tc = sp.pi / 2 * sp.sqrt(3 / aR)
blow = sp.limit(thsol, tt, tc, dir="-")
check("C3_focusing_time", res_ode == 0 and blow in (-sp.oo, sp.zoo) or (res_ode == 0 and sp.simplify(1 / thsol.subs(tt, tc)) == 0),
      f"theta(t) = {sp.simplify(thsol)}; limit at t_c = (pi/2) sqrt(3/(4 pi G rho)): {blow}")
rho_loc = 0.1 * Msun / pc ** 3
aval = 4 * math.pi * G_SI * rho_loc
tc_val = math.pi / 2 * math.sqrt(3 / aval)
T_orb = 2 * math.pi * 8.178 * kpc / 229.8e3
say(f"  rho = 0.1 Msun/pc^3 (round, stated): t_c = {tc_val / Myr:.1f} Myr for zero initial expansion; any finite initial "
    f"expansion: <= {2 * tc_val / Myr:.1f} Myr; one Galactic orbit {T_orb / Myr:.0f} Myr; the Sun's age 4570 Myr")
RES["numbers"]["focusing_time_Myr"] = dict(theta0_zero=tc_val / Myr, any_theta0=2 * tc_val / Myr, orbit=T_orb / Myr)

# ============================================================================ C4 perturbed FRW, own normalisation
say("\n== C4: perturbed FRW (conformal Newtonian), clock tau = T(eta) + chi with T' = a (background Q = 1) ==")
eta, x, y, zz = sp.symbols("eta x y z", real=True)
Y4 = (eta, x, y, zz)
ep = sp.Symbol("epsilon")
aF = sp.Function("a")(eta)
Ph, Psf, ch = [sp.Function(n)(*Y4) for n in ("Phi", "Psi", "chi")]


def tr(e, n=1):
    e = sp.expand(e)
    return sum(e.coeff(ep, j) * ep ** j for j in range(n + 1))


gF = sp.diag(-aF ** 2 * (1 + 2 * ep * Ph), *[aF ** 2 * (1 - 2 * ep * Psf)] * 3)
gFi = sp.diag(-(1 - 2 * ep * Ph) / aF ** 2, *[(1 + 2 * ep * Psf) / aF ** 2] * 3)
Gam = [[[tr(sum(gFi[a, d] * (sp.diff(gF[d, b], Y4[c]) + sp.diff(gF[d, c], Y4[b]) - sp.diff(gF[b, c], Y4[d]))
                for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]
Tf = sp.Function("T")(eta)
if TWIN == "T4":
    tauF = eta + ep * ch                                        # KFR1's normalisation
else:
    tauF = Tf + ep * ch
dF = [sp.diff(tauF, c_) for c_ in Y4]
Q2 = tr(-sum(gFi[a, b] * dF[a] * dF[b] for a in range(4) for b in range(4)))
Qf = tr(sp.series(sp.sqrt(Q2), ep, 0, 2).removeO())
subsT = {sp.diff(Tf, eta): aF, sp.diff(Tf, eta, 2): sp.diff(aF, eta)}
Qf = tr(Qf.subs(subsT))
uF = [tr(sp.series(-dF[m_] / sp.sqrt(Q2), ep, 0, 2).removeO().subs(subsT)) for m_ in range(4)]
uFu = [tr(sum(gFi[m_, n_] * uF[n_] for n_ in range(4))) for m_ in range(4)]
acc = [tr(sum(uFu[k] * (sp.diff(uF[m_], Y4[k]) - sum(Gam[l][k][m_] * uF[l] for l in range(4))) for k in range(4)).subs(subsT))
       for m_ in range(4)]
acc1 = [sp.expand(e).coeff(ep, 1) for e in acc]
Q0 = sp.simplify(Qf.coeff(ep, 0))
dQ = sp.simplify(sp.expand(Qf).coeff(ep, 1))
say(f"  background Q = {Q0}; delta Q = {dQ}")
if TWIN == "T4":
    r_i = [sp.simplify(acc1[i] + sp.diff(dQ / Q0, Y4[i])) for i in (1, 2, 3)]
else:
    r_i = [sp.simplify(acc1[i] + sp.diff(dQ, Y4[i])) for i in (1, 2, 3)]
# dust congruence with the clock's velocity v^i = dx^i/d eta
vF = [sp.Function(f"v{i}")(*Y4) for i in (1, 2, 3)]
uD_up = [(1 - ep * Ph) / aF] + [ep * vF[i] / aF for i in range(3)]
uD = [tr(sum(gF[m_, n_] * uD_up[n_] for n_ in range(4))) for m_ in range(4)]
accD = [sp.expand(tr(sum(uD_up[k] * (sp.diff(uD[m_], Y4[k]) - sum(Gam[l][k][m_] * uD[l] for l in range(4)))
                         for k in range(4)))).coeff(ep, 1) for m_ in range(4)]
Hc = sp.diff(aF, eta) / aF
dust_op = [sp.diff(vF[i], eta) + Hc * vF[i] + sp.diff(Ph, Y4[i + 1]) for i in range(3)]
r_dust = [sp.simplify(accD[i + 1] - dust_op[i]) for i in range(3)]
v_clock = [sp.simplify(sp.expand(aF * uFu[i + 1]).coeff(ep, 1)) for i in range(3)]       # dx^i/d eta = u^i / u^eta
u0c = sp.simplify(sp.expand(uFu[0]).coeff(ep, 0))
same_cong = sp.simplify(sp.expand(uFu[0]).coeff(ep, 1) - (-Ph / aF)) == 0 and u0c == 1 / aF
r_ii = [sp.simplify(acc1[i + 1] - dust_op[i].subs({vF[j]: v_clock[j] for j in range(3)}).doit()) for i in range(3)]
check("C4i_acc_is_minus_grad_dQ", all(r == 0 for r in r_i), f"a_i(clock, Christoffels) + d_i delta Q = {r_i}")
check("C4ii_same_operator_as_dust", all(r == 0 for r in r_dust) and same_cong and all(r == 0 for r in r_ii),
      f"dust: a_i - (v_i' + H v_i + d_i Phi) = {r_dust}; clock u^eta = dust u^eta: {same_cong}; v_clock = {v_clock}; "
      f"a_i(clock) - (v' + H v + d_i Phi)[v = v_clock] = {r_ii}")
say("  => C4iii: the clock's peculiar velocity obeys v' + H v + grad Phi = -grad(delta Q) exactly at first order")
# the action's clock sector at quadratic order: L2 = a^4 [h^ij P_i A_j - (K/2) h^ij P_i P_j - (s/2)(D.P)^2 + (mu^2/2K) dQ^2]
Kk, s_, mu = sp.symbols("K s mu", positive=True)
Pf = [sp.Function(f"P{i}")(*Y4) for i in (1, 2, 3)]
divP = sum(sp.diff(Pf[i], Y4[i + 1]) for i in range(3)) / aF ** 2          # D.P on the leaf a^2 delta_ij
L2 = aF ** 4 * (sum(Pf[i] * acc1[i + 1] for i in range(3)) / aF ** 2 - Kk * sum(p ** 2 for p in Pf) / (2 * aF ** 2)
                - s_ * divP ** 2 / 2 + mu ** 2 * dQ ** 2 / (2 * Kk))
if TWIN != "T4":
    EL_chi = sp.expand(sp.euler_equations(L2, [ch], Y4)[0].lhs)
    Jc = -divP - mu ** 2 * dQ / Kk                                     # the charge: (mu^2/K) dQ = -(J + D.P)
    hit = []
    for n_ in (2, 3, 4):
        for sgn in (1, -1):
            if sp.simplify(EL_chi - sgn * sp.diff(aF ** n_ * Jc, eta)) == 0:
                hit.append((n_, sgn))
    EL_P1 = sp.expand(sp.euler_equations(L2, [Pf[0]], Y4)[0].lhs)
    rP = sp.simplify(EL_P1 - aF ** 2 * (acc1[1] - Kk * Pf[0] + s_ * sp.diff(divP, x)))
    check("C4iv_clock_eq_and_charge", len(hit) > 0 and rP == 0,
          f"EL_chi = (+-) d_eta (a^n J) with J = -D.P - (mu^2/K) delta Q for (n, sign) = {hit}; "
          f"EL_P1 - a^2 (a_1 - K P_1 + s d_1 D.P) = {rP}")
    RES["C4"] = dict(dQ=str(dQ), EL_chi=str(EL_chi), hit=str(hit))
for lab, k_ in (("1/Mpc", 1 / Mpc), ("1/kpc", 1 / kpc), ("1/pc", 1 / pc), ("1/AU", 1 / AU)):
    muP9 = 1e9 / Mpc
    RES["numbers"].setdefault("k_over_muP9_sq", {})[lab] = (k_ / muP9) ** 2
say("  (k / mu_K)^2 at P9 (1/mu_K = " + f"{Mpc / 1e9 / AU:.0f} AU): " + ", ".join(
    f"{k_} {v:.2e}" for k_, v in RES["numbers"]["k_over_muP9_sq"].items()))

# ============================================================================ C5 MS3's two numbers
say("\n== C5: MS3's 0.617 and 0.063 (MS3.json) ==")
ms3 = json.load(open(os.path.join(ROOT, "closure_2026_11_06/MS3_moving_sun_light/MS3.json")))
key = "Lmin" if TWIN == "T5" else "Umax"
bm, bc = ms3["bracket_per_gate"]["G1_Mars"], ms3["bracket_per_gate"]["G3"]
check("C5_ms3_numbers", abs(bm[key] - 0.617) < 5e-4 and abs(bc[key] - 0.063) < 5e-4,
      f"Mars (MS3 'G1_Mars', line 1.4e-15 m/s^2) {key} {bm[key]:.4g} at {bm['at']}; Cassini (MS3 'G3', Q_eff line "
      f"5.2e-27 s^-2) {key} {bc[key]:.4g} at {bc['at']}")
lad = ms3["ladder"]
rows = {}
for k_, v in lad.items():
    if k_.endswith("G1_Mars") or k_.endswith("_G3"):
        rows[k_] = dict(cell=v["cell"], cls=v["cls"], X=v["X"], U=v["U"])
        say(f"  {k_:18s} cell {v['cell']} {v['cls']:12s} rung means {['%.3g' % q for q in v['X']]}  ladder U {v['U']:.3g}")
cells = sorted(set(tuple(v["cell"]) for v in lad.values()))
say(f"  cells in MS3 (footing, L* pc, V m/s): {cells}; mu_K = 0 (MS3 README:87)")
margins = dict(Mars_bracket=1 / bm["Umax"], Cassini_bracket=1 / bc["Umax"], Mars_at_rest_24pc=1 / 0.173,
               Mars_at_rest_21p68=1 / (0.173 * (24 / 21.68) ** 2),
               Mars_qB_ultra_rung_max=1 / max(lad["M234_qB_G1_Mars"]["X"][2], lad["M490_qB_G1_Mars"]["X"][2]),
               Mars_qB_any_rung_max=1 / max(max(lad["M234_qB_G1_Mars"]["X"]), max(lad["M490_qB_G1_Mars"]["X"])),
               Cassini_qB_any_rung_max=1 / max(max(lad["M234_qB_G3"]["X"]), max(lad["M490_qB_G3"]["X"])),
               Cassini_at_rest=1 / 3.6e-8, Mars_q_reading=1 / max(max(lad["M234_q_G1_Mars"]["X"]), max(lad["M490_q_G1_Mars"]["X"])))
say("  margins (1/x): " + ", ".join(f"{k_} {v:.3g}" for k_, v in margins.items()))
RES["numbers"]["ms3"] = dict(Mars=bm, Cassini=bc, rows=rows, cells=cells, margins=margins)

# ============================================================================ C6 path:line quotes
say("\n== C6: quoted excerpts at the cited lines ==")
QUOTES = [
    ("covariant_push_2026_10_22/C6_literal_cassini/README.md", [103], "It is O(ε) and static, in a uniform Galactic field."),
    ("covariant_push_2026_10_22/C6_literal_cassini/README.md", [45], "At 24 pc that is Mars 0.173"),
    ("covariant_push_2026_10_22/C6_literal_cassini/README.md", [47], "γ_v − 1 = 8.1e-6 (24 pc)"),
    ("rebuild_2026_10_22/V3W_v3s_weak_spots/README.md", [20], "γ − 1 = 0 at O(GM)"),
    ("doors_push_2026_10_22/D10_native_Lstar/README.md", [8], "Each cluster is a Plummer sphere at its own R_GC."),
    ("cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", [13], "**V3S-REST** (static hedgehog"),
    ("cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", [15], "**V3S-MOVE** (X15: at β = 0 a moving binary carries no hedgehog)"),
    ("closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md", [119], "It needs no assumption that the Sun is at rest in the khronon frame"),
    ("closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md", [32, 33], "the comparison assumes form B's khronon frame is the CMB frame"),
    ("closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md", [67], "the Milky Way's rows to 82 kpc"),
    ("closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md", [26], "Where the clock stands still around baryons"),
    ("closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md", [126, 127], "How a falling clock becomes a standing one.** Rule 6 here says where each layout holds; it is a rule, not an equation."),
    ("finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md", [25], "the Sun is at rest in the khronon frame"),
    ("closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md", [40], "moving Sun, Cassini at most 0.063 of the line"),
    ("closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md", [42], "moving Sun, Mars at most 0.617"),
    ("closure_2026_11_06/MS3_moving_sun_light/README.md", [42], "| G1 Mars | [0, 0.617] |"),
    ("closure_2026_11_06/MS3_moving_sun_light/README.md", [47], "| G3 Cassini | [1.6e-7, 0.063] |"),
    ("closure_2026_11_06/MS3_moving_sun_light/README.md", [87], "PN order, mu_K = 0"),
    ("closure_2026_12_04/MVS1_moving_sources_at_p9/FROZEN_CRITERIA.md", [36], "u = 229.8 km/s (V_c as stated in JDB1)"),
    ("closure_2026_12_03/MWD1_milky_way_decision_design/RESULT.md", [95], "| 8.178 (scored frame) | 247.30 |"),
    ("action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md", [99], "galaxies moving through their own khronon"),
    ("rebuild_2026_10_22/X15_c1_preferred_frame/FROZEN_CRITERIA.md", [73], "(369/w)"),
    ("closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md", [77], "a star has no R_3 of its own in the Galaxy"),
]
shift = 5 if TWIN == "T6" else 0
qres = []


def norm_ws(s_):
    return re.sub(r"\s+", " ", s_).strip()


for path, lines, q in QUOTES:
    L_ = open(os.path.join(ROOT, path), encoding="utf-8").read().split("\n")
    txt = norm_ws(" ".join(L_[l_ - 1 + shift] for l_ in lines if 0 <= l_ - 1 + shift < len(L_)))
    found = norm_ws(q) in txt
    qres.append(found)
    say(f"  {'ok ' if found else 'MISS'} {path}:{'-'.join(map(str, lines))}  \"{q[:70]}\"")
check("C6_quotes_at_lines", all(qres), f"{sum(qres)}/{len(qres)} excerpts at their cited lines")

# ============================================================================ C7 R_A and the planet table
say("\n== C7: R_A and the planets' largest |delta V|/w ==")
kfr1_tab = {"Mercury": 0.098, "Earth": 0.038, "Mars": 0.025, "Jupiter": 0.0073, "Saturn": 0.0040}
plan = {"Mercury": 0.387, "Earth": 1.0, "Mars": 1.524, "Jupiter": 5.203, "Saturn": 9.537}
thmin = math.radians(59.6 if TWIN == "T7" else 59.6 - 7.0)
tab = {}
for wk in (229.8, 247.30, 369.0):
    w = wk * 1e3; RA = 2 * GMsun / w ** 2
    tab[wk] = {"R_A_AU": RA / AU, **{p: (RA / (2 * r * AU)) / math.sin(thmin / 2) for p, r in plan.items()}}
    say(f"  w {wk} km/s: R_A {RA / AU:.4f} AU; " + ", ".join(f"{p} {tab[wk][p]:.3g}" for p in plan) +
        f"; Mercury at {0.387 / (RA / AU):.1f} R_A")
dev = max(abs(tab[229.8][p] / kfr1_tab[p] - 1) for p in plan)
check("C7_RA_and_planets", abs(tab[229.8]["R_A_AU"] - 0.0336) < 5e-4 and dev <= 0.02,
      f"R_A(229.8) = {tab[229.8]['R_A_AU']:.4f} AU; largest relative deviation from KFR1's table {dev:.3%}")
RES["numbers"]["planets"] = tab

# ============================================================================ C8 a standing clock at P9 (estimate)
say("\n== C8: the charge a clock standing in the Galaxy needs in the dust limit (P9), estimate ==")
muP9 = 1e9 / Mpc
gR0 = 229.8e3 ** 2 / (8.178 * kpc)
drho = muP9 ** 2 * gR0 * (8.178 * kpc) / (4 * math.pi * G_SI)
rho_dm_loc = 0.01 * Msun / pc ** 3
say(f"  g = V_c^2/R0 = {gR0:.3e} m/s^2; required charge-density difference across R0 ~ mu^2 g R0 / (4 pi G) = {drho:.2e} "
    f"kg/m^3, {drho / rho_dm_loc:.1e} times 0.01 Msun/pc^3")
RES["numbers"]["standing_clock_P9"] = dict(g=gR0, drho=drho, ratio=drho / rho_dm_loc)

# ============================================================================ INFO (DEPARTURES D2): own R_3 or not, hosted systems
say("\n== INFO (D2, added after the freeze, no pass line): R_3 against the Jacobi radius, JDB1 RESULT.md:75-77's test ==")
R3_MW, slope = 99.49 * kpc, 0.336                                   # JDB1 RESULT.md:75 (canonical), M_b^0.336
M_MW = (99.49e3 / 23.0) ** (1 / slope)                              # JDB1: extrapolated to 1 Msun gives 23 pc
info = {}
for lab, Mb, D, Vh in (("globular 2e4 Msun at 70 kpc", 2e4, 70.0, 200.0), ("globular 1e5 Msun at 30 kpc", 1e5, 30.0, 220.0),
                       ("dwarf 3e5 Msun at 80 kpc", 3e5, 80.0, 200.0), ("LMC-like 3e9 Msun at 50 kpc", 3e9, 50.0, 220.0)):
    R3 = R3_MW * (Mb / M_MW) ** slope
    rJ = D * kpc * (G_SI * Mb * Msun / (2 * (Vh * 1e3) ** 2 * D * kpc)) ** (1 / 3)   # isothermal host
    info[lab] = dict(R3_kpc=R3 / kpc, rJ_kpc=rJ / kpc, own_R3=R3 < rJ)
    say(f"  {lab}: R_3 {R3 / kpc:.3g} kpc (extrapolated), Jacobi radius {rJ / kpc:.3g} kpc (baryons only) -> "
        f"{'own R_3' if R3 < rJ else 'no R_3 of its own'}")
RES["numbers"]["hosted_R3_info"] = info

n_ok = sum(1 for c_ in RES["checks"].values() if c_["ok"])
say(f"\n{n_ok}/{len(RES['checks'])} checks pass; {time.time() - T0:.0f} s")
try:
    import resource
    RES["maxrss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    say(f"max RSS {RES['maxrss_MB']:.0f} MB")
except Exception:
    pass
with open(os.path.join(HERE, f"kfr2{TAG}.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, f"kfr2{TAG}.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(0 if n_ok == len(RES["checks"]) else 1)
