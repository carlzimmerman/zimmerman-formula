"""HHG1: can a form-B-class screen at the wide-binary scale keep the planets clean?

Criteria: HHG1_CRITERIA.md (frozen, origin ed0ca7f0c5). Read-only inputs pinned at origin 8986a04b75.
Units inside the screen search: accelerations in a0 (per footing), lengths in AU, K = 1.
  m = G M_sun / (a0 AU^2); g_N = m / r^2; law p_law = g_N (nu(g_N) - 1); W'(p) = p / (1 - p).
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 -B hhg1.py [--mutate]
"""
import ast, json, math, os, re, sys, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from scipy.optimize import linprog
from scipy.integrate import solve_ivp

T0 = time.time()
MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TAG = "_MUTATE" if MUT else ""
OUT = []
RES = {"checks": {}, "mutate": MUT}
FAILS = []


def P(s=""):
    print(s); OUT.append(s)


def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)


def rel(path):
    return os.path.relpath(path, ROOT)


# ------------------------------------------------------------------ constants (decimal strings -> exact rationals)
S = dict(GM="1.32712440018e20", AU="1.495978707e11", PC_AU="206264.806247")
A0 = {"canonical": "9.3603e-11", "alt": "1.1312e-10"}
FOOT = ("canonical", "alt")
PLAN = {"Earth": ("1.0", "8.6e-15"), "Mars": ("1.524", "1.40e-15"), "Saturn": ("9.58", "6.9e-15")}   # C6 radii, ARA6 lines
ORDER = ("Earth", "Mars", "Saturn")
BAND = {"canonical": ("1.1614", "1.1814"), "alt": ("1.1917", "1.2267")}                             # GTL1 / ARA3 G2 line
GM, AU, PC_AU = float(S["GM"]), float(S["AU"]), float(S["PC_AU"])
PC = PC_AU * AU
KAU = 1000.0


def fA(foot):
    lo, hi = (Fr(x) for x in BAND[foot]); return (lo - 1) / ((lo + hi) / 2 - 1)


def m_of(foot):
    return Fr(S["GM"]) / (Fr(A0[foot]) * Fr(S["AU"]) ** 2)


def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)


def p_law(r, m):
    gN = m / r ** 2; return gN * (nu(gN) - 1.0)


# ================================================================== K0 known answers
P("== K0 known answers")
src = open(os.path.join(ROOT, "closure_2026_11_19/UDP1_udg_population_host_field/udp1.py")).read()
fn = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "nu")
ns = {"np": np, "MUT": False}; exec(compile(ast.Module(body=[fn], type_ignores=[]), "udp1_nu", "exec"), ns)
yy = np.logspace(-4, 4, 4001); e0 = float(np.max(np.abs(ns["nu"](yy) - nu(yy))))
g_, gN_ = sp.symbols("g g_N", positive=True)
law_id = sp.simplify((g_ ** 2 / (1 + g_)).subs(g_, gN_ * (sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / gN_))) - gN_)
check("K0a", e0 <= 1e-12 and law_id == 0, f"nu equals udp1.py's nu, max |d| {e0:.1e} on y 1e-4..1e4; g^2/(1+g) = g_N at g = g_N nu(g_N): residual {law_id}")
a24 = GM / (24 * PC) ** 2
check("K0b", abs(a24 / 1.40e-15 - 0.173) <= 0.002, f"C6: G M_sun/(24 pc)^2 = {a24:.4e} m/s^2 = {a24 / 1.40e-15:.4f} of Mars's line (C6 README: 0.173)")
ara6 = json.load(open(os.path.join(ROOT, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6_results.json")))
Lhat = {f: ara6["S1"][f]["L_hat"] for f in FOOT}
mine = {f: GM / (Lhat[f] * PC) ** 2 / 1.40e-15 for f in FOOT}
ref = ara6["gates"]["canonical"]["S1_planets_at_L_hat"]["Mars"]
check("K0c", abs(mine["canonical"] / ref - 1) <= 0.005, f"ARA6 Mars at L*-hat canonical: mine {mine['canonical']:.0f}, ARA6 {ref:.0f} (alt mine {mine['alt']:.0f}, ARA6 {ara6['gates']['alt']['S1_planets_at_L_hat']['Mars']:.0f})")

# ================================================================== A1 the hedgehog, derived
P("\n== A1 the hedgehog (sympy)")
r, L, m_, C = sp.symbols("r L m C", positive=True)
p_ = sp.Function("p")
p_hh = m_ / L ** 2
Pi = sp.diff(r ** 2 * p_hh, r) / r ** 2
res_lin = sp.simplify(L ** 2 / 2 * sp.diff(Pi, r) + m_ / r ** 2)           # inner balance gamma_L Pi' = -g_N with W' - p ~ 0
# general regular solution of (L^2/2) d/dr[(r^2 p)'/r^2] = -m/r^2 : p = m/L^2 + C r/3 (+ d/r^2 point charge, set 0)
p_gen = m_ / L ** 2 + C * r / 3
res_gen = sp.simplify(L ** 2 / 2 * sp.diff(sp.diff(r ** 2 * p_gen, r) / r ** 2, r) + m_ / r ** 2)
# spherical EL of J = int [W(p) + F(Pi) - (g_N + p)^2 / 2] r^2 dr with F = gamma Pi^2/2, W = -p - ln(1-p)
gam = sp.symbols("gamma", positive=True); pf = p_(r)
Pif = sp.diff(r ** 2 * pf, r) / r ** 2
Lag = (-pf - sp.log(1 - pf) + gam * Pif ** 2 / 2 - (m_ / r ** 2 + pf) ** 2 / 2) * r ** 2
EL = sp.euler_equations(Lag, [pf], r)[0].lhs
sig = gam * Pif
target = r ** 2 * (pf / (1 - pf) - pf - m_ / r ** 2 - sp.diff(sig, r))
res_el = sp.simplify(sp.expand(EL - target))
P(f"  inside L*: gamma_L Pi' = -g_N  =>  Pi = 2 m/(L*^2 r) + const, P = m/L*^2 r-hat (+ C r/3): residuals {res_lin}, {res_gen}")
P(f"  spherical EL of the reduced functional: sigma' = W'(p) - p - g_N with sigma = gamma Pi: residual {res_el}")
check("A1", res_lin == 0 and res_gen == 0 and res_el == 0, "hedgehog and EL derived, residuals 0")
P("  Mechanism: the grad-div stiffness gamma_L F(Pi) (RTS1 line 57-59). Inside L*, where |P| << a0, W'(p) - p = p^2/(a0-p) is")
P("  second order, so nothing but the stiffness gradient can balance the Sun's Newtonian pull: gamma_L grad F'(Pi) = -grad Phi_N.")
P("  So F'(Pi) tracks the Newtonian POTENTIAL (not the density): Pi = (2/L*^2)(-Phi_N) + c. A 1/r potential gives a charge growing")
P("  as r^2 inside r, so the field Q_enc/r^2 is constant: P = G M/L*^2 r-hat, out to where it meets the law, r ~ L*^2/r_M.")
P("  a0 cancels (it enters only through W), so the anomaly is the same on both footings.")

# ================================================================== A2 REST numbers
P("\n== A2 REST (Sun at rest in its clock; the record's static reading)")
LINES = {k: float(v[1]) for k, v in PLAN.items()}
REST = {}
for lab, Lpc in (("0.09 pc", 0.09), ("L*-hat canonical", Lhat["canonical"]), ("L*-hat alt", Lhat["alt"]),
                 ("band top canonical", ara6["S1"]["canonical"]["band4"][1]), ("band top alt", ara6["S1"]["alt"]["band4"][1]),
                 ("24 pc", 24.0), ("25 pc", 25.0)):
    a = GM / (Lpc * PC) ** 2
    REST[lab] = dict(L_pc=Lpc, a=a, **{k: a / LINES[k] for k in ORDER})
    P(f"  L* {Lpc:.4f} pc ({lab}): G M/L*^2 = {a:.3e} m/s^2; Mars {a / LINES['Mars']:.4g}, Saturn {a / LINES['Saturn']:.4g}, Earth {a / LINES['Earth']:.4g} x line")
for f in FOOT:
    rM = math.sqrt(GM / float(A0[f])) / AU; Lau = 0.09 * PC_AU
    P(f"  [{f}] r_M = {rM:.0f} AU; at L* 0.09 pc the hedgehog holds to about L*^2/r_M = {Lau ** 2 / rM / 1e3:.1f} kAU (isolated); P/a0 = {GM / (0.09 * PC) ** 2 / float(A0[f]):.3f}")
RES["REST"] = REST

# ================================================================== A3 MOVING numbers (read from the record)
P("\n== A3 MOVING (read from the record, pinned files)")
mvs1 = open(os.path.join(ROOT, "closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md")).read()
kfr1 = open(os.path.join(ROOT, "closure_2026_12_04/KFR1_khronon_rest_frame_at_the_sun/RESULT.md")).read()
kfr2 = open(os.path.join(ROOT, "closure_2026_12_04/KFR2_khronon_frame_independent_review/REVIEW.md")).read()
v3 = open(os.path.join(ROOT, "covariant_push_2026_10_22/V3_FULL_PICTURE.md")).read()
core = re.search(r"that is (\d\.\de3) / (\d\.\de3) times Mars's line", mvs1)
wb = re.search(r"gamma_v - 1 = (\d\.\de-8) / (\d\.\de-8) from the ambient wake", mvs1)
ms3 = re.search(r"Mars <= (0\.\d+)", mvs1)
lin = "At\n  omega != 0 the unique decaying solution is P = 0" in kfr1 or "the unique decaying solution is P = 0" in kfr1
x15 = "at β = 0 a moving source does not carry its hedgehog" in v3
ra = re.search(r"R_A = (0\.\d+) AU\)", kfr1)
qread = re.search(r"Mars q reading (\d+)", kfr2)
ok_rec = all([core, wb, ms3, lin, x15, ra, qread])
MOV = dict(linear_mars=0.0, R_A_AU=float(ra.group(1)) if ra else None,
           P9_op_core_mars=[float(core.group(1)), float(core.group(2))] if core else None,
           MS3_mars_bracket=float(ms3.group(1)) if ms3 else None, MS3_mars_q_margin=float(qread.group(1)) if qread else None,
           wb_gamma_v_minus_1=[float(wb.group(1)), float(wb.group(2))] if wb else None)
check("A3", ok_rec, f"record strings found (X15, KFR1 L2, KFR1 R_A, MVS1 core / wide binary, MS3 bracket, KFR2 q margin): {ok_rec}")
P(f"  linear, beta = 0, any mu_K (X15; KFR1 L2): a source moving through its clock carries P = 0 and Newton's Phi outside")
P(f"    R_A = {MOV['R_A_AU']} AU (229.8 km/s); Mars at 1.524 AU = {1.524 / MOV['R_A_AU']:.0f} R_A: anomaly 0 at linear order, on both footings, at every L*.")
P(f"  P9, mu_K in the operator (MVS1 'F-R3 x op'): the moving Sun's supply-limited core, monopole at Mars {MOV['P9_op_core_mars'][0]:.1e} / {MOV['P9_op_core_mars'][1]:.1e} x line")
P(f"    (L*-independent: it is the charge collected over 4.57 Gyr, not the hedgehog). NOT bounded under the line.")
P(f"  mu_K = 0 nonlinear bracket (MS3, 21.7-24.6 pc only): Mars <= {MOV['MS3_mars_bracket']} x line (q reading: margin {MOV['MS3_mars_q_margin']}). No cell at 0.09 pc.")
P(f"  The same moving reading for a DR4 wide binary (CoM through its clock at 229.8 km/s; MVS1 / CQ2 V3S-MOVE): gamma_v - 1 =")
P(f"    {MOV['wb_gamma_v_minus_1'][0]:.1e} / {MOV['wb_gamma_v_minus_1'][1]:.1e}, against Arm A's band low edge 0.1614 / 0.1917: the boost is gone.")
P("  DR4 binaries' barycentres orbit with the disc like the Sun (both move through the Galaxy's clock at ~v_c, KFR1 'F-gal'),")
P("  so a speed-keyed reading cannot treat them differently.")
aword = "CHEAPEST FLIP CLOSED" if ok_rec and MOV["wb_gamma_v_minus_1"][0] < 0.1614 else "NOT EVALUABLE"
RES["MOVING"] = MOV; RES["A_word"] = {f: aword for f in FOOT}
P(f"  A-word (both footings): {aword}")

# ================================================================== B: the form-B-class LP (reduction R1)
P("\n== B  form-B class (C-B), reduction R1: static, isolated, spherical Sun-mass star, mu_K = 0")
P("  T1 (exact): monopole anomaly at R = Q(R)/R^2 with Q(R) = int_0^R Pi r^2 dr (K = 1, the 4 pi absorbed): Poisson + Gauss.")
P("  T2 (C-B): sigma in dF(Pi) >= 0, sigma' = p^2/(1-p) - g_N. Before the first r_t >= 1 AU with sigma' >= 0: sigma > 0 and")
P("     strictly decreasing => Pi >= 0 and nonincreasing (monotone graph). Exit through p_neg excluded by Pi >= 0 (checked).")
P("  T3: rows |Q(r_X)| <= eps_X r_X^2 (X = Earth, Mars, Saturn), Pi >= 0, Pi nonincreasing on [1 AU, r_t], Q(r_t) >= f r_t^2 p_law(r_t).")

R_LO, R_HI, RATIO = 9.58, 60000.0, 1.04


def grid_radii():
    n = int(math.ceil(math.log(R_HI / R_LO) / math.log(RATIO)))
    rs = ["1.0", "1.524", "9.58"] + [f"{R_LO * RATIO ** k:.6g}" for k in range(1, n + 1)]
    return [Fr(x) for x in rs]


RG = grid_radii()
V = lambda x: x ** 3 / 3


def eps_rows(foot, strip=False):
    a0 = Fr(A0[foot]); out = {}
    for k in ORDER:
        rr, b = PLAN[k]; out[k] = (Fr(rr), Fr(b) / a0 * Fr(rr) ** 2)       # (radius, e_X = eps_X r_X^2)
    return {} if strip else out


def pair_bound(e, rt):
    """best two-planet bound on Q(r_t): Q_t <= e_b (1 + rho) + e_a rho, rho = dV(b, t)/dV(a, b)"""
    best = None
    for i, a in enumerate(ORDER):
        for b in ORDER[i + 1:]:
            ra_, ea = e[a]; rb_, eb = e[b]
            rho = (V(rt) - V(rb_)) / (V(rb_) - V(ra_))
            val = eb * (1 + rho) + ea * rho
            if best is None or val < best[0]: best = (val, a, b, rho)
    return best


def lower_bound_plaw(r_, m):
    """rational l <= p_law(r): l_g <= g certified by l_g^2 - gN l_g - gN <= 0 and l_g >= gN/2"""
    gN = m / r_ ** 2; gf = float(gN) * float(nu(float(gN)))
    lg = Fr(f"{gf * (1 - 1e-11):.14e}")
    ok = (lg * lg - gN * lg - gN <= 0) and (lg >= gN / 2)
    return lg - gN, lg, gN, ok


def lp_max_Q(foot, it, strip=False):
    """HiGHS LP: maximise Q(r_t) over (Q_E, Pi_1..Pi_n), shells between grid radii up to r_t = RG[it]"""
    rs = [float(x) for x in RG[:it + 1]]; n = len(rs) - 1
    dV = np.array([(rs[j + 1] ** 3 - rs[j] ** 3) / 3 for j in range(n)])
    e = {k: (float(v[0]), float(v[1])) for k, v in eps_rows(foot, strip).items()}
    A, b = [], []
    idx = {1.0: 0, 1.524: 1, 9.58: 2}
    eu = float(eps_rows(foot)["Saturn"][1]); dV = dV / (9.58 ** 3 / 3)   # units: Q in e_S, Pi in e_S / V(r_S)
    def Qrow(jend):                       # Q(r_jend)/e_S = Q_E' + sum_{j < jend} pi_j dV_j / V_S
        row = np.zeros(n + 1); row[0] = 1.0; row[1:jend + 1] = dV[:jend]; return row
    for k, (rk, ek) in e.items():
        j = idx[rk]; row = Qrow(j); A.append(row); b.append(ek / eu); A.append(-row); b.append(ek / eu)
    for j in range(n - 1):
        row = np.zeros(n + 1); row[j + 2] = 1.0; row[j + 1] = -1.0; A.append(row); b.append(0.0)
    bounds = [(None, None)] + [(0, None)] * n
    c = -Qrow(n)
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=bounds, method="highs",
                  options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    return (-res.fun * eu if res.status == 0 else (math.inf if res.status == 3 else None)), res.status


def farkas(foot, it, f, strip=False):
    """exact rational Farkas certificate that Q(r_t) >= f r_t^2 l_t is infeasible with the LP's rows; returns (ok, y.b, detail)"""
    rs = RG[:it + 1]; n = len(rs) - 1; rt = rs[-1]; m = m_of(foot)
    dV = [V(rs[j + 1]) - V(rs[j]) for j in range(n)]
    e_all = eps_rows(foot); pb = pair_bound(e_all, rt); _, a, bb, rho = pb
    l, lg, gN, okl = lower_bound_plaw(rt, m)
    B = f * rt ** 2 * l
    idx = {Fr("1.0"): 0, Fr("1.524"): 1, Fr("9.58"): 2}
    ra_, ea = e_all[a]; rb_, eb = e_all[bb]; ja, jb = idx[ra_], idx[rb_]
    dVab = V(rb_) - V(ra_)
    # rows: crossing (-Q_t <= -B) x1 ; Q_b <= e_b x(1+rho) ; -Q_a <= e_a x rho ; adjacent monotone rows Pi_{i+1}-Pi_i <= 0 x mult_i
    coef = [Fr(0)] * (n + 1)
    def add_Q(jend, w):
        coef[0] += w
        for j in range(jend): coef[1 + j] += w * dV[j]
    add_Q(n, Fr(-1)); yb = -B
    rows_used = {}
    if not strip:
        add_Q(jb, 1 + rho); yb += (1 + rho) * eb; rows_used[f"Q_{bb} <= e"] = 1 + rho
        add_Q(ja, -rho); yb += rho * ea; rows_used[f"-Q_{a} <= e"] = rho
    # w_jk = dV_j dV_k / dVab for j in [jb, n) (after b), k in [ja, jb) (between a and b); telescoped onto adjacent rows
    wk = [dV[k] / dVab for k in range(ja, jb)]
    suf = [Fr(0)] * (n + 1)              # suf[i] = sum_{j >= max(i, jb)} dV_j
    for j in range(n - 1, -1, -1):
        suf[j] = suf[j + 1] + (dV[j] if j >= jb else 0)
    pre = Fr(0)
    for i in range(n - 1):               # row i: Pi_{i+1} - Pi_i <= 0  (0-based shells i, i+1)
        if ja <= i < jb: pre += wk[i - ja]
        left = pre                       # sum_{k <= i, ja <= k < jb} w_k
        right = suf[max(i + 1, jb)]      # sum_{j > i, j >= jb} dV_j
        mult = left * right
        if mult and not strip:
            coef[2 + i] += mult; coef[1 + i] -= mult
    zero = all(c_ == 0 for c_ in coef)
    ok = zero and yb < 0 and okl
    return ok, float(yb), dict(pair=f"{a}-{bb}", rho=float(rho), B=float(B), zero=zero, l_ok=okl, rows=list(rows_used))


SUMMARY = {}
LEAN = {}
for f_ in FOOT:
    P(f"\n  [{f_}]  a0 {A0[f_]}; m = {float(m_of(f_)):.6e} a0 AU^2; f_A = {float(fA(f_)):.5f}")
    e = eps_rows(f_)
    for k in ORDER:
        P(f"    {k}: r {float(e[k][0])} AU, eps {float(Fr(PLAN[k][1]) / Fr(A0[f_])):.4e} a0, e = eps r^2 = {float(e[k][1]):.4e}")
    m = m_of(f_)
    env, k1err, k1att, rows = [], 0.0, True, []
    it0 = 2                                   # r_t = Saturn onward (Earth..Saturn checked below)
    for it in range(it0, len(RG)):
        rt = RG[it]; pb = pair_bound(e, rt)
        lpv, st = lp_max_Q(f_, it) if (it - it0) % 10 == 0 or it == len(RG) - 1 else (None, None)
        if lpv is not None:
            k1err = max(k1err, abs(lpv / float(pb[0]) - 1))
        env.append((rt, pb[0]))
    # K1 attainment: the step profile Pi = c on [1, r_t] with the binding pair's rows tight is feasible (all three rows)
    for rt, Qb in env[::25]:
        any_ok = False
        for i_, a in enumerate(ORDER):                 # D1: every pair attaining the minimum
            for bb in ORDER[i_ + 1:]:
                ra_, ea = e[a]; rb_, eb = e[bb]
                rho = (V(rt) - V(rb_)) / (V(rb_) - V(ra_))
                if eb * (1 + rho) + ea * rho != Qb: continue
                cst = (eb + ea) / (V(rb_) - V(ra_)); Qa = -ea; QE = Qa - cst * (V(ra_) - V(Fr(1)))
                Qx = {k: QE + cst * (V(e[k][0]) - V(Fr(1))) for k in ORDER}
                feas = all(abs(Qx[k]) <= e[k][1] * (1 + Fr(1, 10 ** 12)) for k in ORDER)
                Qt = QE + cst * (V(rt) - V(Fr(1)))
                any_ok = any_ok or (feas and abs(Qt - Qb) <= abs(Qb) * Fr(1, 10 ** 9))
        k1att = k1att and any_ok
    check(f"K1[{f_}]", k1err <= 1e-9 and k1att, f"LP max Q(r_t) = best two-planet bound, max rel {k1err:.1e} (HiGHS, every 10th r_t); attained by the step profile (feasible on all rows): {k1att}")
    # Earth..Saturn: no crossing (Q nondecreasing, Q <= e_S)
    nocross_in = all(float(e["Saturn"][1]) / rr ** 2 < float(p_law(rr, float(m))) for rr in np.linspace(1.0, 9.58, 200))
    pneg_ok = all(-float(e["Earth"][1]) / rr ** 2 > (-(m / rr ** 2) - math.sqrt(float(m / rr ** 2) ** 2 + 4 * float(m / rr ** 2))) / 2
                  for rr in [float(x) for x in RG[::20]])
    check(f"T2[{f_}]", nocross_in and pneg_ok, f"no crossing on [1, 9.58] AU (Q <= e_S < r^2 p_law); exit through p_neg excluded (Q >= -e_E): {nocross_in}, {pneg_ok}")
    SUMMARY[f_] = {}
    for fl, fv in (("f=1", Fr(1)), ("f=f_A", fA(f_))):
        Rstar, ints, cert_ok, ex = None, [], True, None
        for i in range(len(env) - 1):
            (ra, Qa_), (rb, Qb_) = env[i], env[i + 1]
            l, lg, gN, okl = lower_bound_plaw(ra, m)
            lhs, rhs = Qb_, fv * ra ** 2 * l
            if okl and lhs < rhs:
                ints.append((ra, rb, lhs, rhs, lg, gN)); Rstar = rb
            else:
                break
        # Farkas on the discrete LP at each certified grid r_t (exact rationals), every 5th plus the last
        n_f, n_ok = 0, 0
        for j in range(0, len(ints), 5):
            it = it0 + j + 1
            ok, yb, det = farkas(f_, it, fv, strip=MUT)
            n_f += 1; n_ok += ok
            if ex is None: ex = det
        cert_ok = n_f > 0 and n_ok == n_f
        Rk = float(Rstar) / KAU if Rstar is not None else 0.0
        SUMMARY[f_][fl] = dict(Rstar_kAU=Rk, n_intervals=len(ints), farkas_checked=n_f, farkas_ok=n_ok, example=ex)
        P(f"    {fl}: certified p < {float(fv):.4f} p_law on [1 AU, {Rk:.2f} kAU] ({len(ints)} intervals); exact Farkas certificates {n_ok}/{n_f} (pair {ex['pair'] if ex else '-'})")
        LEAN[(f_, fl)] = ints
        if not MUT:
            check(f"CERT[{f_},{fl}]", cert_ok, f"every Farkas certificate verified in exact rationals (y^T A = 0, y^T b < 0)")
        else:
            check(f"CERT[{f_},{fl}]", cert_ok, f"MUTATE (G3 rows stripped): Farkas certificates {n_ok}/{n_f} verify")
    # envelope table
    tab = []
    for rk in (2, 3, 5, 7, 10, 15, 20, 30):
        rr = Fr(rk * 1000); Q = pair_bound(e, rr)[0]; E = float(Q) / rk ** 2 / 1e6; pl = float(p_law(rk * 1e3, float(m)))
        tab.append(dict(r_kAU=rk, E=E, p_law=pl, ratio=E / pl, gN=float(m) / (rk * 1e3) ** 2))
    P("    envelope E(r) (max monopole anomaly, a0) vs the isolated law: " + "; ".join(f"{t['r_kAU']} kAU {t['E']:.4f}/{t['p_law']:.4f} = {t['ratio']:.3f}" for t in tab))
    SUMMARY[f_]["envelope"] = tab
    if MUT:
        lpv, st = lp_max_Q(f_, len(RG) - 1, strip=True)
        P(f"    MUTATE: LP without the G3 rows at r_t = {float(RG[-1]) / 1e3:.0f} kAU: status {st} (3 = unbounded: the crossing is always reachable)")

# ================================================================== K2 direct solves of two C-B members (R1)
P("\n== K2 direct static solves (R1), two explicit form-B-class members")


def solve_member(foot, kind, par, r0=0.01, r1=1e9):
    m = float(m_of(foot))
    if kind == "quad":
        gam = par["L_AU"] ** 2 / 2; Pi_of = lambda s: max(s, 0.0) / gam
        Q0 = lambda Cc: m * r0 ** 2 / (2 * gam) + Cc * r0 ** 3 / (3 * gam)
    else:
        gam, Pk = par["gamma"], par["Pik"]; Pi_of = lambda s: max(s, 0.0) * Pk / (gam * Pk + max(s, 0.0))
        Q0 = lambda Cc: Pi_of(m / r0 + Cc) * r0 ** 3 / 3

    def rhs(t, y):
        rr = math.exp(t); Q, sg = y; p = Q / rr ** 2
        if p >= 1: p = 1 - 1e-15
        return [rr ** 3 * Pi_of(sg), rr * (p * p / (1 - p) - m / rr ** 2)]

    def ev_up(t, y):                    # overshoot: p reaches 0.999
        return y[0] / math.exp(t) ** 2 - 0.999
    ev_up.terminal = True
    def ev_dn(t, y):                    # undershoot: sigma < 0 while p < p_law
        return y[1] + 1e-30
    ev_dn.terminal = True

    def shoot(Cc):
        s = solve_ivp(rhs, (math.log(r0), math.log(r1)), [Q0(Cc), m / r0 + Cc], method="LSODA", rtol=1e-10, atol=1e-30,
                      events=(ev_up, ev_dn), dense_output=True)
        kind_ = "up" if s.t_events[0].size else ("dn" if s.t_events[1].size else "end")
        return s, kind_
    # bracket C: sigma(r) ~ m/r + C; scan
    lo, hi = None, None
    for Cc in [-x for x in np.logspace(4, -8, 25)] + [0.0] + list(np.logspace(-8, 6, 29)):
        _, k_ = shoot(Cc)
        if k_ == "dn": lo = Cc
        elif k_ in ("up", "end") and lo is not None: hi = Cc; break
    if lo is None or hi is None:
        return None
    for _ in range(80):
        mid = 0.5 * (lo + hi); _, k_ = shoot(mid)
        if k_ == "dn": lo = mid
        else: hi = mid
    s, _ = shoot(lo)
    return s, lo


K2 = {}
for f_ in FOOT:
    m = float(m_of(f_)); e = eps_rows(f_)
    epsf = {k: float(Fr(PLAN[k][1]) / Fr(A0[f_])) for k in ORDER}
    Pik = 0.85 * min(3 * float(e[k][1]) / float(e[k][0]) ** 3 for k in ORDER)
    members = (("quadratic F, L* 12 pc", "quad", dict(L_AU=12 * PC_AU)),
               ("capped F' = gamma Pi/(1 - Pi/Pi_k)", "cap", dict(gamma=(0.09 * PC_AU) ** 2 / 2, Pik=Pik)))
    Rst = SUMMARY[f_]["f=1"]["Rstar_kAU"] * 1e3
    for lab, kind, par in members:
        out = solve_member(f_, kind, par)
        if out is None:
            check(f"K2[{f_},{kind}]", False, f"{lab}: shooting bracket not found"); continue
        s, Cc = out
        pr = lambda rr: s.sol(math.log(rr))[0] / rr ** 2
        pl = {k: pr(float(e[k][0])) / epsf[k] for k in ORDER}
        rr_ = np.exp(np.linspace(math.log(9.58), math.log(min(Rst, math.exp(s.t[-1]) * 0.999)), 400))
        ratio_env = max(pr(x) / (float(pair_bound(e, Fr(f"{x:.9g}"))[0]) / x ** 2) for x in rr_)
        hh = pr(1.524) * float(A0[f_]) / (GM / (12 * PC) ** 2) if kind == "quad" else None
        okk = all(abs(v) <= 1 for v in pl.values()) and ratio_env <= 1 + 1e-6 and (hh is None or abs(hh - 1) <= 1e-3)
        # where does it meet the law?
        tt = np.exp(np.linspace(math.log(10), math.log(math.exp(s.t[-1]) * 0.999), 3000))
        frac = np.array([pr(x) / float(p_law(x, m)) for x in tt])
        rx = float(tt[np.argmax(frac >= 0.99)]) if (frac >= 0.99).any() else None
        dr4 = {rk: pr(rk * 1e3) / float(p_law(rk * 1e3, m)) for rk in (2, 5, 10, 20, 30) if rk * 1e3 < math.exp(s.t[-1])}
        K2[f"{f_}|{kind}"] = dict(planets=pl, max_p_over_E=ratio_env, hedgehog_ratio=hh, C=Cc, r_law99_AU=rx, p_over_plaw=dr4,
                                  r_end_AU=math.exp(s.t[-1]), p_over_plaw_at_end=pr(math.exp(s.t[-1]) * 0.999) / float(p_law(math.exp(s.t[-1]) * 0.999, m)))
        P(f"    [{f_},{kind}] shot (undershoot side) ends at {math.exp(s.t[-1]) / 1e3:.1f} kAU with p/p_law {K2[f'{f_}|{kind}']['p_over_plaw_at_end']:.3f}; C = {Cc:.4g}")
        check(f"K2[{f_},{kind}]", okk, f"{lab}: planets {', '.join(f'{k} {v:.3f}' for k, v in pl.items())} x line; max p/E on [9.58 AU, R*] {ratio_env:.6f}"
              + (f"; Mars p / (G M/L*^2) {hh:.6f}" if hh is not None else f"; Pi_k {Pik:.3e} a0/AU")
              + f"; reaches 0.99 p_law at {rx / 1e3 if rx else float('nan'):.1f} kAU; p/p_law " + ", ".join(f"{k} kAU {v:.3f}" for k, v in dr4.items()))
RES["K2"] = K2

# ================================================================== controls
P("\n== controls")
c1 = REST["25 pc"]["Mars"]
check("C1", c1 < 1 and all(REST["25 pc"][k] < 1 for k in ORDER), f"drop G2: FEASIBLE; witness form B's own F at 25 pc: Mars {c1:.3f}, Saturn {REST['25 pc']['Saturn']:.3f}, Earth {REST['25 pc']['Earth']:.3f} x line (R1 hedgehog)")
st_c2 = [lp_max_Q(f_, len(RG) - 1, strip=True)[1] for f_ in FOOT]
v3s = {}
for f_ in FOOT:
    m = float(m_of(f_)); ph = GM / (0.09 * PC) ** 2 / float(A0[f_])
    v3s[f_] = {rk: min(ph, float(p_law(rk * 1e3, m))) / float(p_law(rk * 1e3, m)) for rk in (2, 5, 10, 20, 30)}
check("C2", all(s_ == 3 for s_ in st_c2), f"drop G3: FEASIBLE (LP without planet rows unbounded, status {st_c2}); witness F = 0 (the law). Beside: v3s at 0.09 pc in R1, p/p_law "
      + "; ".join(f"{f_}: " + ", ".join(f"{k} {v:.2f}" for k, v in v3s[f_].items()) for f_ in FOOT) + " (isolated; ARA6 gamma-hat 1.1575 / 1.1775 < Arm A's low edge)")
RES["C2_v3s_0p09"] = v3s

# ================================================================== words
P("\n== words")
R1W = {}
for f_ in FOOT:
    Ra = SUMMARY[f_]["f=f_A"]["Rstar_kAU"]
    R1W[f_] = "SCREENED THROUGH THE DR4 RANGE" if Ra >= 30 else ("SCREENED IN PART" if Ra > 2 else "NOT SCREENED")
    P(f"  R1 [{f_}]: {R1W[f_]} (R*_A {Ra:.2f} kAU; R* {SUMMARY[f_]['f=1']['Rstar_kAU']:.2f} kAU)")
LW = {}
for cls in ("C-N", "C-B"):
    for f_ in FOOT:
        for cell in ("central", "corner"):
            LW[f"{cls}|{f_}|{cell}"] = "NOT EVALUABLE"
P("  Lane words, C-N and C-B, both footings, both G6 cells: NOT EVALUABLE (no certificate in the gate's own embedded state;")
P("  no explicit U verified by an embedded direct solve). R1's word printed beside; G6 is not used by R1, so both cells agree.")
RES.update(SUMMARY=SUMMARY, R1_word=R1W, lane_words=LW)

# ================================================================== Lean
def to_int_pair(lhs, rhs):
    d = lhs.denominator * rhs.denominator
    return lhs.numerator * rhs.denominator, rhs.numerator * lhs.denominator


def write_lean(path, mutate_word=False):
    L_ = ["set_option maxRecDepth 200000", "-- HHG1: integer certificates. Each pair (a, b) is checked as a < b (or a <= b for the law-root bounds).",
          "-- REST: G M_sun/L*^2 at 0.09 pc exceeds Mars's line 1e4 times; form B at 25 pc is under all three lines.",
          "-- R*: on each interval [r_i, r_{i+1}], Q_max(r_{i+1}) < f r_i^2 l_i with l_i <= p_law(r_i) (root bound below).",
          "def allLt (l : List (Int × Int)) : Bool := l.all (fun p => decide (p.1 < p.2))",
          "def allLe (l : List (Int × Int)) : Bool := l.all (fun p => decide (p.1 ≤ p.2))",
          "inductive W | flipClosed | flipOpen | screenedAll | screenedPart | notScreened | notEvaluable deriving DecidableEq, Repr",
          "def r1word (rx1000 : Int) : W := if rx1000 >= 30000 then W.screenedAll else if rx1000 > 2000 then W.screenedPart else W.notScreened",
          "def aword (wbBoostE9 : Int) (lineE9 : Int) : W := if wbBoostE9 < lineE9 then W.flipClosed else W.flipOpen"]
    # REST: a/line > 1e4 at 0.09 pc, in integers (a in 1e-20 m/s^2 units, floor)
    a09 = Fr(S["GM"]) / (Fr("0.09") * Fr(S["PC_AU"]) * Fr(S["AU"])) ** 2
    lhs, rhs = to_int_pair(Fr(10000) * Fr("1.40e-15"), a09)
    L_.append(f"theorem rest_mars_009 : allLt [({lhs}, {rhs})] = true := by decide")
    a25 = Fr(S["GM"]) / (Fr(25) * Fr(S["PC_AU"]) * Fr(S["AU"])) ** 2
    prs = [to_int_pair(a25, Fr(PLAN[k][1])) for k in ORDER]
    L_.append(f"theorem formB_25pc_clean : allLt [{', '.join(f'({a}, {b})' for a, b in prs)}] = true := by decide")
    for (f_, fl), ints in LEAN.items():
        nm = f"{f_}_{'law' if fl == 'f=1' else 'armA'}"
        lt, le = [], []
        for ra, rb, lhs_, rhs_, lg, gN in ints:
            lt.append(to_int_pair(lhs_, rhs_))
            le.append(to_int_pair(lg * lg - gN * lg, gN))       # l_g^2 - gN l_g <= gN
            le.append(to_int_pair(gN / 2, lg))                  # gN/2 <= l_g
        L_.append(f"theorem cert_{nm} : allLt [{', '.join(f'({a}, {b})' for a, b in lt)}] = true := by decide")
        L_.append(f"theorem root_{nm} : allLe [{', '.join(f'({a}, {b})' for a, b in le)}] = true := by decide")
        Rk = int(round(SUMMARY[f_][fl]["Rstar_kAU"] * 1000))
        if fl == "f=f_A":
            want = {"SCREENED THROUGH THE DR4 RANGE": "screenedAll", "SCREENED IN PART": "screenedPart", "NOT SCREENED": "notScreened"}[R1W[f_]]
            if mutate_word and f_ == "canonical":
                want = "screenedAll" if want != "screenedAll" else "notScreened"
            L_.append(f"theorem r1_{f_} : r1word {Rk} = W.{want} := by decide")
    wbv = int(round(MOV["wb_gamma_v_minus_1"][0] * 1e9)); line = 161400000
    L_.append(f"theorem moving_closed : aword {wbv} {line} = W.flipClosed := by decide")
    open(path, "w").write("\n".join(L_) + "\n")


if not MUT:
    write_lean(os.path.join(HERE, "HHG1.lean"))
    write_lean(os.path.join(HERE, "HHG1_MUTATE.lean"), mutate_word=True)
    P("\n  wrote HHG1.lean and HHG1_MUTATE.lean (one R1 word flipped)")

P(f"\nchecks failed: {FAILS if FAILS else 'none'}; runtime {time.time() - T0:.1f} s")
RES["fails"] = FAILS; RES["runtime_s"] = time.time() - T0


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, Fr): return float(o)
    if isinstance(o, (np.floating,)): return float(o)
    return o


json.dump(clean(RES), open(os.path.join(HERE, f"hhg1{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"hhg1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
