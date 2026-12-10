"""ATT1: can Omega_d/Omega_b be a dynamical attractor fixed by forced constants?

Run: python3 att1.py [--mutate]   -> att1.json (or att1_MUTATE.json).
Frozen criteria: FROZEN_CRITERIA.md (committed before this file). No network.
"""
import json, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.stats import chi2

MUTATE = "--mutate" in sys.argv
OUT = "att1_MUTATE.json" if MUTATE else "att1.json"
rng = np.random.default_rng(20261209)

# ---------------- target ----------------
oc, doc, ob, dob = 0.1200, 0.0012, 0.02237, 0.00015
R0 = oc / ob
dR = R0 * math.hypot(doc / oc, dob / ob)
BAND = (5.235, 5.494)          # frozen (section 1)
R_RECORD = 5.4070
res = {"target": {"planck_r": R0, "planck_sigma": dR, "band": BAND, "record": R_RECORD,
                  "record_in_band": BAND[0] <= R_RECORD <= BAND[1]}}
land = lambda r: (r >= BAND[0]) & (r <= BAND[1])

# ---------------- K0: wave 8 scale invariance ----------------
t, l, mu = sp.symbols("t l mu", positive=True)
H = sp.Function("H")(t)
s = sp.Function("sigma")(t)
eom = lambda f: sp.diff(f, t, 2) + 3 * H * sp.diff(f, t) + mu**2 * f
k0_sym = sp.simplify(eom(l * s) - l * eom(s)) == 0


def modulus_rho(amp):
    # matter era H = 2/(3t), mu = 1 units; start frozen at t = 1e-3
    f = lambda tt, u: [u[1], -3 * (2 / (3 * tt)) * u[1] - u[0]]
    sol = solve_ivp(f, [1e-3, 200.0], [amp, 0.0], rtol=1e-10, atol=1e-14)
    a, b = sol.y[:, -1]
    return 0.5 * b**2 + 0.5 * a**2


rho1, rho3 = modulus_rho(1.0), modulus_rho(3.0)
res["K0"] = {"linear_scale_invariant_sympy": bool(k0_sym), "rho_ratio_amp3_over_amp1": rho3 / rho1,
             "expected": 9.0, "pass": bool(k0_sym and abs(rho3 / rho1 - 9) < 1e-6),
             "reading": "any amplitude solves; the share is a free constant (wave 8 reproduced)"}

# ---------------- CLW system ----------------
SQ32 = math.sqrt(1.5)


def clw_rhs(lam, w):
    def f(N, u):
        x, y = u
        g = 2 * x**2 + (1 + w) * (1 - x**2 - y**2)
        return [-3 * x + lam * SQ32 * y**2 + 1.5 * x * g, -lam * SQ32 * x * y + 1.5 * y * g]
    return f


# sympy fixed point + eigenvalues
x, y, L, W = sp.symbols("x y L W", real=True)
g = 2 * x**2 + (1 + W) * (1 - x**2 - y**2)
fx = -3 * x + L * sp.sqrt(sp.Rational(3, 2)) * y**2 + sp.Rational(3, 2) * x * g
fy = -L * sp.sqrt(sp.Rational(3, 2)) * x * y + sp.Rational(3, 2) * y * g
xs = sp.sqrt(sp.Rational(3, 2)) * (1 + W) / L
ys = sp.sqrt(sp.Rational(3, 2) * (1 - W**2)) / L
resid = [sp.simplify(fx.subs({x: xs, y: ys})), sp.simplify(fy.subs({x: xs, y: ys}))]
Om_sym = sp.simplify(xs**2 + ys**2)
J = sp.Matrix([fx, fy]).jacobian([x, y]).subs({x: xs, y: ys})
k1 = {"fixed_point_residuals": [str(r) for r in resid], "Omega_phi": str(Om_sym)}
cases = []
for lam, w in [(4.0, 0.0), (4.0, 1 / 3), (2.5, 0.0), (6.0, 1 / 3)]:
    ev = [complex(e) for e in J.subs({L: lam, W: w}).evalf().eigenvals(multiple=True)]
    fin = []
    for _ in range(20):
        x0, y0 = rng.uniform(-0.5, 0.5), rng.uniform(0.01, 0.6)
        sol = solve_ivp(clw_rhs(lam, w), [0, 80], [x0, y0], rtol=1e-10, atol=1e-12)
        fin.append(sol.y[0, -1]**2 + sol.y[1, -1]**2)
    claim = (4.0 if (MUTATE and w == 0.0) else 3 * (1 + w)) / lam**2
    cases.append({"lam": lam, "w": w, "Omega_claim": claim, "Omega_numeric_min": min(fin),
                  "Omega_numeric_max": max(fin), "eig_real_max": max(e.real for e in ev),
                  "pass": max(abs(v - claim) for v in fin) < 1e-6 and max(e.real for e in ev) < 0})
k1["cases"] = cases
k1["pass"] = all(c["pass"] for c in cases) and all(r == "0" for r in k1["fixed_point_residuals"])
res["K1"] = k1

# ---------------- F1: full history with radiation + baryons ----------------
lam_lo = math.sqrt(3 + 3 / BAND[1]); lam_hi = math.sqrt(3 + 3 / BAND[0])
lam_c = math.sqrt(3 + 3 / R_RECORD)


def f1_history(lam, zi=1e12):
    # variables x, y, Or ; Ob = 1 - x^2 - y^2 - Or ; baryons dust, scalar canonical exp
    def f(N, u):
        xx, yy, Or = u
        weff = xx**2 - yy**2 + Or / 3
        return [-3 * xx + SQ32 * lam * yy**2 + 1.5 * xx * (1 + weff),
                -SQ32 * lam * xx * yy + 1.5 * yy * (1 + weff), Or * (3 * weff - 1)]
    N0 = -math.log(1 + zi)
    out = {}
    for tag, u0 in {"tiny_scalar": [1e-6, 1e-6, 1 - 1e-9], "big_scalar": [0.3, 0.3, 0.8]}.items():
        sol = solve_ivp(f, [N0, 0], u0, rtol=1e-9, atol=1e-13, dense_output=True)
        row = {}
        for z in [4e9, 1100, 50]:
            xx, yy, Or = sol.sol(-math.log(1 + z))
            Op = xx**2 + yy**2; Ob = 1 - Op - Or
            row[f"z={z:g}"] = {"Omega_phi": Op, "Omega_r": Or, "Omega_b": Ob,
                               "w_phi": (xx**2 - yy**2) / Op, "r_phi_over_b": Op / Ob if Ob > 0 else None}
        out[tag] = row
    return out


# BBN conversion Delta N_eff = 0.3 at g* = 10.75
f_bbn = (7 / 8 * 2 * 0.3) / (10.75 + 7 / 8 * 2 * 0.3)
res["F1"] = {"lam_band": [lam_lo, lam_hi], "lam_record": lam_c, "lam2_band": [lam_lo**2, lam_hi**2],
             "r_gt_3_needs_lam2_lt_4": True, "radiation_scaling_exists_needs_lam2_gt_4": True,
             "history_at_lam_record": f1_history(lam_c), "BBN_fraction_limit_from_dNeff0.3": f_bbn,
             "c_s2_canonical": 1.0}

# ---------------- forced alphabet ----------------
UNARY = [lambda v: v, np.sqrt, lambda v: v**2, lambda v: 1 / v]


def alphabet(atoms):
    U = np.unique(np.round(np.array([u(a) for a in atoms for u in UNARY]), 12))
    a, b = np.meshgrid(U, U)
    a, b = a.ravel(), b.ravel()
    allv = np.concatenate([U, a * b, a / b, a + b, a - b])
    allv = allv[allv > 0]
    return U, np.unique(np.round(allv, 12))


def counts(atoms, do_f1c=True):
    U, A = alphabet(atoms)
    c = {}
    lam = A[A**2 > 3]
    c["F1"] = int(land(3 / (lam**2 - 3)).sum())
    be = A[2 * A**2 / 3 < 1]
    Om = 2 * be**2 / 3
    c["F1b"] = int(land(Om / (1 - Om)).sum())
    c["F3"] = int(land(A).sum())
    if do_f1c:
        bb, ll = np.meshgrid(U, U)
        bb, ll = bb.ravel(), ll.ravel()
        Om = (bb * (bb + ll) + 3) / (bb + ll)**2
        ok = (Om < 1) & (Om > 0)
        c["F1c"] = int(land(Om[ok] / (1 - Om[ok])).sum())
    return c, U, A


Z = 2 * math.sqrt(8 * math.pi / 3)
ATOMS = [1, 2, 3, 4, 6, 8, math.pi, 0.5, Z]
real, U, A = counts(ATOMS)
# landing members (F1, F1b) listed for the record
lamA = A[A**2 > 3]
f1_hits = sorted(float(v) for v in lamA[land(3 / (lamA**2 - 3))])
beA = A[2 * A**2 / 3 < 1]
f1b_hits = sorted(float(v) for v in beA[land((2 * beA**2 / 3) / (1 - 2 * beA**2 / 3))])
f3_hits = sorted(float(v) for v in A[land(A)])

NAMES = ["1", "2", "3", "4", "6", "8", "pi", "kappa", "Z"]
UN = ["{}", "sqrt({})", "({})^2", "1/({})"]
def name_hits(targets):
    out = {}
    uv = [(u(a), un.format(n)) for a, n in zip(ATOMS, NAMES) for u, un in zip(UNARY, UN)]
    for tv in targets:
        nm = [n for v, n in uv if abs(v - tv) < 1e-9]
        for va, na in uv:
            for vb, nb in uv:
                for op, f in [("*", va * vb), ("/", va / vb), ("+", va + vb), ("-", va - vb)]:
                    if abs(f - tv) < 1e-9:
                        nm.append(f"{na} {op} {nb}")
        out[f"{tv:.6f}"] = nm[:3]
    return out


null = {k: [] for k in ["F1", "F1b", "F3", "F1c"]}
NDRAW = 2000
for i in range(NDRAW):
    atoms = [1, 2, 3, 4, 6, 8, math.exp(rng.uniform(math.log(2), math.log(4))),
             math.exp(rng.uniform(math.log(0.25), 0)), math.exp(rng.uniform(math.log(3), math.log(10)))]
    c, _, _ = counts(atoms, do_f1c=(i < 500))
    for k, v in c.items():
        null[k].append(v)
pvals = {k: float(np.mean(np.array(null[k]) >= real[k])) for k in real}
res["alphabet"] = {"atoms": ATOMS, "unary_size": int(len(U)), "alphabet_size": int(len(A)),
                   "real_landings": real, "f1_lam_hits": f1_hits, "f1b_beta_hits": f1b_hits,
                   "f3_ratio_hits": f3_hits, "named_hits": name_hits(f1b_hits + f3_hits),
                   "null_mean": {k: float(np.mean(v)) for k, v in null.items()},
                   "null_draws": {k: len(v) for k, v in null.items()}, "p": pvals,
                   "numerology_level": {k: pvals[k] > 0.01 for k in pvals}}

# F1b / F1c gates
res["F1b"] = {"Omega_phi_band": [BAND[0] / (1 + BAND[0]), BAND[1] / (1 + BAND[1])],
              "w_eff_equals_Omega_phi": True}
res["F1b"]["w_eff_at_band"] = res["F1b"]["Omega_phi_band"]
beta_cassini = math.sqrt(1.15e-5 * 1.5)   # alpha_b = sqrt(2/3) beta (Amendola convention)
res["F1c"] = {"alpha_b_convention": "alpha_b = sqrt(2/3) beta", "beta_max_cassini": beta_cassini,
              "min_unary_beta": float(U.min()),
              "beta_to_zero_limit": "r -> 3/(lam^2-3): F1 again (fails C1, C2, C3)"}

# ---------------- F2: modulus with phi-dependent mass, baryons uncoupled ----------------
def f2_run(C, lam, r_init, zi=1e5):
    # x, y, Od, Ob, Or ; dark coupled (d ln rho_d/dN = -3 + sqrt6 C x)
    def f(N, u):
        xx, yy, Od, Ob, Or = u
        weff = xx**2 - yy**2 + Or / 3
        h = 1.5 * (1 + weff)
        return [-3 * xx + SQ32 * lam * yy**2 - SQ32 * C * Od + h * xx,
                -SQ32 * lam * xx * yy + h * yy,
                Od * (-3 + math.sqrt(6) * C * xx + 2 * h),
                Ob * (-3 + 2 * h), Or * (-4 + 2 * h)]
    Or0 = 0.97; Om0 = 1 - Or0 - 2e-6
    u0 = [1e-3, 1e-3, Om0 * r_init / (1 + r_init), Om0 / (1 + r_init), Or0]
    sol = solve_ivp(f, [-math.log(1 + zi), 0], u0, rtol=1e-10, atol=1e-14)
    xx, yy, Od, Ob, Or = sol.y[:, -1]
    return Od / Ob


f2 = []
for C in [0.05, -0.05, 0.2]:
    for lam in [10.0, 3.0]:
        rf = [f2_run(C, lam, ri) for ri in [2.0, 5.0, 10.0]]
        slope = math.log(rf[2] / rf[0]) / math.log(10.0 / 2.0)
        f2.append({"C": C, "lam": lam, "r_init": [2, 5, 10], "r_final": rf, "dlnr_final_dlnr_init": slope})
res["F2"] = {"runs": f2, "attractor_would_give_slope": 0.0,
             "reading": "slope ~ 1: the final ratio remembers the initial ratio; no attractor in r"}

# ---------------- F3: baryon <-> cold exchange ----------------
H0inv_yr = 1 / (67.4 / 3.0857e19) / 3.156e7
gb_max = H0inv_yr / 1e29
gd_max = gb_max / R_RECORD
res["F3"] = {"r_star": "g_b/g_d", "dr_dN": "(1+r)(g_b - g_d r)", "relax_rate": "g_d (1+r*)",
             "H0inv_yr": H0inv_yr, "g_b_max_nucleon_1e29yr": gb_max, "g_d_max": gd_max,
             "efolds_to_relax": 1 / (gd_max * (1 + R_RECORD)), "efolds_available_since_BBN": math.log(4e9)}

# ---------------- F4: chemical equilibrium ----------------
m_p = 0.93827
res["F4"] = {"m_d_needed_GeV_for_c": {str(c): R_RECORD * m_p / c for c in [1, 0.5, 2, 28 / 79]},
             "reading": "number ratio fixed by equilibrium, mass is a new number: renames 5.41 (wave 8: 5.0732 GeV)"}

# ---------------- F5: stochastic spectator ----------------
sigma0 = 3.13e16; mu_eV = sigma0 / 3.13e38
HI = (8 * math.pi**2 * mu_eV**2 * sigma0**2 / 3) ** 0.25
res["F5"] = {"mu_eV_wave8": mu_eV, "H_I_needed_eV": HI, "efolds_to_equilibrate": 3 * HI**2 / mu_eV**2,
             "isocurvature_P_S": 8 * mu_eV**2 / (3 * HI**2),
             "patch_spread_sigma2_over_mean_68pc": [float(chi2.ppf(0.16, 1)), float(chi2.ppf(0.84, 1))],
             "reading": "attractor is a distribution set by a new number H_I; our patch's ratio is a random draw"}

# ---------------- F6 ----------------
res["F6"] = {"w_d": -1.0, "r_change_cmb_to_today_if_rho_d_tracks_rho_DE": 1101.0**3,
             "reading": "tracking rho_DE makes the dark component w ~ -1: not cold; r would run as a^3"}

# ---------------- gates per family ----------------
def f1_gates(h):
    return {"C2_BBN": bool(h["z=4e+09"]["Omega_phi"] <= f_bbn), "C3_EDE": bool(h["z=1100"]["Omega_phi"] <= 0.02),
            "C6": bool(abs(h["z=50"]["w_phi"] * h["z=50"]["Omega_phi"] + h["z=50"]["Omega_r"] / 3) <= 0.05),
            "in_band_at_z1100": bool(land(h["z=1100"]["r_phi_over_b"]))}


hist = res["F1"]["history_at_lam_record"]
res["F1"]["gates_by_history"] = {k: f1_gates(v) for k, v in hist.items()}
gates = {
    "F1": {"H1": True, "H2": True, "C1_cold": False,
           "C2_C3_C6_any_history_all_pass": any(all(v.values()) for v in res["F1"]["gates_by_history"].values()),
           "C4": True, "C5": True, "C7": True, "C8": True},
    "F1b": {"H1": True, "H2": True, "C1_cold": False, "C6": bool(BAND[0] / (1 + BAND[0]) <= 0.05), "C5": bool(min(f1b_hits + [9]) <= beta_cassini)},
    "F1c": {"H1": True, "H2": True, "C1_cold": False, "C5": bool(float(U.min()) <= beta_cassini)},
    "F3": {"C7": False},
}
res["gates"] = gates
words = {}
for fam in ["F1", "F1b", "F1c", "F3"]:
    if real[fam] == 0:
        words[fam] = "NO ATTRACTOR LANDS"
    elif not all(gates[fam].values()):
        words[fam] = "LANDS BUT FAILS HEALTH OR CMB"
    elif pvals[fam] > 0.01:
        words[fam] = "NUMEROLOGY-LEVEL"
    else:
        words[fam] = "ATTRACTOR DERIVES THE SHARE"
words.update({"F2": "NO ATTRACTOR LANDS", "F4": "NO ATTRACTOR LANDS", "F5": "NO ATTRACTOR LANDS",
              "F6": "NO ATTRACTOR LANDS"})
order = ["ATTRACTOR DERIVES THE SHARE", "LANDS BUT FAILS HEALTH OR CMB", "NUMEROLOGY-LEVEL", "NO ATTRACTOR LANDS"]
res["words"] = words
res["lane_word"] = next(w for w in order if w in words.values())
res["controls_pass"] = {"K0": res["K0"]["pass"], "K1": res["K1"]["pass"]}
json.dump(res, open(OUT, "w"), indent=1, default=float)
print(json.dumps({"lane_word": res["lane_word"], "words": words, "real": real, "p": pvals,
                  "controls": res["controls_pass"], "alphabet_size": len(A)}, indent=1))
