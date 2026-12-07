"""GDS1 stages 1-2: record quotes + symbolic grading of Neon's higher-spatial-derivative clock term.

Criteria: GDS1_CRITERIA.md (e6b3a252a2, committed alone). Pin for quotes: 79a559306e.
Run:  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 gds1_symbolic.py            (exit 0 on a complete grade)
      PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 gds1_symbolic.py --mutate   (D -> -D; quote planted; exit 1)
kappa = 1/2 FITTED. Adopts nothing.
"""
import json
import math
import os
import subprocess
import sys
import time

import sympy as sp
from sympy.calculus.euler import euler_equations

MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
GIT = "/opt/homebrew/bin/git"
PIN = "79a559306e"
TAG = "_MUTATE" if MUTATE else ""
OUT = []
RES = {"mutate": MUTATE, "pin": PIN}
FAILS = []


def log(s=""):
    print(s)
    OUT.append(s)


def check(name, ok, detail, required=True):
    log(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    RES.setdefault("checks", {})[name] = {"ok": bool(ok), "detail": detail, "required": required}
    if required and not ok:
        FAILS.append(name)


t0 = time.time()
log("GDS1: Neon's L_disp = -xi^2 h^ab grad Theta grad Theta on form B's clock (stages 1-2)")
log("=" * 100)

# ===================================================================== STAGE 1: quotes at the pin
log("STAGE 1: record quotes, verbatim at " + PIN)
QUOTES = [
    ("closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md",
     "form B is the action (rules 1-4) plus two rules put in by hand (rules 5, 6)"),
    ("closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md",
     "rule 6's layout is drawn: the clock's own flow delivers 1-7 % (2-12 % when seeded) of the charge the law's halo needs"),
    ("closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md",
     "**So G0 reads FAILS.** The law's action (rules 1-4) PASSES on its own"),
    ("closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md",
     "Folds are unchanged by the blend."),
    ("closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md",
     "W(p)  = (a0^2 / K) [ -p/a0 - ln(1 - p/a0) ]"),
    ("rebuild_2026_10_22/X14_caustic_completion/README.md",
     "**(i) CAUSTICS GENERIC (shown analytically).**"),
    ("rebuild_2026_10_22/X14_caustic_completion/README.md",
     "It folds at\n    **τ_f = w/(KΣ_b)**, half the turnaround time, for every w and Σ_b"),
    ("rebuild_2026_10_22/X14_caustic_completion/README.md",
     "inverts to 𝒰(y) = a₀y/(a₀ − |y|), with a **flux cap |y| < a₀** (F1a)."),
    ("rebuild_2026_10_22/X14_caustic_completion/README.md",
     "Collapse comes within t_ff, or earlier,\n    where the flux cap drives the inward force to −∞."),
    ("rebuild_2026_10_22/X14_caustic_completion/README.md",
     "A new structural fact for the PN system: the hold flux is capped, |K P| < a₀."),
    ("rebuild_2026_10_22/X14_caustic_completion/README.md",
     "| C2 higher-spatial-curvature potential | MU09 higher codimension (an \"expectation\") | ℓ_* |"),
    ("closure_2026_12_05/X14B_fold_completions_clebsch_solid_vector/RESULT.md",
     "There is no k^4 branch: the term is acoustic (n = 2), not dispersive."),
    ("closure_2026_12_07/FPP1_first_principles_phase0/FPP1_AXIOM_MATRIX.md",
     "No record file uses these phrases (\"A^mu only\", \"R_Phi^2\", \"L_kh\", \"smooth Cartesian U(1) polynomials\") as a kill."),
]
if MUTATE:
    QUOTES.append(("rebuild_2026_10_22/X14_caustic_completion/README.md", "a **flux cap |y| < 4a₀** (F1a)"))
qres = []
for f, q in QUOTES:
    txt = subprocess.run([GIT, "-C", ROOT, "show", f"{PIN}:{f}"], capture_output=True, text=True).stdout
    qres.append({"file": f, "quote": q, "found": q in txt})
nq = sum(r["found"] for r in qres)
check("Q", nq == len(QUOTES), f"{nq} / {len(QUOTES)} quotes verbatim at {PIN}")
RES["quotes"] = qres
# premise greps over the whole tree at the pin (tracked .md files)
grep = lambda pat: subprocess.run([GIT, "-C", ROOT, "grep", "-l", "-E", pat, PIN, "--", "*.md"],
                                  capture_output=True, text=True).stdout.split()
hits_rphi = [h for h in grep(r"R_Phi\^2|R_\\\\Phi\^2") if "FPP1" not in h and "neon_push" not in h]
hits_4a0 = grep(r"\|P\| *< *4 *a_?0|4 ?a_?0 (cap|wall|saturat)")
RES["premise_greps"] = {"R_Phi^2 outside FPP1/neon_push": hits_rphi, "|P| < 4 a0": hits_4a0}
log(f"  premise P-b grep 'R_Phi^2' outside FPP1 / neon_push: {len(hits_rphi)} files")
log(f"  premise P-c grep '|P| < 4 a0': {len(hits_4a0)} files")

# ===================================================================== STAGE 2: X14 machinery (copied)
log("")
log("STAGE 2: X3 / X14 linear PN system with the GDS term")
k, om = sp.symbols("k omega", positive=True)
r0 = sp.Symbol("rho0", real=True)
th = sp.Symbol("theta", real=True)
ML, MT = sp.symbols("M_L M_T", positive=True)
K, gL, muK = sp.symbols("K gamma_L mu_K", positive=True)
Bc = sp.Symbol("B", positive=True)
D = sp.Symbol("D", positive=True)          # D = 2 K xi^2 = (c l_xi)^2
W2 = sp.Symbol("W2")
Mth = sp.Symbol("M_theta", positive=True)
Dsg = -D if MUTATE else D                  # MUTATE: D -> -D


def disp(theta_val, cont_extra=0, pois_factor=1, bern_extra=0, muK2=None, roots=False):
    """Copied from X14B x14b_grade.py:106-126 at 9180e3f7ec (itself X14 lines 107-132, X3's disp_switched)."""
    dphi, dsig, dXi, drho = sp.symbols("dphi dsigma dXi drho")
    dP = sp.symbols("dP0:3")
    kh = sp.Matrix([0, 0, 1])
    Ph = sp.Matrix([sp.sin(th), 0, sp.cos(th)])
    Hm = K * (MT * sp.eye(3) + (ML - MT) * Ph * Ph.T)
    dPv = sp.Matrix(dP)
    mu2 = muK ** 2 if muK2 is None else muK2
    Peq = sp.I * k * kh * dXi - theta_val * gL * k ** 2 * kh * (kh.dot(dPv)) - Hm * dPv
    eqs_ = [-k ** 2 * pois_factor * dphi - K * drho, drho - (sp.I * k * kh.dot(dPv) - mu2 * dXi / K),
            -sp.I * om * drho + (r0 + cont_extra) * k ** 2 * dsig, dXi - (dphi + sp.I * om * dsig + bern_extra * drho)] \
        + list(Peq)
    Msys = sp.linear_eq_to_matrix(eqs_, [dphi, dsig, dXi, drho] + list(dP))[0]
    det = sp.factor(sp.simplify(Msys.det()))
    poly_deg = sp.degree(sp.expand(sp.numer(sp.together(det))), om)
    sol_ = sp.solve(sp.Eq(det.subs(om, sp.sqrt(W2)), 0), W2)
    w2 = sp.simplify(sol_[0]) if len(sol_) == 1 else None
    if roots:
        return w2, poly_deg, len(sol_)
    return w2


def to_Mth(expr):
    return sp.simplify(sp.simplify(expr.subs(ML, 1 / ((1 / Mth - sp.sin(th) ** 2 / MT) / sp.cos(th) ** 2))))


def chi(theta_val, mu2=None):
    m2 = muK ** 2 if mu2 is None else mu2
    return k ** 2 / (K * Mth + theta_val * gL * k ** 2) + m2 / K


# ---- KA1 / KA2 / KA3
w2_0 = {tv: to_Mth(disp(tv)) for tv in (0, 1)}
ka1 = all(sp.simplify(w2_0[tv] - r0 * (k ** 2 / chi(tv) - K)) == 0 for tv in (0, 1))
check("KA1", ka1, "X3 B1-S: omega^2 - rho0[k^2/chi - K] = 0 (Theta 0 and 1)")
t, z = sp.symbols("t z", real=True)
sig = sp.Function("sigma")(t, z)
el_c1 = euler_equations(-(Bc / (2 * K)) * sp.diff(sig, z, 2) ** 2, [sig], [t, z])[0].lhs
w2c1 = to_Mth(disp(0, cont_extra=Bc * k ** 2 / K))
ka2a = sp.simplify(el_c1 + (Bc / K) * sp.diff(sig, z, 4)) == 0
ka2b = sp.simplify(w2c1 - (r0 + Bc * k ** 2 / K) * (k ** 2 / chi(0) - K)) == 0
ka2c = sp.simplify(w2c1.subs({r0: 0, Mth: 1}) + Bc * k ** 2 * muK ** 2 / (k ** 2 + muK ** 2)) == 0
check("KA2", ka2a and ka2b and ka2c, "X14 C1-R and X14B C1-DOF reproduced (EL, record form, zero-charge IR band)")

# ---- S2a: EL contribution of the GDS term; theta = -sigma_zz at first order
L_gds = -(Dsg / (2 * K)) * sp.diff(sig, z, 3) ** 2
el_gds = sp.simplify(euler_equations(L_gds, [sig], [t, z])[0].lhs)
s2a_form = sp.simplify(el_gds - (Dsg / K) * sp.diff(sig, z, 6))
log(f"  S2a: EL contribution of -(D/2K) sigma_zzz^2 = {el_gds}  (residual vs (D/K) sigma_zzzzzz: {s2a_form})")
# continuity flux: the sigma-EL is -(d_t rho_tau + d_z(rho_tau v)); X14 C1-R maps -(B/K) sigma_zzzz to rho -> rho + B k^2/K.
# Fourier: C1's -(B/K) sigma_zzzz -> -(B/K) k^4 s;  GDS's (D/K) sigma^(6) -> -(D/K) k^6 s = -(D k^2/K) k^4 s.
fourier = lambda e: sp.simplify(e.subs(sig, sp.exp(sp.I * k * z)).doit() / sp.exp(sp.I * k * z))
c1_f = fourier(-(Bc / K) * sp.diff(sig, z, 4))
gds_f = fourier((Dsg / K) * sp.diff(sig, z, 6))
cont_extra = sp.simplify(Bc * k ** 2 / K * gds_f / c1_f)
check("S2a", s2a_form == 0 and sp.simplify(cont_extra - Dsg * k ** 4 / K) == 0,
      f"EL = (D/K) sigma^(6); by X14's C1 map the continuity extra is {cont_extra} (rho_tau -> rho_tau + D k^4/K)")
RES["S2a"] = {"EL": str(el_gds), "cont_extra": str(cont_extra)}

# ---- S2b: dispersion
w2g, deg_g, nroot_g = disp(0, cont_extra=cont_extra, roots=True)
w2g = to_Mth(w2g)
w2g1 = to_Mth(disp(1, cont_extra=cont_extra))
form_res = sp.simplify(w2g - (r0 + Dsg * k ** 4 / K) * (k ** 2 / chi(0) - K))
check("S2b-form", form_res == 0, "omega^2 = (rho0 + D k^4/K)(k^2/chi - K) (Theta 0), residual 0")
ka3 = sp.simplify(w2g.subs(D, 0) - w2_0[0]) == 0
check("KA3", ka3, "D = 0 returns the adopted action's omega^2 exactly")
mink_mu0 = sp.simplify(w2g.subs({r0: 0, Mth: 1, muK: 0}))
mink_p9 = sp.factor(sp.simplify(w2g.subs({r0: 0, Mth: 1})))
mond_mu0 = sp.factor(sp.simplify(w2g.subs({r0: 0, muK: 0})))
mond_gen = sp.factor(sp.simplify(w2g))
log(f"  S2b Minkowski (rho0 0, M_theta 1), mu_K = 0 : omega^2 = {mink_mu0}")
log(f"  S2b Minkowski, mu_K > 0 (P9)               : omega^2 = {mink_p9}")
log(f"  S2b zero charge, M_theta > 1, mu_K = 0     : omega^2 = {mond_mu0}")
log(f"  S2b general (Theta 0)                      : omega^2 = {mond_gen}")
lead4_mink = sp.limit(mink_p9 / k ** 4, k, sp.oo)
lead2_mink = sp.limit(mink_p9 / k ** 2, k, sp.oo)
pos_k4_mink = (mink_mu0 != 0 and sp.limit(mink_mu0 / k ** 4, k, sp.oo).is_positive) or bool(lead4_mink.is_positive)
def is_ak2_bk4(e):
    p = sp.Poly(sp.expand(e), k) if sp.expand(e).is_polynomial(k) else None
    return p is not None and set(p.monoms()) <= {(2,), (4,)} and p.coeff_monomial(k ** 4).is_positive \
        and not p.coeff_monomial(k ** 2).is_negative


claimed = is_ak2_bk4(mink_mu0) or is_ak2_bk4(mink_p9)
s2b_word = "DISPERSION AS CLAIMED" if claimed else ("DISPERSION CORRECTED" if pos_k4_mink else "DISPERSION FAILS")
log(f"  S2b word: {s2b_word}  (Minkowski: mu_K = 0 gives {mink_mu0}; P9 large-k omega^2/k^2 -> {lead2_mink}, /k^4 -> {lead4_mink})")
RES["S2b"] = {"word": s2b_word, "minkowski_mu0": str(mink_mu0), "minkowski_P9": str(mink_p9),
              "zero_charge_Mth_mu0": str(mond_mu0), "general_Theta0": str(mond_gen), "Theta1": str(w2g1)}
# exponent table on a charged, M_theta > 1 background (information)
rp, dM = sp.symbols("r_p dM", positive=True)
expo = {}
for sgn, lab in ((1, "rho+"), (-1, "rho-")):
    e = sp.simplify(w2g.subs(r0, sgn * rp).subs(Mth, 1 + dM).subs(muK, 0))
    for n in (6, 4, 2, 0):
        c_ = sp.simplify(sp.limit(e / k ** n, k, sp.oo))
        if c_ != 0 and c_ not in (sp.oo, -sp.oo):
            expo[lab] = {"n": n, "coef": str(c_)}
            break
log(f"  S2b info, large-k exponents at M_theta = 1 + dM, mu_K = 0: {expo}")
RES["S2b"]["exponents_info"] = expo

# ---- S2c: ghost
no_time = not any(t in d.variables for d in L_gds.atoms(sp.Derivative))   # D1: run 1 tested sigma(t,z).has(t)
dof_ok = nroot_g + 2 == 3
energy_pos = bool((Dsg / (2 * K)).is_positive)
s2c_word = "NO GHOST HOLDS" if (no_time and dof_ok and energy_pos) else "GHOST"
check("S2c", s2c_word == "NO GHOST HOLDS",
      f"{s2c_word}: no time derivative in the term {no_time}; omega^2 roots {nroot_g} + 2 tensor = {nroot_g + 2} "
      f"(det degree in omega {deg_g}); added energy +(D/2K) sigma_zzz^2 >= 0: {energy_pos}", required=False)
RES["S2c"] = {"word": s2c_word, "no_time_derivative": no_time, "dof": nroot_g + 2, "energy_nonneg": energy_pos}

# ---- S2d: gradient stability at P9 (numbers)
G = 6.67430e-11
C = 299792458.0
MPC = 3.0856775814913673e22
AU = 1.495978707e11
H0 = 67.2e3 / MPC                       # X14's H0_SI
Kn = 4 * math.pi * G
muP9 = 1e9 / MPC                        # ADOPTED P9
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G)
rho_c = 0.26 * rho_crit                 # cold dust, information scale only
k_cut = 1 / AU

# (i) Minkowski: Gamma^2 = -omega^2 = D mu^2 k^4/(k^2 + mu^2); Gamma/k -> sqrt(D) mu (unbounded Gamma)
G2_i = sp.simplify(-mink_p9)
gam_over_k_inf = sp.sqrt(sp.limit(G2_i / k ** 2, k, sp.oo))
unbounded_i = sp.limit(G2_i, k, sp.oo) == sp.oo
# (ii) FRW-like: rho0 > 0, M_theta = 1
G2_ii = sp.factor(sp.simplify(-w2g.subs({Mth: 1})))
unbounded_ii = sp.limit(G2_ii.subs(r0, rp), k, sp.oo) == sp.oo
# smallest D that changes anything (D k^4 / K = rho0 at k_cut) and its rate at k_cut, vs H0
D_min = Kn * rho_c / k_cut ** 4
rate = lambda Dv, kv, r: math.sqrt(max(0.0, float(G2_ii.subs({D: Dv, K: Kn, muK: muP9, r0: r, k: kv}))))
rate_dmin = rate(D_min, k_cut, rho_c)
rate_jeans = rate(0.0, k_cut, rho_c)
l_dmin = math.sqrt(D_min) / C
# the ell that keeps the GDS rate <= H0 at k_cut on Minkowski: sqrt(D) mu k <= H0
l_H0 = H0 / (muP9 * k_cut) / C
log(f"  S2d (i) Minkowski P9: Gamma^2 = {G2_i}; Gamma/k -> {gam_over_k_inf} as k -> oo: unbounded {unbounded_i}")
log(f"  S2d (ii) FRW-like P9: Gamma^2 = {G2_ii}; unbounded {unbounded_ii}")
log(f"     D_min (D k_cut^4/K = rho_c at k_cut = 1/AU) = {D_min:.3e} m^4/s^2 (l = sqrt(D)/c = {l_dmin:.3e} m); "
    f"rate at k_cut {rate_dmin:.3e} /s vs H0 {H0:.3e} /s (D = 0 Jeans-like rate {rate_jeans:.3e} /s)")
log(f"     Minkowski: rate <= H0 at k_cut needs l <= {l_H0:.3e} m; for any l > 0 the rate exceeds H0 above k = "
    f"H0/(c l mu_K)")
# (iii) static MOND background, M_theta > 1, both charge signs (mu_K at P9)
G2_iii = sp.factor(sp.simplify(-w2g.subs(Mth, 1 + dM)))
band_edge = sp.solve(sp.Eq(sp.simplify(k ** 2 / chi(0) - K).subs(Mth, 1 + dM), 0), k)
large_iii = {lab: sp.limit(-G2_iii.subs(r0, s * rp) / k ** 4, k, sp.oo) for s, lab in ((1, "rho+"), (-1, "rho-"))}
log(f"  S2d (iii) M_theta = 1 + dM: Gamma^2 = {G2_iii}")
log(f"     sign of (k^2/chi - K) flips at k = {band_edge}; large-k omega^2/k^4: {large_iii}")
# band rate for (iii), rho0 = 0: max over k < k_edge of D k^4 K[ Mth mu^2 - (Mth-1)k^2 ]... evaluated numerically
iii_rows = []
for dMv in (1e-6, 1e-3, 1.0):                 # far field to x ~ 0.4 (M_theta - 1 = x^2 + 2x)
    for lv in (1.0, AU, 3.0857e19):          # 1 m, 1 AU, 1 kpc
        Dv = (C * lv) ** 2
        f = sp.lambdify(k, G2_iii.subs({r0: 0, D: Dv, K: Kn, muK: muP9, dM: dMv}), "math")
        kk = [muP9 * 10 ** (e / 20) for e in range(-40, 200)]
        best = max(max(0.0, f(x)) for x in kk)
        iii_rows.append({"M_theta-1": dMv, "l_m": lv, "max_rate_per_s": math.sqrt(best), "over_H0": math.sqrt(best) / H0})
for r in iii_rows:
    log(f"     (iii) rho0 0, M_theta-1 {r['M_theta-1']:.0e}, l {r['l_m']:.3e} m: max band rate {r['max_rate_per_s']:.3e} /s "
        f"= {r['over_H0']:.3e} H0")
fatal_i = bool(unbounded_i)
fatal_ii = bool(unbounded_ii)
s2d_word = "GRADIENT UNSTABLE (FATAL)" if (fatal_i or fatal_ii) else "STABLE"
check("S2d", s2d_word == "STABLE", f"{s2d_word}: (i) unbounded rate {fatal_i}, (ii) unbounded rate {fatal_ii} at P9",
      required=False)
# pre-P9 information
log(f"  S2d info, mu_K = 0: Minkowski omega^2 = {mink_mu0} (marginal, the Jordan pair stays omega = 0)")
RES["S2d"] = {"word": s2d_word, "Gamma2_minkowski": str(G2_i), "Gamma_over_k_inf": str(gam_over_k_inf),
              "Gamma2_frw": str(G2_ii), "D_min_m4s2": D_min, "l_Dmin_m": l_dmin, "rate_Dmin_kcut": rate_dmin,
              "H0": H0, "l_for_rate_H0_at_kcut_m": l_H0, "Gamma2_mond": str(G2_iii), "iii_rows": iii_rows,
              "band_edge": [str(b) for b in band_edge], "large_k_iii": {a: str(b) for a, b in large_iii.items()}}

# ---- S2e: static branch
Cs, s0 = sp.symbols("C_s s_0", real=True)
static = sp.simplify(el_gds.subs(sig, -Cs * t + s0).doit())
s2e_word = "LAW EXACT" if static == 0 else "LAW MOVED"
check("S2e", static == 0, f"{s2e_word}: GDS EL on sigma = -C t + const = {static}; SPARC shift 0 dex exactly, xi unbounded by SPARC",
      required=False)
RES["S2e"] = {"word": s2e_word, "static_EL": str(static)}

# ---- stage-2 word
stage2 = "PASSES" if (s2c_word == "NO GHOST HOLDS" and s2d_word == "STABLE" and s2e_word == "LAW EXACT") else "FAILS"
log("")
log(f"STAGE 2 WORD: {stage2}  (S2b {s2b_word}; S2c {s2c_word}; S2d {s2d_word}; S2e {s2e_word})")
if stage2 == "FAILS":
    log("Stop at the first fatal fail: stage 3 (1+1D fold re-run) NOT RUN; FOLD and SATURATION words NOT EVALUATED.")
RES["stage2_word"] = stage2
RES["runtime_s"] = round(time.time() - t0, 1)
log(f"required-check fails: {FAILS}; runtime {RES['runtime_s']} s")

with open(os.path.join(HERE, f"gds1_symbolic{TAG}.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, f"gds1_symbolic{TAG}.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
