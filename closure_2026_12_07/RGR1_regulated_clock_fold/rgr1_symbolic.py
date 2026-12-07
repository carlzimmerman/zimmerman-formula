"""RGR1 (a): X14's C2 / the Horava-type +(alpha/2)(div a)^2 regulator re-graded in GDS1's pipeline.

Criteria: RGR1_CRITERIA.md (local 282acda9b1, origin 749c62bfba, committed alone); D1 (6b0069f610 / b7288cfcf7).
Run:  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_symbolic.py            (exit 0 on a complete grade)
      PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_symbolic.py --mutate   (s -> -1; must exit 1)
kappa = 1/2 FITTED. Adopts nothing.
"""
import json
import math
import os
import signal
import sys
import time

import sympy as sp

MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TAG = "_MUTATE" if MUTATE else ""
OUT, RES, FAILS = [], {"mutate": MUTATE}, []


def log(s=""):
    print(s, flush=True)
    OUT.append(s)


def dump(code):
    with open(os.path.join(HERE, f"rgr1_symbolic{TAG}.json"), "w") as fh:
        json.dump(RES, fh, indent=1, default=str)
    with open(os.path.join(HERE, f"rgr1_symbolic{TAG}.out"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    sys.exit(code)


signal.signal(signal.SIGTERM, lambda *a: (log("SIGTERM: partial output written"), dump(2)))


def check(name, ok, detail, required=True):
    log(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    RES.setdefault("checks", {})[name] = {"ok": bool(ok), "detail": detail, "required": required}
    if required and not ok:
        FAILS.append(name)


t0 = time.time()
log("RGR1 (a): C2 / +(alpha/2)(div a)^2 on form B's PN system (X3 / X14 disp, as GDS1)")
log("=" * 100)

k, om = sp.symbols("k omega", positive=True)
r0 = sp.Symbol("rho0", real=True)
th = sp.Symbol("theta", real=True)
ML, MT = sp.symbols("M_L M_T", positive=True)
K, gL, muK = sp.symbols("K gamma_L mu_K", positive=True)
Bc = sp.Symbol("B", positive=True)
D = sp.Symbol("D", positive=True)
al = sp.Symbol("alpha", positive=True)        # alpha = l^2
lst = sp.Symbol("ell_star", positive=True)
W2 = sp.Symbol("W2")
Mth = sp.Symbol("M_theta", positive=True)
SGN = -1 if MUTATE else 1                     # graded sign s = +1; MUTATE s = -1


def disp(theta_val, cont_extra=0, pois_factor=1, bern_extra=0, muK2=None, roots=False):
    """Copied from GDS1 gds1_symbolic.py (8d2b3d2037), itself X14B x14b_grade.py:106-126 at 9180e3f7ec
    (X14 x14_caustic_completion.py:107-132, X3's disp_switched)."""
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


# ---------------------------------------------------------------- known answers
log("KNOWN ANSWERS")
w2_0 = {tv: to_Mth(disp(tv)) for tv in (0, 1)}
check("KA1", all(sp.simplify(w2_0[tv] - r0 * (k ** 2 / chi(tv) - K)) == 0 for tv in (0, 1)),
      "X3 B1-S omega^2 - rho0[k^2/chi - K] = 0 (Theta 0, 1)")
w2c1 = to_Mth(disp(0, cont_extra=Bc * k ** 2 / K))
check("KA2", sp.simplify(w2c1 - (r0 + Bc * k ** 2 / K) * (k ** 2 / chi(0) - K)) == 0, "X14 C1 row reproduced")
x14 = json.load(open(os.path.join(ROOT, "rebuild_2026_10_22/X14_caustic_completion/x14_caustic_completion_results.json")))
x14c2 = x14["classes"]["C2"]["omega2_Theta0"]
loc = {"K": K, "rho0": r0, "M_theta": Mth, "ell_star": lst, "k": k, "mu_K": muK}
ka3 = []
for sv in (1, -1):
    mine = to_Mth(disp(0, pois_factor=1 + sv * lst ** 2 * k ** 2))
    ka3.append(sp.simplify(mine - sp.sympify(x14c2[str(sv)], locals=loc)) == 0)
check("KA3", all(ka3), f"X14 C2 omega^2 (s = +1, -1) equal to X14's JSON: {ka3}")
w2g = to_Mth(disp(0, cont_extra=D * k ** 4 / K))
check("KA4", sp.simplify(w2g - (r0 + D * k ** 4 / K) * (k ** 2 / chi(0) - K)) == 0, "GDS1 product form reproduced")

# ---------------------------------------------------------------- C2 with alpha = l^2, sign SGN
PF = 1 + SGN * al * k ** 2
w2c2, deg_c2, nroot_c2 = disp(0, pois_factor=PF, roots=True)
w2c2 = to_Mth(w2c2)
w2c2_t1 = to_Mth(disp(1, pois_factor=PF))
log("")
log(f"C2 (s = {SGN:+d}) omega^2, Theta 0: {sp.factor(w2c2)}")
log(f"C2 (s = {SGN:+d}) omega^2, Theta 1: {sp.factor(w2c2_t1)}")
RES["omega2_C2_Theta0"] = str(sp.factor(w2c2))
RES["omega2_C2_Theta1"] = str(sp.factor(w2c2_t1))

# A-DOF
dof = nroot_c2 + 2
check("A-DOF", dof == 3, f"omega^2 roots {nroot_c2} (det degree in omega {deg_c2}) + 2 tensor = {dof}; the term is "
      f"(lap phi)^2 in the Poisson row: no time derivative", required=False)
RES["A_DOF"] = {"word": "3 DOF" if dof == 3 else "NOT 3", "roots": nroot_c2, "det_deg": deg_c2}

# A-GHOST: zero of the Poisson symbol k^2 (1 + s alpha k^2) at real k > 0
zeros = [z_ for z_ in sp.solve(sp.Eq(PF, 0), k) if z_.is_real and z_.is_positive]
ghost_word = "NO GHOST" if not zeros else "POLE"
check("A-GHOST", ghost_word == "NO GHOST", f"{ghost_word}: real positive zeros of 1 + s alpha k^2: {zeros}")
RES["A_GHOST"] = {"word": ghost_word, "zeros": [str(z_) for z_ in zeros]}

# A-CLAIM
claim = sp.K if False else None
claim_expr = K * (al * k ** 4 - muK ** 2) / ((k ** 2 + muK ** 2) * (1 + al * k ** 2))
res_claim = sp.simplify(w2c2.subs(Mth, 1) / r0 - claim_expr)
lim_claim = sp.limit(w2c2.subs(Mth, 1), k, sp.oo)
claim_word = "CLAIM HOLDS" if (res_claim == 0 and sp.simplify(lim_claim - r0 * K) == 0) else "CLAIM WRONG"
log(f"  A-CLAIM: omega^2/rho0 - K(alpha k^4 - mu^2)/[(k^2+mu^2)(1+alpha k^2)] = {res_claim}; lim omega^2 = {lim_claim}")
check("A-CLAIM", claim_word == "CLAIM HOLDS", claim_word, required=False)
RES["A_CLAIM"] = {"word": claim_word, "residual": str(res_claim), "large_k": str(lim_claim)}

# ---------------------------------------------------------------- numbers (SI)
G = 6.67430e-11
C = 299792458.0
MPC = 3.0856775814913673e22
KPC = MPC / 1e3
H0 = 67.2e3 / MPC
Kn = 4 * math.pi * G
muP9 = 1e9 / MPC
rho_crit = 3 * H0 ** 2 / (8 * math.pi * G)
rho_c = 0.26 * rho_crit
L_ISL, L_KAP = 38.6e-6, 56e-6
alpha_b = L_ISL ** 2
log("")
log(f"  numbers: H0 {H0:.4e} /s, mu_P9 {muP9:.4e} /m (1/mu = {1 / muP9 / 1.495978707e11:.1f} AU), rho_c = 0.26 rho_crit "
    f"{rho_c:.3e} kg/m^3, sqrt(K rho_c) = {math.sqrt(Kn * rho_c) / H0:.3f} H0; l = {L_ISL:.3e} m, alpha = {alpha_b:.3e} m^2")


def max_rate(expr, kmin, kmax, n=4000):
    """max over log-spaced k of sqrt(max(0, -omega^2)); also the rate at both ends (unboundedness test)."""
    f = sp.lambdify(k, expr, "mpmath")
    import mpmath
    mpmath.mp.dps = 40
    best, kb = mpmath.mpf(0), None
    for i in range(n + 1):
        kv = mpmath.mpf(kmin) * (mpmath.mpf(kmax) / kmin) ** (mpmath.mpf(i) / n)
        v = -f(kv)
        if v > best:
            best, kb = v, kv
    return float(mpmath.sqrt(best)), (float(kb) if kb is not None else None)


def uv_word(expr):
    if sp.simplify(expr) == 0:
        return "MARGINAL", "0"
    lim = sp.limit(expr, k, sp.oo)
    if lim == sp.oo or (lim.is_real and lim >= 0):
        return "POSITIVE UV", str(lim)
    return "NEGATIVE UV", str(lim)


SUBS_NUM = {K: Kn, al: alpha_b}
rows = []


def background(name, expr_c2, expr_base, numsubs, kmin=1e-30, kmax=1e8):
    w_sym, lim = uv_word(expr_c2)
    wb_sym, limb = uv_word(expr_base)
    unb_c2 = sp.limit(-expr_c2, k, sp.oo) == sp.oo
    unb_base = sp.limit(-expr_base, k, sp.oo) == sp.oo
    e_num = expr_c2.subs(numsubs).subs(SUBS_NUM)
    b_num = expr_base.subs(numsubs).subs(SUBS_NUM)
    rc, kc = max_rate(e_num, kmin, kmax) if e_num != 0 else (0.0, None)
    rb, kb = max_rate(b_num, kmin, kmax) if b_num != 0 else (0.0, None)
    fails = bool(unb_c2) or (rc > max(H0, rb) * (1 + 1e-9))
    word = "FAILS" if fails else "PASS"
    row = {"background": name, "uv_C2": w_sym, "large_k_C2": lim, "uv_base": wb_sym, "large_k_base": limb,
           "C2_unbounded": bool(unb_c2), "base_unbounded": bool(unb_base), "max_rate_C2_over_H0": rc / H0,
           "k_at_max_C2": kc, "max_rate_base_over_H0": rb / H0, "A_UV": word}
    rows.append(row)
    log(f"  {name:52s} C2 {w_sym:12s} (k->oo {lim:28s}) base {wb_sym:12s}; max rate C2 {rc / H0:.4g} H0, "
        f"base {rb / H0:.4g} H0 -> {word}")
    return row


log("")
log("A-UV (Theta 0), alpha = l^2 at the ISL bound for the rates")
base0 = w2_0[0]
# (i) Minkowski
for mu_lab, musub in (("mu_K 0", 0), ("P9", muP9)):
    e = sp.simplify(w2c2.subs({r0: 0, Mth: 1, muK: musub}))
    b = sp.simplify(base0.subs({r0: 0, Mth: 1, muK: musub}))
    background(f"(i) Minkowski rho0 0, M 1, {mu_lab}", e, b, {})
# (ii) FRW-like
e = sp.simplify(w2c2.subs({Mth: 1}))
b = sp.simplify(base0.subs({Mth: 1}))
background("(ii) FRW-like rho0 = rho_c, M 1, P9", e.subs({r0: rho_c, muK: muP9}), b.subs({r0: rho_c, muK: muP9}), {})
# (iii) static MOND
for sgn in (1, -1):
    for dMv in (1e-6, 1e-3, 1.0, 10.0):
        for mu_lab, musub in (("mu_K 0", 0), ("P9", muP9)):
            e = w2c2.subs({r0: sgn * rho_c, Mth: 1 + dMv, muK: musub})
            b = base0.subs({r0: sgn * rho_c, Mth: 1 + dMv, muK: musub})
            background(f"(iii) MOND rho0 {'+' if sgn > 0 else '-'}rho_c, M-1 {dMv:.0e}, {mu_lab}", sp.nsimplify(e) if False else e, b, {})
RES["A_UV_rows"] = rows
mink = [r for r in rows if r["background"].startswith("(i)")]
minkowski_disp = "YES" if any(r["uv_C2"] == "POSITIVE UV" for r in mink) else "NONE"
auv_fail = [r["background"] for r in rows if r["A_UV"] == "FAILS"]
auv_fail_pos = [b_ for b_ in auv_fail if "rho0 -" not in b_]
check("A-UV", not auv_fail, f"FAILS on {len(auv_fail)} rows: {auv_fail}", required=False)
log(f"  DISPERSION ON MINKOWSKI: {minkowski_disp}")
RES["dispersion_on_minkowski"] = minkowski_disp

# ---------------------------------------------------------------- A-STATIC: point-mass Green function of (1 + l^2 k^2) k^2
r, lsym, Msym = sp.symbols("r l M", positive=True)
q = sp.Symbol("q", positive=True)
# 3D: phi(r) = -(K M / (2 pi^2 r)) int_0^oo sin(q r) / (q (1 + l^2 q^2)) dq  (Fourier of 1/(k^2 (1 + l^2 k^2)))
integral = sp.integrate(sp.sin(q * r) / (q * (1 + SGN * lsym ** 2 * q ** 2)), (q, 0, sp.oo), conds="none")
phi = sp.simplify(-K * Msym / (2 * sp.pi ** 2 * r) * integral)
phiN = -K * Msym / (4 * sp.pi * r)
g_ratio = sp.simplify(sp.diff(phi, r) / sp.diff(phiN, r))
target = 1 - (1 + r / lsym) * sp.exp(-r / lsym)
res_static = sp.simplify(g_ratio - target)
dev30 = float((1 + 30) * math.exp(-30))
r_over_l_01kpc = 0.1 * KPC / L_ISL
static_ok = (res_static == 0) and dev30 < 1e-12
static_word = "LAW EXACT ABOVE l" if static_ok else "LAW MOVED"
log("")
log(f"A-STATIC: g/g_N = {g_ratio}; residual vs 1 - (1 + r/l) e^(-r/l): {res_static}; deviation at r = 30 l: {dev30:.3e}; "
    f"r/l at 0.1 kpc = {r_over_l_01kpc:.3e} (SPARC shift 0 dex to e^-{r_over_l_01kpc:.1e}); C2 does not enter the "
    f"clock's static EL (sigma = -C t untouched)")
check("A-STATIC", static_ok, static_word, required=False)
RES["A_STATIC"] = {"word": static_word, "g_ratio": str(g_ratio), "residual": str(res_static), "dev_30l": dev30,
                   "r_over_l_0.1kpc": r_over_l_01kpc, "yukawa": "alpha_Y = -1, lambda = l"}

# A-ISL
RES["A_ISL"] = {"l_max_m": L_ISL, "alpha_max_m2": alpha_b, "kapner_l_m": L_KAP, "source": "Lee et al. PRL 124 101101 (2020)"}
log(f"A-ISL: l <= {L_ISL * 1e6:.1f} um (Lee 2020, 95 %), alpha <= {alpha_b:.3e} m^2; Kapner 2007: {L_KAP * 1e6:.0f} um; "
    f"outside model's 50 um is {50 / 38.6:.2f} x looser")

# ---------------------------------------------------------------- information: C2 + GDS's D together
log("")
log("INFORMATION: C2 + GDS (D) together")
w2cd = to_Mth(disp(0, cont_extra=D * k ** 4 / K, pois_factor=PF))
form_cd = sp.simplify(w2cd - (r0 + D * k ** 4 / K) * w2c2 / r0)
mink_cd = sp.factor(sp.simplify(w2cd.subs({r0: 0, Mth: 1})))
log(f"  omega^2 = (rho0 + D k^4/K) x [C2 factor]: residual {form_cd}; Minkowski P9: {mink_cd}")
lead = sp.limit(mink_cd / k ** 4, k, sp.oo)
edge = (muP9 ** 2 / alpha_b) ** 0.25
# band rate on Minkowski at P9, D symbolic: Gamma^2 = -omega^2; max over k below the edge ~ D mu^2 k_e^2 scale
f_rate = sp.lambdify(k, sp.simplify(-mink_cd.subs({K: Kn, al: alpha_b, muK: muP9, D: 1})), "math")
kk_ = [muP9 * 10 ** (e_ / 50) for e_ in range(-100, int(50 * math.log10(edge / muP9)) + 1)]
g2max = max(f_rate(x) for x in kk_)
D_H0 = H0 ** 2 / g2max
log(f"  large-k omega^2 / k^4 -> {lead}; band edge (mu^2/alpha)^(1/4) = {edge:.3e} /m ({1 / edge:.3e} m); "
    f"band rate <= H0 needs D <= {D_H0:.3e} m^4/s^2, l_xi = sqrt(D)/c <= {math.sqrt(D_H0) / C:.3e} m")
RES["info_C2_plus_GDS"] = {"product_residual": str(form_cd), "minkowski_P9": str(mink_cd), "large_k_over_k4": str(lead),
                           "band_edge_per_m": edge, "D_max_for_H0": D_H0, "l_xi_max_m": math.sqrt(D_H0) / C}

# ---------------------------------------------------------------- (a) word
healthy = (dof == 3 and ghost_word == "NO GHOST" and not auv_fail and static_ok)
if healthy:
    word = "C2 HEALTHY-WITH-BOUND"
else:
    items = [n for n, bad in (("A-DOF", dof != 3), ("A-GHOST", ghost_word != "NO GHOST"),
                              ("A-UV", bool(auv_fail)), ("A-STATIC", not static_ok)) if bad]
    word = f"C2 FAILS ({', '.join(items)})"
log("")
log(f"(a) WORD: {word}; DISPERSION ON MINKOWSKI: {minkowski_disp}; claim: {claim_word}")
if auv_fail and not auv_fail_pos:
    log("    every A-UV FAILS row has rho0 < 0 (excluded by I0 >= 0 per DOF1; printed beside, word unchanged)")
RES["word_a"] = word
RES["auv_fail_rows"] = auv_fail
RES["runtime_s"] = round(time.time() - t0, 1)
log(f"required-check fails: {FAILS}; runtime {RES['runtime_s']} s")
dump(1 if FAILS else 0)
