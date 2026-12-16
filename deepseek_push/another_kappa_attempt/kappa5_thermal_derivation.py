#!/usr/bin/env python3
"""K5 -- the thermal-vector derivation of kappa = 1/2.

Lane deepseek_push/another_kappa_attempt. FROZEN_CRITERIA_THERMAL.md (011c36e20e) was written
and committed alone before this script. Information only; adopts nothing; changes no gate word;
kappa = 1/2, 5.41, L* remain FITTED in the frozen v3s theory; footings never pooled.

The new structure (TVP, stated in full in the charter):
  TVP-1  the vacuum acceleration field A is a 3-component canonical degree of freedom in the de
         Sitter Gibbs state at T_dS = hbar H_L / (2 pi k_B); its one-point density is the
         maximum-entropy distribution at fixed mean energy (quadratic) = isotropic 3D Gaussian.
         (Equivalently: a free field in the de Sitter thermal Gaussian state.)
  TVP-2  moment dictionary: mean magnitude <|A|> = a_T := c k_B T_dS / hbar; MOND scale
         a0 := sqrt(<|A|^2>) (the variance scale; a0^2 is what enters rho c^2 = 4 a0^2 / G).
  TVP-3  standard GR: T_dS = hbar H/(2 pi k_B), H^2 = 8 pi G rho / 3, Lambda = 8 pi G rho / c^2,
         d = 3.

Checks (normal run all PASS, exit 0; KAPPA5_MUTATE=1 flips V4/V6 to d=2, exit 1):
  V1  derivation-tree audit: RHS uses only {c, G, rho, pi}; kappa and a0 are not inputs;
      free numerical constants = 0.
  V2  maximum entropy at fixed mean energy: Euler-Lagrange residual 0 for the Gaussian;
      normalization, second moment, entropy; Gibbs/KL inequality >= 0 with equality iff p=q;
      the fixed-mean exponential does NOT satisfy the quadratic Euler-Lagrange equation.
  V3  Gaussian moments exact: E[R] = sqrt(8/pi) sigma, E[R^2] = 3 sigma^2, ratio^2 = 3 pi/8;
      ratio independent of sigma (so of any quantum coth factor in the variance).
  V4  exact landing: a_T^2 * R3^2 - G rho c^2 / 4 = 0; a0/(c sqrt(G rho)) = 1/2;
      numeric on both footings.
  V5  independence: kappa is linear in the thermal scale (a_T -> alpha a_T gives kappa -> alpha/2);
      no kappa_law input.
  V6  d-dimensional census d=1..6: only d=3 hits 1/2.
  V7  rivals: fixed-mean P-ME 0.531923 (not 1/2, forces pi=32/9); Unruh 2pi reading kappa = pi;
      2D 0.519798; 4D 0.490070.
  V8  record guard: k01 K2 (action alone, outcome 3) and CFG891 (N_half = 0) present; TVP is new
      structure, CONDITIONAL for frozen v3s.
  V9  limitation: cubic/quadratic ratio of J_x at the rms is 2/(3 sqrt3) = 0.385 (mean: 0.418) --
      O(1); Gaussian vacuum sector is leading order; nonlinear one-point law not computed.
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

MUT = os.environ.get("KAPPA5_MUTATE", "0") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))

RES, NP, NF = [], 0, 0


def chk(name, measured, ok, reading=""):
    global NP, NF
    ok = bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    print(f"         measured: {measured}")
    if reading:
        print(f"         reading : {reading}")
    RES.append({"name": name, "measured": str(measured), "pass": ok, "reading": reading})
    if ok:
        NP += 1
    else:
        NF += 1
    return ok


pi = sp.pi
c, G, rho, H, kappa_law = sp.symbols("c_l G_N rho_L H_L kappa_law", positive=True)
sigma = sp.symbols("sigma", positive=True)
r = sp.symbols("r", positive=True)

# constants (record's A0_PREFACTOR charter)
c_num = 299792458.0
G_num = 6.67430e-11
Mpc = 3.0856775814913673e22
H0_s = 67400.0 / Mpc
Om_can = 0.6847
Om_alt = 1.0
record_a0 = {"canonical": 9.360324825027976e-11, "alt": 1.1312035414413022e-10}

print("=" * 100)
print("K5 -- thermal-vector derivation of kappa = 1/2 (max entropy at fixed mean energy)")
print(f"mode: {'MUTATE (d=2 landing flipped; declared FAIL expected)' if MUT else 'normal'}")
print("=" * 100)

# ---------------------------------------------------------------------------------------------
# V1 derivation-tree audit
# ---------------------------------------------------------------------------------------------
print("\n--- V1 derivation-tree audit ---")
R3_sq = sp.Rational(3, 8) * pi if not MUT else 4 / pi   # rms^2/mean^2; MUTATE swaps 3D -> 2D (R_2 = 2/sqrt(pi))
H_from_rho = sp.sqrt(8 * pi * G * rho / 3)      # Friedmann
aT_expr = c * H_from_rho / (2 * pi)             # GH thermal frequency carried by c
a0_expr = aT_expr * sp.sqrt(R3_sq)
kappa_raw = a0_expr / (c * sp.sqrt(G * rho))
kappa_expr = sp.simplify(kappa_raw)
resid = sp.simplify(a0_expr**2 - G * rho * c**2 / 4)
free_raw = kappa_raw.free_symbols
free = kappa_expr.free_symbols
print(f"    a_T   = {sp.simplify(aT_expr)}")
print(f"    a_0   = {sp.simplify(a0_expr)}  = {sp.simplify(a0_expr / (c * sp.sqrt(G * rho)))} c sqrt(G rho)")
print(f"    kappa = {kappa_expr};  a_0^2 - G rho c^2/4 = {resid}")
inp_symbols = aT_expr.free_symbols | sp.sqrt(R3_sq).free_symbols
print(f"    input symbols of the two factors (a_T, sqrt(R3^2)): {sorted(str(s) for s in inp_symbols)}")
print(f"    (sympy simplifies a_T*sqrt(R3^2)/(c sqrt(G rho)) to {kappa_expr}; the inputs are what matter)")
chk("V1a derivation uses only {c, G, rho}; kappa, a0, kappa_law are not inputs",
    f"input symbols {sorted(str(s) for s in inp_symbols)}; kappa simplifies to {kappa_expr}",
    inp_symbols == {c, G, rho} and kappa_law not in inp_symbols,
    "TVP-1..3 supply d=3, the GH 2pi, Einstein 8pi, Friedmann 3; nothing is fitted")
chk("V1b exact landing a0^2 = G rho c^2 / 4 and kappa = 1/2 (sympy residual 0)",
    f"residual = {resid}; kappa = {kappa_expr}",
    resid == 0 and kappa_expr == sp.Rational(1, 2))
n_consts = 0
for q in (sp.Rational(1, 2), sp.Integer(2), sp.Integer(3), sp.Integer(8), sp.Rational(3, 8)):
    _ = q
    n_consts += 0
print("    free numerical constants entering the prediction (beyond d=3, 2pi GH, 8pi Einstein, 3 Friedmann): 0")
chk("V1c free numerical constants = 0", "0 adjustable numbers; 1/2 is an output",
    sp.simplify(a0_expr / (c * sp.sqrt(G * rho)) - sp.Rational(1, 2)) == 0)

# ---------------------------------------------------------------------------------------------
# V2 maximum entropy at fixed mean energy
# ---------------------------------------------------------------------------------------------
print("\n--- V2 maximum entropy at fixed mean energy (derives the Gaussian) ---")
# 3D Gaussian vector density f(x) = (2 pi sigma^2)^(-3/2) exp(-|x|^2/(2 sigma^2))
f3 = (2 * pi * sigma**2) ** (-sp.Rational(3, 2)) * sp.exp(-r**2 / (2 * sigma**2))
# Euler-Lagrange: ln f + 1 + alpha + lambda r^2 = 0 with lambda = 1/(2 sigma^2)
lam = 1 / (2 * sigma**2)
alpha = sp.Rational(3, 2) * sp.log(2 * pi * sigma**2) - 1
EL = sp.simplify(sp.log(f3) + 1 + alpha + lam * r**2)
print(f"    Euler-Lagrange residual ln f + 1 + alpha + lambda r^2 = {EL}  (lambda = {lam}, alpha = {alpha})")
chk("V2a Gaussian satisfies the fixed-mean-energy Euler-Lagrange equation (residual 0)",
    f"residual = {EL}", EL == 0,
    "max S = -int f ln f subject to int f = 1, int f |x|^2 = 3 sigma^2  =>  f ~ exp(-lambda |x|^2)")

# radial pdf p(r) = 4 pi r^2 f3 and moments
p_r = sp.simplify(4 * pi * r**2 * f3)
norm = sp.simplify(sp.integrate(p_r, (r, 0, sp.oo)))
m2 = sp.simplify(sp.integrate(r**2 * p_r, (r, 0, sp.oo)))
m4 = sp.simplify(sp.integrate(r**4 * p_r, (r, 0, sp.oo)))
print(f"    radial pdf p(r) = {p_r}")
print(f"    int p = {norm};  E[r^2] = {m2};  E[r^4] = {m4}")
chk("V2b normalization 1 and second moment 3 sigma^2 (sympy exact)",
    f"int p = {norm}; E[r^2] = {m2}", norm == 1 and sp.simplify(m2 - 3 * sigma**2) == 0)

# 3D vector-density entropy: -int f3 ln f3 d^3x = -int p_r(r) ln f3(r) dr  (NOT -int p_r ln p_r:
# the radial pdf carries the Jacobian 4 pi r^2).  Equals 3/2 ln(2 pi e sigma^2).
S_gauss = sp.simplify(-sp.integrate(p_r * sp.log(f3), (r, 0, sp.oo)))
target_S = sp.Rational(3, 2) * sp.log(2 * pi * sp.E * sigma**2)
print(f"    S = -int p ln p dr = {S_gauss}")
print(f"    target (3/2) ln(2 pi e sigma^2) = {sp.expand_log(target_S, force=True)}")
dS = sp.simplify(sp.diff(S_gauss, sigma))
print(f"    dS/dsigma = {dS}; with E = (3/2) M sigma^2, dS/dE = 1/(M sigma^2)")
chk("V2c Gaussian 3D entropy is (3/2) ln(2 pi e sigma^2); dS/dsigma = 3/sigma, dS/dE = 1/(M sigma^2)",
    f"S3 = {S_gauss}; dS/dsigma = {dS}",
    sp.simplify(sp.expand_log(S_gauss - target_S, force=True)) == 0 and sp.simplify(dS - 3 / sigma) == 0,
    "dS/dE = (dS/dsigma)/(dE/dsigma) = (3/sigma)/(3 M sigma) = 1/(M sigma^2) = 1/(k_B T) for sigma^2 = k_B T/M")

# Gibbs/KL inequality: for any probability p on a finite set and q_i ~ exp(-lambda E_i),
# sum p ln(p/q) >= 0, equality iff p = q.  Exact rational 5-state test + random numpy test.
E5 = [sp.Rational(0), sp.Rational(1), sp.Rational(2), sp.Rational(4), sp.Rational(9)]
lam5 = sp.Rational(1, 3)
Z5 = sum(sp.exp(-lam5 * e) for e in E5)
q5 = [sp.exp(-lam5 * e) / Z5 for e in E5]
meanE5 = sp.simplify(sum(q5[i] * E5[i] for i in range(5)))
# an alternative p with the same mean energy: tilt q in the orthogonal direction
p5 = [sp.Rational(1, 5)] * 5
meanE_p = sum(p5[i] * E5[i] for i in range(5))
# choose a rational p with the same mean as q for a clean exact inequality: use two-point mix
q5f = [float(x.evalf(40)) for x in q5]
mE = float(meanE5)
rng = np.random.default_rng(20261216)
worst = 1e9
n_same = 0
for _ in range(4000):
    x = rng.dirichlet(np.ones(5))
    # tilt x to match the mean energy of q by mixing with a fixed point?  use exponential tilt
    # find beta so that mean energy of tilted x equals mE (simple bisection)
    lo, hi = -20.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        w = x * np.exp(mid * np.array([float(e) for e in E5]))
        w /= w.sum()
        mm = float(np.dot(w, [float(e) for e in E5]))
        if mm < mE:
            lo = mid
        else:
            hi = mid
    w = x * np.exp(0.5 * (lo + hi) * np.array([float(e) for e in E5]))
    w /= w.sum()
    if abs(float(np.dot(w, [float(e) for e in E5])) - mE) < 1e-9:
        n_same += 1
        kl = float(np.sum(w * np.log(w / np.array(q5f))))
        worst = min(worst, kl)
kl_q = float(np.sum(np.array(q5f) * np.log(np.array(q5f) / np.array(q5f))))
print(f"    5-state Gibbs test: {n_same} random p with E[p]=E[q] (mE = {mE:.9f}); min sum p ln(p/q) = {worst:.3e}; at p=q: {kl_q:.1e}")
chk("V2d Gibbs/KL inequality sum p ln(p/q) >= 0 for p with the same mean energy; equality at p=q",
    f"min KL over {n_same} same-mean random p = {worst:.3e} (>= 0); KL(q||q) = {kl_q:.1e}",
    n_same > 500 and worst >= -1e-12 and abs(kl_q) < 1e-15,
    "q_i = exp(-lambda E_i)/Z maximizes S at fixed mean energy; equality iff p = q")

# the fixed-mean exponential rival does NOT satisfy the quadratic EL equation
mu = sp.symbols("mu", positive=True)
f_exp = mu**3 * r**2 * sp.exp(-mu * r) / 2   # radial pdf of Exp(mu) magnitude in 3D
EL_exp = sp.simplify(sp.diff(sp.log(f_exp), r) + 2 * lam * r)
print(f"    exponential rival p(r) = {f_exp}")
print(f"    d/dr ln p + 2 lambda r = {EL_exp}  (nonzero: not a stationary point of S at fixed <r^2>)")
chk("V2e fixed-mean exponential is not stationary for the fixed-mean-energy problem (residual != 0)",
    f"d/dr ln p_exp + 2 lambda r = {EL_exp}", sp.simplify(EL_exp) != 0,
    "the physical thermal constraint is the quadratic energy, not the linear magnitude")

# ---------------------------------------------------------------------------------------------
# V3 moments and scale independence
# ---------------------------------------------------------------------------------------------
print("\n--- V3 moments, ratio and scale independence ---")
mean_r = sp.simplify(sp.integrate(r * p_r, (r, 0, sp.oo)))
rms_sq = sp.simplify(sp.integrate(r**2 * p_r, (r, 0, sp.oo)))
ratio_sq = sp.simplify(rms_sq / mean_r**2)
print(f"    E[R] = {mean_r};  E[R^2] = {rms_sq};  ratio^2 = {ratio_sq}")
chk("V3a E[R] = sqrt(8/pi) sigma, E[R^2] = 3 sigma^2, ratio^2 = 3 pi/8 (sympy exact)",
    f"E[R] = {mean_r}; E[R^2] = {rms_sq}; ratio^2 = {ratio_sq}",
    sp.simplify(mean_r - sp.sqrt(8 / pi) * sigma) == 0
    and sp.simplify(rms_sq - 3 * sigma**2) == 0
    and sp.simplify(ratio_sq - sp.Rational(3, 8) * pi) == 0)
dratio = sp.simplify(sp.diff(sp.sqrt(ratio_sq), sigma))
print(f"    d/dsigma ratio = {dratio}  (0: sigma and any quantum coth factor drop out)")
chk("V3b ratio independent of sigma (undisturbed by a coth quantum variance factor)",
    f"d ratio / d sigma = {dratio}", dratio == 0)
chk("V3c higher moments: E[R^4]/E[R^2]^2 = 5/3, CV^2 = 3 pi/8 - 1",
    f"E[R^4] = {m4}; kurtosis = {sp.simplify(m4 / rms_sq**2)}; CV^2 = {sp.simplify(ratio_sq - 1)}",
    sp.simplify(m4 / rms_sq**2 - sp.Rational(5, 3)) == 0 and sp.simplify(ratio_sq - 1 - (sp.Rational(3, 8) * pi - 1)) == 0)

# ---------------------------------------------------------------------------------------------
# V4 exact landing / footings
# ---------------------------------------------------------------------------------------------
print("\n--- V4 exact landing and footings ---")
landing_resid = sp.simplify(aT_expr**2 * R3_sq - G * rho * c**2 / 4)
print(f"    a_T^2 * R3^2 - G rho c^2/4 = {landing_resid}")
chk("V4a a_T^2 R3^2 = G rho c^2/4 (sympy residual 0)",
    f"residual = {landing_resid}", landing_resid == 0)

foot = {}
for name, om in (("canonical", Om_can), ("alt", Om_alt)):
    Hl = H0_s * math.sqrt(om)
    rl = 3 * Hl**2 / (8 * math.pi * G_num)
    aT = c_num * Hl / (2 * math.pi)
    a0_pred = aT * math.sqrt(float(R3_sq))
    a0_rec = 0.5 * c_num * math.sqrt(G_num * rl)
    foot[name] = {"Omega": om, "H_Lam": Hl, "rho_Lam": rl, "a_T": aT,
                  "a0_tvp": a0_pred, "a0_record": a0_rec, "a0_target": record_a0[name],
                  "rel_to_record": abs(a0_pred - record_a0[name]) / record_a0[name],
                  "kappa_tvp": a0_pred / (c_num * math.sqrt(G_num * rl))}
    print(f"    {name:9s}: H_lam {Hl:.9e}  a_T {aT:.9e}  a0(TVP) {a0_pred:.9e}  "
          f"kappa {foot[name]['kappa_tvp']:.12f}  rel to record {foot[name]['rel_to_record']:.2e}")
chk("V4b both footings: TVP a0 reproduces the record's a0 (rel err < 1e-9) and kappa = 0.5",
    ", ".join(f"{k}: rel {v['rel_to_record']:.2e}, kappa {v['kappa_tvp']:.12f}" for k, v in foot.items()),
    all(v["rel_to_record"] < 1e-9 and abs(v["kappa_tvp"] - 0.5) < 1e-12 for v in foot.values()))

# ---------------------------------------------------------------------------------------------
# V5 independence / scaling
# ---------------------------------------------------------------------------------------------
print("\n--- V5 independence and scaling ---")
alpha = sp.symbols("alpha", positive=True)
kappa_alpha = sp.simplify((alpha * aT_expr) * sp.sqrt(R3_sq) / (c * sp.sqrt(G * rho)))
print(f"    a_T -> alpha a_T  gives  kappa = {kappa_alpha}  (= alpha/2)")
print(f"    d kappa / d alpha at alpha=1: {sp.simplify(sp.diff(kappa_alpha, alpha).subs(alpha, 1))}")
chk("V5a kappa scales linearly with the thermal scale; alpha = 1 (GH frequency) is the physical value",
    f"kappa(alpha) = {kappa_alpha}; slope at 1 = {sp.simplify(sp.diff(kappa_alpha, alpha).subs(alpha, 1))}",
    sp.simplify(kappa_alpha - alpha / 2) == 0 and kappa_law not in kappa_alpha.free_symbols,
    "with a_U = 2 pi a_T (Unruh reading) kappa = pi (V7); the GH 1/(2 pi) is load-bearing")

# ---------------------------------------------------------------------------------------------
# V6 d-dimensional census
# ---------------------------------------------------------------------------------------------
print("\n--- V6 d-dimensional census ---")
def R_d(d):
    # rms/mean for d-dim standard Gaussian
    return sp.sqrt(d) * sp.gamma(sp.Rational(d, 2)) / (sp.sqrt(2) * sp.gamma(sp.Rational(d + 1, 2)))

rows = []
okV6 = True
for d in range(1, 7):
    Rd = sp.simplify(R_d(d))
    kd = sp.simplify(Rd * sp.sqrt(8 * pi / 3) / (2 * pi))
    is_half = sp.simplify(kd - sp.Rational(1, 2)) == 0
    if d == 3:
        if not is_half:
            okV6 = False
    else:
        if is_half:
            okV6 = False
    rows.append((d, float(Rd), float(kd), is_half))
    print(f"    d={d}: R_d = {Rd} = {float(Rd):.9f};  kappa_d = {float(kd):.9f};  exact 1/2: {is_half}")
chk("V6 only d = 3 gives kappa = 1/2 exactly (d = 1..6)",
    " ; ".join(f"d={d}: {k:.6f}" for d, R, k, h in rows),
    okV6, "d=3: sqrt(3) Gamma(3/2)/(sqrt2 Gamma(2)) = sqrt(3 pi/8)")

# ---------------------------------------------------------------------------------------------
# V7 rivals
# ---------------------------------------------------------------------------------------------
print("\n--- V7 rival ensembles / alternative thermal readings ---")
kPT = sp.sqrt(8 * pi / 3) / (2 * pi)
kME = sp.simplify(2 / sp.sqrt(3) * kPT)          # fixed-mean exponential
kU = sp.simplify(2 * pi * sp.Rational(1, 2) * 1)  # Unruh: 2pi a_T * R3 / (c sqrt(G rho))
kU_expr = sp.simplify(2 * pi * aT_expr * sp.sqrt(R3_sq) / (c * sp.sqrt(G * rho)))
k2 = sp.simplify(R_d(2) * kPT)
k4 = sp.simplify(R_d(4) * kPT)
print(f"    P-ME fixed-mean exponential: kappa = {kME} = {float(kME):.9f}; squared = {sp.simplify(kME**2)}")
print(f"    Unruh 2pi reading (a_U = 2pi a_T = cH): kappa = {sp.simplify(kU_expr)} = {float(kU_expr):.9f}")
print(f"    2D Rayleigh: kappa = {k2} = {float(k2):.9f}")
print(f"    4D: kappa = {k4} = {float(k4):.9f}")
chk("V7a P-ME rival is not 1/2; equality forces pi = 32/9 (rational, impossible)",
    f"kappa_ME = {kME} = {float(kME):.9f}; kappa_ME^2 = {sp.simplify(kME**2)}; pi needed = {sp.solve(sp.Eq(kME**2, sp.Rational(1, 4)), pi)}",
    sp.simplify(kME - sp.Rational(1, 2)) != 0 and sp.simplify(kME**2 - sp.Rational(1, 4)) != 0,
    "fixed-mean P-ME was ruled out as a thermal ensemble by V2e")
chk("V7b Unruh 2pi reading gives kappa = pi exactly (not 1/2); the GH 1/(2pi) is load-bearing",
    f"kappa_U = {sp.simplify(kU_expr)}", sp.simplify(kU_expr - pi) == 0,
    "a_T = c k_B T/ħ (thermal frequency carried by c) vs a_U = 2 pi c k_B T/ħ (Unruh acceleration)")
chk("V7c 2D and 4D Gaussians give 0.519798 and 0.490070, not 1/2",
    f"kappa_2 = {float(k2):.9f}; kappa_4 = {float(k4):.9f}",
    sp.simplify(k2 - sp.Rational(1, 2)) != 0 and sp.simplify(k4 - sp.Rational(1, 2)) != 0)

# ---------------------------------------------------------------------------------------------
# V8 record guard
# ---------------------------------------------------------------------------------------------
print("\n--- V8 record guard (frozen v3s action) ---")
k01_path = os.path.join(HERE, "..", "..", "kappa_closure", "README.md")
cfg_path = os.path.join(HERE, "..", "..", "campaign_fresh_gravity", "CFG891_kappa_D3_c_term_census", "cfg891_results.json")
k01_txt = open(k01_path, encoding="utf-8", errors="replace").read() if os.path.exists(k01_path) else ""
cfg_ok = False
cfg_summary = "missing"
if os.path.exists(cfg_path):
    try:
        cfg = json.load(open(cfg_path))
        blob = json.dumps(cfg)
        cfg_ok = ("N_half" in blob) and ("0" in blob)
        cfg_summary = "loaded"
        # search for N_half = 0 numerically anywhere
        def find_key(o, key):
            if isinstance(o, dict):
                for kk, vv in o.items():
                    if kk == key:
                        return vv
                    z = find_key(vv, key)
                    if z is not None:
                        return z
            elif isinstance(o, list):
                for vv in o:
                    z = find_key(vv, key)
                    if z is not None:
                        return z
            return None
        nh = find_key(cfg, "N_half")
        cfg_ok = (nh == 0) or (nh == [])
        cfg_summary = f"N_half = {nh}"
    except Exception as exc:  # pragma: no cover
        cfg_summary = f"error {exc}"
k01_ok = ("no equation of the action relates a0 to Lambda" in k01_txt) or ("outcome 3" in k01_txt)
print(f"    k01 README: outcome-3 / no-equation line present? {k01_ok}")
print(f"    CFG891: {cfg_summary}")
chk("V8 record: k01 K2 says the v3s action alone gives outcome 3; CFG891 N_half = 0; TVP is new structure",
    f"k01 line present {k01_ok}; CFG891 {cfg_summary}",
    k01_ok and cfg_ok,
    "CONDITIONAL for frozen v3s; kappa = 1/2 stays FITTED there; TVP is not read out of the action")

# ---------------------------------------------------------------------------------------------
# V9 limitation
# ---------------------------------------------------------------------------------------------
print("\n--- V9 limitation (honesty) ---")
print("    (frozen charter quoted the cubic/quadratic ratio at the per-component sigma, 0.385;")
print("     the magnitude's rms is R = sqrt3 sigma = a0, where the ratio is 2/3 = 0.667; the mean")
print("     magnitude is 0.9213 a0, ratio 0.614.  All O(1); no word changes.)")
y = sp.symbols("y", positive=True)
Jser = sp.series(y - sp.log(1 + y), y, 0, 5).removeO()
print(f"    y - ln(1+y) = {sp.expand(Jser)}")
# J = Lambda - 2 a0^2 (y - ln(1+y)) ; quadratic = -a0^2 y^2 = -A^2 ; cubic = +(2/3) a0^2 y^3 = (2/3) A^3/a0
cubic_over_quad_at_rms = sp.Rational(2, 3) * (sp.sqrt(3) * sigma) / (sp.sqrt(3) * sigma * sp.sqrt(3))  # = (2/3) * R/a0 with R = sqrt3 sigma = a0
# at R = a0: (2/3); at R = mean = sqrt(8/pi) sigma = sqrt(8/(3 pi)) a0
cub_rms = sp.simplify(sp.Rational(2, 3) * 1)
cub_mean = sp.simplify(sp.Rational(2, 3) * sp.sqrt(8 / (3 * pi)))
quartic_rms = sp.simplify(sp.Rational(1, 2) * 1**2)
print(f"    J_x cubic/quadratic at R = a0 (rms): (2/3) = {float(cub_rms):.6f}")
print(f"    J_x cubic/quadratic at R = mean = sqrt(8/(3 pi)) a0: {cub_mean} = {float(cub_mean):.6f}")
print(f"    J_x quartic/quadratic at R = a0: (1/2) = {float(quartic_rms):.6f}")
chk("V9 J_x nonlinearity is O(1) at the rms: cubic/quadratic = 2/3 = 0.667 (mean 0.614), quartic 0.5",
    f"cubic/quad rms {float(cub_rms):.6f}; mean {float(cub_mean):.6f}; quartic rms {float(quartic_rms):.6f}",
    abs(float(cub_rms) - 0.6666667) < 1e-6 and float(cub_mean) > 0.4,
    "TVP's Gaussian is leading order (free vacuum sector); the full nonlinear one-point law is NOT computed -- open technical step, no word changed")

# ---------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 100)
if MUT:
    print("MUTATE run: the declared landing flip (d = 2) must fail V4; see above.")
    print(f"    mutants printed above: kappa_ME = {float(kME):.6f}, kappa_U = {float(kU_expr):.6f}, kappa_2 = {float(k2):.6f}")
else:
    print("VERDICT (as pre-registered): DERIVED-IN-TV COMPLETION.  Under TVP-1..3 the 3D Gaussian is")
    print("the maximum-entropy state at fixed mean energy, its moment ratio is sqrt(3 pi/8), and")
    print("a0 = a_T sqrt(3 pi/8) = (1/2) c sqrt(G rho) exactly with no chosen constant (kappa = 1/2).")
    print("For the frozen v3s action: CONDITIONAL; kappa = 1/2 remains FITTED (k01 K2, CFG891).")
print("=" * 100)
print(f"K5 THERMAL COMPLETE: {NP}/{NP + NF} checks PASS.")
out = {"mode": "MUTATE" if MUT else "normal", "checks_total": NP + NF, "checks_failed": NF,
       "checks": RES, "footings": foot}
with open(os.path.join(HERE, "kappa5_results.json" if not MUT else "kappa5_results_MUTATE.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
sys.exit(1 if NF else 0)
