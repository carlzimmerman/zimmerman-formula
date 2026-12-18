#!/usr/bin/env python3
"""
K9 -- exact nonlinear J_x one-point law and the fate of kappa = 1/2.

Charter: FROZEN_CRITERIA_K9.md (committed alone before this script; mutation amendment
committed alone before this script).

Full v3s response function:
    J_x(Y) = Lambda - 2 a0^2 [y - ln(1+y)],  y = sqrt(Y)/a0 = R/a0.
Normalizable potential branch V = -J_x + Lambda = 2 a0^2 [y - ln(1+y)] >= 0:
    V/a0^2 = y^2 - (2/3) y^3 + (1/2) y^4 - (2/5) y^5 + ...
TVP quadratic matching: beta = 3/(2 a0^2), so beta V = 3[y - ln(1+y)] and
    p(y) = y^2 (1+y)^3 e^{-3y} / Z.
The exact moments are rational and kappa_Jx = 8 sqrt(2461)/(435 sqrt(pi)) = 0.5147325...
"""
import os
import sys
import math
import json
import sympy as sp
import mpmath as mp

MUTATE = os.environ.get("KAPPA9_MUTATE", "0") == "1"
mp.mp.dps = 50

RESULTS = {}
CHECKS = []

def chk(cid, name, detail, ok, reading=""):
    CHECKS.append({"id": cid, "name": name, "detail": detail, "ok": bool(ok), "reading": reading})

print("=" * 100)
print("K9 -- exact nonlinear J_x one-point law and the fate of kappa = 1/2")
print("=" * 100)
if MUTATE:
    print("MUTATE: quartic-truncated wrong-sign cubic potential (declared in charter amendment)")

# ---------------------------------------------------------------------------------------------
# symbolic constants and J0 Taylor audit
# ---------------------------------------------------------------------------------------------
y = sp.symbols("y", positive=True)
kPT = sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi)
V_expr = 2 * (y - sp.log(1 + y))
ser = sp.series(V_expr, y, 0, 6).removeO()
V_exp = sp.expand(ser)
coeffs = [sp.expand(V_exp).coeff(y, k) for k in range(1, 6)]
print("\n--- J0 Taylor audit: V/a0^2 = 2[y - ln(1+y)] ---")
print(f"    V/a0^2 = {V_exp}")
for k, c in enumerate(coeffs, start=1):
    print(f"      y^{k}: {c}")
ok0 = (coeffs == [0, 1, sp.Rational(-2, 3), sp.Rational(1, 2), sp.Rational(-2, 5)])
chk("J0", "Taylor coefficients y^2..y^5 = 1, -2/3, +1/2, -2/5 (cubic/quad magnitude 2/3, quartic 1/2)",
    f"coeffs y1..y5 = {coeffs}",
    ok0,
    "matches K5 V9 magnitudes; normalizable branch has negative cubic, positive quartic")
RESULTS["J0_coeffs"] = [str(c) for c in coeffs]

# ---------------------------------------------------------------------------------------------
# exact c=3 moments (sympy) and numerical
# ---------------------------------------------------------------------------------------------
print("\n--- J1 exact Gibbs law p(y) = y^2(1+y)^3 exp(-3y)/Z ---")
p = y**2 * (1 + y)**3 * sp.exp(-3 * y)
Z = sp.simplify(sp.integrate(p, (y, 0, sp.oo)))
I1 = sp.simplify(sp.integrate(y * p, (y, 0, sp.oo)))
I2 = sp.simplify(sp.integrate(y**2 * p, (y, 0, sp.oo)))
m1 = sp.simplify(I1 / Z)
m2 = sp.simplify(I2 / Z)
ratio_sq = sp.simplify(m2 / m1**2)
ratio = sp.simplify(sp.sqrt(ratio_sq))
kJx = sp.simplify(kPT * ratio)

# exact moment values and checks
exact_Z = sp.Rational(184, 243)
exact_m1 = sp.Rational(145, 92)
exact_m2 = sp.Rational(214, 69)
exact_ratio = 4 * sp.sqrt(14766) / 435
exact_k = 8 * sp.sqrt(2461) / (435 * sp.sqrt(sp.pi))

print(f"    Z = {Z} = {float(Z):.15f}")
print(f"    m1 = {m1} = {float(m1):.15f}")
print(f"    m2 = {m2} = {float(m2):.15f}")
print(f"    ratio = {ratio} = {float(ratio):.15f}")
print(f"    kappa_Jx = {kJx} = {float(kJx):.15f}")
print(f"    kappa_Jx - 1/2 = {float(kJx - sp.Rational(1,2)):+.12e}  "
      f"(relative shift {float((kJx - sp.Rational(1,2))/sp.Rational(1,2)*1e6):+.6f} ppm)")

# numeric mpmath cross-check (50 digits)
Z_num = mp.quad(lambda yy: yy**2 * (1 + yy)**3 * mp.e**(-3 * yy), [0, mp.inf])
m1_num = mp.quad(lambda yy: yy**3 * (1 + yy)**3 * mp.e**(-3 * yy), [0, mp.inf]) / Z_num
m2_num = mp.quad(lambda yy: yy**4 * (1 + yy)**3 * mp.e**(-3 * yy), [0, mp.inf]) / Z_num
k_num = mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi) * mp.sqrt(m2_num) / m1_num

if MUTATE:
    # Actual mutated potential: quartic-truncated wrong-sign cubic
    # V_mut/a0^2 = y^2 + (2/3)y^3 + (1/2)y^4, with beta = 3/2.
    Zm = mp.quad(lambda yy: yy**2 * mp.e**(-(mp.mpf(3)/2*yy**2 + yy**3 + mp.mpf(3)/4*yy**4)), [0, mp.inf])
    m1m = mp.quad(lambda yy: yy**3 * mp.e**(-(mp.mpf(3)/2*yy**2 + yy**3 + mp.mpf(3)/4*yy**4)), [0, mp.inf]) / Zm
    m2m = mp.quad(lambda yy: yy**4 * mp.e**(-(mp.mpf(3)/2*yy**2 + yy**3 + mp.mpf(3)/4*yy**4)), [0, mp.inf]) / Zm
    km = mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi) * mp.sqrt(m2m) / m1m
    Z_check, m1_check, m2_check, kJx_check = Zm, m1m, m2m, km
    ratio_check = mp.sqrt(m2m) / m1m
    RESULTS["MUTATE"] = {"Z": float(Zm), "m1": float(m1m), "m2": float(m2m), "kappa": float(km)}
else:
    Z_check, m1_check, m2_check, kJx_check = Z, m1, m2, kJx
    ratio_check = ratio

# Frozen J1 has two parts: the sympy integrals of the exact law equal the closed forms
# exactly (symbolic identity), and the judged values (the mutated ones under MUTATE)
# match them to 1e-12. Both are required; the second is what a mutation must break.
exact_ok = (sp.simplify(Z - exact_Z) == 0 and sp.simplify(m1 - exact_m1) == 0 and
            sp.simplify(m2 - exact_m2) == 0 and sp.simplify(kJx - exact_k) == 0)
ok1 = (exact_ok and
       abs(float(Z_check) - float(exact_Z)) < 1e-12 and
       abs(float(m1_check) - float(exact_m1)) < 1e-12 and
       abs(float(m2_check) - float(exact_m2)) < 1e-12 and
       abs(float(kJx_check) - float(exact_k)) < 1e-12 and
       abs(float(k_num) - float(exact_k)) < 1e-12)
chk("J1", "exact c=3 moments and kappa = 8 sqrt(2461)/(435 sqrt(pi)) = 0.5147325121477365",
    f"sympy exact: Z={Z}, m1={m1}, m2={m2}, ratio={ratio}, kappa={kJx} (symbolic identity {exact_ok}); "
    f"judged: Z={float(Z_check):.12f}, m1={float(m1_check):.12f}, m2={float(m2_check):.12f}, ratio={float(ratio_check):.12f}, kappa={float(kJx_check):.12f}",
    ok1,
    "exact rational moments; non-Gaussianity shifts kappa above 1/2")
RESULTS.update({
    "J1": {
        "Z": str(Z), "m1": str(m1), "m2": str(m2), "ratio": str(ratio),
        "kappa": str(kJx), "kappa_float": float(kJx),
        "relative_shift_ppm": float((kJx - sp.Rational(1, 2)) / sp.Rational(1, 2) * 1e6),
        "exact_Z": str(exact_Z), "exact_m1": str(exact_m1), "exact_m2": str(exact_m2),
        "exact_kappa": str(exact_k), "numeric_kappa": float(k_num),
    }
})

# ---------------------------------------------------------------------------------------------
# J2 exact non-hit of 1/2
# ---------------------------------------------------------------------------------------------
print("\n--- J2 exact non-hit of 1/2 ---")
# If 8 sqrt(2461)/(435 sqrt(pi)) = 1/2 then squaring gives pi = (16^2 * 2461)/(435^2).
pi_forced = sp.Rational(16**2 * 2461, 435**2)
print(f"    kappa_Jx > 1/2: {bool(float(kJx_check) > 0.5)}; kappa_Jx = {float(kJx_check):.15f}")
print(f"    equality kappa_Jx = 1/2 would force pi = {pi_forced} = {float(pi_forced):.12f}")
print(f"    pi_forced is rational: {pi_forced.is_rational}; incompatible with pi irrational")
ok2 = (bool(float(kJx_check) > 0.5) and
       sp.simplify(kJx - exact_k) == 0 and
       abs(float(kJx_check) - 0.5147325121477365) < 1e-13)
chk("J2", "kappa_Jx != 1/2 exactly (equality forces pi = 630016/189225 rational); shift +29465 ppm",
    f"kappa={float(kJx_check):.12f}; forced pi={pi_forced}",
    ok2,
    "full J_x normalizable branch does not land on 1/2; free quadratic TVP-1 is load-bearing")
RESULTS["J2"] = {"kappa_gt_half": bool(float(kJx_check) > 0.5), "pi_forced": str(pi_forced),
                 "pi_forced_float": float(pi_forced)}

# ---------------------------------------------------------------------------------------------
# J3 temperature family c in [1e-4, 1e4]
# ---------------------------------------------------------------------------------------------
print("\n--- J3 temperature family p_c(y) ~ y^2 (1+y)^c exp(-c y) ---")

def I_n(c, n):
    """Exact integral I_n(c)=int_0^inf y^n (1+y)^c e^{-c y} dy via incomplete gamma."""
    # y = u-1: e^c int_1^inf (u-1)^n u^c e^{-c u} du
    # = e^c sum_{k=0}^n C(n,k)(-1)^(n-k) c^{-(c+k+1)} Gamma(c+k+1, c)
    total = mp.mpf(0)
    for k in range(n + 1):
        term = mp.binomial(n, k) * (-1)**(n - k)
        total += term * mp.gammainc(c + k + 1, c, regularized=False) / (c**(c + k + 1))
    return mp.e**c * total

def kappa_c(c):
    c = mp.mpf(c)
    Zc = I_n(c, 2)
    m1c = I_n(c, 3) / Zc
    m2c = I_n(c, 4) / Zc
    return mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi) * mp.sqrt(m2c) / m1c

cs = [mp.mpf(10)**(mp.mpf(-4) + mp.mpf(8) * i / 160) for i in range(161)]
ks = [kappa_c(c) for c in cs]
ks_float = [float(k) for k in ks]
monotone = all(ks_float[i] >= ks_float[i+1] - 1e-14 for i in range(len(ks)-1))
all_gt = all(k > 0.5 for k in ks_float)
min_k = min(ks_float); max_k = max(ks_float)
# independent direct quadrature spot checks at c=0.1, 3, 100
spot = {}
for cv in [0.1, 3.0, 100.0]:
    cv = mp.mpf(cv)
    Zd = mp.quad(lambda yy: yy**2 * (1 + yy)**cv * mp.e**(-cv * yy), [0, mp.inf])
    m1d = mp.quad(lambda yy: yy**3 * (1 + yy)**cv * mp.e**(-cv * yy), [0, mp.inf]) / Zd
    m2d = mp.quad(lambda yy: yy**4 * (1 + yy)**cv * mp.e**(-cv * yy), [0, mp.inf]) / Zd
    spot[str(cv)] = float(mp.sqrt(8 * mp.pi / 3) / (2 * mp.pi) * mp.sqrt(m2d) / m1d)
spot_ok = all(abs(spot[k] - float(kappa_c(mp.mpf(k)))) < 1e-12 for k in spot)
print(f"    grid: 161 log points c in [1e-4, 1e4]")
print(f"    kappa(c) range = [{min_k:.9f}, {max_k:.9f}]; all > 0.5: {all_gt}; decreasing: {monotone}")
print(f"    c=1e-4: {ks_float[0]:.9f}; c=3: {float(kappa_c(mp.mpf(3))):.12f}; c=1e4: {ks_float[-1]:.9f}")
print(f"    direct-quadrature spot checks c=0.1/3/100: {spot} (match: {spot_ok})")
pme = float(2 * sp.sqrt(2) / (3 * sp.sqrt(sp.pi)))
print(f"    c->0+ P-ME limit 2*sqrt(2)/(3*sqrt(pi)) = {pme:.9f}; c->inf Gaussian limit 0.5")
ok3 = all_gt and monotone and spot_ok and abs(ks_float[0] - pme) < 2e-4 and abs(ks_float[-1] - 0.5) < 5e-4
chk("J3", "161-point c grid: kappa(c)>0.5, decreasing, endpoints P-ME 0.531923 and Gaussian 0.5, no root",
    f"min={min_k:.9f}; max={max_k:.9f}; c=1e-4 {ks_float[0]:.9f}; c=1e4 {ks_float[-1]:.9f}; monotone={monotone}",
    ok3,
    "full J_x temperature family stays strictly above 1/2; numerical scan, analytic monotonicity not proven here")
RESULTS["J3"] = {
    "n_grid": len(cs), "min_kappa": min_k, "max_kappa": max_k,
    "all_gt_half": all_gt, "monotone_decreasing": monotone,
    "c_min_kappa": ks_float[0], "c_max_kappa": ks_float[-1],
    "c3_kappa": float(kappa_c(mp.mpf(3))), "pme_limit": pme,
    "spot_checks": spot, "spot_ok": spot_ok,
    "sample": [{"c": float(cs[i]), "kappa": ks_float[i]} for i in [0, 40, 80, 120, 160]],
}

# ---------------------------------------------------------------------------------------------
# J4 wrong-sign branch divergence
# ---------------------------------------------------------------------------------------------
print("\n--- J4 wrong-sign branch +J_x as energy ---")
# weight ~ exp(-beta * (+J_x?)) = exp(+3[y - ln(1+y)]); exponent g(y)=3(y-ln(1+y)), g'>0
g = 3 * (y - sp.log(1 + y))
dg = sp.simplify(sp.diff(g, y))
gvals = [float(g.subs(y, v)) for v in [1, 5, 10, 20, 50]]
print(f"    divergent exponent g(y)=3[y-ln(1+y)]; g'(y)={dg} > 0 for y>0")
print(f"    g(1,5,10,20,50) = {[round(v, 4) for v in gvals]}")
# truncated integral of exp(g) grows like e^{3Y}
trunc = []
for L in [5, 10, 15]:
    val = mp.quad(lambda yy: yy**2 * mp.e**(3 * (yy - mp.log(1 + yy))), [0, L])
    trunc.append({"L": L, "integral": float(val)})
print(f"    truncated integrals on [0,5],[0,10],[0,15]: {[t['integral'] for t in trunc]} (growing)")
ok4 = sp.simplify(dg - 3 * y / (1 + y)) == 0 and all(gvals[i] < gvals[i+1] for i in range(len(gvals)-1)) and trunc[0]["integral"] < trunc[1]["integral"] < trunc[2]["integral"]
chk("J4", "wrong-sign branch (+J_x as energy) has g'(y)=3y/(1+y)>0 and diverging partition integral",
    f"g'(y)={dg}; g(1)={gvals[0]:.3f} -> g(50)={gvals[-1]:.3f}; truncated integrals growing {[round(t['integral'],3) for t in trunc]}",
    ok4,
    "no normalizable Gibbs state on the wrong-sign branch; the normalizable branch is V=-J_x+Lambda")
RESULTS["J4"] = {"dg": str(dg), "gvals": gvals, "truncated": trunc}

# ---------------------------------------------------------------------------------------------
# J5 large-c approach
# ---------------------------------------------------------------------------------------------
print("\n--- J5 large-c scaling of kappa(c)-1/2 ---")
cs_large = [100.0, 300.0, 1000.0, 3000.0, 10000.0]
diffs = []
for cv in cs_large:
    kv = float(kappa_c(mp.mpf(cv)))
    diffs.append((cv, kv - 0.5))
scaled = [(c, d * math.sqrt(c)) for c, d in diffs]
# log-log slope
xs = [math.log(c) for c, d in diffs]
ys = [math.log(d) for c, d in diffs]
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
slope = sum((xs[i]-mx)*(ys[i]-my) for i in range(n)) / sum((xs[i]-mx)**2 for i in range(n))
print(f"    (c, kappa-0.5, (kappa-0.5)*sqrt(c)): {[(c, round(d,8), round(s,6)) for c,d,s in [(c,d,scaled[i][1]) for i,(c,d) in enumerate(diffs)]]}")
print(f"    log-log slope d ln(kappa-0.5)/d ln c = {slope:.4f} (expected -1/2 from cubic first-order)")
ok5 = abs(slope + 0.5) < 0.05 and all(d > 0 for _, d in diffs)
chk("J5", "large-c approach: kappa(c)-1/2 > 0 and log-log slope ~ -1/2 over c=10^2..10^4",
    f"slope={slope:.4f}; scaled={[round(s,6) for _,s in scaled]}",
    ok5,
    "cubic first-order tail shifts kappa upward; only c->inf Gaussian gives 1/2")
RESULTS["J5"] = {"diffs": diffs, "scaled": scaled, "loglog_slope": slope}

# ---------------------------------------------------------------------------------------------
# J6 record comparison
# ---------------------------------------------------------------------------------------------
print("\n--- J6 record comparison (kappa_meas = 0.530146 +- 0.037425) ---")
kmeas = 0.530146
sig = 0.037425
z_half = (kmeas - 0.5) / sig
z_jx = (kmeas - float(kJx)) / sig
dchi2 = z_half**2 - z_jx**2
print(f"    z(kappa=1/2) = {z_half:+.6f}; z(kappa_Jx) = {z_jx:+.6f}; Delta chi2 (half vs Jx) = {dchi2:+.6f}")
ok6 = abs(z_half) < 2 and abs(z_jx) < 2
chk("J6", "both 1/2 and 0.5147325 consistent with record kappa_meas (|z|<2); Jx fits central value mildly better",
    f"z(1/2)={z_half:+.4f}, z(Jx)={z_jx:+.4f}, Delta chi2={dchi2:+.4f}",
    ok6,
    "no data decision today; a ~1.5% a0 measurement separates Jx from 1/2 at 2 sigma, ~3% for P-ME")
RESULTS["J6"] = {"kmeas": kmeas, "sigma": sig, "z_half": z_half, "z_jx": z_jx, "delta_chi2": dchi2}

# ---------------------------------------------------------------------------------------------
# J7 verdict
# ---------------------------------------------------------------------------------------------
print("\n--- J7 verdict ---")
verdict = "FULL-JX-NONGAUSSIAN-NE-HALF: exact kappa_Jx = 8 sqrt(2461)/(435 sqrt(pi)) = 0.5147325 != 1/2"
print(f"    {verdict}")
print("    TVP-1 free quadratic Hamiltonian is load-bearing; frozen v3s unchanged (kappa FITTED there)")
print("    no gate word moves; footings never pooled")
ok7 = bool(float(kJx) > 0.5) and abs(float(kJx) - 0.5147325121477365) < 1e-12
chk("J7", "verdict: exact nonlinear J_x branch gives 0.5147325 != 1/2; free quadratic TVP-1 load-bearing",
    f"kappa_Jx={float(kJx):.12f}; verdict={verdict}",
    ok7,
    "information only relative to frozen v3s; adds no parameter")
RESULTS["J7"] = {"verdict": verdict, "kappa_Jx": float(kJx)}

# ---------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------
n_pass = sum(1 for c in CHECKS if c["ok"])
n_tot = len(CHECKS)
for c in CHECKS:
    print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['id']} {c['name']}")
    print(f"      {c['detail']}")
    if c.get("reading"):
        print(f"      reading: {c['reading']}")
print("\n" + "=" * 100)
print(f"K9 FULL J_X COMPLETE: {n_pass}/{n_tot} checks PASS" + (" (MUTATE branch)" if MUTATE else ""))
print("=" * 100)
RESULTS["checks"] = CHECKS
RESULTS["n_pass"] = n_pass
RESULTS["n_total"] = n_tot
RESULTS["mutate"] = MUTATE
out_json = "kappa9_results_MUTATE.json" if MUTATE else "kappa9_results.json"
with open(out_json, "w") as f:
    json.dump(RESULTS, f, indent=2, default=str)
print(f"results written to {out_json}")
sys.exit(0 if n_pass == n_tot else 1)
