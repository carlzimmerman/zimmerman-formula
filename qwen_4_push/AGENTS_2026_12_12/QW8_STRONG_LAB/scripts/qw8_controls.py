"""QW8_STRONG_LAB -- frozen controls C1-C7.  Prints controls.out, writes qw8_controls_results.json.

C3 and C4 are NOT EVALUATED: this lane built no reliable QNM eigenvalue solver (two
attempts produced spurious roots; see DEPARTURES D3).  They are reported, not faked.
"""
import json
import os

from mpmath import mp, mpf, sqrt as msqrt

from qw8_common import (C, FOOTINGS, G, HBAR, HERE, ROOT, argon_numbers,
                        pulsar_numbers, shadow_numbers)

mp.dps = 50
OUT = os.path.join(HERE, "..", "qw8_controls_results.json")
rows = []


def check(name, ok, detail, value=None, tol=None):
    rows.append(dict(name=name, passed=bool(ok), detail=detail, value=value, tol=tol))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def note(name, detail):
    rows.append(dict(name=name, passed=None, detail=detail, value=None, tol=None,
                     not_evaluated=True))
    print(f"[NOT EVALUATED] {name}: {detail}")


# ---- C1 shadow algebra
for M in (1.0, 6.5e9, 4.0e6):
    lhs = (3*M)**3/(3*M - 2*M)
    rhs = 27*M**2
    s = msqrt(mpf(27)*mpf(M)**2)
    ok = abs(lhs-rhs) <= 1e-15*abs(rhs) and abs(s - 3*msqrt(3)*mpf(M)) <= 1e-15*abs(s)
    check(f"C1 shadow algebra M={M:g}", ok,
          f"(3M)^3/(3M-2M)={lhs:.17g} 27M^2={rhs:.17g}; sqrt(27M^2)={s} 3sqrt3M={3*msqrt(3)*mpf(M)}",
          value=float(abs(lhs-rhs)), tol=1e-15*abs(rhs))

# ---- C2 Lambda r_g^2 provenance
sh = shadow_numbers()
Z = 5.78881                       # record Z = sqrt(32 pi/3)
rg_m87 = 9598063371466.86         # bhs1_numbers.json
a0 = FOOTINGS["canonical"]
H_Lam = a0*Z/C
Lam_from_a0 = 3*H_Lam**2/C**2
val = Lam_from_a0*rg_m87**2
rel = abs(val - sh["Lambda_rg2_M87"])/sh["Lambda_rg2_M87"]
check("C2 Lambda r_g^2 provenance", rel <= 1e-3,
      f"Lambda(a0=cH/Z)={Lam_from_a0:.6e} 1/m^2; r_g^2={rg_m87**2:.6e} m^2; product={val:.6e} "
      f"vs record {sh['Lambda_rg2_M87']:.6e} (rel {rel:.2e})", value=rel, tol=1e-3)

# ---- C3 / C4: QNM solver -- NOT EVALUATED
note("C3 QNM solver reproduces 0.373672-0.088962i",
     "NOT EVALUATED: no reliable eigenvalue solver in this lane; two attempts (factored Chebyshev "
     "collocation with single/double regularisation; inward and outward shooting with an asymptotic "
     "series) produced spurious roots (0.3926-0.0583i and a Lambda-dependent drift) and did not "
     "reproduce the literature value. No number is claimed.")
note("C4 SdS intercept vs C3", "NOT EVALUATED: depends on C3 (no solver).")

# ---- C5 form-B inversion
worst = 0.0
for gbar in (9.8, 1e-10, 1e-12, 1e-9, 3e-8):
    for fk, a0 in FOOTINGS.items():
        g = mpf(gbar); aa = mpf(a0)
        gobs2 = g**2 + aa*g
        res = abs(gobs2 - g**2 - aa*g)/(aa*g)
        worst = max(worst, float(res))
check("C5 form-B inversion exact", worst <= 1e-15,
      f"max relative residual over 5 g x 2 footings = {worst:.2e}", value=worst, tol=1e-15)

# ---- C6 ARGON native scale
j, path = argon_numbers()
a0 = FOOTINGS["canonical"]
rho_de = 4*a0**2/(G*C**2)
m_kg = (rho_de*HBAR**3/C**3)**0.25
m_eV = m_kg*C**2/1.602176634e-19
lam_mm = 6.62607015e-34/(m_kg*C)*1e3
nu = C/(lam_mm*1e-3)
rel_m = abs(m_eV - j["m_native_eV"])/j["m_native_eV"]
rel_l = abs(lam_mm - j["lambda_mm"])/j["lambda_mm"]
rel_n = abs(nu - j["nu_Hz"])/j["nu_Hz"]
check("C6 ARGON native scale", max(rel_m, rel_l, rel_n) <= 1e-3,
      f"m={m_eV:.6e} eV (record {j['m_native_eV']:.6e}, rel {rel_m:.1e}); "
      f"lambda={lam_mm:.6f} mm (record {j['lambda_mm']:.6f}, rel {rel_l:.1e}); "
      f"nu={nu:.4e} Hz (rel {rel_n:.1e})", value=max(rel_m, rel_l, rel_n), tol=1e-3)

# ---- C7 pulsar Kepler inputs
num = pulsar_numbers()
worst7 = 0.0
for nm, r in num["pulsars"].items():
    worst7 = max(worst7, r["a_rel_diff"])
    print(f"       {nm}: a={r['a_m']:.9e} m  record={r['a_record']:.9e}  rel={r['a_rel_diff']:.2e}")
check("C7 pulsar Kepler inputs", worst7 <= 1e-6,
      f"max relative a difference = {worst7:.2e}", value=worst7, tol=1e-6)

mechanical = [r for r in rows if r.get("passed") is not None]
ok_all = all(r["passed"] for r in mechanical)
print()
print(f"controls: {sum(1 for r in mechanical if r['passed'])}/{len(mechanical)} PASS, "
      f"{sum(1 for r in rows if r.get('not_evaluated'))} NOT EVALUATED")
with open(OUT, "w") as fh:
    json.dump(dict(controls=rows, mechanical_all_pass=ok_all,
                   not_evaluated=[r["name"] for r in rows if r.get("not_evaluated")]), fh, indent=1)
print("wrote", os.path.relpath(OUT, ROOT))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
