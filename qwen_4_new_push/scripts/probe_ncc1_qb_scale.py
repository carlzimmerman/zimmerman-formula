#!/usr/bin/env python3
"""probe_ncc1_qb_scale.py — DOOR: the NCC1 smooth-class scale test.

Grounded in closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md
and the 30 December framework audit (reviews/framework_audit_2026_12_30/README.md,
lines 61-65), which states the test this probe reproduces:

    For any positive b,  Q_b(s) = b s / (b + s),
    (s - Q_b(s))/s^2 = 1/(b+s),   Q_b'(0) = 1,   Q_b''(0) = -2/b.
    Reading off -2/Q''(0) returns whichever scale b was inserted.
    "For the canonical acceleration formula, a candidate in this smooth class
     would have to predict Q''(0) = -4 / (c sqrt(G rho_Lambda)) without
     inserting the target value."

This probe checks the family identities in exact sympy arithmetic, then checks
the numerical footing identity on the canonical numbers. It is a probe of a
result the record states; it adopts nothing and kappa = 1/2 stays FITTED.

Checks:
  N1  Q_b(s) = b s/(b+s) is the family (exact)
  N2  (s - Q_b)/s^2 = 1/(b+s)          (exact identity)
  N3  Q_b'(0) = 1                       (exact)
  N4  Q_b''(0) = -2/b                   (exact)
  N5  the readout -2/Q_b''(0) = b       (the family reads back the inserted b)
  N6  canonical: c*sqrt(G*rho_Lambda) = 2*a0 exactly (a0 = (1/2) c sqrt(G rho))
  N7  the required Q''(0) = -4/(c sqrt(G rho_Lambda)) equals -2/a0
  N8  honest reading: the family does NOT predict the scale; it returns b

Verdict line at the end. Exit 0 if all pass, 1 otherwise.
"""
import sympy as sp

s, b = sp.symbols("s b", positive=True)
checks = []

def check(cid, name, measured, threshold, ok):
    checks.append((cid, name, measured, threshold, ok))
    word = "PASS" if ok else "FAIL"
    print(f"  [{word}] {cid} {name}: measured {measured}  threshold {threshold}")

print("probe_ncc1_qb_scale — the NCC1 smooth-class scale test (DOOR D-family)")

# The family
Qb = b * s / (b + s)

# N1 family form
check("N1", "Q_b family form", "Q_b = b*s/(b+s)", "as stated", Qb == b * s / (b + s))

# N2 (s - Q_b)/s^2 = 1/(b+s)
lhs = sp.simplify((s - Qb) / s**2)
ok_n2 = sp.simplify(lhs - 1 / (b + s)) == 0
check("N2", "(s-Q_b)/s^2 = 1/(b+s)", str(lhs), "1/(b+s)", ok_n2)

# N3 Q_b'(0) = 1
d1 = sp.diff(Qb, s)
d1_at0 = sp.limit(d1, s, 0)
check("N3", "Q_b'(0)", str(d1_at0), "1", d1_at0 == 1)

# N4 Q_b''(0) = -2/b
d2 = sp.diff(Qb, s, 2)
d2_at0 = sp.limit(d2, s, 0)
ok_n4 = sp.simplify(d2_at0 - (-2 / b)) == 0
check("N4", "Q_b''(0)", str(d2_at0), "-2/b", ok_n4)

# N5 the readout -2/Q_b''(0) = b  (reads back the inserted scale)
readout = sp.simplify(-2 / d2_at0)
ok_n5 = sp.simplify(readout - b) == 0
check("N5", "readout -2/Q''(0)", str(readout), "b (the inserted scale)", ok_n5)

# N6 canonical footing: c*sqrt(G*rho_Lambda) = 2*a0
# Canonical numbers (a0-prefactor campaign footing, quoted in the record):
c_light = 299792458.0          # m/s
G_Newton = 6.67430e-11         # m^3 kg^-1 s^-2
rho_Lambda_can = 5.842446e-27  # kg/m^3
a0_can = 9.360324825e-11       # m/s^2
csqrtGrho = c_light * (G_Newton * rho_Lambda_can) ** 0.5
ratio = csqrtGrho / a0_can
ok_n6 = abs(ratio - 2.0) < 1e-3
check("N6", "c*sqrt(G rho_L)/a0 (canonical)", f"{ratio:.6f}", "2 (a0 = c sqrt(G rho)/2)", ok_n6)

# N7 required Q''(0) = -4/(c sqrt(G rho_Lambda)) equals -2/a0
req_qpp = -4.0 / csqrtGrho
minus2_a0 = -2.0 / a0_can
ok_n7 = abs(req_qpp - minus2_a0) / abs(minus2_a0) < 1e-3
check("N7", "required Q''(0) vs -2/a0", f"{req_qpp:.6e} vs {minus2_a0:.6e}", "equal", ok_n7)

# N8 honest reading: the readout returns b, so the family does NOT predict the
# scale independently. The check PASSES when the family is confirmed NOT to be
# an independent prediction (readout = the inserted b).
ok_n8 = ok_n5  # readout == b  =>  family is not an independent prediction
check("N8", "family is NOT an independent prediction",
      "readout = b (inserted), so no prediction", "confirmed not-a-prediction", ok_n8)

n_pass = sum(1 for c in checks if c[4])
n_tot = len(checks)
print()
print(f"PROBE NCC1 QB SCALE COMPLETE: {n_pass}/{n_tot} checks PASS.")
print("Reading: the smooth family Q_b reads back whichever scale b was inserted")
print("(-2/Q''(0) = b). It does NOT predict the scale. A candidate microscopic law")
print("would have to predict Q''(0) = -4/(c sqrt(G rho_Lambda)) = -2/a0 WITHOUT")
print("inserting a0. The family alone is no derivation of the scale; kappa and a0")
print("stay FITTED. Information only; adopts nothing.")
raise SystemExit(0 if n_pass == n_tot else 1)
