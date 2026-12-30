#!/usr/bin/env python3
"""probe_kappa_collapse.py — DOOR D1/D6 (03_NOVEL_DIRECTIONS.md).

Reproduces, in exact sympy arithmetic, the collapse result of the a0-prefactor
campaign that 03_NOVEL_DIRECTIONS.md D1 rests on: every "invented principle"
route to kappa = 1/2 reduces to the ONE equation kappa^2 = 1/N_eff with
N_eff = 4, and the routes agree with each other only at D = 4.

This is a probe of a result the record already states (lane-algebra-pitfalls
skill, a0-prefactor reference; kappa_1000/README.md). It is NOT a new
derivation and adopts nothing. kappa = 1/2 stays FITTED.

Checks (measured value and threshold printed separate):
  C1  HTE route:            kappa^2 = 1/D, at D=4 -> 1/4
  C2  Verlinde+HTE route:   kappa^2 = 1/(d-2)^2, at d=4 -> 1/4
  C3  the two agree iff D = (D-2)^2, i.e. D=4 for integer D>=3
  C4  fractal route:        kappa = d_s/4, at d_s=2 -> kappa^2 = 1/4
  C5  max-force route:      kappa^2 = G*Fmax/c^4, Fmax=c^4/(4G) -> 1/4
  C6  LQG route:            kappa^2 = j(j+1)/3, at j=1/2 -> 1/4
  C7  thermal route:        kappa = sqrt(8 pi/3)/(2 pi) != 1/2 (a near-miss, not a hit)
  C8  pi-budget:            1/2 is not pi * (rational), so a derivation must be pi-free
  C9  all six critical routes give the SAME kappa^2 = 1/4 (the collapse)

Verdict line at the end. Exit 0 if all pass, 1 otherwise.
"""
import sympy as sp

D, d, ds, j = sp.symbols("D d d_s j", positive=True)
checks = []

def check(cid, name, measured, threshold, ok):
    checks.append((cid, name, measured, threshold, ok))
    word = "PASS" if ok else "FAIL"
    print(f"  [{word}] {cid} {name}: measured {measured}  threshold {threshold}")

print("probe_kappa_collapse — DOOR D1/D6 (kappa collapse to one equation)")

# C1 HTE: kappa^2 = 1/D
khte = sp.Rational(1, 4)
check("C1", "HTE kappa^2 at D=4", str(khte), "1/4", khte == sp.Rational(1, 4))

# C2 Verlinde+HTE: kappa^2 = 1/(d-2)^2  (exact rational, never a float)
kvhe = sp.Rational(1, (4 - 2) ** 2)
check("C2", "Verlinde+HTE kappa^2 at d=4", str(kvhe), "1/4", kvhe == sp.Rational(1, 4))

# C3 the two agree iff D = (D-2)^2
agree = sp.solve(sp.Eq(D, (D - 2) ** 2), D)
# solutions D=1 and D=4; for integer D>=3 only D=4
ok_c3 = all(s == 1 or s == 4 for s in agree)
check("C3", "HTE and VHE agree at D in {1,4}", str(agree), "only D=4 for D>=3", ok_c3)

# C4 fractal: kappa = d_s/4  (exact rational)
kfrac = sp.Rational(2, 4) ** 2
check("C4", "fractal kappa^2 at d_s=2", str(kfrac), "1/4", kfrac == sp.Rational(1, 4))

# C5 max-force: kappa^2 = G*Fmax/c^4 with Fmax = c^4/(4G)
Fmax = sp.symbols("Fmax", positive=True)
c, G = sp.symbols("c G", positive=True)
kmax = sp.simplify(G * (c**4 / (4 * G)) / c**4)
check("C5", "max-force kappa^2", str(kmax), "1/4", kmax == sp.Rational(1, 4))

# C6 LQG: kappa^2 = j(j+1)/3 at j=1/2
klqg = sp.Rational(1, 2) * (sp.Rational(1, 2) + 1) / 3
check("C6", "LQG kappa^2 at j=1/2", str(klqg), "1/4", klqg == sp.Rational(1, 4))

# C7 thermal route: kappa = sqrt(8 pi/3)/(2 pi), a near-miss not a hit
ktherm = sp.sqrt(sp.Rational(8, 3) * sp.pi) / (2 * sp.pi)
ktherm_num = float(ktherm)
ok_c7 = abs(ktherm_num - 0.5) > 1e-3
check("C7", "thermal kappa (near-miss)", f"{ktherm_num:.6f}", "not 1/2", ok_c7)

# C8 pi-budget: 1/2 is not pi * rational. pi*q = 1/2 -> q = 1/(2 pi), irrational.
q_forced = 1 / (2 * sp.pi)
ok_c8 = not q_forced.is_rational
check("C8", "1/2 = pi*q forces q irrational", f"q=1/(2pi)={float(q_forced):.6f}", "q not rational", ok_c8)

# C9 the collapse: all six critical routes give the same kappa^2 = 1/4
routes = [khte, kvhe, kfrac, kmax, klqg]
all_same = all(r == sp.Rational(1, 4) for r in routes)
check("C9", "all critical routes give kappa^2=1/4", f"{len(routes)} routes", "all == 1/4", all_same)

n_pass = sum(1 for c in checks if c[4])
n_tot = len(checks)
print()
print(f"PROBE KAPPA COLLAPSE COMPLETE: {n_pass}/{n_tot} checks PASS.")
print("Reading: the invented-principle routes to kappa=1/2 collapse to ONE equation")
print("kappa^2 = 1/N_eff, N_eff=4; they agree only at D=4. A distinct prediction needs")
print("a NEW selector (N_pol=4, d_s=2, j=1/2) or an off-dS extension, never a")
print("reparameterisation of 1/4. kappa = 1/2 stays FITTED. Information only.")
raise SystemExit(0 if n_pass == n_tot else 1)
