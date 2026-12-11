"""MKV1: independent SI recomputation of the numbers in MUK_CENSUS's 1.72 autopsy.

Pure arithmetic from SI definitions; nothing read from deepseek_push at run time.
Run: python3 -I mkv1_si.py > mkv1_si.out
"""
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
import json, math, sys

getcontext().prec = 40
FAILS = []


def check(name, ok):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok:
        FAILS.append(name)


# ---- SI constants (definitions, not a chain copied from any lane)
c = D(299792458)                       # m/s, exact (SI 2019)
km = D(1000)                           # m
AU = D("149597870700")                 # m, IAU 2012 exact
pc = D("3.0856775814913673e16")        # m, IAU 2015: 648000/pi AU
Mpc = pc * D(10) ** 6
G = D("6.67430e-11")                   # CODATA 2018
Msun = D("1.98841e30")                 # IAU 2015 nominal GM / G
PI = D("3.14159265358979323846264338327950288")

print("MKV1 - independent SI check of MUK_CENSUS")
print("=" * 78)
print("K1 units")
check("1 Mpc / 1 AU = 206264.806...e6", abs(Mpc / AU / D(10) ** 6 - D("206264.80624709636")) < D("1e-6"))
check("c / (100 km/s/Mpc) = 2997.92458 Mpc", abs(c / (100 * km / Mpc) / Mpc - D("2997.92458")) < D("1e-9"))


def H_over_c_perMpc(H_kms_Mpc):
    H_si = D(str(H_kms_Mpc)) * km / Mpc          # s^-1
    return H_si / c * Mpc                         # (1/m) * (m/Mpc) -> 1/Mpc


print()
print("C4  H/c in 1/Mpc from SI, at the record's H values")
OL = D("0.6847")                                   # record: BFG1 bfg1_g10c.py:26
H_alt = D("67.4")
H_lam = H_alt * OL.sqrt()
rows = {}
for tag, H in (("alt H0 = 67.4", H_alt), ("canonical H_Lambda = 67.4 sqrt(0.6847)", H_lam)):
    hc = H_over_c_perMpc(H)
    r = D("0.232") / hc
    rows[tag] = dict(H=str(H), H_over_c_perMpc=f"{hc:.10e}", H_over_c_perm=f"{hc / Mpc:.6e}",
                     ratio_0232=f"{r:.4f}")
    print(f"  {tag:<40} H = {H:.6f} km/s/Mpc  H/c = {hc:.6e} /Mpc = {hc / Mpc:.6e} /m ; 0.232/(H/c) = {r:.2f}")
H_exact = D("0.232e-3") * c / km               # km/s/Mpc giving H/c = 0.232e-3 /Mpc
print(f"  H0 at which H0/c = 0.232e-3 /Mpc exactly: {H_exact:.4f} km/s/Mpc (not a record H)")
print(f"  readings of 0.232: H0/c at H0 = 67.4 is {H_over_c_perMpc(H_alt) * 1000:.4f} per Gpc (3.1 % below 0.232);")
print(f"    at H0 = 70: {H_over_c_perMpc(D(70)) * 1000:.4f} per Gpc; neither record H gives 0.232 per Gpc to 1 %")
ratio_alt = D("0.232") / H_over_c_perMpc(H_alt)
check("C4 band: 0.232/(H0/c) at alt within 1000 x [0.9, 1.1]", D(900) <= ratio_alt <= D(1100))
check("C4 refutation band [100, 10000] not entered", D(100) <= ratio_alt <= D(10000))

print()
print("C2/K3  exact rational")
q = Fr("0.4") / Fr("0.232")
check("0.4/0.232 == 50/29", q == Fr(50, 29))
print(f"  50/29 = {D(50) / D(29):.12f} ; rounds to 3 s.f. = {round(50 / 29, 2)}")
check("50/29 rounds to 1.72 at 3 s.f.", round(50 / 29, 2) == 1.72)

print()
print("C3  SPINE3's window = 1.72 sqrt(1 -/+ 0.0005) (a tolerance on 5.41, no data)")
lo = D("1.72") * (1 - D("0.0005")).sqrt()
hi = D("1.72") * (1 + D("0.0005")).sqrt()
print(f"  window [{lo:.7f}, {hi:.7f}] ; record text 1.71956-1.72043")
check("window reproduced to 1e-5", abs(lo - D("1.71957")) < D("1e-5") and abs(hi - D("1.72043")) < D("1e-5"))
inside = lo < D(50) / D(29) < hi
print(f"  50/29 = 1.7241379 inside the window? {inside}  (the exact quotient gives N_h/N_b = 5.41 x (50/29 / 1.72)^2 = "
      f"{D('5.41') * (D(50) / D(29) / D('1.72')) ** 2:.5f})")

print()
print("C5  MUT2's chameleon m = 0.4 /Mpc")
print("  used in mut2_charge.py as ker = (1 + m r) exp(-m r) with r in Mpc (rM_Mpc, RG), a grid value of")
print("  mut2_charge_ga.py (m in 0.4, 0.7, 1.0, 1.5, 2.0, 3.0): no H, no c, no km in its chain.")
print(f"  1/m = {1 / D('0.4'):.4f} Mpc = {Mpc / D('0.4'):.6e} m")

print()
print("C6  1.72 x H/c (arithmetic only)")
for tag, H in (("alt", H_alt), ("canonical", H_lam)):
    mu = D("1.72") * H_over_c_perMpc(H)
    print(f"  {tag:<10} mu = {mu:.6e} /Mpc = {mu / Mpc:.6e} /m ; 1/mu = {1 / mu:.3f} Mpc")
mu_clock = D("1.72") * H_over_c_perMpc(H_alt)
check("1.72 H0/c = 3.8669e-4 /Mpc (to 1e-4 rel)", abs(mu_clock / D("3.8669e-4") - 1) < D("1e-4"))
check("coherence 2586 Mpc (to 1e-3 rel)", abs((1 / mu_clock) / D(2586) - 1) < D("1e-3"))

print()
print("C8  the other two scales")
print(f"  0.4 /Mpc -> 1/m = 2.5 Mpc")
p9 = D("1e9")
r9 = Mpc / p9 / AU
print(f"  P9 1e9 /Mpc -> 1/mu = {r9:.4f} AU ; pi/mu = {PI * r9:.2f} AU ; pi sqrt(3)/mu = {PI * D(3).sqrt() * r9:.1f} AU")
check("1/P9 = 206.265 AU to 0.1 %", abs(r9 / D("206.265") - 1) < D("0.001"))
check("DRV1 A13 L_max at P9 (mu_min 1) = 1122 AU to 0.1 %", abs(PI * D(3).sqrt() * r9 / D(1122) - 1) < D("0.001"))

print()
print("C9  A5's comparison, 0.5 mu^2 DeltaPhi vs 4 pi G rho_b (s^-2)")
print("  (a) MUK_CENSUS's own inputs: galaxy DeltaPhi 4e10 m^2/s^2, rho_b 1e-21 kg/m^3; cluster 1e12, 1e-24")
ENVS = (("galaxy", D("4e10"), D("1e-21")), ("cluster", D("1e12"), D("1e-24")))
A5 = {}
for env, dphi, rho in ENVS:
    op = 4 * PI * G * rho
    cold = (mu_clock / Mpc) ** 2 * dphi / 2
    A5[env] = dict(cold=f"{cold:.4e}", op=f"{op:.4e}", orders=f"{(op / cold).log10():.2f}")
    print(f"    {env:<8} cold {cold:.4e}  op {op:.4e}  log10(op/cold) = {(op / cold).log10():.2f}")
print("  (b) the record's own A5 inputs (FPC1_A5.lean: v 220 km/s, rho_b 0.1 Msun/pc^3), per m^2 after / c^2")
rhob = D("0.1") * Msun / pc ** 3
opLaw = 4 * PI * G * rhob / c ** 2
for tag, mu in (("P9 1e9", D("1e9")), ("BBN 8.89e6", D("8.89e6")), ("KiDS 0.063", D("0.063")),
                ("1.72 H0/c", mu_clock), ("chameleon 0.4", D("0.4"))):
    cold = (mu / Mpc) ** 2 * (D(220000) / c) ** 2 / 2
    print(f"    {tag:<14} coldLB/opLaw = {cold / opLaw:.6e}")
cold_p9 = (D("1e9") / Mpc) ** 2 * (D(220000) / c) ** 2 / 2
check("record's L4_P9 ratio 4.478e12 reproduced to 0.1 %", abs(cold_p9 / opLaw / D("4.478e12") - 1) < D("0.001"))

print()
print("C10 crossovers mu_x = sqrt(8 pi G rho_b / DeltaPhi), MUK_CENSUS's inputs")
X = {}
for env, dphi, rho in ENVS:
    mux = (8 * PI * G * rho / dphi).sqrt() * Mpc
    X[env] = mux
    print(f"    {env:<8} mu_x = {mux:.4f} /Mpc")
check("galaxy crossover 199.8 /Mpc to 0.5 %", abs(X["galaxy"] / D("199.822") - 1) < D("0.005"))
check("cluster crossover 1.26 /Mpc to 0.5 %", abs(X["cluster"] / D("1.263785") - 1) < D("0.005"))

print()
print("Consequence scales (reciprocals, for the table in RESULT.md)")
for tag, mu in (("HCK1 Mars ceiling 1.417e5", D("1.417e5")), ("BBN floor 8.89e6", D("8.89e6")),
                ("MK1 cold by z 3400 198", D(198)), ("FRS1 k* 30", D(30)), ("CTS1 late 1.00", D(1)),
                ("CTS1 alt 0.765", D("0.765")), ("RPS1 KiDS 0.063", D("0.063"))):
    print(f"    {tag:<28} {mu:>12} /Mpc ; 1/mu = {Mpc / mu / AU:.4e} AU = {1 / mu:.4e} Mpc ; mu/(1.72 H0/c) = {mu / mu_clock:.3e}")

print()
print("K2 planted slips")
c_slip = D("299.792458")                  # km/s in units of 1e3 km/s
hc_slip = H_alt / c_slip                  # the slipped 'H/c' in /Mpc
fac = hc_slip / H_over_c_perMpc(H_alt)
print(f"  c entered as 299.792458: H0/c -> {hc_slip:.6f} /Mpc, factor {fac:.1f}")
check("planted c-slip flagged as a 1e3 change", abs(fac / 1000 - 1) < D("1e-9"))
fac2 = (1 / (D("0.4") / Mpc)) / (1 / D("0.4"))   # 1/m in m over 1/m in "Mpc" read as m
print(f"  0.4 read as /m instead of /Mpc: length changes by {fac2:.6e}")
check("planted /m slip flagged as 3.0857e22", abs(fac2 / D("3.0856775814913673e22") - 1) < D("1e-15"))

print()
print(f"CONTROLS: {'ALL PASS' if not FAILS else 'FAILED: ' + ', '.join(FAILS)}")
json.dump(dict(rows=rows, H_exact=str(H_exact), quotient="50/29", window=[str(lo), str(hi)],
               fiftytwentynine_inside=inside, mu_clock_perMpc=f"{mu_clock:.6e}", A5=A5,
               crossovers={k: f"{v:.4f}" for k, v in X.items()}, fails=FAILS),
          open(sys.argv[1] if len(sys.argv) > 1 else "/dev/null", "w"), indent=1)
sys.exit(1 if FAILS else 0)
