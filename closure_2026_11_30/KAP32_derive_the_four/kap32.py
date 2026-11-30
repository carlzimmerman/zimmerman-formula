#!/usr/bin/env python3
"""KAP32: can a stated physical principle derive the 4 (kappa = 1/2)? Criteria: CRITERIA.md (frozen before this script).
sympy exact for every kappa; numpy-free. Run: nice -n 10 python3 kap32.py [--mutate].
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import itertools, json, math, sys
import sympy as sp

MUTATE = "--mutate" in sys.argv
FAIL = []
def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    if not ok: FAIL.append(name)

# ---- record inputs (as HZN1's hzn1.py)
Gn = 6.674e-11; Cn = 2.99792458e8; MPC = 3.0857e22
H0KMS = 67.4; OLn = 0.685
H0n = H0KMS * 1e3 / MPC
RHOC = 3 * H0n ** 2 / (8 * math.pi * Gn); RHODE = OLn * RHOC
UNIT_DE = Cn * math.sqrt(Gn * RHODE)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
BAND = (0.227, 0.607)

# ---- symbols
G, c, hb, kB, rho, M, r, a, OL = sp.symbols("G c hbar k_B rho M r a Omega_L", positive=True)
Lam = 8 * sp.pi * G * rho / c ** 2
L_dS = sp.sqrt(3 / Lam)                      # de Sitter radius
L_H = L_dS * sp.sqrt(OL)                     # Hubble radius c/H0 (H0 = H_L / sqrt(Omega_L))
UNIT = c * sp.sqrt(G * rho)                  # c sqrt(G rho_DE)
LP2 = G * hb / c ** 3

def T_GH(L):
    return hb * c / ((1 if MUTATE else 2 * sp.pi) * kB * L)
def T_U(acc):
    return hb * acc / (2 * sp.pi * c * kB)
def kap(acc):
    return sp.simplify(sp.nsimplify(sp.simplify(acc / UNIT)))
def num(k):
    return float(k.subs(OL, OLn))

L_main = L_H if MUTATE else L_dS
RES = {}
def record(pid, label, acc_or_none, word_hint, choices, universal=True, note=""):
    if acc_or_none is None:
        RES[pid] = dict(label=label, kappa_can=None, kappa_alt=None, word="NOT A DERIVATION (NO UNIVERSAL SCALE)",
                        choices=choices, note=note)
        print(f"  {pid:6s} {label:70s} NO UNIVERSAL SCALE  {note}")
        return
    k = kap(acc_or_none)
    kc = num(k); ka = kc * math.sqrt(OLn)
    a0 = kc * UNIT_DE
    inband = BAND[0] <= kc <= BAND[1]
    exact_half = sp.simplify(k - sp.Rational(1, 2)) == 0
    need = sp.simplify(sp.Rational(1, 2) / k)
    word = "DERIVES 1/2" if exact_half else f"GIVES kappa = {kc:.4f}"
    if word_hint == "variant":
        word = ("GIVES kappa = 1/2 BY CHOICE" if exact_half else word) + " (variant)"
    RES[pid] = dict(label=label, kappa_can_exact=str(k), kappa_can=kc, kappa_alt=ka, in_band=inband,
                    a0=a0, ratio_can=a0 / FOOT["canonical"], ratio_alt=a0 / FOOT["alt"],
                    factor_to_half=str(need), factor_to_half_num=float(need.subs(OL, OLn)), word=word,
                    choices=choices, note=note)
    print(f"  {pid:6s} {label:70s} kappa_can = {str(k):28s} = {kc:.4f}  kappa_alt {ka:.4f}  "
          f"{'IN BAND' if inband else 'out of band'}  a0/can {a0 / FOOT['canonical']:.3f} a0/alt {a0 / FOOT['alt']:.3f}  "
          f"factor to 1/2: {need} = {float(need.subs(OL, OLn)):.4f}")

print("=" * 110); print(f"KAP32 {'MUTATE run' if MUTATE else 'main run'}"); print("=" * 110)
print("Known answers")
k_gh = kap(c ** 2 / (2 * sp.pi * L_dS))                                   # direct form
k_gh_T = kap(c ** 2 * kB * T_GH(L_main) / (hb * c))                       # via the thermal wavelength (P3 route)
check("KA1 c H_L/2pi -> sqrt(6)/(3 sqrt(pi)) = 0.460659 (via T_GH, P3 route)",
      abs(num(k_gh_T) - 0.460659) < 1e-6, f"{k_gh_T} = {num(k_gh_T):.6f}")
k_v = kap(c * (c / L_H) / 6)
check("KA2 Verlinde c H0/6 -> kappa_can 0.5829", abs(num(k_v) - 0.5829) < 1e-3, f"{k_v} = {num(k_v):.4f}")
a0h = UNIT / 2
check("KA3a a0^2/c^4 = Lambda/(32 pi) at kappa = 1/2", sp.simplify(a0h ** 2 / c ** 4 - Lam / (32 * sp.pi)) == 0, "sympy")
check("KA3b A_dS a0^2/c^4 = 3/8 and kappa_s^2/a0^2 = 32pi/3",
      sp.simplify(4 * sp.pi * L_dS ** 2 * a0h ** 2 / c ** 4 - sp.Rational(3, 8)) == 0 and
      sp.simplify((c ** 2 / L_dS) ** 2 / a0h ** 2 - 32 * sp.pi / 3) == 0, "sympy")
a_can = 0.5 * UNIT_DE; a_alt = Cn * H0n / math.sqrt(32 * math.pi / 3)
check("KA3c footings reproduced to 0.1%", abs(a_can / FOOT['canonical'] - 1) < 1e-3 and abs(a_alt / FOOT['alt'] - 1) < 1e-3,
      f"{a_can:.5e} / {a_alt:.5e}")
# KA4 Gauss-Bonnet on S^4 radius R: E = Riem^2 - 4 Ric^2 + R^2 with Riem^2 = 24/R^4, Ric^2 = 36/R^4, R^2 = 144/R^4
Rr = sp.symbols("R", positive=True)
E_S4 = 24 / Rr ** 4 - 4 * 36 / Rr ** 4 + 144 / Rr ** 4
vol_S4 = sp.Rational(8, 3) * sp.pi ** 2 * Rr ** 4
chi = sp.simplify(E_S4 * vol_S4 / (32 * sp.pi ** 2))
check("KA4 chi(S^4) = (1/32 pi^2) int E = 2", chi == 2, f"E = {sp.simplify(E_S4)}, chi = {chi}")
# KA5 Padmanabhan equipartition in de Sitter: N_sur = 4 pi L^2 / L_P^2; N_bulk = 2 |rho + 3p| c^2 V / (k_B T_GH)
N_sur = 4 * sp.pi * L_dS ** 2 / LP2
N_bulk = 2 * (2 * rho * c ** 2) * (sp.Rational(4, 3) * sp.pi * L_dS ** 3) / (kB * T_GH(L_dS))
check("KA5 N_sur = N_bulk identically in de Sitter", sp.simplify(N_sur / N_bulk - 1) == 0, f"ratio {sp.simplify(N_sur / N_bulk)}")

print("-" * 110); print("Principles (default choices first, then variants)")
# P1 thermal match
sol = sp.solve(sp.Eq(T_U(a), T_GH(L_main)), a)[0]
record("P1", "T_U(a0) = T_GH, de Sitter radius", sol, "", ["de Sitter radius", "H_Lambda"])
record("P1v1", "  variant: Hubble radius c/H0", sp.solve(sp.Eq(T_U(a), T_GH(L_H)), a)[0], "variant", ["Hubble radius"])
# P2 Milgrom net temperature: mu(a) = (sqrt(a^2 + ks^2) - ks)/a; deep limit mu ~ a/a0
ks = c ** 2 / L_main
mu = (sp.sqrt(a ** 2 + ks ** 2) - ks) / a
lead = sp.limit(mu / a, a, 0)                   # = 1/a0
record("P2", "Milgrom 1999 net temperature, deep limit", sp.simplify(1 / lead), "", ["as printed"])
# P3 thermal wavelength
lamT = hb * c / (kB * T_GH(L_main))
record("P3", "a0 = c^2 / lambda_T, lambda_T = hbar c/(k_B T_GH)", c ** 2 / lamT, "", ["hbar (reduced)"])
record("P3v1", "  variant: h in place of hbar (lambda = h c / k_B T)", c ** 2 / (2 * sp.pi * lamT), "variant", ["h"])
record("P3v2", "  variant: reduced lambda / 2 pi", 2 * sp.pi * c ** 2 / lamT, "variant", ["lambda/2pi"])
# P4 Padmanabhan equipartition for a bound mass M on sphere r: solve for G M / r^2
def p4(nsur_factor, nbulk_factor, L):
    eq = sp.Eq(nsur_factor * 4 * sp.pi * r ** 2 / LP2, nbulk_factor * M * c ** 2 / (kB * T_GH(L)))
    Msol = sp.solve(eq, M)[0]
    g = sp.simplify(G * Msol / r ** 2)
    return g if not g.has(r) else None
record("P4", "N_sur = A/L_P^2 equals N_bulk = 2 M c^2 / k_B T_GH", p4(1, 2, L_main), "", ["A/L_P^2", "2E/kT", "dS radius"])
record("P4v1", "  variant: N_sur = A/(4 L_P^2) (entropy count)", p4(sp.Rational(1, 4), 2, L_dS), "variant", ["A/4"])
record("P4v2", "  variant: N_bulk = E/kT", p4(1, 1, L_dS), "variant", ["E/kT"])
record("P4v3", "  variant: A/4 and E/kT", p4(sp.Rational(1, 4), 1, L_dS), "variant", ["A/4", "E/kT"])
record("P4v4", "  variant: Hubble radius (MT1 twin)", p4(1, 2, L_H), "variant", ["Hubble radius"])
# P5 Verlinde entropy matching
def p5(L, elastic=1):
    S_GH = kB * sp.pi * L ** 2 * c ** 3 / (G * hb)
    eq = sp.Eq(S_GH * (r / L) ** 3, 2 * sp.pi * kB * M * c * r / hb)
    Msol = sp.solve(eq, M)[0]
    g = sp.simplify(G * Msol / r ** 2) * elastic
    return g if not g.has(r) else None
record("P5", "S_GH (r/L)^3 = Bekenstein 2 pi k M c r / hbar", p5(L_main), "", ["volume law", "Bekenstein 2 pi", "dS radius"])
record("P5v1", "  variant: Verlinde elastic 1/(d-1) = 1/3", p5(L_dS, sp.Rational(1, 3)), "variant", ["elastic 1/3"])
record("P5v2", "  variant: elastic 1/3 and H0 (Verlinde as printed)", p5(L_H, sp.Rational(1, 3)), "variant", ["elastic 1/3", "H0"])
# P6 Euclidean saddle share
I_dS = sp.pi * L_main ** 2 * c ** 3 / (G * hb)
eq6 = sp.Eq(I_dS * (r / L_main) ** 3, (2 * sp.pi * L_main / c) * M * c ** 2 / hb)
g6 = sp.simplify(G * sp.solve(eq6, M)[0] / r ** 2)
record("P6", "S^4 action share inside r = beta M c^2 / hbar", None if g6.has(r) else g6, "", ["volume share", "horizon period"],
       note=f"G M / r^2 = {g6}")
# P7 Gauss-Bonnet density matching (Schwarzschild exterior: E = Kretschmann = 48 G^2 M^2 / (c^4 r^6))
eq7 = sp.Eq(48 * G ** 2 * M ** 2 / (c ** 4 * r ** 6), 24 / L_main ** 4)
g7 = sp.simplify(G * sp.solve(eq7, M)[0] / r ** 2)
record("P7", "Gauss-Bonnet density of the mass's exterior = de Sitter's", None if g7.has(r) else g7, "", ["Gauss-Bonnet"],
       note=f"G M / r^2 = {g7}; Weyl^2 variant: C^2(dS) = 0 against 48 G^2 M^2/(c^4 r^6) > 0, no solution")
# P8 GHY boundary: static observer acceleration in SdS, weak field a/c^2 = G M/(c^2 r^2) - r/L^2
a_mass = G * M / r ** 2; a_vac = c ** 2 * r / L_main ** 2
g8b = sp.simplify(a_mass.subs(M, sp.solve(sp.Eq(a_mass, a_vac), M)[0]))
record("P8a", "GHY: acceleration term set to the horizon's, a = kappa_s", c ** 2 / L_main, "", ["horizon reading"],
       note="restates P1")
record("P8b", "GHY: mass part = vacuum part of a/c^2", None if g8b.has(r) else g8b, "", ["mass = vacuum"],
       note=f"G M / r^2 = {g8b} (the zero-velocity radius)")
# P9 field-energy equipartition
def p9(lhs_coeff, rho_fac):
    return sp.solve(sp.Eq(lhs_coeff * a ** 2 / G, rho_fac * rho * c ** 2), a)[0]
record("P9", "a0^2/(8 pi G) = rho_DE c^2", p9(1 / (8 * sp.pi), 1), "", ["rho c^2"])
record("P9v1", "  variant: active |rho + 3p| = 2 rho", p9(1 / (8 * sp.pi), 2), "variant", ["active"])
record("P9v2", "  variant: (1/32 pi G)(grad h)^2, h = 4 Phi/c^2 (trace-reversed)", p9(16 / (32 * sp.pi), 1), "variant", ["h-bar"])
record("P9v3", "  variant: two polarisations of h = 2 Phi/c^2", p9(2 * 4 / (32 * sp.pi), 1), "variant", ["2 pol"])
# P10 dynamical time
tff = lambda rf: sp.sqrt(3 * sp.pi / (32 * G * rf * rho))
record("P10", "a0 = c / t_ff, t_ff = sqrt(3 pi / 32 G rho_DE)", c / tff(1), "", ["rho_DE"])
record("P10v1", "  variant: active 2 rho_DE", c / tff(2), "variant", ["active"])
# P11 Misner-Sharp
M_MS = sp.Rational(4, 3) * sp.pi * rho * L_main ** 3
rs = 2 * G * M_MS / c ** 2
record("P11", "Schwarzschild surface gravity of the Misner-Sharp mass in the dS horizon", c ** 2 / (2 * rs), "", ["dS radius"])

print("-" * 110); print("MT1 twin: Hubble radius in place of the de Sitter radius must change kappa_can by 1/sqrt(Omega_L)")
if not MUTATE:
    for base, tw in (("P1", "P1v1"), ("P4", "P4v4")):
        rat = RES[tw]["kappa_can"] / RES[base]["kappa_can"]
        check(f"MT1 {tw}/{base} = 1/sqrt(Omega_L) = {1 / math.sqrt(OLn):.4f}", abs(rat - 1 / math.sqrt(OLn)) < 1e-9, f"{rat:.6f}")

print("-" * 110); print("T1: linear-class principles give kappa = sqrt(8 pi/3) x (rational x pi^n)")
lin_ids = ["P1", "P2", "P3", "P3v1", "P3v2", "P4", "P4v1", "P4v2", "P4v3", "P5", "P5v1", "P11", "P8a"]
t1 = True
for pid in lin_ids:
    q = sp.nsimplify(sp.simplify(sp.sympify(RES[pid]["kappa_can_exact"]) / sp.sqrt(8 * sp.pi / 3)))
    # rational x pi^n test: q / pi^n rational for some integer n in [-4, 4]
    ok = any(sp.simplify(q / sp.pi ** n).is_rational for n in range(-4, 5))
    t1 &= ok
    print(f"  {pid:6s} q = {q}   rational x pi^n: {ok}")
T1_word = "TRUE" if t1 else "FALSE"
print(f"  T1 {T1_word}: then kappa = 1/2 needs q^2 = 3/(32 pi), i.e. pi^(2n+1) rational; impossible (pi transcendental).")
if not MUTATE:
    check("T1 graded TRUE on the linear-class outputs", t1, T1_word)

print("=" * 110); print("Numerology pool (CRITERIA section 4)")
s8p3 = sp.sqrt(8 * sp.pi / 3)
BASES = {"kappa_s": s8p3, "c^2 sqrt(Lambda)": sp.sqrt(8 * sp.pi), "c^2/sqrt(A)": s8p3 / sp.sqrt(4 * sp.pi),
         "c^2/L_S": s8p3 / sp.sqrt(sp.pi)}
BASES.update({k + " [H0]": v / sp.sqrt(OL) for k, v in list(BASES.items())})
F = [1, 2, 3, 4, 6, 8, 2 * sp.pi, 4 * sp.pi, 8 * sp.pi, 16 * sp.pi, 32 * sp.pi, sp.pi ** 2, 32 * sp.pi ** 2]
EXP_FULL = [1, -1, sp.Rational(1, 2), -sp.Rational(1, 2)]
def pool(exps):
    opts = [(sp.sympify(f) ** e, f"{f}^{e}") for f in F for e in exps]
    forms = []
    for bname, b in BASES.items():
        for (v1, n1), (v2, n2) in itertools.combinations_with_replacement(opts, 2):
            val = b * v1 * v2
            forms.append((bname, n1, n2, val, float(val.subs(OL, OLn))))
    return forms
def stats(forms, tag):
    n = len(forms)
    distinct = sorted(set(round(x[4], 10) for x in forms))
    inb = sum(1 for x in forms if BAND[0] <= x[4] <= BAND[1])
    near = [x for x in forms if abs(x[4] / 0.5 - 1) < 0.01]
    exact = [x for x in near if not x[3].has(OL) and sp.simplify(x[3] - sp.Rational(1, 2)) == 0]
    dinb = sum(1 for v in distinct if BAND[0] <= v <= BAND[1]); dnear = sum(1 for v in distinct if abs(v / 0.5 - 1) < 0.01)
    print(f"  {tag}: {n} forms ({len(distinct)} distinct values); in band {inb} ({100 * inb / n:.2f} %; distinct {dinb}, "
          f"{100 * dinb / len(distinct):.2f} %); within 1 % of 1/2: {len(near)} ({100 * len(near) / n:.2f} %; distinct {dnear}, "
          f"{100 * dnear / len(distinct):.2f} %); exactly 1/2: {len(exact)}")
    for x in exact[:12]:
        print(f"      exact 1/2: {x[0]} x {x[1]} x {x[2]}")
    for x in [y for y in near if y not in exact][:12]:
        print(f"      within 1 %, not exact: {x[0]} x {x[1]} x {x[2]} = {x[4]:.5f}")
    return dict(forms=n, distinct=len(distinct), in_band=inb, in_band_frac=inb / n, distinct_in_band=dinb,
                near_half=len(near), near_half_frac=len(near) / n, distinct_near_half=dnear,
                distinct_near_half_frac=dnear / len(distinct), exact_half=len(exact),
                exact_examples=[f"{x[0]} x {x[1]} x {x[2]}" for x in exact])
POOL = {"full": stats(pool(EXP_FULL), "full pool"), "linear": stats(pool([1, -1]), "linear class (exponents +-1)")}

print("=" * 110)
print("Words table")
for pid, v in RES.items():
    print(f"  {pid:6s} {v['word']}")
derives = [p for p, v in RES.items() if v["word"].startswith("DERIVES")]
print(f"  DERIVES 1/2: {derives if derives else 'none'}")
json.dump(dict(mutate=MUTATE, results=RES, T1=T1_word, pool=POOL, fail=FAIL, derives=derives),
          open("kap32_MUTATE.json" if MUTATE else "kap32.json", "w"), indent=1, default=str)
print(f"FAILED checks: {FAIL}" if FAIL else "all checks PASS")
sys.exit(1 if FAIL else 0)
