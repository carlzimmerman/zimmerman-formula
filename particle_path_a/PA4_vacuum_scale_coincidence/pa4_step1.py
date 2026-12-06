# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA4 step 1: derive the dark medium's EOS, the a0 formula, the Bose condition and the breakdown radius from the
phonon Lagrangian (sympy); then Lambda_s = rho^(1/4) per footing and alpha from a0. --mutate plants an error
(exponent 3/2 -> 5/4 in P(X), and alpha^3 -> alpha^2 in the a0 check) and exits non-zero if detected.
kappa = 1/2 and 5.41 FITTED. POST HOC. Adopts nothing."""
import sys, math
import sympy as sp
from pa4_common import *

MUT = "--mutate" in sys.argv
OUT = []; FAIL = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok: FAIL.append(name)

P(BANNER); P("PA4 step 1" + (" (MUTATE)" if MUT else ""))

# ---------------------------------------------------------------- (i) EOS at rest
Lam, m, X, rho, g, r, M, alpha, Mpl, Gs = sp.symbols("Lambda m X rho g r M alpha M_Pl G", positive=True)
ex = sp.Rational(5, 4) if MUT else sp.Rational(3, 2)
Pc = 2 * Lam * (2 * m) ** sp.Rational(3, 2) / 3                     # coefficient of X |X|^(1/2)
PX = Pc * X ** ex                                                     # X > 0 at rest
n = sp.diff(PX, X); rho_of_X = m * n
Xs = sp.solve(sp.Eq(rho_of_X, rho), X)[0]
Prho = sp.simplify(PX.subs(X, Xs))
target = rho ** 3 / (12 * Lam ** 2 * m ** 6)
P(f"(i) n = dP/dX = {sp.simplify(n)}; X(rho) = {sp.simplify(Xs)}; P(rho) = {Prho}")
check("P(rho) = rho^3 / (12 Lambda^2 m^6)", sp.simplify(Prho - target) == 0)
cs2 = sp.simplify(sp.diff(Prho, rho)); P(f"    c_s^2 = dP/drho = {cs2}")
check("c_s^2 = rho^2 / (4 Lambda^2 m^6) = 3 K rho^2 with K = 1/(12 Lambda^2 m^6)",
      sp.simplify(cs2 - rho ** 2 / (4 * Lam ** 2 * m ** 6)) == 0)
X0 = sp.simplify(Xs)

# ---------------------------------------------------------------- (ii) static phonon equation, law regime
# gradient-dominated: X = -g^2/(2m), X|X|^(1/2) = -(g^2/2m)^(3/2); L_static(g) = -Pc (g^2/2m)^(3/2) - alpha Lam theta rho_b / Mpl
Lg = -Pc * (g ** 2 / (2 * m)) ** sp.Rational(3, 2)
dLdg = sp.simplify(sp.diff(Lg, g)); P(f"(ii) dL/d(grad theta) = {dLdg}  (= -2 Lambda g^2)")
# Euler-Lagrange, spherical: (1/r^2) d/dr (r^2 dL/dg) = dL/dtheta = -alpha Lam rho_b / Mpl
# integrate over the ball: 4 pi r^2 dL/dg = -alpha Lam M(r) / Mpl
gsol = sp.solve(sp.Eq(4 * sp.pi * r ** 2 * dLdg, -alpha * Lam * M / Mpl), g)
gsol = [s for s in gsol if s.is_positive is not False][0]
P(f"    grad theta = {gsol}")
aphi = alpha * Lam * gsol / Mpl                                       # force per unit baryon mass
a0_expr = sp.simplify((aphi ** 2 * r ** 2 / (Gs * M)).subs(Gs, 1 / (8 * sp.pi * Mpl ** 2)))
P(f"    a_phi^2 r^2 / (G M) with G = 1/(8 pi M_Pl^2): a0 = {a0_expr}")
a0_claim = alpha ** (2 if MUT else 3) * Lam ** 2 / Mpl
check("a0 = alpha^3 Lambda^2 / M_Pl (reduced M_Pl), no extra factor", sp.simplify(a0_expr - a0_claim) == 0)
MP = sp.symbols("M_P", positive=True)
a0_unred = sp.simplify(a0_expr.subs(Mpl, MP / sp.sqrt(8 * sp.pi)))
P(f"    with the unreduced M_P = sqrt(8 pi) M_Pl: a0 = {a0_unred}  (so a0 = alpha^3 Lambda^2 / M_P carries an extra sqrt(8 pi))")

# ---------------------------------------------------------------- (iii) Bose condition
sig, hb, z = sp.symbols("sigma hbar zeta", positive=True)
lam_dB = sp.sqrt(2 * sp.pi) * hb / (m * sig)                          # kT = m sigma^2
cond = sp.Eq((rho / m) * lam_dB ** 3, z)
mstar4 = sp.solve(cond, m)[0] ** 4
P(f"(iii) condensed iff n lambda^3 >= zeta(3/2): m < m_*, m_*^4 = {sp.simplify(mstar4)}")
check("m_*^4 = (2 pi)^(3/2) hbar^3 rho / (zeta sigma^3)",
      sp.simplify(mstar4 - (2 * sp.pi) ** sp.Rational(3, 2) * hb ** 3 * rho / (z * sig ** 3)) == 0)

# ---------------------------------------------------------------- (iv) breakdown radius
# B1 Landau: g/m = c_s ; B2: g^2/(2m) = X0 (the rest chemical potential at ambient rho)
gB1 = m * sp.sqrt(cs2); gB2 = sp.sqrt(2 * m * X0)
P(f"(iv) B1 grad theta at v_s = c_s: {sp.simplify(gB1)}; B2 at X = 0: {sp.simplify(gB2)}")
check("B1 and B2 coincide", sp.simplify(gB1 - gB2) == 0)
rb = sp.solve(sp.Eq(gsol, gB1), r)[0]
P(f"    r_b = {sp.simplify(rb)}  (law-like, X < 0, inside r_b; subsonic X > 0 outside)")

# ---------------------------------------------------------------- numbers: identification
P("\n--- the identification Lambda_s^4 = rho c^2 (the footing's density) ---")
P(f"M_Pl (reduced) {MPL_RED_EV:.6e} eV; M_P (unreduced) {MPL_EV:.6e} eV; hbar c route 2 {HBAR*C/EV:.10e} vs {HBARC_EVM:.10e} eV m")
res = {}
for f in FEET:
    a0_SI = KAPPA * C * math.sqrt(G * RHO[f])
    check(f"[{f}] KA: a0 = kappa c sqrt(G rho) = {a0_SI:.5e} vs record {A0_RECORD[f]:.5e} (1e-4)", abs(a0_SI / A0_RECORD[f] - 1) < 1e-4)
    u1 = J_m3_to_eV4(RHO[f] * C ** 2, 1); u2 = J_m3_to_eV4(RHO[f] * C ** 2, 2)
    # route 3, Planck units: u / u_Planck * M_P^4, u_Planck = c^7/(hbar G^2)
    u3 = RHO[f] * C ** 2 / (C ** 7 / (HBAR * G ** 2)) * MPL_EV ** 4
    check(f"[{f}] energy density in eV^4 three routes agree (1e-6): {u1:.6e} {u2:.6e} {u3:.6e}", abs(u2 / u1 - 1) < 1e-6 and abs(u3 / u1 - 1) < 1e-6)
    L_s = u1 ** 0.25
    a0_nat = a0_SI / C * HBAR / EV                                    # eV
    al3 = a0_nat * MPL_RED_EV / L_s ** 2
    if MUT: al3 = a0_nat * MPL_RED_EV / L_s ** 2.5
    al3_SI = a0_SI / (C * math.sqrt(8 * math.pi * G * RHO[f]))        # SI route: a0 = alpha^3 c sqrt(8 pi G rho)
    check(f"[{f}] alpha^3 natural {al3:.6f} = SI route {al3_SI:.6f} = kappa/sqrt(8 pi) {KAPPA/math.sqrt(8*math.pi):.6f}",
          abs(al3 / al3_SI - 1) < 1e-5 and abs(al3_SI / (KAPPA / math.sqrt(8 * math.pi)) - 1) < 1e-4)
    al = al3 ** (1 / 3); al_un = (a0_nat * MPL_EV / L_s ** 2) ** (1 / 3)
    P(f"[{f}] rho {RHO[f]:.5e} kg/m^3 -> Lambda_s^4 {u1:.5e} eV^4, Lambda_s = {L_s*1e3:.4f} meV; alpha = {al:.4f} (reduced M_Pl), "
      f"alpha' = {al_un:.4f} if a0 = alpha'^3 Lambda^2 / M_P (unreduced, = kappa^(1/3) {KAPPA**(1/3):.4f})")
    res[f] = dict(rho_kg_m3=RHO[f], a0_SI=a0_SI, Lambda4_eV4=u1, Lambda_s_eV=L_s, alpha3=al3, alpha=al, alpha_unreduced=al_un)
# variant: alt footing with Lambda_s^4 = rho_DE
uv = J_m3_to_eV4(RHO["canonical"] * C ** 2); a0n = A0_RECORD["alt"] / C * HBAR / EV
alv = (a0n * MPL_RED_EV / math.sqrt(uv)) ** (1 / 3)
P(f"[alt variant] Lambda_s^4 = rho_DE ({uv**0.25*1e3:.4f} meV) with alt a0: alpha^3 = kappa/sqrt(8 pi Omega_L) -> alpha = {alv:.4f}")
res["alt_variant_rhoDE"] = dict(Lambda_s_eV=uv ** 0.25, alpha=alv)
P("Word on alpha: TRADE (alpha is a free coupling of the Lagrangian; the identification trades kappa for alpha one for one).")

ok = not FAIL
dump("pa4_step1_MUTATE.json" if MUT else "pa4_step1.json", dict(results=res, fails=FAIL, word_alpha="TRADE"))
if MUT: P(f"MUTATE: {len(FAIL)} checks failed -> {'BITES, exit 1' if FAIL else 'DOES NOT BITE'}")
open(os.path.join(HERE, "pa4_step1_MUTATE.out" if MUT else "pa4_step1.out"), "w").write("\n".join(OUT) + "\n")
sys.exit((1 if FAIL else 0) if MUT else (0 if ok else 1))
