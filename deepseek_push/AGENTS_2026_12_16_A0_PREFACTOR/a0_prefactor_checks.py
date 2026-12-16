#!/usr/bin/env python3
"""A0_PREFACTOR checks: the exact algebra and numbers behind
a0 = (1/2) c sqrt(G rho_Lambda) = c^2 sqrt(Lambda/(32 pi)).
Every identity is sympy-exact; every number uses the record's constants (c = 299792458,
G = 6.67430e-11, H0 = 67400 (m/s)/Mpc, Omega_Lambda = 0.6847 canonical / 1.0 alt,
Mpc = 3.0856775814913673e22). Exit 0; PASS/FAIL printed per check.
  python3 -I -B a0_prefactor_checks.py -> a0_prefactor_checks.out / numbers.json"""
import json, math, os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
NCHK = [0, 0]
def chk(name, cond, detail=""):
    NCHK[0] += 1; ok = bool(cond); NCHK[1] += (0 if ok else 1)
    P(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    return ok

# ---------------- constants (record's, EQN1 closure_2026_12_06 inputs) ----------------
c_ = 299792458.0; G_ = 6.67430e-11; Mpc_ = 3.0856775814913673e22; H0_ = 67400.0 / Mpc_
OM = {"canonical": 0.6847, "alt": 1.0}
REC = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}

# ---------------- symbols (distinct names; no reuse) ----------------
G_N = sp.symbols("G_N", positive=True); c_L = sp.symbols("c_light", positive=True)
Lam = sp.symbols("Lambda", positive=True); rho = sp.symbols("rho_Lam", positive=True)
a0s = sp.symbols("a0_scale", positive=True); H_L = sp.symbols("H_Lam", positive=True)
L_s = sp.symbols("L_hor", positive=True); hbar = sp.symbols("hbar_", positive=True); kB = sp.symbols("kB_", positive=True)
pi = sp.pi

# ================= A1: the dictionary =================
P("== A1 dictionary (sympy exact) ==")
a0_def = c_L * sp.sqrt(G_N * rho) / 2
Lam_rho = 8 * pi * G_N * rho / c_L**2
chk("S1 a0^2 = Lambda c^4/(32 pi)", sp.simplify(a0_def**2 - c_L**4 * Lam_rho / (32 * pi)) == 0)
chk("S2 Lambda = 32 pi a0^2/c^4", sp.simplify((32 * pi * a0s**2 / c_L**4).subs(a0s, a0_def) - Lam_rho) == 0)
kap_expr = c_L**2 * sp.sqrt(Lam / 3)
chk("S3 kappa_sg = c^2 sqrt(Lambda/3) = c H_Lam", sp.simplify(kap_expr.subs(Lam, 3 * H_L**2 / c_L**2) - c_L * H_L) == 0)
chk("S4 kappa_sg = sqrt(32 pi/3) a0", sp.simplify(kap_expr.subs(Lam, 32 * pi * a0_def**2 / c_L**4) - sp.sqrt(32 * pi / 3) * a0_def) == 0)
chk("S5 kappa_sg = sqrt(8 pi/3) c sqrt(G rho)", sp.simplify(kap_expr.subs(Lam, Lam_rho) - sp.sqrt(8 * pi / 3) * c_L * sp.sqrt(G_N * rho)) == 0)
Z = sp.sqrt(8 * pi / 3); Z2 = sp.sqrt(32 * pi / 3)
chk("S6 Z2 = 2 Z", sp.simplify(Z2 - 2 * Z) == 0)
P(f"   Z = sqrt(8pi/3) = {float(Z):.9f};  Z2 = sqrt(32pi/3) = {float(Z2):.9f}")

numbers = {}
for foot in ("canonical", "alt"):
    Hl = H0_ * math.sqrt(OM[foot]); ks = c_ * Hl; RL = c_ / Hl
    rh = 3 * Hl**2 / (8 * math.pi * G_); Lm = 3 * Hl**2 / c_**2
    a0 = 0.5 * c_ * math.sqrt(G_ * rh)
    numbers[foot] = dict(H_Lam=Hl, kappa_sg=ks, rho_Lam=rh, Lambda=Lm, L_dS=RL, a0=a0,
                         a0_over_ks=math.sqrt(3 / (32 * math.pi)), ks_over_a0=math.sqrt(32 * math.pi / 3))
    P(f"   {foot}: H_Lam {Hl:.6e} s^-1; kappa_sg {ks:.6e} m/s^2; rho_Lam {rh:.6e} kg/m^3; L {RL:.6e} m; a0 {a0:.12e}")
    chk(f"N1 {foot} a0 reproduces the record footing", abs(a0 - REC[foot]) / REC[foot] < 1e-12, f"({a0:.12e} vs {REC[foot]:.12e})")
P(f"   brief's 0.97e-10 vs canonical a0: ratio {0.97e-10 / REC['canonical']:.4f}")

a0c = REC["canonical"]; ksc = numbers["canonical"]["kappa_sg"]

# ================= A2: Avenue A - Misner-Sharp =================
P("\n== Avenue A (Misner-Sharp / unified first law) ==")
r = sp.symbols("r", positive=True)
mMS_rho = (4 * pi / 3) * rho * r**3
rho_H = 3 * H_L**2 / (8 * pi * G_N)
chk("A1 m_MS(r) = H^2 r^3/(2G) = (4pi/3) rho r^3 (H^2 = 8piG rho/3)",
    sp.simplify(mMS_rho.subs(rho, rho_H) - H_L**2 * r**3 / (2 * G_N)) == 0)
m_L = sp.simplify(mMS_rho.subs({r: c_L / H_L, rho: rho_H}))
chk("A2 m_MS(L) = c^2 L/(2G) = c^3/(2 G H_Lam)", sp.simplify(m_L - c_L**2 * (c_L / H_L) / (2 * G_N)) == 0)
a_at_L = sp.simplify(G_N * m_L / (c_L / H_L)**2)
chk("A3 G m_MS(L)/L^2 = c^2/(2L) = kappa_sg/2", sp.simplify(a_at_L - c_L**2 / (2 * c_L / H_L)) == 0)
chk("A3b a_at_L = Z a0 = 2.8944 a0", sp.simplify(a_at_L.subs(H_L, c_L * sp.sqrt(Lam / 3)) - sp.sqrt(8 * pi / 3) * a0_def.subs(rho, Lam * c_L**2 / (8 * pi * G_N))) == 0)
Rstar = c_L / sp.sqrt(G_N * rho)
aR = sp.simplify(G_N * (4 * pi / 3 * rho * Rstar**3) / Rstar**2)
chk("A4 vacuum ball at R* = c/sqrt(G rho): G m(R*)/R*^2 = (4pi/3) c sqrt(G rho) = (8pi/3) a0", sp.simplify(aR - 4 * pi / 3 * 2 * a0_def) == 0)
TdS = hbar * c_L / (2 * pi * kB * L_s); SdS = kB * pi * L_s**2 * c_L**3 / (hbar * G_N)
chk("A5 T_dS S_dS = c^4 L/(2G) = m_MS(L) c^2", sp.simplify(TdS * SdS - c_L**4 * L_s / (2 * G_N)) == 0)
for nm, val in [("G m(L)/L^2 = kappa_sg/2", ksc / 2), ("k_B T_dS c/hbar (Avenue C)", ksc / (2 * math.pi)),
                ("vacuum ball at R*", 4 * math.pi / 3 * 2 * a0c), ("kappa_sg", ksc), ("a0", a0c)]:
    P(f"   {nm:<28} = {val:.6e} = {val / a0c:8.4f} a0")
P("   -> no candidate equals a0 without inserting 1/(2 Z2) by hand: AVENUE-A: NO-DERIVATION")

# ================= A3: Avenue B - action / dimension count =================
P("\n== Avenue B (action / symmetry) ==")
Mdim = sp.Matrix([[3, 1, 1, -2], [-1, 0, 0, 0], [-2, -1, -2, 0]])   # (L,M,T) x (G,c,a0,Lambda)
rk = Mdim.rank(); ns = Mdim.nullspace()
chk("B1 dimension matrix (G,c,a0,Lambda): rank 3, nullspace dim 1", rk == 3 and len(ns) == 1)
P(f"   null vector: {list(ns[0])}  -> the one dimensionless invariant is a0^2/(c^4 Lambda)")
chk("B2 invariant a0^2/(c^4 Lambda) = 1/(32 pi) on the a0 = 1/2 c sqrt(G rho) footing",
    sp.simplify(a0_def**2 / (c_L**4 * Lam_rho) - 1 / (32 * pi)) == 0)
D = sp.symbols("D_coef", positive=True)
chk("B3 eps_vac = D a0^2/(16 pi G) => kappa^2 = 16 pi/D", sp.simplify(a0_def**2 / (G_N * (D * a0_def**2 / (16 * pi * G_N))) - 16 * pi / D) == 0)
Dhalf = sp.solve(sp.Eq(16 * pi / D, sp.Rational(1, 4)), D)[0]
chk("B4 kappa = 1/2 needs D = 64 pi = 201.0619", sp.simplify(Dhalf - 64 * pi) == 0, f"(D = {float(Dhalf):.4f})")
chk("B5 Lambda ell0^2 = 32 pi with ell0 = c^2/a0", sp.simplify((32 * pi * a0s**2 / c_L**4) * (c_L**2 / a0s)**2 - 32 * pi) == 0)

# ================= A4: Avenue C - thermal / Verlinde =================
P("\n== Avenue C (Unruh / Verlinde / equipartition) ==")
kap_PT = Z / (2 * pi); kap_U = Z; kap_V = Z / 6
kap_Vpub = Z / (6 * sp.sqrt(sp.Rational(6847, 10000))); kap_14 = Z / 4
chk("C1 k_B T_dS c/hbar = kappa_sg/(2 pi) => kappa = Z/(2 pi)", sp.simplify(kap_PT) == sp.sqrt(8 * pi / 3) / (2 * pi), f"= {float(kap_PT):.9f}")
chk("C2 kappa_PT^2 = 2/(3 pi)", sp.simplify(kap_PT**2 - 2 / (3 * pi)) == 0)
a_test = sp.symbols("a_test", positive=True)
a_unruh = sp.solve(sp.Eq(hbar * a_test / (2 * pi * c_L * kB), TdS), a_test)[0]
chk("C3 Unruh match T_U(a)=T_dS gives a = c^2/L = kappa_sg (2 pi cancels)", sp.simplify(a_unruh - c_L**2 / L_s) == 0)
chk("C4 kappa_1/2 / kappa_PT = sqrt(3 pi/8)", sp.simplify(sp.Rational(1, 2) / kap_PT - sp.sqrt(3 * pi / 8)) == 0, f"= {float(sp.sqrt(3*pi/8)):.9f}")
chk("C5 kappa_PT = 1/2 would need pi = 8/3", abs(float(kap_PT) - 0.5) > 0.03, f"(kappa_PT {float(kap_PT):.6f})")
for nm, val in [("de Sitter thermal scale Z/(2 pi)", float(kap_PT)), ("Verlinde 1/6 on H_Lam", float(kap_V)),
                ("Verlinde c H0/6 mapped", float(kap_Vpub)), ("Bekenstein quarter", float(kap_14)),
                ("Unruh-dS match / surface gravity", float(kap_U)), ("Tangherlini at R* = 1/(2Z)", 0.5)]:
    P(f"   {nm:<34} kappa = {val:.6f}  (dev from 1/2: {100*(val/0.5-1):+.2f}%)")

# ================= A5: what the 1/2 is =================
P("\n== A5 what the 1/2 is: a0 = c^2/(2 R*), R* = c/sqrt(G rho) = Z L ==")
chk("D1 a0 = c^2/(2 R*) = (1/2) c sqrt(G rho)", sp.simplify(c_L**2 / (2 * Rstar) - a0_def) == 0)
Rstar_L = c_L / sp.sqrt(Lam * c_L**2 / (8 * pi))
chk("D2 R* = Z L_dS = sqrt(8pi/3) sqrt(3/Lambda)", sp.simplify(Rstar_L / sp.sqrt(3 / Lam) - sp.sqrt(8 * pi / 3)) == 0)
r_s = c_L**2 / (2 * a0s)
chk("D3 r_s = c^2/(2 a0) = R* and G rho r_s^2/c^2 = 1", sp.simplify((G_N * rho * r_s**2 / c_L**2).subs(a0s, a0_def) - 1) == 0)
chk("D4 K_Sigma = 1/r_s^2 = G rho/c^2", sp.simplify((1 / r_s**2).subs(a0s, a0_def) - G_N * rho / c_L**2) == 0)
chk("D5 Lambda ell0^2 = 32 pi with ell0 = c^2/a0", sp.simplify((Lam_rho * (c_L**2 / a0_def)**2) - 32 * pi) == 0)
chk("D6 A Lambda = 32 pi^2 at r_s", sp.simplify((4 * pi * r_s**2 * Lam_rho).subs(a0s, a0_def) - 32 * pi**2) == 0)
chk("D7 no-go: R* sqrt(Lambda) = sqrt(8 pi) = 5.0133 > sqrt 3", float(sp.sqrt(8 * pi)) > float(sp.sqrt(3)))
x = sp.sqrt(8 * pi)
Msq = sp.simplify((x - x**3 / 3) / 2)
P(f"   SdS horizon equation x^3/3 - x + 2 M sqrt(Lambda) = 0, x = r sqrt(Lambda); at x = sqrt(8pi): M sqrt(Lambda) = {float(Msq):.4f}")
chk("D8 SdS mass for a horizon at R* is negative", float(Msq) < 0)
chk("D9 A Lambda at R* = 32 pi^2 = 315.83 > 12 pi = 37.70", 32 * math.pi**2 > 12 * math.pi)

# ================= A6: nu <-> mu identities =================
P("\n== A6 interpolating-function identities ==")
x = sp.symbols("x_pos", positive=True); y = sp.symbols("y_pos", positive=True)
muQ = x / (1 + x)
yofx = sp.simplify(x * muQ)                                  # y = x mu(x)
nu_from_mu = sp.simplify(x / yofx)                           # nu = x/y = 1/mu
nu_given = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y)
chk("Q1 mu_Q(x)=x/(1+x) and nu(y)=1/2+sqrt(1/4+1/y) are exact duals (nu(y(x)) = x/y)",
    sp.simplify(sp.expand((nu_from_mu - sp.Rational(1, 2))**2) - (sp.Rational(1, 4) + 1 / yofx)) == 0
    and float((nu_from_mu - sp.Rational(1, 2)).subs(x, 1)) > 0)
lim_lo = sp.limit(nu_given * sp.sqrt(y), y, 0)
lim_hi = sp.limit((nu_given - 1) * y, y, sp.oo)
chk("Q3 nu ~ 1/sqrt(y) as y->0 and nu-1 ~ 1/y as y->oo", sp.simplify(lim_lo - 1) == 0 and sp.simplify(lim_hi - 1) == 0)
chk("Q4 mu_Q(1) = 1/2 ; nu(1) = (1+sqrt5)/2", sp.simplify(muQ.subs(x, 1) - sp.Rational(1, 2)) == 0 and abs(float(nu_given.subs(y, 1)) - (1 + 5**0.5) / 2) < 1e-12)
for nn in (1, 2, 3, 4):
    mn = 1 - (1 + x / nn)**(-nn)
    P(f"   mu_{nn}(x) = 1-(1+x/{nn})^{-nn}; mu_{nn}(1) = {float(mn.subs(x,1)):.5f}; deep slope {sp.limit(mn/x, x, 0)}")
chk("Q5 mu_n n=1 equals mu_Q", sp.simplify((1 - (1 + x)**(-1)) - muQ) == 0)
chk("Q6 mu_n deep limit mu_n/x -> 1", sp.simplify(sp.limit((1 - (1 + x / 3)**(-3)) / x, x, 0) - 1) == 0)
mu_std = x / sp.sqrt(1 + x**2)
chk("Q7 mu_std = x/sqrt(1+x^2): 1-mu ~ 1/(2x^2) faster than mu_Q's 1/x",
    sp.simplify(sp.limit((1 - mu_std) * x**2, x, sp.oo) - sp.Rational(1, 2)) == 0 and sp.simplify(sp.limit((1 - muQ) * x, x, sp.oo) - 1) == 0)

json.dump(dict(numbers=numbers, checks_total=NCHK[0], checks_failed=NCHK[1]), open(os.path.join(HERE, "numbers.json"), "w"), indent=1)
open(os.path.join(HERE, "a0_prefactor_checks.out"), "w").write("\n".join(LOG) + "\n")
P(f"\nchecks: {NCHK[0] - NCHK[1]} PASS, {NCHK[1]} FAIL of {NCHK[0]}")
raise SystemExit(0 if NCHK[1] == 0 else 1)
