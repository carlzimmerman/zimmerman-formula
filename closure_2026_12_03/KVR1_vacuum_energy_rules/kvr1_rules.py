"""KVR1: independent physical rules for the vacuum energy, and the kappa each implies.

Exact algebra (sympy, symbolic pi, exact rationals). No data files, no network.
Every rule is reduced to rho_R = A c^2/(G L^2) and a_R = beta c^2/L, so kappa = beta/sqrt(A).
Run:   python3 -I -B kvr1_rules.py            -> kvr1_rules.out / .json
       python3 -I -B kvr1_rules.py --mutate   -> kvr1_rules_MUTATE.out / .json  (Einstein 8 pi G -> 4 pi G)
kappa = 1/2 is FITTED; nothing here is adopted.
"""
import json
import os
import re
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
LINES = []


def out(s=""):
    LINES.append(str(s))
    print(s)


G, c, rho, hbar, L, kB, m, H, a = sp.symbols("G c rho hbar L k_B m H a", positive=True)
alpha_s, nu, Cc, alpha_R = sp.symbols("alpha_s nu C alpha_R", positive=True)
pi = sp.pi
EIN = 4 * pi if MUTATE else 8 * pi          # Einstein coupling (G_mu_nu = EIN G T_mu_nu / c^4)
HALF = sp.Rational(1, 2)
OMEGA_L = 0.6847                             # Planck 2018, end-of-chain footing conversion only


def kappa_of(a_R, rho_R):
    return sp.simplify(a_R / (c * sp.sqrt(G * rho_R)))


def H_of(rho_):                              # Friedmann, flat, the rule's own density
    return sp.sqrt(EIN * G * rho_ / 3)


def solve_rho(eq):
    s = sp.solve(eq, rho, dict=True)
    assert len(s) == 1, s
    return sp.simplify(s[0][rho])


rules = []


def add(rid, name, native, hbar_status, cls, options, a0z, dups, notes, independent=True, movers=None):
    rules.append(dict(id=rid, name=name, native=native, hbar=hbar_status, cls=cls, options=options,
                      a0z=a0z, dups=dups, notes=notes, independent=independent, mover=movers))


# ---------------- R01 black-hole bound, sphere, energy ----------------
M_BH = c**2 * L / (2 * G)                     # 2 G M / c^2 = L
rho01 = solve_rho(sp.Eq(sp.Rational(4, 3) * pi * L**3 * rho, M_BH))
k01 = kappa_of(c**2 / (2 * L), rho01)
add("R01", "black-hole bound on vacuum energy, sphere radius L, saturated; a = BH surface gravity c^2/(2L) = G M/L^2",
    "V", "CLASSICAL", "DETERMINATE", [("sphere, energy", k01, rho01, c**2 / (2 * L))],
    "FOLLOWS rho_DE (a ~ 1/L and rho ~ 1/L^2 whatever L does)",
    "K843 (Bekenstein vs S_BH -> J = 3/(8 pi), 1.447), K343 RR-24, K179 OR18, K131 KS05",
    "CKN keep O(1) loose; exact saturation is this lane's statement of it", movers=False)

# ---------------- R02 cube ----------------
s = sp.symbols("s", positive=True)
cube_opts = []
for lab, R_of_s in [("R = s/2 (inscribed sphere)", s / 2),
                    ("R = s sqrt3/2 (circumscribed = hoop in every orientation)", s * sp.sqrt(3) / 2),
                    ("R = s (side as size)", s)]:
    rho_c = solve_rho(sp.Eq(s**3 * rho, c**2 * R_of_s / (2 * G)))
    cube_opts.append((lab, kappa_of(c**2 / (2 * R_of_s), rho_c), rho_c, c**2 / (2 * R_of_s)))
add("R02", "black-hole bound, cube of side s, saturated; a = c^2/(2R)", "V", "CLASSICAL", "MENU", cube_opts,
    "FOLLOWS rho_DE", "K058 p52 (cube source, VOID), K382 RV-14, K389 RV-21 (cube stories)",
    "nothing in the bound fixes a cube; isotropy and the spherical Schwarzschild horizon select R01", movers=False)

# ---------------- R03-R05 holographic dark energy ----------------
rho_hde = 3 * Cc**2 * c**2 / (EIN * G * L**2)
rho_hde1 = rho_hde.subs(Cc, 1)
hde_opts = [("C = 1, a = c^2/(2L) (black-hole bound origin)", kappa_of(c**2 / (2 * L), rho_hde1), rho_hde1, c**2 / (2 * L)),
            ("C = 1, a = c^2/L (horizon surface gravity, de Sitter limit)", kappa_of(c**2 / L, rho_hde1), rho_hde1, c**2 / L)]
k_hde_C = kappa_of(c**2 / L, rho_hde)
for rid, hor, nat, a0z, dups in [
        ("R03", "Hubble horizon L = c/H", "T", "FOLLOWS H (rho_DE = 3 H^2/(8 pi G) = rho_total: Omega_DE = 1, w = 0 for the DE; excluded as a cosmology, Hsu 2004)",
         "K645 W4-09/E1 (TRADE, = CKN), K343, K131"),
        ("R04", "particle horizon", "V", "FOLLOWS the particle horizon (a0 ~ 1/R_p rises into the past); gives w > -1/3, no acceleration (Li 2004): excluded as a cosmology",
         "K645, K017 p14 (particle horizon, 0.55 cont, MISS)"),
        ("R05", "future event horizon", "V", "FOLLOWS rho_DE(z) of holographic DE (a ~ 1/R_h ~ sqrt(rho_DE)); w0 = -1/3 - 2 sqrt(Omega_DE)/(3C)",
         "K645, K416 RV-48 (event vs apparent horizon), K418 RV-50")]:
    add(rid, "holographic dark energy, " + hor + "; rho = 3 C^2 c^2/(8 pi G L^2)", nat, "HBAR CANCELS (M_P^2 L^-2 is classical: hbar c/(8 pi G) x (hbar c)^-1 per length^2)",
        "MENU", hde_opts, a0z, dups, "C is fitted in Li's fits (about 0.6-0.8); C = 1 only by saturation; with free C kappa^2 = 8 pi/(3 C^2): TRADE",
        movers=True)

# ---------------- R06 de Sitter-Unruh equality ----------------
H_L = H_of(rho)
T_U = hbar * a / (2 * pi * c * kB)
T_GH = hbar * H_L / (2 * pi * kB)
a06 = sp.solve(sp.Eq(T_U, T_GH), a)[0]
k06 = kappa_of(a06, rho)
add("R06", "de Sitter-Unruh: T_Unruh(a) = T_Gibbons-Hawking -> a = c H_L", "V",
    "HBAR CANCELS (" + str(sp.simplify(a06)) + ")", "DETERMINATE", [("a = c H_L", k06, rho, a06)],
    "FOLLOWS rho_DE (constant under Lambda)", "K455 RT-13 (2.894 odd), K093 N, K163 OR2, K361 RR-43",
    "campaign rules section 0: dS-Unruh never gives 1/2", movers=True)

# ---------------- R07 Milgrom 1999 ----------------
dT = hbar * (sp.sqrt(a**2 + c**2 * H_L**2) - c * H_L) / (2 * pi * c * kB)
ser = sp.series(dT, a, 0, 3).removeO()
# MOND-like inertia: dT ~ (hbar/(2 pi c kB)) a^2/(2 c H_L) = (hbar a/(2 pi c kB)) * a/a0  with a0 = 2 c H_L
a07 = sp.simplify((hbar * a / (2 * pi * c * kB)) * a / ser)
k07 = kappa_of(a07, rho)
add("R07", "Milgrom 1999 excess temperature T(a) - T(0) in de Sitter -> a0 = 2 c H_L", "V",
    "HBAR CANCELS (a0 = " + str(a07) + ")", "DETERMINATE", [("a0 = 2 c H_L", k07, rho, a07)],
    "FOLLOWS rho_DE (constant under Lambda)", "K324 RR-01, K171 OR10, K191 OP3 (5.79 odd)",
    "the one forced 1/2 in this family is the Taylor 1/2 of the temperature root; it lands on 2 c H_L", movers=True)

# ---------------- R08 Verlinde ----------------
H0sym = sp.symbols("H0", positive=True)
rho_tot = sp.symbols("rho_tot", positive=True)
k08_native = kappa_of(c * H_of(rho) / 6, rho)       # native-footing value either way
add("R08", "elastic / entropic dark medium: a_M = c H / 6 (Verlinde)", "T or V", "HBAR CANCELS (entropy ratios)",
    "MENU", [("H = H0 written (native T): kappa_alt exact", k08_native, rho, c * H_of(rho) / 6),
             ("H = H_L (de Sitter derivation, native V): kappa_can exact", k08_native, rho, c * H_of(rho) / 6)],
    "FOLLOWS H (H0 reading) or rho_DE (H_L reading)", "K038 p33 (0.482 odd, local term fails SPARC, K039 p34), K240 sol61-31, K106 Y, K380 RV-12, K165 OR4",
    "the two readings give the same closed form on different footings, so the canonical value is 0.4824 or 0.4824/sqrt(Omega_L)", movers=True)

# ---------------- R09 holographic equipartition ----------------
LP2 = hbar * G / c**3
N_sur = 4 * pi * c**2 / (H**2 * LP2)
V_H = sp.Rational(4, 3) * pi * (c / H)**3
T_H = hbar * H / (2 * pi * kB)
N_bulk = 2 * (2 * rho) * c**2 * V_H / (kB * T_H)      # abs(rho + 3p/c^2) = 2 rho for w = -1
rho09 = solve_rho(sp.Eq(N_sur, N_bulk))
fried = sp.simplify(rho09 - 3 * H**2 / (8 * pi * G))
a09 = c * H
k09 = kappa_of(a09, rho09)
add("R09", "holographic equipartition N_sur = N_bulk in de Sitter; a = horizon surface gravity c H", "V",
    "HBAR CANCELS", "DETERMINATE (but NOT INDEPENDENT)", [("N_sur = N_bulk, a = c H", k09, rho09, a09)],
    "FOLLOWS rho_DE in de Sitter", "K057 p51, K134 KS08, K380 RV-12, K412 RV-44, K366 RR-48",
    "equilibrium gives rho = " + str(rho09) + "; minus the 8 pi G Friedmann density = " + str(fried) +
    " -> it is Friedmann rewritten (the area entropy A/4 L_P^2 encodes 8 pi G)", independent=False, movers=False)

# ---------------- R10 CosMIn ----------------
add("R10", "cosmic information N_c = 4 pi: fixes Lambda L_P^2 ~ exp(-24 pi^2 mu)", "V",
    "CANNOT APPLY (hbar through L_P; the number needs the inflation and equality densities)", "NO NUMBER", [],
    "n/a", "none by name (new by name; no trial)",
    "it fixes the size of Lambda in Planck units, not a relation between rho_DE and an acceleration; the a0-Lambda relation would still come from another rule (R06 / R07 family)")

# ---------------- R11 everpresent Lambda ----------------
V4 = sp.symbols("V4", positive=True)
rho11 = solve_rho(sp.Eq(EIN * G * rho / c**2, alpha_s / sp.sqrt(V4)))
k11 = sp.simplify(kappa_of(c**2 / V4**sp.Rational(1, 4), rho11))
add("R11", "everpresent Lambda = alpha_s/sqrt(V4) (hbar cancels in Planck units)", "T", "HBAR CANCELS",
    "TRADE", [("a = c^2/V4^(1/4)", k11, rho11, c**2 / V4**sp.Rational(1, 4))],
    "FOLLOWS H on average, fluctuates in sign and size", "K651 W4-09/E7 (TRADE, kappa^2 = 8 pi/alpha_s)",
    "alpha_s is a random O(1) amplitude (about 0.01-0.02 in the 2004 simulations); no number", movers=True)

# ---------------- R12-R13, R16: no number ----------------
add("R12", "vacuum-energy sequestering Lambda = <T>/4 over the whole history", "T", "CLASSICAL", "NO NUMBER", [],
    "set by the whole past and future history (finite spacetime volume required; <T> -> 0 for eternal expansion)",
    "K206 KC2, K279 sol61-70, K303 sol61-94, K668 p63-C3",
    "fixes the residual Lambda only once the full history is given; no length that a0 shares")
add("R13", "unimodular gravity: Lambda an integration constant", "V", "CLASSICAL", "NO NUMBER", [],
    "CONSTANT (free)", "K594 XR20, K276 sol61-67", "by construction the value is free")
add("R16", "self-tuning vacuum variables (q-theory; Fab Four)", "V", "CLASSICAL (q-theory equilibrium)", "NO NUMBER", [],
    "residual ~ H^2/G with a model-dependent coefficient (FOLLOWS H)", "K237 sol61-28, K749, K296 sol61-87",
    "equilibrium vacuum energy is exactly zero; any residual coefficient is model-dependent")

# ---------------- R14 running vacuum ----------------
rho14 = 3 * nu * H**2 / (EIN * G)
k14 = kappa_of(c * H, rho14)
add("R14", "running vacuum rho = rho_0 + 3 nu (H^2 - H0^2)/(8 pi G); pure-H^2 limit", "T", "CLASSICAL", "TRADE",
    [("pure H^2, a = c H", k14, rho14, c * H)], "FOLLOWS H (pure-H^2 limit); otherwise rho_0 dominated (constant)",
    "K629 W4-05/V6", "nu (about 1e-3 in fits) and rho_0 free", movers=True)

# ---------------- R15 Zel'dovich ----------------
lam = hbar / (m * c)
rho15 = G * m**2 / lam**4 / c**2
k15 = kappa_of(c**2 / lam, rho15)
add("R15", "gravitational self-energy rho c^2 = G m^2/lambda^4, lambda = hbar/(m c); a = c^2/lambda", "V",
    "CANNOT APPLY (hbar survives: kappa = " + str(k15) + ")", "TRADE", [("a = c^2/lambda", k15, rho15, c**2 / lam)],
    "CONSTANT (m fixed)", "none by name (new by name; no trial)",
    "kappa = (m_Planck/m)^2, about 1e38-1e40 for hadron masses; m is free")

# ---------------- R17 Bekenstein ----------------
E17 = sp.Rational(4, 3) * pi * L**3 * rho * c**2
S_hor = kB * (4 * pi * L**2) / (4 * hbar * G / c**3)
rho17 = solve_rho(sp.Eq(S_hor, 2 * pi * kB * E17 * L / (hbar * c)))
k17 = kappa_of(c**2 / (2 * L), rho17)
add("R17", "Bekenstein bound saturated by the vacuum in a sphere of radius L (S = horizon area entropy)", "V",
    "HBAR CANCELS", "DETERMINATE", [("saturated, a = c^2/(2L)", k17, rho17, c**2 / (2 * L))],
    "FOLLOWS rho_DE", "K843 (Bekenstein vs S_BH, reduces to J = 3/(8 pi), 1.447)", "identical to R01", movers=False)

# ---------------- R18 Ricci dark energy ----------------
rho18 = 3 * alpha_R * (2 * H**2) / (EIN * G)       # de Sitter, dH/dt = 0
alpha_dS = sp.solve(sp.Eq(rho18, 3 * H**2 / (EIN * G)), alpha_R)[0]
k18 = kappa_of(c * H, rho18)
add("R18", "Ricci dark energy rho = 3 alpha (dH/dt + 2 H^2)/(8 pi G); a = c H", "T", "CLASSICAL", "TRADE",
    [("de Sitter, a = c H", k18, rho18, c * H)], "FOLLOWS H",
    "none by name (K289 sol61-80 is a Ricci portal, a different mechanism)",
    "alpha free; de Sitter self-consistency forces alpha = " + str(alpha_dS) + ", which is Friedmann (not independent)", movers=True)

# ---------------- R19 active (Komar) mass ----------------
rho19 = solve_rho(sp.Eq(sp.Rational(4, 3) * pi * L**3 * 2 * rho, M_BH))
k19 = kappa_of(c**2 / (2 * L), rho19)
add("R19", "black-hole bound on the vacuum's ACTIVE mass abs(rho + 3p/c^2) = 2 rho, sphere; a = c^2/(2L)", "V", "CLASSICAL",
    "DETERMINATE", [("sphere, active mass", k19, rho19, c**2 / (2 * L))], "FOLLOWS rho_DE",
    "value 2.05 appears only as a menu option in K057 p51 (a different mechanism); new as a determinate trial",
    "variant of R01; with R01 it is the energy-vs-active-mass reading of 'mass'", movers=False)

rules.sort(key=lambda r: r["id"])

# ================= report, kappa first (no measurement used yet) =================
out("KVR1 kvr1_rules.py" + ("  [MUTATE: Einstein coupling 8 pi G -> 4 pi G]" if MUTATE else ""))
out("kappa = 1/2 FITTED. Footings never pooled. Each rule: rho_R = A c^2/(G L^2), a_R = beta c^2/L, kappa = beta/sqrt(A).")
out("Footing conversion at the end only: kappa_alt = kappa_can * sqrt(Omega_L), Omega_L = %.4f (Planck 2018)." % OMEGA_L)
out()

SYMS = {G, c, rho, hbar, L, kB, s, H, V4}
results = []
fails = []
lam_, mu_, nu_ = sp.symbols("lam mu nuc", positive=True)


def pi_weight(k2):
    k2 = sp.nsimplify(k2)
    num, den = sp.fraction(sp.together(k2))
    w = sp.degree(sp.Poly(num, pi)) if num.has(pi) else 0
    w -= sp.degree(sp.Poly(den, pi)) if den.has(pi) else 0
    return w


for r in rules:
    out("== %s  %s" % (r["id"], r["name"]))
    out("   native density %s | hbar: %s | class: %s | independent: %s" % (r["native"], r["hbar"], r["cls"], r["independent"]))
    ropts = []
    for (lab, k, rho_R, a_R) in r["options"]:
        free = sorted(str(x) for x in k.free_symbols)
        A = sp.simplify(rho_R * G * L**2 / c**2) if rho_R.has(L) else None
        # C3 scaling test
        ks = sp.simplify(k.subs({G: lam_ * G, rho: mu_ * rho, c: nu_ * c}, simultaneous=True)) if not free else None
        if ks is not None and sp.simplify(ks - k) != 0:
            fails.append("C3 " + r["id"])
        kv = float(k) if not free else None
        native_is_T = r["native"].startswith("T")
        if kv is not None:
            if r["id"] == "R08" and "H_L" in lab:
                kcan, kalt = kv, kv * OMEGA_L**0.5
            elif r["id"] == "R08" or native_is_T:
                kalt, kcan = kv, kv / OMEGA_L**0.5
            else:
                kcan, kalt = kv, kv * OMEGA_L**0.5
            pw = pi_weight(k**2)
        else:
            kcan = kalt = None
            pw = None
        out("   option: %s" % lab)
        out("      kappa = %s %s" % (sp.nsimplify(k) if not free else k, "" if free else "= %.6f (native footing)" % kv))
        if A is not None and not free:
            out("      A = G rho L^2/c^2 = %s ; pi-weight of kappa^2 = %s ; kappa^2 = %s" % (A, pw, sp.nsimplify(k**2)))
        elif not free:
            out("      pi-weight of kappa^2 = %s ; kappa^2 = %s" % (pw, sp.nsimplify(k**2)))
        if free:
            out("      free symbols survive in kappa: %s -> %s" % (free, "CANNOT APPLY / TRADE"))
        else:
            out("      canonical %.6f | alt %.6f | exactly 1/2: %s | from 1/2: %+.2f %% (canonical)" %
                (kcan, kalt, sp.simplify(k - HALF) == 0, 100 * (kcan / 0.5 - 1)))
        ropts.append(dict(label=lab, kappa=str(k), kappa_native=kv, kappa_can=kcan, kappa_alt=kalt,
                          free_symbols=free, pi_weight=pw, exact_half=(not free) and sp.simplify(k - HALF) == 0))
    out("   a0(z): %s" % r["a0z"])
    out("   register duplicates: %s" % r["dups"])
    out("   note: %s" % r["notes"])
    out()
    rr = dict(r)
    rr["options"] = ropts
    results.append(rr)

# C5 known identity
J01 = sp.simplify(rho01 * G * L**2 / c**2)
c5 = (J01 == 3 / (8 * pi)) and sp.simplify(k01 - sp.sqrt(2 * pi / 3)) == 0
out("C5 R01 sphere: J = G rho L^2/c^2 = %s, kappa = %s ; matches K843 (3/(8 pi), sqrt(2 pi/3)): %s" % (J01, k01, c5))
if not c5:
    fails.append("C5")

# Statement search: what makes kappa = 1/2
out()
out("== The search for 1/2 (kappa = beta/sqrt(A); 1/2 <=> A = 4 beta^2)")
fsym = sp.symbols("f", positive=True)
k_cube_f = sp.simplify((HALF) / sp.sqrt(sp.Rational(1, 2) * fsym**3))
out("   cube with R = f s: kappa = %s ; kappa = 1/2 needs f^3 = %s (side = R/2^(1/3)): no natural cube reading" %
    (k_cube_f, sp.solve(sp.Eq(k_cube_f, HALF), fsym)[0]**3))
out("   R01: A = 3/(8 pi) = (sphere volume 4 pi/3)^-1 x (Schwarzschild 1/2); beta = 1/2 -> kappa = sqrt(2 pi/3); off by sqrt(8 pi/3)")
out("   R06: A = 3/(8 pi) (Friedmann 8 pi G/3); beta = 1 (de Sitter surface gravity c H, no 1/2) -> sqrt(8 pi/3); off by 2 sqrt(8 pi/3)")
out("   R07: as R06 with beta = 2 -> 2 sqrt(8 pi/3)")
out("   R08: as R06 with beta = 1/6 -> sqrt(8 pi/3)/6 = %.6f; off 1/2 by the factor sqrt(8 pi/3)/3 = %.6f" %
    (float(sp.sqrt(8 * pi / 3) / 6), float(sp.sqrt(8 * pi / 3) / 3)))
out("   R19: A = 3/(16 pi); beta = 1/2 -> sqrt(4 pi/3)")
out("   1/2 needs A = 1 with beta = 1/2: G rho l^2 = c^2 (no 4 pi/3, no 8 pi/3, no 2) and a0 = c^2/(2 l)")

# R05 second prediction (information): holographic DE with the event horizon, C = 1; Omega_L converts at the end
w0_hde = -1.0 / 3 - 2 * OMEGA_L**0.5 / 3
out()
out("== R05 second prediction (C = 1, flat, matter + holographic DE; information only)")
out("   w0 = -1/3 - 2 sqrt(Omega_DE)/3 = %.4f" % w0_hde)
# dOmega/dln a = Omega (1 - Omega) (1 + 2 sqrt(Omega)/C); integrate back to z = 2.5 with RK4
def dOm(Om):
    return Om * (1 - Om) * (1 + 2 * Om**0.5)
Om, x, nstep = OMEGA_L, 0.0, 20000
xend = -sp.log(3.5).evalf()
hstep = float(xend) / nstep
zs = {1.0: None, 1.5: None, 2.0: None, 2.5: None}
import math
for i in range(nstep):
    k1 = dOm(Om); k2 = dOm(Om + hstep * k1 / 2); k3 = dOm(Om + hstep * k2 / 2); k4 = dOm(Om + hstep * k3)
    Om += hstep * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    x += hstep
    zc = math.exp(-x) - 1
    for zz in zs:
        if zs[zz] is None and zc >= zz - 1e-9:
            # a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE0) = sqrt(Om/Om0 * (1+z)^3 (1-Om0)/(1-Om))
            zs[zz] = (Om / OMEGA_L * (1 + zc)**3 * (1 - OMEGA_L) / (1 - Om))**0.5
for zz in sorted(zs):
    out("   z = %.1f: a0(z)/a0(0) = %.3f (law under Lambda: 1.000; a0 ~ H(z) rival: %.3f)" %
        (zz, zs[zz], ((1 - OMEGA_L) * (1 + zz)**3 + OMEGA_L)**0.5))
out("   so R05 makes a0 RISE into the past (w > -1 throughout); the record's galaxy a0(z) cannot yet separate this (KAPPA_CLOSURE section 3)")

# ================= mutation control =================
expected_movers = {r["id"]: r["mover"] for r in rules if r["mover"] is not None}
base_file = os.path.join(HERE, "kvr1_rules.json")
mut_report = []
if MUTATE:
    if not os.path.exists(base_file):
        out("MUTATE: base run missing; run without --mutate first")
        sys.exit(2)
    base = {r["id"]: r for r in json.load(open(base_file))["rules"]}
    for r in results:
        if r["id"] not in expected_movers:
            continue
        b = base[r["id"]]["options"]
        for o, ob in zip(r["options"], b):
            if o["kappa_native"] is None:
                continue
            moved = abs(o["kappa_native"] - ob["kappa_native"]) > 1e-12
            ratio = o["kappa_native"] / ob["kappa_native"]
            ok = moved == expected_movers[r["id"]] and (not moved or abs(ratio - 2**-0.5) < 1e-12)
            mut_report.append((r["id"], o["label"], ob["kappa_native"], o["kappa_native"], expected_movers[r["id"]], ok))
            out("MUTATE %s %-55s base %.6f -> %.6f  expected to move: %s  %s" %
                (r["id"], o["label"][:55], ob["kappa_native"], o["kappa_native"], expected_movers[r["id"]], "PASS" if ok else "FAIL"))
            if not ok:
                fails.append("MUTATE " + r["id"])

# ================= C1 grep of own source (grading block excluded) =================
src = open(os.path.abspath(__file__)).read()
pre = src.split("# BEGIN GRADING " + "BLOCK")[0]
post = src.split("# END GRADING " + "BLOCK")[-1]
forbidden = [x.replace("_", "") for x in ["9.36_e-11", "9.3603_e-11", "1.13_e-10", "1.1312_e-10", "1.2_e-10", "0.5_51", "0.4_65", "0.4_17", "5.78_88"]]
hits = [f for f in forbidden if (f in pre or f in post)]
out()
out("C1 forbidden-constant grep outside the grading block: %s" % ("PASS (none)" if not hits else "FAIL " + str(hits)))
if hits:
    fails.append("C1")
out("C2 symbolic dependence printed per option above (free symbols -> CANNOT APPLY / TRADE)")
out("C3 scaling G, rho, c: %s" % ("PASS" if not [f for f in fails if f.startswith("C3")] else "FAIL"))
out("C4 pi-weight printed per determinate option")

# BEGIN GRADING BLOCK  (measurements read only here, after every kappa above is fixed)
MEAS = [  # name, footing, centre, sigma_lo, sigma_hi
    ("M1 distance-free 0.551+-0.043", "can", 0.551, 0.043, 0.043),
    ("M2 Tully-Fisher 0.465+-0.076", "can", 0.465, 0.076, 0.076),
    ("M3a CFG493 kappa_L 0.417+-0.095", "can", 0.417, 0.095, 0.095),
    ("M3b CFG493 kappa_crit 0.345+-0.078", "alt", 0.345, 0.078, 0.078),
    ("M4 MNRAS R1 0.450+-0.073", "can", 0.450, 0.073, 0.073),
    ("M5 KDR4 DR4 MW curve 0.580 [0.4675,0.7350]", "can", 0.580, 0.580 - 0.4675, 0.7350 - 0.580),
    ("M5 KDR4 DR4 MW curve 0.4825 [0.3875,0.6075]", "alt", 0.4825, 0.4825 - 0.3875, 0.6075 - 0.4825),
]
W_DATA = (0.227, 0.607)


def nsig(k, m_):
    _, _, cen, lo, hi = m_
    return (k - cen) / (hi if k > cen else lo)


out()
out("== Grading against the measurements (sigma on the matching footing; read after every kappa was fixed)")
near = []
for r in results:
    for o in r["options"]:
        if o["kappa_can"] is None:
            continue
        d = []
        for m_ in MEAS:
            k = o["kappa_can"] if m_[1] == "can" else o["kappa_alt"]
            d.append((m_[0], round(nsig(k, m_), 2)))
        o["sigma"] = d
        inW = W_DATA[0] <= o["kappa_can"] <= W_DATA[1]
        o["in_W_data"] = inW
        within2 = [x for x in d if abs(x[1]) <= 2]
        out("   %s %-48s can %.4f alt %.4f | in W_data %s | %s" % (r["id"], o["label"][:48], o["kappa_can"], o["kappa_alt"], inW,
                                                                    "; ".join("%s %+.2f" % (n.split()[0], v) for n, v in d)))
        if r["cls"] == "DETERMINATE" and r["independent"] and within2 and not o["exact_half"]:
            near.append((r["id"], o["label"], o["kappa_can"], o["kappa_alt"]))
# END GRADING BLOCK

found = [(r["id"], o["label"]) for r in results for o in r["options"]
         if r["cls"] == "DETERMINATE" and r["independent"] and o.get("exact_half") and not o["free_symbols"]]
# duplicate check for a found candidate is by the register column; none expected to need it
if found:
    word = "RULE FOUND (CANDIDATE, TO BE AUDITED)"
elif near:
    word = "NEAR MISS"
else:
    word = "NO INDEPENDENT RULE GIVES ONE HALF"
out()
det = [(r["id"], o["kappa_can"]) for r in results for o in r["options"] if r["cls"] == "DETERMINATE" and r["independent"]]
out("Independent determinate rules: %s" % ", ".join("%s %.4f" % x for x in det))
out("Nearest independent determinate value to 1/2: %s" % (min(det, key=lambda x: abs(x[1] - 0.5)),))
out("Exact 1/2 among independent determinate rules: %s ; within 2 sigma of a measurement: %s" % (found, near))

# ================= look-elsewhere =================
new_trials = [("R19", float(k19), "odd")]   # kappa^2 = 4 pi/3: pi-odd class     # R01/R17 duplicate K843 (mechanism and value), R06 K455, R07 K324; R09 not independent
p_data = {"flat": 0.2783, "simple": 0.2761}     # generator odd class (kappa_campaign_lee.out)
p_exact_simple = 0.0                            # odd class cannot reach 1/2 (K2)
E0_flat, E0_simple, P0_exact_simple, n0, obs0 = 16.43, 16.04, 0.2090, 60, 17
n_new = len(new_trials)
land_new = sum(1 for _, k, _ in new_trials if W_DATA[0] <= k <= W_DATA[1])
E_flat = E0_flat + n_new * p_data["flat"]
E_simple = E0_simple + n_new * p_data["simple"]
P_exact = 1 - (1 - P0_exact_simple) * (1 - p_exact_simple) ** n_new
obs = obs0 + land_new
z = (obs - E_flat) / E_flat**0.5
out()
out("== Look-elsewhere (campaign style)")
out("   new determinate trials: %d %s; new data-level landings: %d" % (n_new, [(t[0], round(t[1], 4)) for t in new_trials], land_new))
out("   determinate trials %d -> %d; observed data-level landings %d; expected %.2f (flat) / %.2f (simple); excess %+.2f Poisson sigma" %
    (n0, n0 + n_new, obs, E_flat, E_simple, z))
out("   P_LEE(exact, simple) %.4f -> %.4f" % (P0_exact_simple, P_exact))
out("   if R01 were also counted (K843 did not count it): trials %d, expected %.2f (flat), landings %d" %
    (n0 + n_new + 1, E_flat + p_data["flat"], obs))
out("   menus are never trials; this lane's menus with an option in W_data: %s" %
    [r["id"] for r in results if r["cls"] == "MENU" and any(o.get("in_W_data") for o in r["options"])])

out()
out("WORD: %s" % word)
out("checks failed: %s" % (fails if fails else "none"))
out("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")

json.dump(dict(mutate=MUTATE, einstein_coupling=str(EIN), omega_L=OMEGA_L, word=word, rules=results,
               near=near, found=found, fails=fails,
               lee=dict(new_trials=new_trials, trials=n0 + n_new, observed=obs, expected_flat=E_flat,
                        expected_simple=E_simple, P_exact_simple=P_exact)),
          open(os.path.join(HERE, "kvr1_rules%s.json" % TAG), "w"), indent=1, default=str)
open(os.path.join(HERE, "kvr1_rules%s.out" % TAG), "w").write("\n".join(LINES) + "\n")
sys.exit(1 if fails else 0)
