#!/usr/bin/env python3
"""QW8_SYNTHESIS — the derivation chain, exact checks S1-S13 and S15.

Assembles the record's eight links from its own committed objects. Every S-check is an
exact sympy identity or a reproduction of a record number from the record's own inputs.
Nothing is fitted, nothing is invented; a failed line is printed with both values.

Run:  python3 -B scripts/qw8syn_chain.py
 ->   qw8syn_chain.out  (the human-readable capture)
      qw8syn_chain_results.json (the structured record)

Sources (read-only, commit-pinned in SOURCES.md): astra_63_push/THEORY.md; QW5_ACTION_TERM;
QW5_CARRIER_STATIONARY; QW7D_G16_SHAPE; argon_push/AG4_law_from_action; QW8_LAMBDA_A0;
QW7D_EFE_BINARY; QW7D_K12_QSLOT; QW6_MASTER_CERT. No network. Footings never pooled.
"""
import json
import math
import os
import sys

sys.dont_write_bytecode = True
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))

OUT = []
RES = {"lane": "QW8_SYNTHESIS", "script": "scripts/qw8syn_chain.py", "checks": {}}


def say(s=""):
    OUT.append(s)
    print(s, flush=True)


def chk(cid, link, name, ok, detail="", numbers=None):
    RES["checks"][cid] = dict(link=link, name=name, ok=bool(ok), detail=detail,
                              numbers=numbers or {})
    say("  %-4s %-3s %-58s %s" % (cid, link, name, "PASS" if ok else "**FAIL**"))
    if detail:
        say("        " + detail)
    return ok


def zero(e):
    return sp.simplify(e) == 0


say("=" * 108)
say("QW8_SYNTHESIS — the derivation chain, exact checks (qwen_4_push wave 2026-12-12)")
say("repo root (relative to the lane): ../../../   |  no network  |  footings never pooled")
say("=" * 108)

# ---------------------------------------------------------------------------------
say("\n## L1 — the action and its Euler-Lagrange equation (S1-S3)")

# S1: W and its derivatives on both branches
p, q = sp.symbols("p q", positive=True)
Wp_pos = -p - sp.log(1 - p)          # W(p) at p > 0,  |p| = p
Wp_neg = -q - sp.log(1 - q)          # W(p) at p = -q < 0, |p| = q
r1 = sp.simplify(sp.diff(Wp_pos, p) - p / (1 - p))
r2 = sp.simplify(sp.diff(Wp_pos, p, 2) - 1 / (1 - p) ** 2)
r3 = sp.simplify(-sp.diff(Wp_neg, q) - (-q) / (1 - q))          # dW/dp at p=-q equals p/(1-|p|)
r4 = sp.simplify(sp.diff(Wp_neg, q, 2) - 1 / (1 - q) ** 2)      # d2W/dp2 = +d2W/dq2 at p=-q
chk("S1", "L1", "W' = p/(1-|p|), W'' = 1/(1-|p|)^2 on both branches",
    zero(r1) and zero(r2) and zero(r3) and zero(r4),
    "residuals %s %s %s %s (p>0: 2, p<0: 2)" % (r1, r2, r3, r4),
    dict(r_pos_w=r1, r_pos_ww=r2, r_neg_w=r3, r_neg_ww=r4))

# S2: the C-slot Euler-Lagrange equation
u, eta, Q, C, Cs, Css = sp.symbols("u eta Q C C_s C_ss", positive=True)
pexpr = (Q - C) / u ** 2
Wpp = -pexpr - sp.log(1 - pexpr)                     # p > 0 branch (record's |p|<1 domain)
L = Cs ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * Wpp
dLdCs = sp.diff(L, Cs)
EL = sp.diff(dLdCs, u) + Css / (eta ** 2 * u ** 2) - sp.diff(L, C)
target = Css / (eta ** 2 * u ** 2) - 2 * Cs / (eta ** 2 * u ** 3) + (Q - C) / (u ** 2 * (1 - pexpr))
r5 = sp.simplify(EL - target)
r6 = sp.simplify(eta ** 2 * u ** 2 * target - (Css - 2 * Cs / u + eta ** 2 * (Q - C) / (1 - pexpr)))
# negative branch: p = -q, W = -q - log(1-q);  W'(p) = q/(1-q) = |p|/(1-|p|)
m = sp.symbols("m", positive=True)
pexpr_n = -(Q - C) / u ** 2
msym = sp.symbols("msym", positive=True)
Wpn = -msym - sp.log(1 - msym)
Ln = Cs ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * Wpn.subs(msym, (C - Q) / u ** 2)
ELn = sp.diff(sp.diff(Ln, Cs), u) + Css / (eta ** 2 * u ** 2) - sp.diff(Ln, C)
targetn = Css / (eta ** 2 * u ** 2) - 2 * Cs / (eta ** 2 * u ** 3) + (Q - C) / (u ** 2 * (1 - (C - Q) / u ** 2))
r7 = sp.simplify(ELn - targetn)
chk("S2", "L1", "EL(C) = 0 <=> C_uu - 2 C_u/u + eta^2 (Q-C)/(1-|p|) = 0, both branches",
    zero(r5) and zero(r6) and zero(r7),
    "residuals %s %s %s ; the Q-slot force is dL/dQ = +W'(p)" % (r5, r6, r7),
    dict(r_pos=r5, r_scaled=r6, r_neg=r7))

# S3: the Q-slot table of QW7D_K12_QSLOT 2.2, recomputed from its own printed columns
CELLS = [
    # cell          u*          C(u*)      Q(u*)     printed p    printed W'     printed a_c/a0
    ("c|canonical", 5.813968, 2.702150, 2.752433, 1.488e-3, 1.489778e-3, -0.109522),
    ("m|canonical", 5.837722, 2.825542, 2.878023, 1.540e-3, 1.542355e-3, -0.112253),
    ("p|canonical", 5.787434, 2.572743, 2.620720, 1.432e-3, 1.434443e-3, -0.106665),
    ("c|alt", 6.433620, 2.903140, 2.957008, 1.301e-3, 1.303125e-3, -0.094296),
    ("m|alt", 6.451030, 2.992959, 3.048427, 1.333e-3, 1.334638e-3, -0.095946),
    ("p|alt", 6.415828, 2.815117, 2.867417, 1.271e-3, 1.272177e-3, -0.092682),
]
s3 = []
worst = 0.0
for (cell, uu, CC, QQ, pp, Wpr, acr) in CELLS:
    pc = (QQ - CC) / uu ** 2
    Wc = pc / (1 - abs(pc))
    T = 1 + QQ
    acc = Wc - T / uu ** 2
    e_p = abs(pc / pp - 1)
    e_W = abs(Wc / Wpr - 1)
    e_a = abs(acc / acr - 1)
    worst = max(worst, e_p, e_W, e_a)
    s3.append(dict(cell=cell, p=pc, Wp=Wc, ac_over_a0=acc, e_p=e_p, e_Wp=e_W, e_ac=e_a))
    say("        %-12s p %.6e (print %.4e)  W' %.6e (print %.6e)  a_c/a0 %+.6f (print %+.6f)"
        % (cell, pc, pp, Wc, Wpr, acc, acr))
chk("S3", "L1", "W'(p) = a_c/a0 + T/u^2 reproduces the six-cell table (printed precision)",
    worst <= 5.0e-4, "worst relative deviation %.2e vs the 5e-4 line (4-significant-digit p column; D1)" % worst,
    dict(worst=worst, cells=s3))

# ---------------------------------------------------------------------------------
say("\n## L2 — the carrier field equation (S4-S6)")

# S4: carrier-first inverse and the residual-zero identity
B = sp.symbols("B", positive=True)
Cv = sp.symbols("Cv", real=True)
p_inv_pos = B / (u ** 2 + B)
r8 = sp.simplify(u ** 2 * p_inv_pos / (1 - p_inv_pos) - B)
Bn = sp.symbols("Bn", positive=True)          # B < 0 branch, B = -Bn
p_inv_neg = -Bn / (u ** 2 + Bn)               # B(u^2 - B) = u^2 p with B = -Bn  =>  p = -Bn/(u^2+Bn)
r9 = sp.simplify(u ** 2 * p_inv_neg / (1 - Bn / (u ** 2 + Bn)) - (-Bn))   # |p| = Bn/(u^2+Bn)
# residual zero: arbitrary C, B := -(C_ss - 2 C_s/u)/eta^2, p = B/(u^2+|B|), Q = C + u^2 p
eta2, uu2, Cs2, Css2 = sp.symbols("eta2 uu2 Cs2 Css2", positive=True)
Bdef = -(Css2 - 2 * Cs2 / uu2) / eta2
pdef = Bdef / (uu2 + sp.Abs(Bdef))
Qdef = Cv + uu2 * pdef
R4 = Css2 - 2 * Cs2 / uu2 + eta2 * (Qdef - Cv) / (1 - sp.Abs(pdef))
r10 = sp.simplify(sp.simplify(R4.subs(sp.Abs(Bdef), Bdef)) if False else R4)
r10b = sp.simplify(eta2 * (uu2 * pdef) / (1 - sp.Abs(pdef)) - eta2 * Bdef)
chk("S4", "L2", "B = u^2 p/(1-|p|) => p = B/(u^2+|B|); any C gives R4 = 0 identically",
    zero(r8) and zero(r9) and zero(r10b),
    "inverse residuals %s, %s ; R4 = (C_ss-2C_s/u) + eta^2 u^2 p/(1-|p|) = 0 by B's definition (%s)"
    % (r8, r9, r10b),
    dict(r_pos=r8, r_neg=r9, r_resid=r10b))

# S5: the second variation
eps, k, ku = sp.symbols("eps k k_u", real=True)
Cc = sp.symbols("Cc", real=True)
pc = (Q - Cc) / u ** 2
Wc = -pc - sp.log(1 - pc)
Fc = ku ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * Wc
# exact second variation from the explicit expansion in eps
pce = (Q - Cc - eps * k) / u ** 2
We = -pce - sp.log(1 - pce)
Fe = (ku + eps * Css) ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * We   # k_u -> k_u + eps*k_u'
# simpler: F[C + eps k] with C_u -> C_u + eps k_u
pce = (Q - Cc - eps * k) / u ** 2
Fe = (Cs + eps * ku) ** 2 / (2 * eta ** 2 * u ** 2) + u ** 2 * We
d2 = sp.simplify(sp.diff(Fe, eps, 2))
target2 = ku ** 2 / (eta ** 2 * u ** 2) + k ** 2 / (u ** 2 * (1 - pce) ** 2)
r11 = sp.simplify(d2 - target2)
ps = sp.symbols("ps", positive=True)
Wsym = -ps - sp.log(1 - ps)
r12 = sp.simplify(1 / (1 - ps) ** 2 - sp.diff(Wsym, ps, 2))
chk("S5", "L2", "d^2F[k] = int[k_u^2/(eta^2 u^2) + W'' k^2/u^2]; W'' >= 1 > 0",
    zero(r11) and zero(r12), "residuals %s, %s (W'' = 1/(1-|p|)^2 >= 1 on |p| < 1)" % (r11, r12),
    dict(r_second=r11, r_ww=r12))

# S6: U3, no local 3D carrier equation
s = sp.symbols("s", positive=True)
Cfun = sp.Function("C")
Csf = sp.diff(Cfun(s), s)
Cssf = sp.diff(Cfun(s), s, 2)
lift = sp.simplify((1 / s ** 2) * sp.diff(s ** 2 * (Csf / (eta ** 2 * s ** 2)), s))
N5 = Cssf / (eta ** 2 * s ** 2) - 2 * Csf / (eta ** 2 * s ** 3)
r13 = sp.simplify(lift - Cssf / (eta ** 2 * s ** 2))
r14 = sp.simplify(N5 - lift + 2 * Csf / (eta ** 2 * s ** 3))   # the deficit IS -2 C_s/(eta^2 s^3)
deficit = sp.simplify(N5 - lift)
t = sp.symbols("t", positive=True)
Wpt = sp.Function("Wp")
I_s = sp.Integral(t ** 2 * Wpt(t), (t, 0, s))
Fflux = -I_s / s ** 2                              # F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'
lhs_flux = sp.simplify((1 / s ** 2) * sp.diff(s ** 2 * Fflux, s))
r15 = sp.simplify(lhs_flux + Wpt(s))
chk("S6", "L2", "U3: the volumetric lift = C_ss/(eta^2 s^2); deficit -2 C_s/(eta^2 s^3); non-local flux exact",
    zero(r13) and zero(r14) and zero(r15),
    "lift-C_ss residual %s ; (N5)-lift = %s ; deficit identity residual %s ; flux identity residual %s"
    % (r13, deficit, r14, r15),
    dict(r_lift=r13, deficit=sp.sstr(deficit), r_deficit=r14, r_flux=r15))

# ---------------------------------------------------------------------------------
say("\n## L3 — the law: the rest state of the frozen S2 action (S7-S9)")
gbar, a0s, nn = sp.symbols("gbar a0 n", positive=True)
g = gbar + u
rest = u ** 2 + nn * gbar * u - a0s * gbar            # u^2 + n gbar u = a0 gbar
gen = g ** 2 - (gbar ** 2 + a0s * gbar + (2 - nn) * gbar * u)
r16 = sp.simplify(gen - rest)                         # exact identity, no substitution needed
r17 = sp.simplify((g ** 2 - gbar * (g + a0s)) - rest.subs(nn, 1))
r18 = sp.simplify((gbar - g ** 2 / (g + a0s)) * (g + a0s) - (gbar * (g + a0s) - g ** 2))
r19 = sp.simplify((g ** 2 - gbar ** 2 - a0s * gbar) - rest.subs(nn, 2))
u1 = (sp.sqrt(gbar ** 2 + 4 * a0s * gbar) - gbar) / 2
u2 = -gbar + sp.sqrt(gbar ** 2 + a0s * gbar)
r20 = sp.simplify(u1 ** 2 + gbar * u1 - a0s * gbar)
r21 = sp.simplify(u2 ** 2 + 2 * gbar * u2 - a0s * gbar)
r22 = sp.simplify((u2 ** 2 + gbar * u2 - a0s * gbar).subs({gbar: 1, a0s: 1}))
chk("S7", "L3", "u^2+n gbar u = a0 gbar <=> g^2 = gbar^2 + a0 gbar + (2-n) gbar u; n=1 Form B; n=2 quadratic",
    zero(r16) and zero(r17) and zero(r18) and zero(r19) and zero(r20) and zero(r21)
    and r22 != 0 and sp.simplify(r22) != 0,
    "n=1 residuals %s %s %s ; n=2 residual %s ; roots %s %s ; n=2-not-canonical at gbar=a0=1: %s"
    % (r16, r17, r18, r19, r20, r21, r22),
    dict(r_general=r16, r_n1=r17, r_n1b=r18, r_n2=r19, r_u1=r20, r_u2=r21, r_n2_notcanon=sp.sstr(r22)))

# S8: PAPER49 anchors
x = sp.symbols("x", positive=True)
nu1 = sp.simplify(1 + (sp.sqrt(x ** 2 + 4 * x) - x) / (2 * x))
nu_1e4 = sp.simplify(nu1.subs(x, sp.Rational(1, 10000)))
val = float(nu_1e4)
G_SI = 6.674e-11
a0_AG4 = 9.3619e-11
MSUN = 1.98892e30
PC = 3.0856775814913673e16
sig1 = a0_AG4 / (math.pi * G_SI) / (MSUN / PC ** 2)
sig2 = sig1 / 2
chk("S8", "L3", "PAPER49 nu(1e-4 a0) = 100.50125; tether capacity 213.8 / 106.9 Msun/pc^2",
    abs(val - 100.50125) < 5e-6 and abs(sig1 - 213.8) < 0.05 and abs(sig2 - 106.9) < 0.05,
    "nu = %.8f ; Sigma_max(n=1) = %.4f, (n=2) = %.4f Msun/pc^2 at AG4's a0 = 9.3619e-11"
    % (val, sig1, sig2),
    dict(nu=val, sigma_n1=sig1, sigma_n2=sig2))

# S9: three distinct laws; the empirical formula is Form B
y = sp.symbols("y", positive=True)
nu_FormB = (1 + sp.sqrt(1 + 4 / y)) / 2
nu_n2 = sp.sqrt(1 + 1 / y)
nu_bal = (sp.sqrt(1 + 4 * y ** 2) - 1) / (2 * y)
v1, v2, v3 = (float(nu_FormB.subs(y, 1)), float(nu_n2.subs(y, 1)), float(nu_bal.subs(y, 1)))
# the SPARC fit formula 0.5 gb + sqrt(0.25 gb^2 + a0 gb) IS Form B's g_obs(g_bar)
gb, a0b = sp.symbols("gb a0b", positive=True)
fits = gb * sp.Rational(1, 2) + sp.sqrt(gb ** 2 * sp.Rational(1, 4) + a0b * gb)
r23 = sp.simplify((fits - gb * sp.Rational(1, 2)) ** 2 - (gb ** 2 + 4 * a0b * gb) / 4)
r24 = sp.simplify(sp.expand(fits ** 2 - gb * fits - a0b * gb))       # implicit Form B check
chk("S9", "L3", "three distinct laws at y=1 (1.618034 / 1.414214 / 0.618034); SPARC formula = Form B",
    abs(v1 - 1.618034) < 1e-6 and abs(v2 - 1.414214) < 1e-6 and abs(v3 - 0.618034) < 1e-6
    and zero(r23) and zero(r24),
    "nu_FormB %.6f, nu_n2 %.6f, nu_bal %.6f ; SPARC-formula residual %s ; implicit Form B residual %s"
    % (v1, v2, v3, r23, r24),
    dict(nu_FormB=v1, nu_n2=v2, nu_bal=v3, r_fit=r23, r_implicit=r24))

# S9b: the a2 bracket (QW8_LAMBDA_A0 B1/B6): a2_IL(n) = (n^2-5n+5)/4, excludes n=2
a2n = (nn ** 2 - 5 * nn + 5) / 4
a2_1 = sp.simplify(a2n.subs(nn, 1))
a2_2 = sp.simplify(a2n.subs(nn, 2))
root_lo = sp.simplify((5 - sp.sqrt(5)) / 2)
r34 = sp.simplify(a2n.subs(nn, root_lo))
chk("S9b", "L3", "a2_IL(n) = (n^2-5n+5)/4: Form B (n=1) = +1/4, the n=2 line = -1/4 (excluded), bracket n < 1.381966",
    a2_1 == sp.Rational(1, 4) and a2_2 == sp.Rational(-1, 4) and zero(r34),
    "a2(1) = %s ; a2(2) = %s ; a2((5-sqrt5)/2) = %s ; the bracket's root = %.6f"
    % (a2_1, a2_2, r34, float(root_lo)),
    dict(a2_n1=str(a2_1), a2_n2=str(a2_2), root=float(root_lo)))

# ---------------------------------------------------------------------------------
say("\n## L4 — a0: the scaling theorem and the coefficient (S10-S12)")

# S10: the dimensional nullspace
Gm, rho, c, a0 = sp.symbols("G rho c a0", positive=True)
M = sp.Matrix([[3, -3, 1, 1], [-1, 1, 0, 0], [-2, 0, -1, -2]])   # rows: m, kg, s exponents
ns = M.nullspace()
dim = len(ns)
gen = ns[0] if dim == 1 else None
ref = sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), 1, -1])
prop = bool(dim == 1 and gen is not None and
            sp.simplify(gen[0] / ref[0] - gen[1] / ref[1]) == 0 and
            sp.simplify(gen[0] / ref[0] - gen[2] / ref[2]) == 0 and
            sp.simplify(gen[0] / ref[0] - gen[3] / ref[3]) == 0)
chk("S10", "L4", "exponent nullspace of {G, rho, c, a0}: dim 1, generator (1/2,1/2,1,-1)",
    prop, "dim = %d, generator %s (proportional to (1/2,1/2,1,-1)); M*v = %s"
    % (dim, [sp.sstr(t) for t in gen] if gen else "None", sp.sstr(list(M * gen)) if gen else "None"),
    dict(dim=dim, generator=[sp.sstr(g) for g in gen] if gen else []))

# S11: kappa = q Z/2 and the census
Z = 2 * sp.sqrt(sp.Rational(8, 3) * sp.pi)
Zf = float(Z)
kap = qb = sp.symbols("q", positive=True)
kappa_expr = sp.simplify(qb * c * sp.sqrt(Gm * rho) - qb * c * sp.Symbol("H") * sp.sqrt(sp.Rational(3, 8) / sp.pi)
                         * sp.sqrt(Gm * rho)) if False else None
# a0 = q c H  and  a0 = kappa c sqrt(G rho)  with  H^2 = 8 pi G rho / 3
Hs = sp.sqrt(8 * sp.pi * Gm * rho / 3)
kap_of_q = sp.simplify(qb * c * Hs / (c * sp.sqrt(Gm * rho)))
r25 = sp.simplify(kap_of_q - qb * sp.sqrt(8 * sp.pi / 3))
CENS = [("energy matching in the 8pi convention", sp.Rational(1), Zf / 2),
        ("a0 = c sqrt(G rho)", sp.Rational(1), Zf / 2),
        ("Unruh-DeWitt alone (a0 = cH)", sp.Rational(1), Zf / 2),
        ("dS-Unruh balance (a0 = 2cH)", sp.Integer(2), Zf),
        ("reduced GH (a0 = cH/(2pi))", 1 / (2 * sp.pi), Zf / (4 * sp.pi))]
n_half = sum(1 for (_, qv, kv) in CENS if abs(float(kv) - 0.5) < 1e-12)
closest = min(abs(float(kv) / 0.5 - 1) for (_, _, kv) in CENS)
q_req = float(1 / Z)
chk("S11", "L4", "kappa = q Z/2; census of 5 has 0 entries = 1/2; closest 7.868%; q_req = 1/Z",
    zero(r25) and n_half == 0 and abs(closest - 0.07868) < 5e-4 and abs(q_req - 0.172747) < 5e-7,
    "kappa = q*Z/2 residual %s ; Z = %.9f ; entries = 1/2: %d ; closest %.4f%% ; q_req = %.12f"
    % (r25, Zf, n_half, 100 * closest, q_req),
    dict(Z=Zf, n_half=n_half, closest=closest, q_req=q_req,
         census=[(nm, float(qv), float(kv)) for (nm, qv, kv) in CENS]))

# S12: the dS-Unruh balance
gg, HH, cc = sp.symbols("g H c", positive=True)
geff = sp.sqrt(gg ** 2 + cc ** 2 * HH ** 2) - cc * HH
ser = sp.series(geff, gg, 0, 3).removeO()
r26 = sp.simplify(ser - gg ** 2 / (2 * cc * HH))
a0q = 2 * cc * HH
# the record's identity: g_obs^2 - g_bar^2 = a0 g_bar with (g_obs, g_bar) = (g, g_eff)
gbex = (sp.sqrt(4 * gg ** 2 + a0q ** 2) - a0q) / 2
r27 = sp.simplify(geff - gbex)
r28 = sp.simplify(gg ** 2 - geff ** 2 - a0q * geff)
# mu_du = geff/g equals Milgrom's mu_hat(y) at y = g/a0, a0 = 2cH
yy = sp.symbols("yy", positive=True)
mu_du = sp.simplify((sp.sqrt((2 * yy) ** 2 + 1) - 1) / (2 * yy))
mu_hat = sp.sqrt(1 + (2 * yy) ** (-2)) - (2 * yy) ** (-1)
r29 = sp.simplify(mu_du - mu_hat)
# and the same function is the n=2 capacity member: mu = x/nu_2(x)
nu2 = sp.sqrt(1 + 1 / x)
yy2 = sp.simplify((nu2 * x) ** 2)
r30a = sp.simplify((1 + 4 * yy2) - (2 * x + 1) ** 2)      # exact square: sqrt(1+4x(x+1)) = 2x+1
mu_n2 = sp.simplify(x / sp.sqrt(yy2))
cand = sp.simplify((2 * x + 1 - 1) / (2 * sp.sqrt(yy2)))  # using the exact square
r30 = sp.simplify(mu_n2 - cand)
chk("S12", "L4", "balance: deep limit g^2/(2cH), q = 2 exactly; law = g_obs^2-g_bar^2 = a0 g_bar; mu = nu_2",
    zero(r26) and zero(r27) and zero(r28) and zero(r29) and zero(r30) and zero(r30a),
    "series residual %s ; gbar root residual %s ; law residual %s ; mu_hat %s ; n2 member %s ; exact square %s"
    % (r26, r27, r28, r29, r30, r30a),
    dict(r_series=r26, r_root=r27, r_law=r28, r_muhat=r29, r_n2=r30, r_square=r30a, q=2))

# ---------------------------------------------------------------------------------
say("\n## L5 — the lensing / EFE saturated tensor (S13)")

# the exact linearized operator: A_ij = d(mu g_i)/d g_j = mu_e (delta_ij + L0 ghat_i ghat_j)
xe = sp.symbols("x_e", positive=True)
mu_k = xe / (1 + xe)
L0 = sp.simplify(xe * sp.diff(sp.log(mu_k), xe))
r31 = sp.simplify(L0 - 1 / (1 + xe))
# A_ij = d(mu g_i)/d g_j = mu delta_ij + (mu'/R) g_i g_j = mu (delta_ij + L0 ghat_i ghat_j)
g1, g2 = sp.symbols("g1 g2", real=True)
Rg = sp.sqrt(g1 ** 2 + g2 ** 2)
mu_ker = Rg / (1 + Rg)
dmu = 1 / (1 + Rg) ** 2
Araw = sp.Matrix([[sp.diff(mu_ker * g1, g1), sp.diff(mu_ker * g1, g2)],
                  [sp.diff(mu_ker * g2, g1), sp.diff(mu_ker * g2, g2)]])
Aref = mu_ker * sp.eye(2) + dmu * sp.Matrix(
    [[g1 * g1 / Rg, g1 * g2 / Rg], [g1 * g2 / Rg, g2 * g2 / Rg]])
r32 = sp.simplify(Araw - Aref)
r32_zero = all(sp.simplify(e) == 0 for e in r32)
chk("S13a", "L5", "L0 = dln(mu)/dln(x) = 1/(1+x); A_ij = mu_e (delta_ij + L0 ghat_i ghat_j)",
    zero(r31) and r32_zero, "L0 residual %s ; operator residual %s" % (r31, r32),
    dict(r_L0=r31, r_op=sp.sstr(r32)))

# the record's two eigenvalues and the six numbers, both footings
FOOT = {"canonical": (1.900000, [1.1614, 1.1814]), "alt": (1.572185, [1.1917, 1.2267])}
S13 = {}
for f, (xev, band) in FOOT.items():
    nue = float(1 / (xev / (1 + xev)))
    L0v = 1 / (1 + xev)
    bpar = nue
    bperp = nue / math.sqrt(1 + L0v)
    Rpar = bpar - 1
    Rperp = bperp - 1
    # candidate compositions for the report's gamma_v
    c39 = math.cos(math.radians(39.23)) ** 2
    cands = {
        "f1_(5/9)Rpar+(4/9)Rperp": (5 / 9) * Rpar + (4 / 9) * Rperp,
        "f2_(4/9)Rpar+(5/9)Rperp": (4 / 9) * Rpar + (5 / 9) * Rperp,
        "f3_interp_cos2_to_Rpar": (5 / 9) * (Rperp + (Rpar - Rperp) * c39) + (4 / 9) * Rpar,
        "f4_interp_sin2_to_Rpar": (5 / 9) * (Rperp + (Rpar - Rperp) * (1 - c39)) + (4 / 9) * Rpar,
        "f5_interp_cos2_to_Rperp": (5 / 9) * (Rperp + (Rpar - Rperp) * c39) + (4 / 9) * Rperp,
        "f6_mean": (Rpar + Rperp) / 2,
    }
    gv = {k: math.sqrt(1 + v) for k, v in cands.items()}
    S13[f] = dict(x_e=xev, nu_e=nue, L0=L0v, B_par=bpar, B_perp=bperp,
                  R_par=Rpar, R_perp=Rperp, cos2_39=c39, candidates=cands, gamma_candidates=gv,
                  band=band)
    say("        [%s] x_e %.6f  nu_e %.6f  L0 %.6f  B_par %.6f  B_perp %.6f" % (f, xev, nue, L0v, bpar, bperp))
    for k in cands:
        say("            %-28s R_avg %+.6f  gamma_v %.6f  in band %s"
            % (k, cands[k], gv[k], band[0] <= gv[k] <= band[1]))
# the six record numbers
ok_nums = (abs(S13["canonical"]["nu_e"] - 1.526316) < 1e-5 and
           abs(S13["canonical"]["B_perp"] - 1.316167) < 1e-5 and
           abs(S13["alt"]["nu_e"] - 1.636057) < 1e-5 and
           abs(S13["alt"]["B_perp"] - 1.388296) < 1e-5)
chk("S13b", "L5", "the tensor numbers (1.526316 / 1.316167 ; 1.636057 / 1.388296) reproduce",
    ok_nums, "canonical %.6f / %.6f ; alt %.6f / %.6f"
    % (S13["canonical"]["nu_e"], S13["canonical"]["B_perp"], S13["alt"]["nu_e"], S13["alt"]["B_perp"]),
    dict(canonical=S13["canonical"], alt=S13["alt"]))

# the composite gamma_v of the record's REPORT 5: 1.174696 / 1.209105
REPORT_GV = {"canonical": 1.174696, "alt": 1.209105}
hit = {}
for f in FOOT:
    hit[f] = {k: abs(S13[f]["gamma_candidates"][k] - REPORT_GV[f]) for k in S13[f]["gamma_candidates"]}
best = {f: min(hit[f], key=hit[f].get) for f in FOOT}
# the weight each footing would need for a fixed angular interpolation to reproduce the report
implied = {}
for f in FOOT:
    Rpar, Rperp = S13[f]["R_par"], S13[f]["R_perp"]
    # R_avg = (5/9)(Rperp + (Rpar-Rperp)w) + (4/9)Rperp  = report R_avg
    Rrep = REPORT_GV[f] ** 2 - 1
    implied[f] = ((Rrep - Rperp) * 9 / 5) / (Rpar - Rperp)
    say("        [%s] report gamma_v %.6f => R_avg %.6f ; implied angular weight w = %.4f"
        % (f, REPORT_GV[f], Rrep, implied[f]))
chk("S13c", "L5", "the report's composite gamma_v 1.174696/1.209105 from the record's own tensor",
    all(hit[f][best[f]] < 1e-5 for f in FOOT),
    "closest candidate per footing: %s (|d| %.3e) / %s (|d| %.3e); a SINGLE angular weight "
    "w = %.4f (canonical) / %.4f (alt) would reproduce the pair, but w is neither cos^2(39.23) = 0.600 "
    "nor sin^2 = 0.400, and the committed script prints gamma_v_inf = 0.00000 (qw7d_efe_binary.out L122/L132)"
    % (best["canonical"], hit["canonical"][best["canonical"]], best["alt"], hit["alt"][best["alt"]],
       implied["canonical"], implied["alt"]),
    dict(hit=hit, best=best, implied_weight=implied, report=REPORT_GV))

# ---------------------------------------------------------------------------------
say("\n## L7 — the certificate (S15)")

CERT = os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean")
K12 = os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean")
cert_src = open(CERT).read()
k12_src = open(K12).read()
import re
conj = re.findall(r"^    -- C(\d+):", cert_src, re.M)
prem = {k: (k in cert_src) for k in ["(Lam kappa share : ℝ)", "(hLam : 0 < Lam)",
                                   "(hkappa : kappa = 1 / 2)", "(hshare : share = 5.41)",
                                   "(hC1Slice : QW5ShortTime.MethodOfLines",
                                   "(hSymmetriser : SymmetriserExists)",
                                   "(hStationary : StationaryMember"]}
n_prem = (3 if prem["(Lam kappa share : ℝ)"] else 0) + sum(1 for k in list(prem)[1:] if prem[k])
k12 = {k: (k in k12_src) for k in ["k1Rec = 1", "k2Rec = 1 / 8", "Hrec = Matrix.diagonal ![(1 : ℚ), 8]",
                                   "Hrec_ne_one"]}
chk("S15", "L7", "certificate: 25 conjuncts, 9 premises; K12 k1=1, k2=1/8, H=diag(1,8)!=I",
    len(conj) == 25 and n_prem == 9 and all(k12.values()),
    "conjuncts %d/25; premises %d/9 %s; K12 %s" % (len(conj), n_prem, prem, k12),
    dict(conjuncts=len(conj), premises=n_prem, premise_names=prem, k12=k12))

# the certificate's dead premise, exactly: V3 = 0 (p = 0) + MemberBalance => C = -1
p0 = sp.symbols("p0", real=True)
bal = sp.simplify((1 + Cv) - u ** 2 * p0 * sp.Abs(p0) / (1 - sp.Abs(p0)))   # MemberBalance algebra
bal_p0 = sp.simplify(bal.subs(p0, 0))
r33 = sp.simplify(bal_p0 - (1 + Cv))
chk("S15b", "L7", "qslot + balance force C = -1 (the only exact member is the void)",
    zero(r33), "MemberBalance at p = 0 reads 0 = 1 + C (%s), so C = -1 identically; T = 1+Q = 0" % r33,
    dict(r_void=r33))

# ---------------------------------------------------------------------------------
say("\n## summary")
npass = sum(1 for c in RES["checks"].values() if c["ok"])
ntot = len(RES["checks"])
say("  checks: %d/%d PASS" % (npass, ntot))
fails = [k for k, c in RES["checks"].items() if not c["ok"]]
if fails:
    say("  FAILED: %s (each is a deliverable, printed with both values above)" % ", ".join(fails))
RES["summary"] = dict(pass_=npass, total=ntot, failed=fails)
RES["termination"] = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
                      "adopts nothing; changes no gate word.")

with open(os.path.join(LANE, "qw8syn_chain.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n\n" + RES["termination"] + "\n")
with open(os.path.join(LANE, "qw8syn_chain_results.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
    fh.write("\n")
say("\nwrote qw8syn_chain.out and qw8syn_chain_results.json")
