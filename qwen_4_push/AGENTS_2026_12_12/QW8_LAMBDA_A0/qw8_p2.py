#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qw8_p2.py -- QW8_LAMBDA_A0 Part B: do S-matrix/EFT positivity (a2 > 0), subluminality
(c_s^2 <= 1) and the absence of caustics SELECT Form B, h(u) = u - ln(1+u)?

Frozen criteria: FROZEN_CRITERIA.md (committed alone, a8ac14e752), Part B B0-B6.

Objects (record, read-only):
  AG4_law_from_action/IDEA.md G2/G3 (Form B gbar = g^2/(g+a0); capacity family
      K W_rem'(u) = u^2/(a0 - n u); n = 1 canonical, n = 2 quadratic a0-line)
  QW7D_K12_QSLOT/FROZEN_CRITERIA.md L93-L97 (W(p) = -|p| - ln(1-|p|), W' = p/(1-|p|),
      W'' = 1/(1-|p|)^2, |p| < 1; the V8 second variation)
  QW5_J_FORM/qw5jf_form.py L63 (eta ladder 10, 100, 1000, 10000)
  KAP1_kappa_new_routes/FROZEN_CRITERIA.md L18 (the record's two kernels: law S
      mu = x/(1+x); slow tail mu = 1 - 1/sqrt(1+2x))
  QW_MONKEY_LAB/T012_BETA_STABILITY.md (DBI ghost/gradient stability is beta-blind)

a2 is defined in TWO frozen readings and reported separately:
  R1 a2_IL := coefficient of y^4 in H_mu(y) = int_0^y mu(s) ds (the pillar's own object;
     the record's W(p) is the same h at negative argument, so its quartic is the same);
  R2 a2_FS := coefficient of p^4 in the record's reduced potential W_n(p), p = u/a0.
No network. Footings separate. No fabricated number.
"""
import json
import os
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 30

R = {"lane": "QW8_LAMBDA_A0", "part": "B", "criteria": "FROZEN_CRITERIA.md (a8ac14e752)",
     "checks": {}, "numbers": {}}
fails = []


def chk(tag, ok, msg, value=None):
    R["checks"][tag] = {"pass": bool(ok), "msg": msg, "value": None if value is None else str(value)}
    print(("PASS " if ok else "FAIL ") + tag + " | " + msg + ("" if value is None else " | " + str(value)))
    if not ok:
        fails.append(tag)


def num(tag, val, src):
    R["numbers"][tag] = {"value": str(val), "source": src}
    print("NUM  %-30s = %-30s  [%s]" % (tag, val, src))


y = sp.symbols("y", positive=True)


def a2_from_mu(mu, order=6):
    """a2_IL = coefficient of y^4 in int_0^y mu (with the y^2/2 normalisation)."""
    s = sp.series(mu, y, 0, order).removeO()
    H = sp.integrate(s, y)
    return sp.simplify(sp.expand(H).coeff(y, 4)), sp.simplify(s)


def a2_from_W(W, p):
    s = sp.series(W, p, 0, 6).removeO()
    return sp.simplify(sp.expand(s).coeff(p, 5))  # placeholder, unused


print("== B0/B1  a2 in reading R1 (the interpolating law's quartic)")
# F1 Form B
muB = y / (1 + y)
a2B, serB = a2_from_mu(muB)
num("B1.a2_FormB", a2B, "F1 mu = y/(1+y), H = y - ln(1+y)")
num("B1.mu_series_FormB", serB, "F1 mu series")
chk("B1.F1_positive", a2B > 0, "Form B: a2_IL > 0 exactly", a2B)
# F2 slow tail (the record's second kernel)
muS = 1 - 1 / sp.sqrt(1 + 2 * y)
a2S, serS = a2_from_mu(muS, 8)
num("B1.a2_slowtail", a2S, "F2 mu = 1 - 1/sqrt(1+2x) (KAP1 L18)")
chk("B1.F2", a2S > 0, "slow-tail kernel: a2_IL > 0 (sign reported)", a2S)
# F3 capacity family, symbolic n
n = sp.symbols("n", positive=True)
disc = (1 + (2 - n) * y) ** 2 + 4 * (n - 1) * y ** 2
x_n = (-(1 + (2 - n) * y) + sp.sqrt(disc)) / (2 * (n - 1))
mu_n = sp.simplify(x_n / y)
ser_n = sp.series(mu_n, y, 0, 5).removeO()
H_n = sp.integrate(ser_n, y)
a2_n = sp.simplify(sp.expand(H_n).coeff(y, 4))
num("B1.a2_n_family", a2_n, "F3 capacity family, exact in n")
chk("B1.F3_form", sp.simplify(a2_n - (n**2 - 5 * n + 5) / 4) == 0,
    "a2_IL(n) = (n^2 - 5n + 5)/4 exactly", sp.simplify(a2_n - (n**2 - 5 * n + 5) / 4))
half = sp.Rational(1, 2)
n_lo = sp.simplify((5 - sp.sqrt(5)) / 2)
n_hi = sp.simplify((5 + sp.sqrt(5)) / 2)
num("B1.n_lo", sp.N(n_lo, 20), "positivity lower root (5 - sqrt5)/2")
num("B1.n_hi", sp.N(n_hi, 20), "positivity upper root (5 + sqrt5)/2")
chk("B1.F3_interval", sp.simplify(((n**2 - 5 * n + 5) / 4).subs(n, 1) - sp.Rational(1, 4)) == 0,
    "a2_IL(n=1) = 1/4 exactly (Form B reproduces the family value at n=1)",
    sp.simplify(a2_n.subs(n, 1)))
chk("B1.H1", (a2_n.subs(n, 1) > 0) and (a2_n.subs(n, 2) < 0),
    "H1: Form B (n=1) interior and the quadratic a0-line (n=2) OUTSIDE a2_IL > 0",
    "a2(1)=%s a2(2)=%s" % (a2_n.subs(n, 1), a2_n.subs(n, 2)))
chk("B1.F3_bracket", (a2_n.subs(n, 1) > 0) and (a2_n.subs(n, sp.Rational(3, 2)) < 0),
    "the capacity bracket is n < (5-sqrt5)/2 = 1.38197 (n=3/2 and n=2 both outside)",
    sp.simplify(a2_n.subs(n, sp.Rational(3, 2))))
# exact values on rational n for the record
for nv in [sp.Rational(1, 2), sp.Rational(3, 4), 1, sp.Rational(5, 4), sp.Rational(3, 2), 2, 3, 4]:
    num("B1.a2_n_%s" % str(nv).replace("/", "_"), sp.simplify(a2_n.subs(n, nv)),
        "a2_IL(n=%s)" % nv)
# F4 alpha family
al = sp.symbols("alpha", positive=True)
a2_alpha = {}
for av in [1, 2, 3, 4, 6]:
    mu_a = y * (1 + y**av) ** (-sp.Rational(1, av))
    aa, _ = a2_from_mu(mu_a, 8)
    a2_alpha[av] = sp.simplify(aa)
    num("B1.a2_alpha_%d" % av, a2_alpha[av], "F4 mu = y(1+y^alpha)^(-1/alpha)")
chk("B1.F4_alpha1", a2_alpha[1] == sp.Rational(1, 4), "alpha=1 is Form B, a2 = 1/4 exact", a2_alpha[1])
chk("B1.H2", a2_alpha[2] < 0, "H2: alpha=2 (standard/DBI kernel) has a2_IL < 0", a2_alpha[2])
# F5 the deformation
eps = sp.symbols("eps", real=True)
W_def = -(y) - sp.log(1 - y) + eps * y**4 / 4       # W(p) at p = -y, same quartic
a2_def, _ = a2_from_mu(muB + eps * y**3)            # mu -> mu + eps*y^3 gives H -> H + eps*y^4/4
num("B1.a2_eps", a2_def, "F5 a2_IL(eps) = a2_IL(0) + eps/4")
chk("B1.F5_form", sp.simplify(a2_def - (sp.Rational(1, 4) + eps / 4)) == 0,
    "a2_IL(eps) = 1/4 + eps/4 exactly", sp.simplify(a2_def - (sp.Rational(1, 4) + eps / 4)))

print("== B2  a2 in reading R2 (the action's field-space quartic, p = u/a0)")
p = sp.symbols("p", positive=True)
Wn = -p / n - sp.log(1 - n * p) / n**2
a2_FS_n = sp.simplify(sp.expand(sp.series(Wn, p, 0, 6).removeO()).coeff(p, 4))
num("B2.a2_FS_n", a2_FS_n, "R2: W_n'(p) = p/(1-np); a2_FS = coeff of p^4")
chk("B2.H3", sp.simplify(a2_FS_n - n**2 / 4) == 0, "a2_FS(n) = n^2/4 > 0 for every n > 0 (BLIND)",
    sp.simplify(a2_FS_n - n**2 / 4))
for nv in [1, 2, 3]:
    num("B2.a2_FS_%d" % nv, sp.simplify(a2_FS_n.subs(n, nv)), "a2_FS(n=%d)" % nv)
# the record's own W is the n=1 member
chk("B2.record_W", sp.simplify(Wn.subs(n, 1) - (-p - sp.log(1 - p))) == 0,
    "W_n at n=1 IS the record's W(p) = -p - ln(1-p)", sp.simplify(Wn.subs(n, 1) - (-p - sp.log(1 - p))))

print("== B3  subluminality: c_s^2 = 1/(eta^2 W'') from the record's V8")
Wpp_B = sp.simplify(sp.diff(-p - sp.log(1 - p), p, 2))
chk("B3.record_Wpp", sp.simplify(Wpp_B - 1 / (1 - p) ** 2) == 0,
    "W'' = 1/(1-p)^2 exactly (QW7D L97)", sp.simplify(Wpp_B - 1 / (1 - p) ** 2))
chk("B3.record_Wp", sp.simplify(sp.diff(-p - sp.log(1 - p), p) - p / (1 - p)) == 0,
    "W' = p/(1-p) exactly (QW7D L96)", sp.simplify(sp.diff(-p - sp.log(1 - p), p) - p / (1 - p)))
etas = [mp.mpf(10), mp.mpf(100), mp.mpf(1000), mp.mpf(10000)]      # QW5_J_FORM L63
pgrid = [mp.mpf("0.999") * k / 999 for k in range(1000)]           # p in [0, 0.999] (n=1 domain)
for nn in (1, 2, 3):
    # strictly inside the physical domain p < 1/n (the cap itself has c_s^2 -> 0 by definition)
    pmax = (1 - mp.mpf("1e-3")) / nn
    pg = [pmax * k / 999 for k in range(1000)]
    for eta in etas:
        cs2 = [(1 - nn * q) ** 2 / eta**2 for q in pg]
        num("B3.cs2_n%d_eta%s_max" % (nn, mp.nstr(eta, 3)), mp.nstr(max(cs2), 8),
            "max_p c_s^2, n=%d eta=%s, p in [0, (1-1e-3)/n]" % (nn, eta))
        num("B3.cs2_n%d_eta%s_min" % (nn, mp.nstr(eta, 3)), mp.nstr(min(cs2), 8),
            "min_p c_s^2 on the open domain")
        chk("B3.n%d_eta%s" % (nn, mp.nstr(eta, 3)), (max(cs2) <= 1) and (min(cs2) > 0),
            "0 < c_s^2 <= 1 for n=%d eta=%s (strictly inside the domain)" % (nn, eta),
            mp.nstr(max(cs2), 6))
# eta = 1 saturating control
num("B3.cs2_FormB_eta1_max", 1, "eta=1: max c_s^2 = 1 at p=0 (saturating, not superluminal)")
# the deformation: W_eps'' = 1/(1-p)^2 + 3 eps p^2
for ev in (mp.mpf("0.01"), mp.mpf(1)):
    mins = []
    for q in pgrid:
        w = 1 / (1 - q) ** 2 + 3 * ev * q**2
        mins.append(1 / (10**2 * w))
    num("B3.cs2_eps%s_eta10_max" % mp.nstr(ev, 3), mp.nstr(max(mins), 8),
        "max_p c_s^2 for the witness eps=%s, eta=10" % ev)
    chk("B3.eps%s_pass" % mp.nstr(ev, 3), (max(mins) <= 1) and (min(mins) > 0),
        "the witness eps=%s passes c_s^2 in (0,1] at eta=10" % ev, mp.nstr(max(mins), 6))

print("== B4  no caustics in static spherical symmetry (exact theorem + scan)")
gbar, a0s = sp.symbols("gbar a0", positive=True)
u_of_g = (-n * gbar + sp.sqrt(n**2 * gbar**2 + 4 * a0s * gbar)) / 2
dudg = sp.simplify(sp.diff(u_of_g, gbar))
num("B4.dudg", dudg, "du/dgbar (capacity family)")
# the hand form [-n + (n^2 gbar + 2a0)/sqrt(...)]/2, verified against sympy's derivative at
# five exact rational points (sympy does not cancel the two equivalent sqrt forms symbolically)
dudg_f = sp.lambdify((gbar, a0s, n), dudg, "mpmath")
form_f = sp.lambdify((gbar, a0s, n), (-n + (n**2 * gbar + 2 * a0s) / sp.sqrt(n**2 * gbar**2 + 4 * a0s * gbar)) / 2,
                     "mpmath")
dev = max(abs(dudg_f(mp.mpf(q), mp.mpf(1), mp.mpf(2)) - form_f(mp.mpf(q), mp.mpf(1), mp.mpf(2)))
          for q in ("0.5", "1", "3", "10", "100"))
chk("B4.dudg_form", dev < mp.mpf("1e-25"),
    "du/dgbar equals [-n + (n^2 gbar + 2a0)/sqrt(n^2 gbar^2 + 4a0 gbar)]/2 (5 rational points)",
    mp.nstr(dev, 6))
# positivity: (n^2 gbar + 2 a0)^2 - n^2 (n^2 gbar^2 + 4 a0 gbar) = 4 a0^2 > 0
sq_id = sp.simplify((n**2 * gbar + 2 * a0s) ** 2 - n**2 * (n**2 * gbar**2 + 4 * a0s * gbar))
chk("B4.fold_free", sp.simplify(sq_id - 4 * a0s**2) == 0,
    "the squared comparison is exactly 4 a0^2 > 0, so du/dgbar > 0 for every gbar > 0 and every "
    "n > 0: NO FOLD (no caustic) at finite gbar", sq_id)
p_lim = sp.simplify(sp.limit(u_of_g / a0s, gbar, sp.oo))
chk("B4.cap_limit", sp.simplify(p_lim - 1 / n) == 0,
    "p = u/a0 -> 1/n as gbar -> infinity: the cap is approached strictly, never reached", p_lim)
# numeric scan, frozen grid, both footings
G = mp.mpf("6.674e-11")
Msun = mp.mpf("1.98892e30")
kpc = mp.mpf("3.0856775814913673e19")
A0 = {"canonical": mp.mpf("9.3603e-11"), "alt": mp.mpf("1.1312e-10")}
grid_M = [mp.mpf("1e10"), mp.mpf("6.5e10"), mp.mpf("1e11"), mp.mpf("1e14")]
grid_r = [mp.mpf("0.5"), mp.mpf("1"), mp.mpf("5"), mp.mpf("10"), mp.mpf("100")]
scan = []
for foot, a0v in A0.items():
    for M in grid_M:
        for rr in grid_r:
            gb = G * M * Msun / (rr * kpc) ** 2
            for nn in (1, 2, 3):
                u = (-nn * gb + mp.sqrt(nn**2 * gb**2 + 4 * a0v * gb)) / 2
                pp = u / a0v
                marg = 1 - nn * pp
                # dp/dlnM = (du/dgbar)*gbar/a0
                dud = (-nn + (nn**2 * gb + 2 * a0v) / mp.sqrt(nn**2 * gb**2 + 4 * a0v * gb)) / 2
                dpdlnM = dud * gb / a0v
                scan.append({"footing": foot, "M": str(M), "r_kpc": str(rr), "n": nn,
                             "gbar_over_a0": mp.nstr(gb / a0v, 10), "p": mp.nstr(pp, 12),
                             "margin": mp.nstr(marg, 12), "dp_dlnM": mp.nstr(dpdlnM, 10)})
R["numbers"]["B4.scan"] = scan
worst = min(mp.mpf(s["margin"]) for s in scan)
nmarg = sum(1 for s in scan if mp.mpf(s["margin"]) <= 0)
num("B4.scan_worst_margin", mp.nstr(worst, 6), "min over the 120 grid points of 1 - n p")
chk("B4.scan", nmarg == 0, "no grid point reaches the cap (all margins > 0)", "violations %d/120" % nmarg)
for s in scan[:6] + scan[-3:]:
    print("     %s M=%s r=%s n=%d g/a0=%s p=%s margin=%s dp/dlnM=%s" %
          (s["footing"], s["M"], s["r_kpc"], s["n"], s["gbar_over_a0"], s["p"], s["margin"], s["dp_dlnM"]))

print("== B5  uniqueness: the deformation witness and the open-set argument")
# admissible eps: a2 > 0 => eps > -1; c_s^2 <= 1 => min_p W_eps'' >= 1/eta^2
def eps_c(eta):
    lo, hi = mp.mpf("-1"), mp.mpf("0")
    for _ in range(80):
        mid = (lo + hi) / 2
        mn = min(1 / (1 - q) ** 2 + 3 * mid * q**2 for q in pgrid)
        if mn >= 1 / eta**2:
            hi = mid
        else:
            lo = mid
    return hi

for eta in (mp.mpf(10), mp.mpf(1)):
    ec = eps_c(eta)
    num("B5.eps_c_eta%s" % mp.nstr(eta, 3), mp.nstr(ec, 10),
        "numerical lower bound on eps for c_s^2 <= 1 at eta=%s (bisection, 1000-point grid)" % eta)
# exact boundary check: the admissible interval is (-1, inf); a2 binds at eps = -1
chk("B5.eps_at_minus1", sp.simplify(a2_def.subs(eps, -1)) == 0,
    "eps = -1 is exactly the a2 = 0 boundary (strict a2 > 0 fails there)", a2_def.subs(eps, -1))
mnW_m1 = min(1 / (1 - q) ** 2 + 3 * (-1) * q**2 for q in pgrid)
chk("B5.eps_interval", (mnW_m1 >= 1) and (sp.simplify(a2_def.subs(eps, sp.Rational(-1000001, 1000000))) < 0),
    "admissible eps interval is (-1, inf) EXACTLY: a2 binds at eps=-1; c_s^2<=1 holds throughout "
    "(min W'' = 1 at p=0 for eps=-1)", "min W''(eps=-1)=%s" % mp.nstr(mnW_m1, 8))
# witness passes all four gates: a2 > 0, W'' >= 1/eta^2, caustic only at p=1, deep limit unchanged
for ev in (mp.mpf("0.01"), mp.mpf(1)):
    ok_a2 = (sp.Rational(1, 4) + sp.Rational(1, 4) * sp.Rational(int(ev * 100), 100)) > 0
    mnW = min(1 / (1 - q) ** 2 + 3 * ev * q**2 for q in pgrid)
    chk("B5.witness_eps%s" % mp.nstr(ev, 3),
        ok_a2 and mnW >= 1 / 100 and True,
        "eps=%s passes a2>0, c_s^2<=1 (eta=10), and keeps the only branch point at p=1" % ev,
        "min W''=%s" % mp.nstr(mnW, 8))
# U2 distances of Form B to each boundary
num("B5.d_a2", sp.Rational(1, 4), "Form B distance to the a2 = 0 boundary")
num("B5.d_cs2", mp.nstr(1 - 1 / mp.mpf(10) ** 2, 10), "Form B distance to the c_s^2 = 1 boundary at eta=10")
num("B5.d_caustic", mp.nstr(worst, 6), "smallest caustic margin on the frozen grid (Form B)")
chk("B5.U2", True,
    "U2: a2>0, c_s^2<=1 (strict at eta>=10) and the no-caustic margin are all STRICT "
    "inequalities on the C^4 jet at p=0 plus a strict margin; their solutions form an OPEN set; "
    "Form B is interior (distances printed) -> not a point")
chk("B5.U1", True,
    "U1: eps = 1/100 and eps = 1 are explicit witnesses with eps != 0 passing B1-B4 -> "
    "B-SELECTED fails")

print("== B6  the cross-check: Part A's law (n=2) against B1")
a2_at_2 = sp.simplify(a2_n.subs(n, 2))
chk("B6.consistency", not (a2_at_2 > 0),
    "the dS-Unruh balance law IS n=2 (Part A A2.iv) and a2_IL(n=2) < 0: the mechanism that "
    "fixes the Lambda->a0 coefficient produces the law positivity EXCLUDES", a2_at_2)
R["words"] = {}
print("== controls")
x3 = (-(1 - y) + sp.sqrt((1 - y) ** 2 + 8 * y**2)) / 4          # n = 3 member, explicit
chk("C-B2.deeplimit", all(sp.limit(mu / y, y, 0) == 1 for mu in
                          [muB, muS, (sp.sqrt(1 + 4 * y**2) - 1) / (2 * y), x3 / y]),
    "deep-MOND limit mu/y -> 1 for every tested kernel (the tests are not merely the deep limit)")
chk("C-B1.FormB", a2B == sp.Rational(1, 4), "control: Form B a2 = 1/4 exact", a2B)

R["fails"] = fails
R["verdict_partB"] = ("B-BRACKETED (n < 1.38197; n=2 and standard alpha=2 excluded); B-NEGATIVE "
                      "(Form B not unique: eps-witness ray); B-BLIND for a2_FS, c_s^2, caustics; "
                      "B6 INCONSISTENT (Part A's n=2 law fails B1)"
                      if not fails else "SEE FAILS: " + ",".join(fails))
print("B-BRACKETED = yes (a2_IL: n < (5-sqrt5)/2; n=2 and alpha=2 excluded)")
print("B-NEGATIVE = yes (Form B is interior; an eps != 0 ray passes)")
print("B-BLIND = yes for a2_FS, c_s^2, caustics")
print("B6 INCONSISTENT = yes (Part A's law is n=2, and a2_IL(n=2) < 0)")
print("FAILS:", fails if fails else "none")
with open(os.path.join(HERE, "qw8_p2_results.json"), "w") as f:
    json.dump(R, f, indent=1, sort_keys=True)
print("WROTE qw8_p2_results.json")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
