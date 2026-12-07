#!/usr/bin/env python3
"""SBC1: Neon's C-infinity rational screen G = c_G K L*^2 Pi^6/(b^4 + Pi^4) in place of form B's one-sided Pi^6 blend.
Criteria FROZEN_CRITERIA.md (local e4e085940e, origin cba882a998), committed alone before this script or any number.
kappa = 1/2 FITTED; footings never pooled; adopts nothing. Read-only imports: QX8's SPARC loader.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/SBC1_smooth_convex_screen/sbc1.py [--mutate]
MUTATE: M1 c_G = 1/2 (K1 must fail); M2 one-sided G+ in 1b (1b flips); M3 Christoffel-built |D_i P_j|^2 in item 2 (2 flips).
"""
import os, sys, json, math, time
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_bvp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import qx8 as Q8  # noqa: E402

G_N, C = 6.67430e-11, 299792458.0
KN = 4 * math.pi * G_N                        # K = 4 pi G (Newtonian units: density in kg/m^3)
PC = 3.0856775814913673e16; KPC = 1e3 * PC; AU = 1.495978707e11
MSUN = 1.98892e30; GMS = G_N * MSUN           # the record's f24 GM_sun
LST = 25 * PC
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
GEXT = 1.778e-10
LINE, PASSLINE = 9.0e-27, 0.9e-27
C6MAX24 = dict(canonical=1.86e-34, alt=1.58e-34)          # C6 README table, 24 pc row (max over E0-E3)
C6TAB = {24: (1.86e-34, 1.58e-34), 50: (2.05e-35, 1.75e-35), 90: (3.52e-36, 3.00e-36)}
UNSCR = dict(canonical=3.114e-26, alt=3.480e-26)           # CQ2X1 / ARA3 calibration
PIMIN = dict(canonical=0.0055, alt=0.0062)                 # X3 D2, Msun/pc^3, min total D.P within 1 kpc of the Sun
CG = 0.5 if MUTATE else 0.25                               # M1
OUT, R, FAILS = [], dict(lane="SBC1", criteria="e4e085940e (origin cba882a998)", mutate=MUTATE), []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    R.setdefault("controls", {})[name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        FAILS.append(name)


def rho_de(a0):
    return 4 * a0 ** 2 / (C ** 2 * G_N)


def bscales(a0):
    return dict(b1=rho_de(a0), b2=a0 / (KN * LST))


# ------------------------------------------------------------------ the stiffness functions (in q = Pi/b)
def g_(q, cg=None):
    cg = CG if cg is None else cg
    return 2 * cg * q ** 6 / (1 + q ** 4)


def gp(q, cg=None):          # g'(q)
    cg = CG if cg is None else cg
    return 2 * cg * q ** 5 * (6 + 2 * q ** 4) / (1 + q ** 4) ** 2


def gpp(q, cg=None):         # g''(q)
    cg = CG if cg is None else cg
    return 2 * cg * q ** 4 * (30 + 2 * q ** 8) / (1 + q ** 4) ** 3


# RTS1's one-sided blend f (AC21 iter_6 form.json): f'' pieces on (0, 1], f'' = 1 for q >= 1, f = 0 for q <= 0
FORM = json.load(open(os.path.join(REPO, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")))
_qs = sp.Symbol("q")
_pieces = []
_f1 = sp.Integer(0)
for lo, hi, e in FORM["pieces"]:
    lo, hi = sp.Rational(lo), sp.Rational(hi)
    ex = sp.sympify(e)
    fp_ = sp.integrate(ex, (_qs, lo, _qs)) + _f1
    _pieces.append((float(lo), float(hi), sp.lambdify(_qs, fp_, "numpy"), sp.lambdify(_qs, ex, "numpy")))
    _f1 = fp_.subs(_qs, hi)
F1_AT_1 = float(_f1)


def fp_blend(q):
    q = np.asarray(q, float); out = np.where(q >= 1, q, 0.0)
    for lo, hi, fpl, _ in _pieces:
        m = (q > lo) & (q <= hi)
        if m.any():
            out = np.where(m, fpl(np.where(m, q, 0.5)), out)
    return np.where(q <= 0, 0.0, out)


def fpp_blend(q):
    q = np.asarray(q, float); out = np.where(q >= 1, 1.0, 0.0)
    for lo, hi, _, fppl in _pieces:
        m = (q > lo) & (q <= hi)
        if m.any():
            out = np.where(m, fppl(np.where(m, q, 0.5)), out)
    return np.where(q <= 0, 0.0, out)


# inverse of g' (odd, monotone) and of the blend's f' (one-sided) by log tables
_LQ = np.linspace(-40, 40, 160001)
def _mk_inv(fun):
    qv = 10.0 ** _LQ; v = fun(qv)
    lv = np.log10(np.maximum(v, 1e-300))
    ok = np.concatenate([[True], np.diff(lv) > 0])
    return lv[ok], _LQ[ok]


_INV = {}


def inv_gp(y, kind, cg=None):
    key = (kind, cg if cg is not None else CG)
    if key not in _INV:
        _INV[key] = _mk_inv((lambda q: gp(q, cg)) if kind == "G" else fp_blend)
    lv, lq = _INV[key]
    y = np.asarray(y, float); s = np.sign(y); a = np.abs(y)
    qa = np.where(a > 0, 10.0 ** np.interp(np.log10(np.maximum(a, 1e-300)), lv, lq), 0.0)
    f1, f2 = ((lambda qq: gp(qq, cg)), (lambda qq: gpp(qq, cg))) if kind == "G" else (fp_blend, fpp_blend)
    for _ in range(3):                      # Newton polish (smooth in y), guarded to stay positive
        d2 = f2(qa)
        step = np.where((a > 0) & (d2 > 0), (f1(qa) - a) / np.where(d2 > 0, d2, 1.0), 0.0)
        qa = np.where(qa - step > 0.5 * qa, qa - step, 0.5 * qa)
    if kind == "G":
        return s * qa
    return np.where(y > 0, qa, 0.0)


def stiff(kind):
    """returns (g', g'') as functions of q for kind 'G' (candidate), 'F' (RTS1 blend), 'Gplus' (one-sided G)."""
    if kind == "G":
        return gp, gpp
    if kind == "Gplus":
        return (lambda q: np.where(np.asarray(q) > 0, gp(q), 0.0)), (lambda q: np.where(np.asarray(q) > 0, gpp(q), 0.0))
    return fp_blend, fpp_blend


# ================================================================== symbolic: items 1a, 1b (K1, K2), 1c, 2, 3, 4
def symbolic():
    P("\n=== SYMBOLIC (sympy) ===")
    u, q, s0, rd, gl, eps, cg = sp.symbols("u q s0 rho_d gamma_L epsilon c_G", real=True)
    f = u ** 6 / (1 + u ** 4)
    fpp_ = sp.simplify(sp.diff(f, u, 2))
    neon = u ** 4 * (30 + 2 * u ** 8) / (1 + u ** 4) ** 3
    ok_formula = sp.simplify(fpp_ - neon) == 0
    num = sp.factor(sp.numer(sp.together(fpp_)))
    zero_vals = [sp.simplify(sp.diff(f, u, k).subs(u, 0)) for k in range(3)]
    gq = 2 * sp.Rational(CG).limit_denominator() * q ** 6 / (1 + q ** 4)
    lim_diff = sp.limit(gq - q ** 2 / 2, q, sp.oo)
    lim_ratio_half = sp.limit((2 * sp.Rational(1, 2) * q ** 6 / (1 + q ** 4)) / (q ** 2 / 2), q, sp.oo)
    P(f"1a: f = u^6/(1+u^4): f'' = {fpp_}; equals Neon's u^4(30+2u^8)/(1+u^4)^3: {ok_formula}")
    P(f"    numerator factored {num}: a sum of even powers with positive coefficients, zero only at u = 0")
    P(f"    f(0), f'(0), f''(0) = {zero_vals}")
    P(f"    c_G = {CG}: lim (g - q^2/2) = {lim_diff}; c_G = 1/2 ratio g/(q^2/2) -> {lim_ratio_half}")
    pos = bool(ok_formula) and all(z == 0 for z in zero_vals)
    check("K1", lim_diff == 0 and lim_ratio_half == 2,
          f"c_G = {CG}: g - q^2/2 -> {lim_diff} (needs 0); c_G = 1/2: g/(q^2/2) -> {lim_ratio_half} (needs 2)")
    w1a = "HOLDS" if (pos and lim_diff == 0) else "DOES NOT"
    P(f"    leaf convexity: G convex in Pi (G'' >= 0) and W strictly convex in the vector P (X3 B3-S) -> convex. 1a {w1a}")
    R["1a"] = dict(fpp=str(fpp_), neon_formula=bool(ok_formula), word=w1a)

    # K2: X3's symbol, c^2 = (s0 + rho_d) Gamma''(s0) with Gamma the stiffness term (X3: Gamma = (gamma_L/2) F)
    s = sp.Symbol("s", real=True)
    Gam_v3 = gl / 2 * s ** 2
    c2_v3 = sp.simplify((s0 + rd) * sp.diff(Gam_v3, s, 2).subs(s, s0))
    Gam_sm = gl / 2 * ((s + sp.sqrt(s ** 2 + eps ** 2)) / 2) ** 2
    c2_sm = sp.nsimplify(sp.simplify(((s0 + rd) * sp.diff(Gam_sm, s, 2)).subs({s: -eps, s0: -eps, rd: 0}).subs(eps, 1)))
    want = (5 * sp.sqrt(2) - 8) / 16
    k2ok = sp.simplify(c2_v3 - gl * (s0 + rd)) == 0 and abs(float(c2_sm.subs(gl, 1) - want)) < 1e-12
    check("K2", k2ok, f"v3 s^2: c^2 = {c2_v3}; smoothed max at s0 = -eps: c^2/(eps gamma_L) = {float(c2_sm.subs(gl, 1)):.6f} "
                      f"(X3: (5 sqrt2 - 8)/16 = {float(want):.6f})")

    # 1b symbol for the candidate: Gamma = gamma_L b^2 g(s/b) -> Gamma'' = gamma_L g''(s/b)
    bq = sp.Symbol("b", positive=True)
    gsym = 2 * sp.Rational(CG).limit_denominator() * (s / bq) ** 6 / (1 + (s / bq) ** 4)
    if MUTATE:   # M2: one-sided G+ (zero on s <= 0)
        c2_b = lambda sv: 0
    else:
        c2_b = lambda sv: sp.simplify((s0 * gl * bq ** 2 * sp.diff(gsym, s, 2)).subs({s: sv * bq, s0: sv * bq}) / (gl * bq))
    vals = {str(v): c2_b(v) for v in (sp.Rational(-1, 2), -1, -2)}
    P(f"1b: c^2(s0)/(gamma_L b) at rho_d = 0, s0/b = -1/2, -1, -2: {vals}{'  (MUTATE M2: one-sided G+)' if MUTATE else ''}")
    neg = any(sp.N(v) < 0 for v in vals.values())
    w1b = "SOFT-SIDE HADAMARD" if neg else "HYPERBOLIC ON BOTH SIDES"
    R["1b_sym"] = dict(vals={k: str(v) for k, v in vals.items()}, word=w1b)
    P(f"    1b word (both b, the sign is scale-free): {w1b}")

    # 1c: one-sided G+: smoothness and c(w) expansion (AC21 T1 (i))
    g6 = sp.diff(2 * sp.Rational(1, 4) * q ** 6 / (1 + q ** 4), q, 6).subs(q, 0)
    gppq = sp.diff(q ** 6 / (2 * (1 + q ** 4)), q, 2)
    cq = sp.series(sp.sqrt(sp.expand(sp.simplify(gppq / q ** 4))), q, 0, 9).removeO()    # c / (sqrt(gamma_L b) q^(5/2))
    t = sp.Symbol("t", positive=True)
    wq_int = sp.integrate(sp.series(sp.sqrt(sp.simplify(gppq.subs(q, t) / t ** 4)), t, 0, 9).removeO() * t ** sp.Rational(3, 2), (t, 0, q))
    wq = sp.expand(wq_int / q ** sp.Rational(5, 2))
    ratio = sp.series(cq / wq, q, 0, 9).removeO()
    a4 = sp.simplify(ratio.coeff(q, 4))
    expo = sp.Rational(13, 5) if a4 != 0 else None
    P(f"1c (information, G+): 6th derivative at 0+ = {g6} (left side 0) -> C^5, not C-infinity; c/w = {sp.nsimplify(ratio)} "
      f"(q ~ w^(2/5)): first non-linear term w^{expo} -> AC21 T1 (i) {'NOT MET' if a4 != 0 else 'MET'}")
    R["1c"] = dict(sixth_derivative=str(g6), c_over_w=str(ratio), first_nonlinear_exponent=str(expo),
                   word="NOT MET" if a4 != 0 else "MET")

    # item 4: Pi on a static metric equals the 3D divergence; item 2: the TT action
    x, y, z = sp.symbols("x y z", real=True)
    X = (x, y, z)
    nc = sp.symbols("n1:10", real=True)
    Nl = 1 + nc[0] * x + nc[1] * y + nc[2] * z + nc[3] * x * x + nc[4] * y * y + nc[5] * z * z + nc[6] * x * y + nc[7] * y * z + nc[8] * x * z
    pcs = [sp.symbols(f"p{j}_0:10", real=True) for j in range(3)]
    mon = [1, x, y, z, x * x, y * y, z * z, x * y, y * z, x * z]
    Pj = [sum(c_ * m for c_, m in zip(pcs[j], mon)) for j in range(3)]
    G0, G1, G2, dl = sp.symbols("G0 G1 G2 delta", real=True)
    gam = G0 + G1 * z + G2 * z ** 2 / 2
    Qc = [sp.symbols(f"Q{j}_0:3", real=True) for j in range(3)]
    qj = [Qc[j][0] + Qc[j][1] * z + Qc[j][2] * z ** 2 / 2 for j in range(3)]
    Gv0, Gv1, Gv2 = sp.symbols("Gv0 Gv1 Gv2", real=True)
    org = {x: 0, y: 0, z: 0}

    def pi_of(H, Pc):
        gm = sp.eye(3) + eps * H
        gi = gm.inv()
        sg = sp.sqrt(gm.det())
        Pu = [sum(gi[i, j] * Pc[j] for j in range(3)) for i in range(3)]
        pi4 = sum(sp.diff(Nl * sg * Pu[i], X[i]) for i in range(3)) / (Nl * sg) - sum(Pu[i] * sp.diff(sp.log(Nl), X[i]) for i in range(3))
        pi3 = sum(sp.diff(sg * Pu[i], X[i]) for i in range(3)) / sg
        return pi4, pi3, sg, gm, gi

    def tidal(H, Pc):
        gm = sp.eye(3) + eps * H
        gi = gm.inv()
        sg = sp.sqrt(gm.det())
        Gam = [[[sum(gi[k, l] * (sp.diff(gm[l, i], X[j]) + sp.diff(gm[l, j], X[i]) - sp.diff(gm[i, j], X[l])) / 2 for l in range(3))
                 for j in range(3)] for i in range(3)] for k in range(3)]
        DP = [[(sp.diff(Pc[j], X[i]) - sum(Gam[k][i][j] * Pc[k] for k in range(3))).subs(org) for j in range(3)] for i in range(3)]
        gio = gi.subs(org)
        T = sum(gio[i, k] * gio[j, l] * DP[i][j] * DP[k][l] for i in range(3) for j in range(3) for k in range(3) for l in range(3))
        return T, sg.subs(org)

    Hs = dict(plus=sp.Matrix([[gam, 0, 0], [0, -gam, 0], [0, 0, 0]]), cross=sp.Matrix([[0, gam, 0], [gam, 0, 0], [0, 0, 0]]))
    res2 = {}
    m2_coef = {}
    item4 = True
    for pol, H in Hs.items():
        pi4, pi3, sg, gm, gi = pi_of(H, Pj)
        dd = (pi4 - pi3).subs(org)
        d43 = sp.simplify(dd.subs(eps, 0))
        d43b = sp.simplify(sp.diff(dd, eps).subs(eps, 0))
        d43c = sp.simplify(sp.diff(dd, eps, 2).subs(eps, 0))
        item4 = item4 and d43 == 0 and d43b == 0 and d43c == 0
        if MUTATE:
            arg, sg2 = tidal(H, Pj)
        else:
            arg, sg2 = pi4.subs(org), sg.subs(org)
        for tag, Pc in (("2a", Pj), ("2b", [Pj[j] + dl * qj[j] for j in range(3)])):
            if tag == "2b":
                arg2 = (tidal(H, Pc)[0] if MUTATE else pi_of(H, Pc)[0].subs(org))
            else:
                arg2 = arg
            a0v = arg2.subs({eps: 0, dl: 0})
            dA = arg2 - a0v
            Lg = sg2 * (Gv0 + Gv1 * dA + Gv2 * dA ** 2 / 2)          # N = 1 at the origin
            if tag == "2a":
                c2 = sp.expand(sp.diff(Lg, eps, 2).subs(eps, 0) / 2)
                cpr = sp.expand(c2.coeff(G1, 2) - c2.coeff(G0, 1).coeff(G2, 1))
                c12 = sp.expand(c2.coeff(G1, 1).coeff(G2, 1)); c22 = sp.expand(c2.coeff(G2, 2))
                ok = cpr == 0 and c12 == 0 and c22 == 0
                res2[f"{pol}_2a"] = dict(principal=str(cpr)[:300], c12=str(c12)[:120], c22=str(c22)[:120], ok=bool(ok))
                m2_coef[pol] = c2.coeff(G0, 2)
                P(f"2a {pol}: [coef(G1^2) - coef(G0 G2)] = {str(cpr)[:160]}; coef(G1 G2) = {c12}; coef(G2^2) = {c22} -> "
                  f"{'ZERO' if ok else 'NONZERO'}")
            else:
                c11 = sp.expand(sp.diff(sp.diff(Lg, eps).subs(eps, 0), dl).subs(dl, 0))
                bad = [t_ for t_ in sp.Add.make_args(c11) if t_.has(G1) or t_.has(G2)]
                res2[f"{pol}_2b"] = dict(n_terms=len(sp.Add.make_args(c11)), with_derivative_of_h=len(bad), ok=not bad)
                P(f"2b {pol}: eps*delta coefficient has {len(sp.Add.make_args(c11))} terms, {len(bad)} with G1 or G2 -> "
                  f"{'NO DERIVATIVE ON h' if not bad else 'DERIVATIVE COUPLING'}")
    P(f"item 4: Pi (4D, P^0 = 0, A = d ln N) minus the 3D slice divergence at the origin, orders eps^0..2: "
      f"{'IDENTICALLY 0' if item4 else 'NONZERO'}")
    R["2sym"] = res2; R["4"] = dict(identity=bool(item4), word="3 DOF (DOF1 LEVEL, STRUCTURAL)" if item4 else "COUNT OPEN")
    # item 3
    P(f"item 3: G(0), G'(0), G''(0) = {zero_vals} -> no quadratic term on Pi0 = 0 backgrounds; GDS1 / X14 dispersion is "
      f"form B's (theta = 0). UNCHANGED. Form B's rho0 < 0 class (RGR1, CAN1 item 4): NOT REMOVED (carried).")
    R["3"] = dict(word="UNCHANGED" if all(z_ == 0 for z_ in zero_vals) else "CHANGED")
    sym2_ok = all(v["ok"] for v in res2.values())
    return dict(w1a=w1a, w1b=w1b, sym2_ok=sym2_ok, m2_coef=m2_coef, symbols=dict(nc=nc, pcs=pcs, Gv=(Gv0, Gv1, Gv2)))


# ================================================================== numeric pieces
def item1b_numbers():
    P("\n=== ITEM 1b numbers: soft-side rate sqrt(|c^2|) at s0 = -b, rho_d = 0 (frozen-coefficient growth = sqrt|c^2| k) ===")
    out = {}
    gl = KN * LST ** 2 / 2
    for foot, a0 in FOOT.items():
        for bn, b in bscales(a0).items():
            kinds = ("Gplus",) if MUTATE else ("G",)
            _, gpp_k = stiff(kinds[0])
            c2 = (-b) * gl * float(gpp_k(-1.0))
            out[f"{foot}|{bn}"] = dict(b=b, c2=c2, rate_per_k=math.sqrt(abs(c2)))
            P(f"  {foot} {bn} (b = {b:.3e} kg/m^3): c^2 = {c2:.3e} m^2/s^2 -> sqrt|c^2| = {math.sqrt(abs(c2)):.3e} m/s "
              f"(e-fold time at k = 1/AU: {AU / math.sqrt(abs(c2)) / 3.156e7 if c2 != 0 else float('inf'):.3e} yr)")
    R["1b_num"] = out
    return out


def item2_size(m2_coef):
    """|dv| = m^2/(2k^2), m^2 = 8 K |coef(eps^2 G0^2)| / c^4 (SI), each term in absolute value."""
    P("\n=== ITEM 2c: size of the mass-like terms (f = 10 Hz) ===")
    k = 2 * math.pi * 10 / C
    out = {}; worst = 0.0
    nc = sp.symbols("n1:10", real=True)
    pcs = [sp.symbols(f"p{j}_0:10", real=True) for j in range(3)]
    Gv0, Gv1, Gv2 = sp.symbols("Gv0 Gv1 Gv2", real=True)
    terms = {pol: sp.Add.make_args(sp.expand(c)) for pol, c in m2_coef.items()}
    gl = KN * LST ** 2 / 2
    for foot, a0 in FOOT.items():
        for bn, b in bscales(a0).items():
            cases = [("Sun 1 AU", GMS / LST ** 2, AU, GMS / AU ** 2)]
            for rp in (1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0):
                cases.append((f"nucleus {rp:g} pc", a0, rp * PC, 1e4 * a0))
            mx = 0.0
            for name, pmag, r, gl_acc in cases:
                Pm = pmag / KN; D = 2 * pmag / r; q0 = (D / KN) / b
                vals = {Gv0: gl * b ** 2 * float(g_(q0)), Gv1: gl * b * float(gp(q0)), Gv2: gl * float(gpp(q0))}
                for j in range(3):
                    for i_, c_ in enumerate(pcs[j]):
                        vals[c_] = Pm if i_ == 0 else (Pm / r if i_ <= 3 else Pm / r ** 2)
                for i_, c_ in enumerate(nc):
                    vals[c_] = gl_acc / C ** 2 if i_ <= 2 else gl_acc / C ** 2 / r
                M = max(sum(abs(float(t_.subs(vals))) for t_ in ts) for ts in terms.values())
                m2 = 8 * KN * M / C ** 4
                dv = m2 / (2 * k ** 2)
                mx = max(mx, dv)
            out[f"{foot}|{bn}"] = mx; worst = max(worst, mx)
            P(f"  {foot} {bn}: max |dv| over the Sun at 1 AU and nuclei 1e-3..100 pc = {mx:.3e} (line 7e-16)")
    R["2c"] = out
    return worst


# ---------------------------------------------------------------- item 5a/5b: radial BVP for the isolated Sun
def sun_bvp(a0, b, kind, Lst=LST, cg=None, r_out=1e4 * PC, max_nodes=400000):
    """Isolated Sun, exact stiffness. Y0 = p L*^2/(GM) (p the polarization field, an acceleration), Y1 = w r/(GM), w = U_D.
    d(r^2 p)/dr = r^2 D(w); dw/dr = h(p) - p - GM/r^2; D(w) = beta (g')^{-1}(2 w/(L*^2 beta)).
    Inner BC (D ~ 1/r inside the screen, so r^2 p = D r^3/2): Y0 = r D L*^2/(2 GM). Outer BC: w = the unscreened law's U_D."""
    beta = KN * b
    gpk, _ = stiff(kind)
    if kind in ("G", "Gplus") and cg is not None:
        gpk = lambda qq: gp(qq, cg)
    r_in = 0.05 * AU
    s = np.linspace(math.log(r_in), math.log(r_out), 4001)
    r = np.exp(s)
    def plaw(rr):
        gN = GMS / rr ** 2
        return (-gN + np.sqrt(gN ** 2 + 4 * gN * a0)) / 2
    def Dlaw(rr):
        h = rr * 1e-4
        return ((rr + h) ** 2 * plaw(rr + h) - (rr - h) ** 2 * plaw(rr - h)) / (2 * h) / rr ** 2
    kind_inv = "G" if kind in ("G", "Gplus") else "F"
    def Dof(w):
        y = 2 * w / (Lst ** 2 * beta)
        if kind == "Gplus":
            return beta * np.where(y > 0, inv_gp(y, "G", cg), 0.0)
        return beta * inv_gp(y, kind_inv, cg)
    pu = GMS / Lst ** 2
    def fun(sv, Y):
        rr = np.exp(sv)
        p = np.clip(Y[0] * pu, -0.999999 * a0, 0.999999 * a0)
        h = a0 * p / (a0 - np.abs(p))
        w = GMS * Y[1] / rr
        d0 = rr * Dof(w) / pu - 2 * Y[0]
        d1 = rr ** 2 / GMS * (h - p) - 1 + Y[1]
        return np.vstack([d0, d1])
    wout = (Lst ** 2 / 2) * beta * float(gpk(Dlaw(r_out) / beta))
    def bc(Ya, Yb):
        Din = Dof(np.array([GMS * Ya[1] / r_in]))[0]
        return np.array([Ya[0] - r_in * Din / (2 * pu), Yb[1] - r_out * wout / GMS])
    Pg = np.minimum(1.0, plaw(r) / pu)
    Wg = 1.0 / (1 + (r / Lst) ** 2)
    sol = solve_bvp(fun, bc, s, np.vstack([Pg, Wg]), tol=1e-7, max_nodes=max_nodes)
    sol.pu = pu
    return sol, beta


def readouts(sol, beta, a0):
    """graded read-outs of one BVP solution (D1 compares them between r_out = 1e3 and 1e4 pc)."""
    r_sat, r_mars = 9.537 * AU, 1.524 * AU
    sv = np.linspace(math.log(0.05 * AU), math.log(1e3 * PC), 40001); rv = np.exp(sv)
    Y = sol.sol(sv); Wr = Y[1]
    wv = GMS * Wr / rv
    qv = inv_gp(2 * wv / (LST ** 2 * beta), "G")
    Leff = LST * np.sqrt(np.maximum(gpp(qv), 0))
    below = np.where((rv >= r_sat) & (rv <= 100 * PC) & (Leff <= rv))[0]
    rstar = float(rv[below[0]]) if len(below) else 100 * PC
    ih = np.argmax(Wr < 0.5)
    rM = math.sqrt(GMS / a0)
    return dict(w1=float(sol.sol(math.log(AU))[1]), w10=float(sol.sol(math.log(10 * AU))[1]),
                pmars=float(sol.sol(math.log(r_mars))[0] * sol.pu), psat=float(sol.sol(math.log(r_sat))[0] * sol.pu),
                Lsat=float(np.interp(math.log(r_sat), sv, Leff)), rstar=rstar,
                r_half_AU=float(rv[ih] / AU) if Wr[ih] < 0.5 else float("nan"),
                Leff_rM_pc=float(np.interp(math.log(rM), sv, Leff)) / PC,
                q={k: float(np.interp(math.log(v), sv, qv)) for k, v in (("1AU", AU), ("10AU", 10 * AU), ("rM", rM), ("1pc", PC))})


def stable_solve(a0, b, kind, keys, Lst=LST):
    """D1: solve at r_out = 1e3 and 1e4 pc; a key is accepted iff the two agree within 1e-3 relative."""
    sA, beta = sun_bvp(a0, b, kind, Lst=Lst, r_out=1e3 * PC, max_nodes=1500000)
    sB, _ = sun_bvp(a0, b, kind, Lst=Lst, r_out=1e4 * PC, max_nodes=1500000)
    ra, rb = readouts(sA, beta, a0), readouts(sB, beta, a0)
    stab = {k: abs(ra[k] - rb[k]) <= 1e-3 * max(abs(rb[k]), 1e-300) for k in keys}
    return rb, stab, (sA.status, sB.status), sB, beta


def item5():
    P("\n=== ITEM 5: Solar System (D1: status-1 solutions accepted per read-out if r_out 1e3 / 1e4 pc agree within 1e-3) ===")
    out = {}; words = {}
    for foot, a0 in FOOT.items():
        b1 = rho_de(a0)
        rb, st, stat, _, _ = stable_solve(a0, b1, "F", ("pmars", "w1"))
        hh = GMS / LST ** 2
        check(f"K3_{foot}", all(st.values()) and abs(rb["pmars"] / hh - 1) <= 0.01 and abs(rb["w1"] - 1) <= 0.01,
              f"RTS1 blend, b1: p(Mars) {rb['pmars']:.4e} vs hedgehog {hh:.4e} ({rb['pmars'] / hh:.5f}); w r/GM at 1 AU {rb['w1']:.6f}; "
              f"solver status {stat}; D1 boundary-stable {st}")
        rk = 1 * KPC; gN = GMS / rk ** 2; pl = (-gN + math.sqrt(gN ** 2 + 4 * gN * a0)) / 2
        s0, _ = sun_bvp(a0, b1, "F", Lst=0.01 * PC, r_out=1e4 * PC, max_nodes=1500000)
        s0b, _ = sun_bvp(a0, b1, "F", Lst=0.01 * PC, r_out=3e3 * PC, max_nodes=1500000)
        p0 = float(s0.sol(math.log(rk))[0] * s0.pu); p0b = float(s0b.sol(math.log(rk))[0] * s0b.pu)
        check(f"K4_{foot}", abs(p0 / pl - 1) <= 1e-3 and abs(p0b / p0 - 1) <= 1e-3,
              f"stiffness nearly off (L* = 0.01 pc): p(1 kpc) {p0:.6e} vs law {pl:.6e} (r_out 3e3 pc: {p0b:.6e}); status {s0.status}/{s0b.status}")
    for foot, a0 in FOOT.items():
        rM = math.sqrt(GMS / a0)
        for bn, b in bscales(a0).items():
            keys = ("w1", "w10", "pmars", "psat") + (("Lsat", "rstar") if bn == "b2" else ())
            rb, st, stat, sol, beta = stable_solve(a0, b, "G", keys)
            ok = all(st.values())
            claim = "HOLDS" if (abs(rb["w1"] - 1) <= 0.01 and abs(rb["w10"] - 1) <= 0.01) else "DOES NOT HOLD"
            pmars, psat = rb["pmars"], rb["psat"]
            w5b = ("PASSES" if (pmars <= 1.4e-15 and psat <= 7.0e-15) else "FAILS") if (st["pmars"] and st["psat"]) else "NOT EVALUABLE (BOUNDARY)"
            rec = dict(solver_status=stat, boundary_stable=st, w_r_GM_1AU=rb["w1"], w_r_GM_10AU=rb["w10"], claim=claim,
                       r_half_AU=rb["r_half_AU"], p_mars=pmars, p_saturn=psat, mars_frac=pmars / 1.4e-15, saturn_frac=psat / 7.0e-15,
                       word_5b=w5b, q=rb["q"])
            if bn == "b1":
                qmin = PIMIN[foot] * MSUN / PC ** 3 / b
                mp.mp.dps = 50
                qm = mp.mpf(qmin)
                g2 = qm ** 4 * (30 + 2 * qm ** 8) / (2 * (1 + qm ** 4) ** 3) * (4 * CG)
                g1q = qm ** 4 * (6 + 2 * qm ** 4) / (1 + qm ** 4) ** 2 * (2 * CG)
                eps_ = float(max(abs(g2 - 1), abs(g1q - 1)))
                Q2 = C6MAX24[foot] * (24 / 25) ** 3
                w5c = "PASSES (CARRIED EXACTLY)" if (eps_ <= 1e-6 and Q2 <= PASSLINE) else "NOT DECIDED"
                rec.update(q_min=qmin, eps=eps_, Q2=Q2, word_5c=w5c)
                P(f"  {foot} b1: q_min = {qmin:.4e}, eps = {eps_:.3e} -> Q2 = RTS1/C6's {Q2:.3e} s^-2 ({Q2 / LINE:.2e} of the line) -> {w5c}")
            else:
                rstar, Lsat = rb["rstar"], rb["Lsat"]
                Q2hi = C6MAX24[foot] * (24 * PC / rstar) ** 3
                if rstar < 1.78 * rM:
                    Q2hi = UNSCR[foot]
                Q2lo = C6MAX24[foot] * (24 * PC / Lsat) ** 3
                if st["rstar"] and st["Lsat"]:
                    w5c = ("PASSES (BRACKET)" if Q2hi <= PASSLINE else ("FAILS" if Q2lo >= LINE else "NOT DECIDED"))
                else:
                    w5c = "NOT EVALUABLE (BOUNDARY)"
                rec.update(r_star_pc=rstar / PC, r_star_over_rM=rstar / rM, L_eff_saturn_pc=Lsat / PC, Q2_hi=Q2hi, Q2_lo=Q2lo,
                           word_5c=w5c, Leff_rM_pc=rb["Leff_rM_pc"])
                P(f"  {foot} b2: L_eff(Saturn) = {Lsat / PC:.3f} pc, L_eff(r_M) = {rb['Leff_rM_pc']:.3f} pc; r* = {rstar / PC:.3f} pc "
                  f"({rstar / rM:.1f} r_M) -> Q2 in [{Q2lo:.2e}, {Q2hi:.2e}] s^-2 (Neon ~1.4e-28) -> {w5c}")
            P(f"  {foot} {bn}: solver status {stat}, boundary-stable {ok}; w r/GM at 1 / 10 AU = {rb['w1']:.6f} / {rb['w10']:.6f} -> "
              f"Neon's G'(Pi) = GM/r {claim} (w r/GM = 1/2 at {rb['r_half_AU']:.3e} AU); q at 1 AU / 10 AU / r_M / 1 pc = "
              f"{rb['q']['1AU']:.3e} / {rb['q']['10AU']:.3e} / {rb['q']['rM']:.3e} / {rb['q']['1pc']:.3e}")
            P(f"     planets: Mars {pmars:.3e} ({pmars / 1.4e-15:.3f} of 1.4e-15), Saturn {psat:.3e} ({psat / 7e-15:.3f} of 7.0e-15) -> {w5b}")
            out[f"{foot}|{bn}"] = rec
    for bn in ("b1", "b2"):
        w5bs = [out[f"{f}|{bn}"]["word_5b"] for f in FOOT]
        w5c = [out[f"{f}|{bn}"]["word_5c"] for f in FOOT]
        if all(w == "PASSES" for w in w5bs) and all(w.startswith("PASSES") for w in w5c):
            words[bn] = "PASSES" + (" (BRACKET)" if bn == "b2" else "")
        elif any(w == "FAILS" for w in w5bs + w5c):
            words[bn] = "FAILS AT 5"
        elif any(w.startswith("NOT EVALUABLE") for w in w5bs + w5c):
            words[bn] = "NOT EVALUABLE (BOUNDARY)"
        else:
            words[bn] = "NOT DECIDED"
        P(f"  ITEM 5 {bn}: {words[bn]}")
    P(f"  (info) Neon's c_G = 1/2 on b1: stiffness doubled = L*_eff 35.36 pc; Q2 x (24/35.36)^3 = "
      f"{C6MAX24['canonical'] * (24 / 35.36) ** 3:.3e} / {C6MAX24['alt'] * (24 / 35.36) ** 3:.3e}")
    r50 = [C6TAB[24][i] / C6TAB[50][i] / (50 / 24) ** 3 for i in (0, 1)]
    r90 = [C6TAB[24][i] / C6TAB[90][i] / (90 / 24) ** 3 for i in (0, 1)]
    check("KC", all(abs(v - 1) <= 0.05 for v in r50 + r90), f"C6 table vs L*^-3: 24->50 {r50[0]:.3f}/{r50[1]:.3f}, 24->90 {r90[0]:.3f}/{r90[1]:.3f}")
    R["5"] = out; R["5_words"] = words
    return words


# ---------------------------------------------------------------- item 6: SPARC (CAN2 1c estimator)
def item6():
    P("\n=== ITEM 6: SPARC (CAN2 1c estimator; QX8 loader, Ud 0.5, Ub 0.7) ===")
    Gs = Q8.load_sparc()
    rows = []
    for q in Gs:
        Rk = np.asarray(q["R"], float); Vo = np.asarray(q["Vobs"], float)
        vb2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
        Rm = Rk * KPC
        gN = vb2 * 1e6 / np.maximum(Rm, 1e-30)
        ok = (Vo > 0) & (Rk > 0) & (gN > 0)
        if ok.sum() < 3:
            continue
        zd = 0.196 * max(q["meta"]["Rdisk"], 0.05) ** 0.633 * KPC
        SB = 0.5 * np.asarray(q["SBd"], float) + 0.7 * np.asarray(q["SBb"], float)
        rhos = np.maximum(SB, 0) * MSUN / PC ** 2 / (2 * zd)
        rows.append(dict(name=q["name"], R=Rm[ok], gN=gN[ok], rhos=rhos[ok], SBd=np.asarray(q["SBd"], float)[ok]))
    allSB = np.concatenate([r_["SBd"] for r_ in rows])
    t1, t2 = np.quantile(allSB, [1 / 3, 2 / 3])
    P(f"  {sum(len(r_['R']) for r_ in rows)} points in {len(rows)} galaxies; SBdisk tercile edges {t1:.2f} / {t2:.2f}")
    out = {}; words = {}

    def run(a0, b, kind, Lst=LST, cg=None):
        beta = KN * b
        gpk, _ = stiff(kind)
        if cg is not None:
            gpk = lambda qq: gp(qq, cg)
        D_all, q_all, terc, names, Rall = [], [], [], [], []
        for r_ in rows:
            gN, Rm = r_["gN"], r_["R"]
            lr = np.log(Rm)
            nu = 0.5 + np.sqrt(0.25 + a0 / gN)
            g = nu * gN; p0 = a0 * g / (a0 + g)
            dnu = np.gradient(nu, lr) / Rm
            D0 = (nu - 1) * KN * r_["rhos"] + dnu * gN
            qq = D0 / beta
            UD = (Lst ** 2 / 2) * beta * gpk(qq)
            dUD = np.gradient(UD, lr) / Rm
            hp = a0 ** 2 / (a0 - p0) ** 2
            dg = dUD / (hp - 1)
            arg = 1 + dg / g
            D = np.where(arg > 0, np.log10(np.maximum(arg, 1e-300)), -np.inf)
            D_all.append(D); q_all.append(qq); names += [r_["name"]] * len(D); Rall.append(Rm)
            terc.append(np.where(r_["SBd"] <= t1, 0, np.where(r_["SBd"] <= t2, 1, 2)))
        return np.concatenate(D_all), np.concatenate(q_all), np.concatenate(terc), np.array(names), np.concatenate(Rall)

    def word(D, terc):
        fin = np.isfinite(D)
        mx = float(np.max(np.abs(D[fin]))) if fin.any() else float("inf")
        if not fin.all():
            mx = float("inf")
        med_t = [float(np.median(D[terc == j])) for j in range(3)]
        nN = int(np.sum(D <= -0.3))
        if mx <= 0.010:
            w = "LAW KEPT"
        elif max(abs(v) for v in med_t) >= 0.020:
            w = "LAW MOVED"
        else:
            w = "SMALL SHIFT"
        return w, mx, med_t, nN

    for foot, a0 in FOOT.items():
        # K5
        Dz, _, _, _, _ = run(a0, rho_de(a0), "G", Lst=0.0)
        Dg, qg, _, _, _ = run(a0, rho_de(a0), "G")
        Df, _, _, _, _ = run(a0, rho_de(a0), "F")
        both = (qg >= 1) & np.isfinite(Dg) & np.isfinite(Df)          # D2: finite points only
        same_inf = bool(np.array_equal(~np.isfinite(Dg), ~np.isfinite(Df)))
        dd = float(np.max(np.abs(Dg[both] - Df[both]))) if both.any() else 0.0
        check(f"K5_{foot}", float(np.max(np.abs(Dz))) <= 1e-12 and dd <= 1e-6 and same_inf,
              f"L* = 0: max |Delta| {np.max(np.abs(Dz)):.1e}; b1 G vs RTS1 blend where both finite and q >= 1: max diff {dd:.1e} dex; "
              f"non-finite points coincide: {same_inf} ({int(np.sum(~np.isfinite(Dg)))})")
        for bn, b in list(bscales(a0).items()) + [("RTS1 blend (info)", rho_de(a0))]:
            kind = "F" if bn.startswith("RTS1") else "G"
            D, qq, terc, names, Rall = run(a0, b, kind)
            w, mx, med_t, nN = word(D, terc)
            fin = np.isfinite(D)
            rec = dict(word=w, maxabs=mx, terciles=med_t, newtonian_points=nN, median=float(np.median(D[fin])),
                       p05=float(np.quantile(D[fin], .05)), p95=float(np.quantile(D[fin], .95)),
                       q_median=float(np.median(np.abs(qq))))
            for gname in ("CamB", "UGC04305"):
                m = names == gname
                if m.any():
                    i = np.where(m)[0][np.argmin(Rall[m])]
                    rec[gname] = dict(R_kpc=float(Rall[i] / KPC), q=float(qq[i]), Delta=float(D[i]))
            out[f"{foot}|{bn}"] = rec
            if not bn.startswith("RTS1"):
                words.setdefault(bn, []).append((w, nN))
            cb = rec.get("CamB", {}); ug = rec.get("UGC04305", {})
            P(f"  {foot} {bn}: median {rec['median']:+.2e} p05 {rec['p05']:+.2e} p95 {rec['p95']:+.2e} max|D| {mx:.3e} dex; "
              f"terciles {med_t[0]:+.2e}/{med_t[1]:+.2e}/{med_t[2]:+.2e}; Newtonian points {nN}; median |q| {rec['q_median']:.2e} -> {w}")
            P(f"     CamB innermost R {cb.get('R_kpc', float('nan')):.3f} kpc q {cb.get('q', float('nan')):.3e} Delta {cb.get('Delta', float('nan')):+.2e}; "
              f"UGC 4305 R {ug.get('R_kpc', float('nan')):.3f} kpc q {ug.get('q', float('nan')):.3e} Delta {ug.get('Delta', float('nan')):+.2e}")
        # information: Neon's c_G = 1/2 on b1
        D, qq, terc, names, Rall = run(a0, rho_de(a0), "G", cg=0.5)
        w, mx, med_t, nN = word(D, terc)
        P(f"  (info) {foot} b1 at Neon's c_G = 1/2: max|D| {mx:.3e}, terciles {med_t[0]:+.2e}/{med_t[1]:+.2e}/{med_t[2]:+.2e}, Newtonian {nN} -> {w}")
        out[f"{foot}|b1_cG_half_info"] = dict(word=w, maxabs=mx, terciles=med_t, newtonian_points=nN)
    w6 = {}
    for bn, lst in words.items():
        w6[bn] = "PASSES" if all(w in ("LAW KEPT", "SMALL SHIFT") and n == 0 for w, n in lst) else "FAILS AT 6"
        P(f"  ITEM 6 {bn}: {w6[bn]}")
    R["6"] = out; R["6_words"] = w6
    return w6


def main():
    t0 = time.time()
    P(f"SBC1{' -- MUTATE (M1 c_G = 1/2, M2 one-sided G+ in 1b, M3 tidal |D_i P_j|^2 in item 2)' if MUTATE else ''}. "
      f"kappa = 1/2 FITTED; footings never pooled; adopts nothing. c_G = {CG}; L* = 25 pc.")
    for foot, a0 in FOOT.items():
        bs = bscales(a0)
        P(f"  {foot}: a0 {a0:.4e}; b1 = rho_DE = {bs['b1']:.4e} kg/m^3; b2 = a0/(K L*) = {bs['b2']:.4e} kg/m^3 "
          f"({bs['b2'] / bs['b1']:.4e} x b1); r_M = {math.sqrt(GMS / a0) / AU:.1f} AU")
    sy = symbolic()
    item1b_numbers()
    worst = item2_size(sy["m2_coef"])
    w2 = "PASSES (c_T = 1 EXACTLY AT THE PRINCIPAL LEVEL)" if (sy["sym2_ok"] and worst <= 7e-16) else "FAILS LOCALLY"
    P(f"  ITEM 2: {w2}  (RTS1 G4 beside: c_T = c, |dv/c| <= 5.1e-32)")
    R["2_word"] = w2
    if not MUTATE:
        w5 = item5()
        w6 = item6()
    else:
        w5, w6 = {"b1": "skipped", "b2": "skipped"}, {"b1": "skipped", "b2": "skipped"}
        # M1 must bite K1 (done in symbolic); numeric parts are not rerun in the twin
    w1 = "PASSES" if (sy["w1a"] == "HOLDS" and sy["w1b"] == "HYPERBOLIC ON BOTH SIDES") else "FAILS AT 1"
    P(f"\n=== WORDS ===\n  item 1: 1a {sy['w1a']}, 1b {sy['w1b']} -> {w1}")
    P(f"  item 2: {w2}\n  item 3: {R['3']['word']} (rho0 < 0 class NOT REMOVED)\n  item 4: {R['4']['word']}")
    final = {}
    for bn in ("b1", "b2"):
        items = [("1", w1.startswith("PASSES")), ("2", w2.startswith("PASSES")), ("3", R["3"]["word"] == "UNCHANGED"),
                 ("4", R["4"]["word"].startswith("3 DOF")), ("5", str(w5.get(bn, "")).startswith("PASSES")),
                 ("6", str(w6.get(bn, "")).startswith("PASSES"))]
        failing = [i for i, ok in items if not ok]
        final[bn] = ("CANDIDATE PASSES ITEMS 1-6, STILL NEEDING RULES 5/6" if not failing else
                     f"FAILS AT {failing[0]}" + (f" (also fails / not passed: {', '.join(failing[1:])})" if len(failing) > 1 else ""))
        P(f"  {bn}: item 5 {w5.get(bn)}; item 6 {w6.get(bn)} -> FINAL: {final[bn]}")
    R["final"] = final; R["fails"] = FAILS; R["seconds"] = round(time.time() - t0, 1)
    P(f"\ncontrols failed: {FAILS if FAILS else 'none'}; {R['seconds']} s")
    json.dump(R, open(os.path.join(HERE, f"sbc1{TAG}.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, f"sbc1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    bite = MUTATE and ("K1" in FAILS or sy["w1b"] == "HYPERBOLIC ON BOTH SIDES" or not sy["sym2_ok"])
    sys.exit(1 if (FAILS or bite) else 0)


if __name__ == "__main__":
    main()
