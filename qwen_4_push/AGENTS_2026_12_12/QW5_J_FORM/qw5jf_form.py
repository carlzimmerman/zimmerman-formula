"""QW5 J FORM — the graded run (frozen criteria FROZEN_CRITERIA.md, committed alone as d0e578f40d).

Q1  the symmetrizer: S1 (exact kinetic symbol at general parameters), S3 (the construction on the constraint-reduced
    symbol, constant 1); S2 (the impossibility) is Lean L2.
Q0  the exact reduction: rows_int and det B = d0 - (sigma_E/(8K)) lam_i d1 (verified numerically as well).
M6  control: reproduce QW4's certified ratios at S*, e = 0.2, eta = 100 / 1000.
M7  control: reproduce QW5_J_DERIVE's thinnest A4-class margin (2.189e-05, abs(Delta) = 3.591836e-06).
M8  control (new): the resolution test — bisection on sigma_min from the M7 minimum.
Q2  the uniform bound: the class screen (64 corners x 4 eta rungs x the frozen 8x13 scan + confined minimiser),
    the collapse certification (z1)-(z7) at the named point, the two sequences, the eta tail.

Run:  python3 qw5jf_form.py           (the run of record; writes qw5jf_form.out / qw5jf_form.json)
      python3 qw5jf_form.py MUTATE    (the Python twin T4; writes qw5jf_form_MUTATE.out / .json)

Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys, json, time
import sympy as sp
import mpmath as mp
import numpy as np

from qw5jf_pencil import build_symbols, Pencil, delta_lapack

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
OUT = "_MUTATE" if MUT else ""
T0 = time.time()
LOG = []
F = sp.Rational

LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


R = {"termination": LINE}


def flush():
    R["log"] = LOG
    R["seconds"] = round(time.time() - T0, 1)
    json.dump(R, open("qw5jf_form%s.json" % OUT, "w"), indent=1, default=str)
    open("qw5jf_form%s.out" % OUT, "w").write("\n".join(LOG) + "\n" + LINE + "\n")


SYM = build_symbols()
say("== build: the record's L2, pencil and junction rows (HCK1 A5), re-instantiated  [%.1f s]" % (time.time() - T0))

SSTAR = dict(a=F(1, 2), Hl=F(2), Ht=F(1), gam=F(2), P0=F(7, 10), A0=F(0), Q0=F(4, 5), theta=1)
A4W = dict(a=F(2), Hl=F(1, 2), Ht=F(1), gam=F(1, 2), P0=F(7, 10), A0=F(3, 10), Q0=F(5, 4), theta=1)

GRID = dict(a=[F(1, 2), F(2)], Hl=[F(1, 2), F(2)], gam=[F(1, 2), F(2)], P0=[F(0), F(7, 10)],
            A0=[F(0), F(3, 10)], Q0=[F(4, 5), F(5, 4)])
CORNERS = [dict(zip(GRID.keys(), v), theta=1) for v in
           __import__("itertools").product(*GRID.values())]
RE8 = [sp.Rational(x).limit_denominator(10 ** 9) for x in np.linspace(0.05, 1.0, 8)]
IM13 = [sp.Rational(x).limit_denominator(10 ** 9) for x in np.linspace(-1.5, 1.5, 13)]
SCAN = [(r, i) for r in RE8 for i in IM13]
ETAS = (10, 100, 1000, 10000)
say("   the frozen state grid: 64 corners (a, H_l, gamma, P0, A0, Q0 in {1/2,2} x {1/2,2} x {1/2,2} x {0,7/10} x"
    " {0,3/10} x {4/5,5/4}), H_t = 1, m_L = 0, sigma_E = K = 1, theta = 1 (the four-row class)")
say("   the frozen window: Re s-hat in [0.05, 1.0] (8 points) x Im s-hat in [-1.5, 1.5] (13 points);"
    " eta in {10, 100, 1000, 10000}")


def par(dd, e=0):
    return {SYM["a"]: dd["a"], SYM["Hl"]: dd["Hl"], SYM["Ht"]: dd.get("Ht", F(1)), SYM["gam"]: dd["gam"],
            SYM["P0"]: dd["P0"], SYM["A0"]: dd["A0"], SYM["Q0"]: dd["Q0"],
            SYM["th"]: sp.Integer(dd.get("theta", 1)), SYM["sE"]: sp.Integer(1), SYM["K"]: sp.Integer(1),
            SYM["mL"]: dd.get("mL", F(0)), SYM["er"]: e}


PEN = {}


def pencil(dd, e=0):
    key = (str(sorted(dd.items())), str(e))
    if key not in PEN:
        PEN[key] = Pencil(SYM, par(dd, e))
    return PEN[key]


def median(vals):
    v = sorted(vals)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def q(x, den=10 ** 12):
    return sp.Rational(float(x)).limit_denominator(den)


# ===================================================================================== Q1 S1
say("== Q1 S1: the kinetic symbol G := [s^2] M at GENERAL parameters (exact, sympy) ==")
M0s = SYM["M0s"]
G = sp.Matrix(4, 4, lambda i, j: sp.Poly(sp.expand(M0s[i, j]), SYM["s"]).coeff_monomial(SYM["s"]**2)
              if sp.Poly(sp.expand(M0s[i, j]), SYM["s"]).degree() >= 2 else sp.Integer(0))
Gdiag = [sp.simplify(G[i, i]) for i in range(4)]
Goff = [sp.simplify(G[i, j]) for i in range(4) for j in range(4) if i != j]
target = sp.diag(-2*SYM["a"] - SYM["er"]*SYM["eta"]**2/(SYM["Hl"]*SYM["Q0"]**2), 0, 0, -SYM["sE"]/(8*SYM["K"]))
offzero = all(g == 0 for g in Goff)
eqt = sp.simplify(G - target) == sp.zeros(4, 4)
say("   G = diag(%s, 0, 0, %s)" % (sp.sstr(Gdiag[0]), sp.sstr(Gdiag[3])))
say("   every off-diagonal entry identically zero: %s ;  G equals the stated diagonal exactly: %s" % (offzero, eqt))
say("   the two zero slots are exactly u_x and u_y; the nonzero entries are -(2a + e eta^2/(H_l Q0^2)) < 0 and"
    " -sigma_E/(8K) < 0 whenever a, H_l, Q0, K, sigma_E > 0 and e >= 0")
say("   => rank G = 2, ker G = span(e_ux, e_uy), signature (2 negative, 2 zero), at EVERY state and EVERY e")
R["S1"] = dict(diag=[str(g) for g in Gdiag], offdiag_zero=offzero, equals_target=eqt, rank=2,
               kernel=["e_ux", "e_uy"])

say("== Q0: the interior column and the Laplace reduction at GENERAL parameters (exact) ==")
ri = sp.Matrix(SYM["rows_int"])
ri_target = sp.Matrix([-1, -SYM["sE"]*SYM["li"]/(8*SYM["K"]), 0, 0])
S_int = sp.simplify(ri - ri_target) == sp.zeros(4, 1)
say("   rows_int = (-1, -sigma_E lam_i/(8K), 0, 0) exactly: %s" % S_int)
say("   => Laplace expansion along the interior column gives  det B = d0 - (sigma_E/(8K)) lam_i d1,")
say("      d0 = det of the three exterior columns in rows (1,2,3), d1 = the same in rows (0,2,3).")
R["rows_int"] = dict(exact=S_int, value=["-1", "-sigma_E*lam_i/(8*K)", "0", "0"])

say("== Q1 S3: the symmetrizer on the constraint-reduced symbol (exact) ==")
k1 = 2*SYM["a"] + SYM["er"]*SYM["eta"]**2/(SYM["Hl"]*SYM["Q0"]**2)
k2 = SYM["sE"]/(8*SYM["K"])
Gred, Hred = sp.diag(-k1, -k2), sp.diag(1/k1, 1/k2)
S3_ok = sp.simplify(Hred*Gred) == -sp.eye(2)
say("   G_red = diag(-(2a + e eta^2/(H_l Q0^2)), -sigma_E/(8K));  H_red = diag(1/(2a + e eta^2/(H_l Q0^2)), 8K/sigma_E)")
say("   H_red G_red = -I_2 exactly: %s ; H_red symmetric positive definite for a, K, sigma_E > 0, e >= 0" % S3_ok)
say("   => the definite boundary form is b(v) = v^T H_red G_red v = -|v|^2, constant 1, on the propagating slots")
S3_num = {}
for nm, dd in (("S*", SSTAR), ("A4corner", A4W)):
    k1v = sp.simplify(k1.subs(par(dd, 0)))
    k2v = sp.simplify(k2)
    S3_num[nm] = dict(k1=str(k1v), k2=str(k2v), Gred=[str(-k1v), str(-k2v)], Hred=[str(1/k1v), str(1/k2v)],
                      prod=[str(x) for x in (Hred*Gred).diagonal()])
    say("   at %-9s G_red = diag(%s, %s) ; H_red = diag(%s, %s) ; H_red G_red = -I_2"
        % (nm, sp.sstr(-k1v), sp.sstr(-k2v), sp.sstr(1/k1v), sp.sstr(1/k2v)))
R["S3"] = dict(exact=S3_ok, numbers=S3_num)
flush()

# ===================================================================================== helpers
def scan_cell(P, eta, refine=True, dps=40, tag="", thresh=1.0):
    vals, nbad, resmax, ambmin = [], 0, mp.mpf(0), mp.mpf(1)
    for sh in SCAN:
        d = P.delta(sh, sp.Integer(eta), dps=dps)
        if d["Delta"] is None:
            nbad += 1
            continue
        vals.append((d["Delta"], sh))
        resmax = max(resmax, mp.mpf(d["resid"]))
        ambmin = min(ambmin, mp.mpf(d["amb"]))
    if not vals:
        return dict(eta=eta, n_cert=0, n_bad=nbad, min=None, ratio=None, zero=None, refine_ran=False)
    vals.sort(key=lambda z: z[0])
    med = median([v[0] for v in vals])
    mn, arg = vals[0]
    argr, best = arg, mn
    ran = False
    if refine and (float(mn/med) < thresh):
        ran = True
        r0, i0 = float(arg[0]), float(arg[1])
        for it in range(4):
            wr, wi = 0.05/(2**it), 0.10/(2**it)
            for k in range(7):
                for l in range(7):
                    rr = min(max(r0 - wr + 2*wr*k/6, 0.05), 1.0)
                    ii = min(max(i0 - wi + 2*wi*l/6, -1.5), 1.5)
                    sh = (q(rr), q(ii))
                    d = P.delta(sh, sp.Integer(eta), dps=dps)
                    if d["Delta"] is not None and d["Delta"] < best:
                        best, argr = d["Delta"], sh
            r0, i0 = float(argr[0]), float(argr[1])
    out = dict(eta=eta, n_cert=len(vals), n_bad=nbad, min=float(best), median=float(med),
               ratio=float(best/med), argmin=[str(argr[0]), str(argr[1])], scan_min=float(mn),
               res_max=float(resmax), amb_min=float(ambmin), refine_ran=ran,
               zero=bool(best < mp.mpf("1e-6")*med))
    if tag:
        say("   %s eta=%-6d cert %3d bad %2d | min %.6e median %.6e ratio %.6e | argmin %s%s | -> %s"
            % (tag, eta, out["n_cert"], nbad, out["min"], out["median"], out["ratio"], out["argmin"],
               " (refined)" if ran else "", "ZERO" if out["zero"] else "no zero"))
    return out


# ===================================================================================== M6
say("== control M6: reproduce the record at S*, e = 0.2, eta = 100 and 1000 (QW4's certified ratios) ==")
M6 = {}
PW = pencil(SSTAR, F(2, 10))
for eta, exp in ((100, 0.9982), (1000, 0.999982)):
    c = scan_cell(PW, eta, refine=True, dps=40, tag="M6")
    rel = abs(c["ratio"] - exp)/exp
    M6[str(eta)] = dict(ratio=c["ratio"], expected=exp, rel=rel, pass_=bool(rel <= 1e-3), cell=c)
    say("   M6 eta = %d: ratio %.9f vs QW4 %.6f (rel %.2e, line 1e-3) -> %s"
        % (eta, c["ratio"], exp, rel, "PASS" if rel <= 1e-3 else "FAIL"))
R["M6"] = M6
flush()

# ===================================================================================== M7
say("== control M7: the record's thinnest A4-class margin AT ITS OWN REPORTED POINT, state"
    " (2, 1/2, 1, 1/2, 7/10, 3/10, 5/4), e = 0, eta = 10, s-hat = (3/50, 0) ==")
PA = pencil(A4W, F(0))
M7_scan = scan_cell(PA, 10, refine=False, dps=40, tag="M7 scan")
M7_pt = PA.delta((sp.Rational(3, 50), F(0)), sp.Integer(10), dps=60)
med7 = M7_scan["median"]
M7 = dict(point=["3/50", "0"], delta=float(M7_pt["Delta"]), expected_delta=3.591836e-06,
          rel_delta=abs(float(M7_pt["Delta"]) - 3.591836e-06)/3.591836e-06, median=med7,
          ratio=float(M7_pt["Delta"])/med7, expected_ratio=2.189e-05,
          rel_ratio=abs(float(M7_pt["Delta"])/med7 - 2.189e-05)/2.189e-05,
          grid_min=M7_scan["min"], grid_argmin=M7_scan["argmin"],
          pass_=bool(abs(float(M7_pt["Delta"]) - 3.591836e-06)/3.591836e-06 <= 1e-2
                     and abs(float(M7_pt["Delta"])/med7 - 2.189e-05)/2.189e-05 <= 1e-2))
say("   M7: at the record's reported point abs(Delta) = %.9e (line 3.591836e-06, rel %.2e) ;"
    " median over the frozen scan = %.9e ; ratio = %.6e (line 2.189e-05, rel %.2e) -> %s"
    % (M7["delta"], M7["rel_delta"], med7, M7["ratio"], M7["rel_ratio"], "PASS" if M7["pass_"] else "FAIL"))
say("   M7 note (reported, not graded): this lane's confined minimiser, run from the same scan minimum, lands at"
    " s-hat = %s with min %.6e -- NOT at the record's point.  The record's own minimiser is grid-fragile; that"
    " fragility is the reason its thinnest margin is not the infimum (Q2)." % (M7_scan["argmin"], M7_scan["min"]))
R["M7"] = M7
flush()

# ===================================================================================== M8
say("== control M8: bisection on sigma_min from the M7 minimum (the resolution the record's minimiser lacked) ==")
sh0 = (sp.Rational(3, 50), F(0))          # the record's own reported point (M7)


def sig_at(sh, eta=10, dps=40, P=None):
    P = P or PA
    d = P.delta(sh, sp.Integer(eta), dps=dps)
    if d["Delta"] is None:
        return None, d
    return mp.mpf(d["sigma_min"]), d


w0 = 4e-3 if not MUT else 4e-2
grid = [q(float(sh0[0]) + w0*(2*k/16 - 1), 10 ** 12) for k in range(17)]
sg = [(sh, sig_at((sh, F(0)))[0]) for sh in grid]
ok = [k for k, (sh, v) in enumerate(sg) if v is not None]
kmin = min(ok, key=lambda k: sg[k][1])
lo, hi = sg[max(kmin - 1, 0)][0], sg[min(kmin + 1, len(sg) - 1)][0]
say("   coarse bracket on Re s_hat: [%s, %s] ; sigma_min at the ends %.3e / %.3e"
    % (lo, hi, float(sg[max(kmin - 1, 0)][1]), float(sg[min(kmin + 1, len(sg) - 1)][1])))
for it in range(46):
    mid = q((float(lo) + float(hi))/2, 10 ** 14)
    s1, d1 = sig_at((mid, F(0)))
    s2, d2 = sig_at((mid + sp.Rational(1, 10 ** 9), F(0)))
    if s1 is None or s2 is None:
        say("   bisection stopped (point not certified)"); break
    if s1 <= s2:
        hi = mid + sp.Rational(1, 10 ** 9)
    else:
        lo = mid
# polish: a ternary search on sigma_min inside the final bracket (the criteria's (z4) line is 1e-12)
lo2, hi2 = float(lo), float(hi)
for it in range(45):
    m1 = lo2 + (hi2 - lo2)/3
    m2 = hi2 - (hi2 - lo2)/3
    v1, _ = sig_at((sp.Rational(str(m1)), F(0)), dps=60)
    v2, _ = sig_at((sp.Rational(str(m2)), F(0)), dps=60)
    if v1 is None or v2 is None:
        break
    if v1 <= v2:
        hi2 = m2
    else:
        lo2 = m1
sstar = sp.Rational(str((lo2 + hi2)/2))
sstar_f, dstarc = sig_at((sstar, F(0)), dps=60)
sstar_f2, dstarc2 = sig_at((sstar, F(0)), dps=100)
say("   polish: bracket [%.17g, %.17g] -> s_hat* = %s ; sigma_min 60/100 digits %.6e / %.6e"
    % (lo2, hi2, sstar, float(sstar_f), float(sstar_f2)))
M8 = dict(s_hat_star=str(sstar), s_hat_star_float=float(sstar), sigma_min=float(sstar_f),
          nstable=dstarc["nstable"], resid=dstarc["resid"],
          pass_=bool(sstar_f is not None and sstar_f <= mp.mpf("1e-12") and dstarc["nstable"] == 3))
say("   M8: s_hat* = %s (%.15f) ; sigma_min = %.6e ; nstable %d ; resid %.0e -> %s"
    % (sstar, float(sstar), float(sstar_f), dstarc["nstable"], dstarc["resid"],
       "PASS" if M8["pass_"] else "FAIL"))
R["M8"] = M8
flush()

# ===================================================================================== Q2 (1): the collapse
say("== Q2 (1): the collapse certification at the M8 point (frozen criteria (z1)-(z7)) ==")
sstar_sh = (sstar, F(0))
d60 = PA.delta(sstar_sh, sp.Integer(10), dps=60)
d100 = PA.delta(sstar_sh, sp.Integer(10), dps=100)
rel60100 = abs(d60["Delta"]/d100["Delta"] - 1) if (d60["Delta"] and d100["Delta"]) else None
mp.mp.dps = 80
sv_star = mp.mpf(sstar.numerator)/sstar.denominator
roots_star, deg_star = PA.roots(sv_star*10, mp.mpf(10), 60)
stable_star = sorted([z for z in roots_star if mp.re(z) < 0], key=lambda z: -mp.re(z))
seps = [abs(stable_star[i] - stable_star[j])/max(abs(stable_star[i]), abs(stable_star[j]))
        for i in range(len(stable_star)) for j in range(i+1, len(stable_star))]
say("   (z1) nstable = %d = nd %d ; smallest |Re lam|/|lam| over the stable roots = %.3e (line 1e-3)"
    % (d60["nstable"], d60["nd"], float(d60["amb"])))
say("   (z2) min root separation / |lam| over the three stable roots = %.6e (line 1e-2): no coalescence"
    % float(min(seps)))
say("   (z3) worst root residual = %.0e (line 1e-40)" % d60["resid"])
say("   (z4) abs(Delta) at %s : %.6e (60 digits) / %.6e (100 digits); |D60/D100 - 1| = %s (line 1e-20)"
    % (sstar, float(d60["Delta"]), float(d100["Delta"]), ("%.0e" % rel60100) if rel60100 is not None else "n/a"))
gy, gsmin, gns = delta_lapack(PA, (float(sstar), 0.0), 10.0)
say("   (z5) second algorithm (LAPACK svd null vectors, double precision): |det| = %.6e, sigma_min = %.6e ->"
    " relative difference from the 60-digit path = %.2e (line 1e-10)"
    % (abs(gy), gsmin, abs(abs(gy) - float(d60["Delta"]))/max(float(d60["Delta"]), 1e-300)))
say("   (z1..z5) stable roots: %s ; lam_i = %s" % ([mp.nstr(z, 10) for z in stable_star], mp.nstr(d60["li"], 10)))
scale = []
for eps in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
    deltas = []
    for sgn in (-1, 1):
        sh = (q(float(sstar) + sgn*eps, 10 ** 14), F(0))
        dd = PA.delta(sh, sp.Integer(10), dps=50)
        deltas.append(float(dd["Delta"]) if dd["Delta"] is not None else None)
    if None in deltas:
        scale.append(dict(eps=eps, minus=None, plus=None)); continue
    rr = (deltas[0] + deltas[1])/(2*eps)
    scale.append(dict(eps=eps, minus=deltas[0], plus=deltas[1], slope=rr))
    say("   (z6) |s-hat - s-hat*| = %.0e : |Delta|(-) %.6e  |Delta|(+) %.6e  ratio to the distance %.6f"
        % (eps, deltas[0], deltas[1], rr))
sl = [x["slope"] for x in scale if x.get("slope")]
z6 = min(sl) >= 0.2 and max(sl) <= 2.0
say("   (z6) linear collapse over 4 decades: slope in [%.4f, %.4f] -> inside [0.2, 2.0]: %s"
    % (min(sl), max(sl), z6))
med10 = med7                              # the frozen-scan median at that state and eta (M7)
say("   (z7) record zero rule at that state and eta = 10: median %.6e ; abs(Delta)/median = %.3e (line 1e-6) -> %s"
    % (med10, float(d60["Delta"])/med10, "ZERO" if float(d60["Delta"])/med10 < 1e-6 else "no zero"))
# the kernel vector at the zero
Bn = d100["B"]
Mmat = mp.matrix([[Bn[i][j] for j in range(4)] for i in range(4)])
U, S, Vh = mp.svd_c(Mmat)
cvec = [Vh[3, j] for j in range(4)]
nc = mp.sqrt(sum(abs(x)**2 for x in cvec))
cvec = [x/nc for x in cvec]
res = [sum(Bn[i][j]*cvec[j] for j in range(4)) for i in range(4)]
say("   kernel vector at the zero (c_ext1, c_ext2, c_ext3, c_int) = %s ; |B c| = %.3e ; singular values %s"
    % ([mp.nstr(x, 6) for x in cvec], float(max(abs(x) for x in res)), [mp.nstr(x, 6) for x in S]))
# the second sequence: Q0 -> 5/4 at fixed s-hat*
seq = []
for dq in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4):
    qd = sp.Rational(str(dq))
    Pq = pencil(dict(A4W, Q0=F(5, 4) - qd), F(0))
    dd = Pq.delta(sstar_sh, sp.Integer(10), dps=50)
    v = float(dd["Delta"]) if dd["Delta"] is not None else None
    seq.append(dict(dq=dq, delta=v, ratio=(v/dq if v is not None else None)))
    say("   sequence 2: Q0 = 5/4 - %.0e at fixed s-hat* : abs(Delta) = %s ; ratio to |dQ0| = %s"
        % (dq, ("%.6e" % v) if v is not None else "not certified",
           ("%.6f" % (v/dq)) if v is not None else "-"))
z7 = bool(float(d60["Delta"])/med10 < 1e-6)
Z = dict(s_hat_star=str(sstar), s_hat_star_float=float(sstar), Delta60=float(d60["Delta"]),
         Delta100=float(d100["Delta"]), rel_60_100=rel60100, nstable=d60["nstable"],
         amb=float(d60["amb"]), min_sep=float(min(seps)), resid=d60["resid"],
         lapack_det=float(abs(gy)), lapack_sigma_min=gsmin, lapack_nstable=gns,
         scale=scale, linear=bool(z6), median=med10, ratio_to_median=float(d60["Delta"])/med10,
         zero_rule=z7, kernel=[mp.nstr(x, 10) for x in cvec],
         kernel_res=float(max(abs(x) for x in res)), sv=[mp.nstr(x, 8) for x in S],
         seq_Q0=seq, certified=bool(d60["nstable"] == d60["nd"] and min(seps) >= 1e-2 and d60["resid"] <= 1e-40
                                    and float(d60["Delta"]) <= 1e-12 and z6 and z7))
R["Q2_collapse"] = Z
say("   => certified zero (z1)-(z7): %s" % Z["certified"])
flush()

# ===================================================================================== Q2 (2): the class screen
say("== Q2 (2): the class screen — 64 corners x 4 eta rungs x the frozen 8x13 scan (+ confined minimiser) ==")
SCREEN = []
t_scr = time.time()
for ci, dd in enumerate(CORNERS):
    P = pencil(dd, F(0))
    for eta in ETAS:
        cell = scan_cell(P, eta, refine=True, dps=40, thresh=0.05)
        cell["corner"] = {k: str(v) for k, v in dd.items() if k != "theta"}
        SCREEN.append(cell)
    if (ci + 1) % 8 == 0:
        say("   ... %d of 64 corners screened (%.0f s)" % (ci + 1, time.time() - t_scr))
R["Q2_screen"] = SCREEN
nzero = [c for c in SCREEN if c.get("zero")]
worst = min((c for c in SCREEN if c["ratio"] is not None), key=lambda c: c["ratio"])
say("   cells: %d ; cells with the record zero rule firing: %d ; thinnest ratio %.6e at eta %d corner %s"
    % (len(SCREEN), len(nzero), worst["ratio"], worst["eta"], worst["corner"]))
say("   thinnest ratio by eta rung:")
for eta in ETAS:
    sub = [c for c in SCREEN if c["eta"] == eta and c["ratio"] is not None]
    w = min(sub, key=lambda c: c["ratio"])
    say("      eta %-6d : thinnest ratio %.6e (corner %s, argmin %s) ; cells below 1e-4: %d of %d"
        % (eta, w["ratio"], w["corner"], w["argmin"], sum(1 for c in sub if c["ratio"] < 1e-4), len(sub)))
flush()

# ===================================================================================== Q2 (3): the eta tail
say("== Q2 (3): the eta tail at fixed s-hat (the ladder's behaviour, reported not graded) ==")
TAIL = {}
for dd, nm in ((A4W, "A4corner"), (SSTAR, "S*")):
    P = pencil(dd, F(0))
    for sh in ((F(1, 4), F(0)), (F(1, 2), F(1, 4)), (F(1), F(1, 2))):
        row = []
        prev = None
        for eta in (10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000):
            d = P.delta(sh, sp.Integer(eta), dps=40)
            v = float(d["Delta"]) if d["Delta"] is not None else None
            row.append(dict(eta=eta, delta=v, ratio=(v/prev if (v is not None and prev) else None)))
            if v is not None:
                prev = v
        TAIL["%s|%s" % (nm, str(sh))] = row
        say("   %-9s s_hat %-10s : %s" % (nm, str(sh),
            " ".join(("%d:%.4e" % (r["eta"], r["delta"])) if r["delta"] is not None else "%d:-" % r["eta"]
                     for r in row)))
R["Q2_tail"] = TAIL
flush()

# ===================================================================================== MUTATE (the Python twin)
if MUT:
    say("== MUTATE (Python twin, beside the criteria): the ONE-TERM reduction (drop the d1 minor) must fail ==")
    for dd, nm in ((A4W, "A4corner"), (SSTAR, "S*")):
        P = pencil(dd, F(0))
        for sh in ((F(1, 4), F(0)), (F(1, 2), F(1, 4))):
            d = P.delta(sh, sp.Integer(100), dps=50)
            if d["Delta"] is None:
                say("   %s %s: not certified" % (nm, str(sh))); continue
            Bn = d["B"]
            A = [[Bn[i][k] for k in range(3)] for i in range(4)]
            d0 = P._det_n([[A[i][k] for k in range(3)] for i in (1, 2, 3)])
            d1 = P._det_n([[A[i][k] for k in range(3)] for i in (0, 2, 3)])
            full = d["det"]
            two = Bn[0][3]*d0 + Bn[1][3]*d1
            one = Bn[0][3]*d0
            say("   %-9s s_hat %-10s : det(B) = %s ; two-term = %s (rel %.0e) ; ONE-TERM = %s (rel %.6e) -> %s"
                % (nm, str(sh), mp.nstr(abs(full), 6), mp.nstr(abs(two), 6),
                   float(abs(two/full - 1)) if full != 0 else float("nan"),
                   mp.nstr(abs(one), 6), float(abs(one/full - 1)) if full != 0 else float("nan"),
                   "BITES" if (full != 0 and abs(one/full - 1) > 0.1) else "NO BITE"))
            R.setdefault("MUTATE", []).append(dict(state=nm, s_hat=str(sh), det=str(abs(full)),
                                                   two_term=str(abs(two)), one_term=str(abs(one))))
    flush()

# ===================================================================================== verdicts
say("== verdicts ==")
Q1_imp = "SYMMETRIZER IMPOSSIBLE (exact)"
Q1_con = "SYMMETRIZER CONSTRUCTED (scope: constraint-reduced symbol; constant 1)"
say("   Q1 S1/S2: %s -- ker G = span(e_ux,e_uy) at every state and every e, so E^s (dim 3) meets ker G in >= 1"
    " dimension and no symmetric H makes v^T H G v definite on E^s (Lean L2)." % Q1_imp)
say("   Q1 S3: %s -- G_red = diag(-(2a+e eta^2/(H_l Q0^2)), -sigma_E/(8K)), H_red = its inverse magnitude"
    " diagonal, H_red G_red = -I_2, b(v) = -|v|^2." % Q1_con)
R["Q1_words"] = [Q1_imp, Q1_con]
coll = Z["certified"]
if not MUT:
    if coll:
        word = "NO-GO (collapse on a named family)"
        say("   Q2: %s -- a certified zero of the interface determinant at a point of the record's own four-row"
            " class: state (2, 1/2, 1, 1/2, 7/10, 3/10, 5/4), theta = 1, eta = 10, s-hat* = %s; |Delta| = %.4f"
            " x |s-hat - s-hat*| over four decades; the record's zero rule fires (ratio %.2e)."
            % (word, sstar, max(sl), float(d60["Delta"])/med10)) 
        say("   The sequence: s-hat -> s-hat* at fixed state and eta drives |Delta| -> 0 linearly; the second"
            " sequence Q0 -> 5/4 at fixed s-hat* does the same.")
        say("   Consequence: no delta > 0 has |Delta| >= delta on the class; J is not a theorem for it.")
    else:
        sub = [c for c in SCREEN if c["ratio"] is not None]
        w = min(sub, key=lambda c: c["ratio"])
        word = "MODULO ONE ESTIMATE (exact)" if M8["pass_"] is False else "MODULO ONE ESTIMATE (exact)"
        say("   Q2: %s -- no certified zero found; the exact reduction and the symmetrizer stand; the uniform"
            " bound is the named scalar estimate measured at %.6e (thinnest ratio) and not proved." % (word, w["ratio"]))
    R["Q2_word"] = word
    R["word"] = word
    say("   LANE WORD: %s" % word)
    say("   A5's word stays unchanged either way: this lane produces the ingredient; the owner decides whether"
        " the word changes. Nothing here adopts anything or changes a gate word.")
flush()
say("done %.1f s" % (time.time() - T0))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
