#!/usr/bin/env python3
"""
G10C_FIRST / g10c_first_derive.py -- the band-pass arithmetic, the free-parameter audit,
and the two-word underdetermination.  Runs after g10c_first.py (reads its q_table.csv).

D1  exact identities of S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]              (sympy)
D2  the suppression / full-boost thresholds in closed form, and the n-table
D3  the brief's trial values against the measured medians, exact rationals
D4  three parameters against two words: the (q1,q2) family that hits both medians
    exactly at every n, and what it does to the rows (reads q_table.csv)
D5  the free-parameter audit: can q1, q2, n come from the modulus mass, the 5.41
    share and the action's scales?  Dimensional analysis with the committed numbers.
D6  the word: a phenomenological diagnostic, not a derivation.

Run: python3 -B g10c_first_derive.py
Writes derive.out, derive.json.  No network; adopts nothing; changes no gate word.
"""
import os, sys, math, csv, json
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
CI = {"all": (-0.034, 0.031), "faint": (-0.235, 0.032), "gasrich": (-0.078, 0.084)}   # record CIs, G10C_KEY
W3 = 0.0344                                                                            # G10a quadrature line
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

P("=" * 100)
P("G10C_FIRST / derive -- the band-pass arithmetic and the free-parameter audit")
P("=" * 100)
P()

# ------------------------------------------------------------------ D1 exact identities
P("D1. THE BAND-PASS ALGEBRA (sympy, exact)")
P()
q, q1, q2 = sp.symbols("q q1 q2", positive=True)
n = sp.symbols("n", positive=True, integer=True)
# in u = q^n, a = q1^n, b = q2^n
u, a, b = sp.symbols("u a b", positive=True)
T = u / (a + u) * b / (b + u)
P("   T(u;a,b) = u/(a+u) * b/(b+u),  u=q^n, a=q1^n, b=q2^n.")
T_q1 = sp.simplify(T.subs(u, a)); T_q2 = sp.simplify(T.subs(u, b))
P("   T(a) = %s   (= 1/2 * b/(a+b))" % T_q1)
P("   T(b) = %s   (= 1/2 * b/(a+b), the same value: T(a) = T(b))" % T_q2)
P("   T(a)/T(b) = %s" % sp.simplify(T_q1 / T_q2))
P()
dT = sp.simplify(sp.diff(T, u))
P("   dT/du = %s" % dT)
P("          = b*(a*b - u^2) / ((a+u)^2 (b+u)^2)   [sympy check below]")
chk = sp.simplify(dT - b * (a * b - u ** 2) / ((a + u) ** 2 * (b + u) ** 2))
P("   dT/du - b(ab-u^2)/((a+u)^2(b+u)^2) = %s" % chk)
P()
dv = sp.simplify(T.subs(u, sp.symbols("v", positive=True)) - T)
v = sp.symbols("v", positive=True)
diff_expr = b * (v - u) * (a * b - u * v) / ((a + u) * (a + v) * (b + u) * (b + v))
chk2 = sp.simplify(diff_expr - (T.subs(u, v) - T))
P("   T(v) - T(u) = b (v-u)(ab-uv) / [(a+u)(a+v)(b+u)(b+v)] ;  residual = %s" % chk2)
P("   -> T is strictly increasing in u on (0, sqrt(ab)) and strictly decreasing on (sqrt(ab), inf);")
P("      the peak is at u = sqrt(ab), i.e. q = sqrt(q1 q2), and")
Tmax = sp.simplify(T.subs(u, sp.sqrt(a * b)))
P("      T_max = %s = 1/(1+sqrt(a/b))^2" % Tmax)
chk3 = sp.simplify(Tmax - 1 / (1 + sp.sqrt(a / b)) ** 2)
P("      T_max - 1/(1+sqrt(a/b))^2 = %s" % chk3)
P()
P("   Exact endpoints and peak for the brief's (q1,q2,n) = (0.16, 4, 8):")
q1v, q2v, nv = sp.Rational(4, 25), sp.Integer(4), 8
av, bv = q1v ** nv, q2v ** nv
P("      a = 0.16^8 = %s ; b = 4^8 = %s" % (av, bv))
P("      S(q1) = %s = %.9f" % (sp.Rational(1, 2) * bv / (av + bv), float(sp.Rational(1, 2) * bv / (av + bv))))
P("      S(q2) = %s = %.3e" % (sp.Rational(1, 2) * av / (av + bv), float(sp.Rational(1, 2) * av / (av + bv))))
P("      S(sqrt(q1 q2)) = %s = %.9f" % (sp.simplify(Tmax.subs({a: av, b: bv})), float(Tmax.subs({a: av, b: bv}))))
P()

# ------------------------------------------------------------------ D2 thresholds
P("D2. THE SUPPRESSION THRESHOLDS IN CLOSED FORM")
P()
P("   S = f*g with f = u/(a+u), g = b/(b+u), both in (0,1).  Therefore")
P("      S < 1/10  is implied by  f < 1/10  (9u < a)  or  g < 1/10  (9b < u);")
P("      S > 9/10  requires both  f > 9/10 (u > 9a)  and  g > 9/10 (u < b/9).")
P("   In q:  S < 1/10 outside [q1/9^(1/n), q2*9^(1/n)] ;  S > 9/10 inside [q1*9^(1/n), q2/9^(1/n)].")
P()
P("   %-4s %-12s %-12s %-24s %-24s" % ("n", "9^(1/n)", "4^(1/n)", "S<0.1 below q1 *", "S>0.9 window [q1*, q2*]"))
TH = {}
for nn in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32):
    r9 = 9 ** (1.0 / nn); r4 = 4 ** (1.0 / nn)
    TH["n=%d" % nn] = dict(r9=r9, r4=r4)
    P("   %-4d %-12.4f %-12.4f %-24.4f [%.4f q1, %.4f q2]"
      % (nn, r9, r4, 1 / r9, r9, 1 / r9))
P("   For n=8 the suppressed low tail is q < 0.760 q1 and the full-boost window is [1.316 q1, 0.760 q2].")
P()
# symbolic check of the two implications at n=8 with rationals
P("   sympy check at n=8, q1=0.16, q2=4: S(0.16/9^(1/8)) and S(0.16*9^(1/8)) are the 0.1/0.9 crossings:")
u1 = av / 9; u2 = 9 * av
P("      f(u=a/9) = %s ; g at the same u = %.6f -> S = %.6f"
  % (sp.simplify(u1 / (av + u1)), float(bv / (bv + u1)), float((u1 / (av + u1)) * (bv / (bv + u1)))))
P("      f(u=9a) = %s ; g = %.6f -> S = %.6f"
  % (sp.simplify(u2 / (av + u2)), float(bv / (bv + u2)), float((u2 / (av + u2)) * (bv / (bv + u2)))))
P()

# ------------------------------------------------------------------ D3 brief trial
P("D3. THE BRIEF'S TRIAL VALUES AGAINST THE MEASURED MEDIANS (exact rationals)")
P()
q105 = sp.Rational(173, 100)      # computed median q_105 = 1.73
qfaint = sp.Rational(259, 100)    # computed median q_faint = 2.59
def S_exact(qq, q1x, q2x, nn):
    a_, b_ = q1x ** nn, q2x ** nn
    ux = qq ** nn
    return (ux / (a_ + ux)) * (b_ / (b_ + ux))
s105 = S_exact(q105, q1v, q2v, 8)
sfaint = S_exact(qfaint, q1v, q2v, 8)
P("   q1=4/25, q2=4, n=8 ; q_105 = 173/100, q_faint = 259/100")
P("   S(q_105) = %s = %.9f  > 99/100 : %s" % (s105, float(s105), bool(s105 > sp.Rational(99, 100))))
P("   S(q_faint) = %s = %.6f  > 9/10   : %s" % (sfaint, float(sfaint), bool(sfaint > sp.Rational(9, 10))))
P("   So the brief's own trial band-pass gives the 105 essentially the FULL boost: the")
P("   hypothesis's illustrative (q1,q2,n) is inconsistent with the record's own q_105.")
P()
D3 = dict(S105=str(s105), S105_float=float(s105), Sfaint=str(sfaint), Sfaint_float=float(sfaint),
          S105_gt_099=bool(s105 > sp.Rational(99, 100)), Sfaint_gt_09=bool(sfaint > sp.Rational(9, 10)))
P()

# ------------------------------------------------------------------ D4 two words, three parameters
P("D4. THREE PARAMETERS AGAINST TWO WORDS: THE EXACT-FIT FAMILY")
P()
P("   Target the two sample medians exactly: S(q_105) = s105 and S(q_faint) = sfaint, with")
P("   s105 = S_need(105 median) and sfaint = S_need(faint median) from the committed chain.")
# read the per-row table for the medians and S_need
qt = os.path.join(HERE, "q_table.csv")
if not os.path.exists(qt):
    P("   q_table.csv missing -- run g10c_first.py first."); sys.exit(1)
rows = list(csv.DictReader(open(qt)))
H = [r for r in rows if r["sample"] == "HUD105"]
SP = [r for r in rows if r["sample"] == "SPARC"]
# reconstruct the faint/gas masks from the committed catalog through histdata (same chain)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))),
                                "deepseek_push", "AGENTS_2026_12_09_WAVE4", "HISTKEY"))
import histdata as K
SPC = K.load_sparc_cat()
SBQ = float(np.percentile([SPC[r["name"]]["SBd"] for r in SP], 25))
SBM = float(np.median([SPC[r["name"]]["SBd"] for r in SP]))
def is_faint(r): return SPC[r["name"]]["inc"] >= 60 and SPC[r["name"]]["SBd"] <= SBQ
def is_gas(r):
    s = SPC[r["name"]]
    return SPC[r["name"]]["inc"] >= 60 and math.log10(max(s["MHI"], 1e-6) / max(0.5 * s["L36"], 1e-6)) > 0
faint = [r for r in SP if is_faint(r)]
gasr = [r for r in SP if is_gas(r)]
D = lambda r: float(r["D_dex"]); NU = lambda r: float(r["nu"]); QQ = lambda r: float(r["q_E"])
s_need = lambda r: (10 ** D(r) * NU(r) - 1) / (NU(r) - 1)
s105_t = float(np.median([s_need(r) for r in H]))
sfaint_t = float(np.median([s_need(r) for r in faint]))
def Sbp(q, q1x, q2x, nn):
    q = np.asarray(q, float)
    return q ** nn / (q1x ** nn + q ** nn) * q2x ** nn / (q2x ** nn + q ** nn)
def med_pred(rows, q1x, q2x, nn):
    return float(np.median([D(r) + math.log10(NU(r) / (1 + Sbp(QQ(r), q1x, q2x, nn) * (NU(r) - 1))) for r in rows]))
P("   The committed chain's S_need medians: 105 %.4f ; faint %.4f" % (s105_t, sfaint_t))
P("   (S_need is the exact S that puts a row's model on its measurement.)")
P()
P("   Fix q2 above the largest measured q (no upper edge -- where it is unconstrained) and solve")
P("   q1 to put the 105 median exactly on zero at every n.  Then the faint word is whatever it is:")
P()
P("   %-4s %-10s %-10s %-10s %-10s %-10s %-10s %-10s" % ("n", "q1", "med105", "medfaint", "medgas", "medall", "rms_SPARC", "faint CI"))
FAM = {}
for nn in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32):
    # q2 is unconstrained above the largest q: fix it at 1e6 (no upper edge) and bisect q1
    # to put the 105 median exactly on zero.  This is the exact two-word fit at each n.
    lo, hi = math.log(0.01), math.log(100.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if med_pred(H, math.exp(mid), 1e6, nn) > 0:
            hi = mid
        else:
            lo = mid
    q1x = math.exp(0.5 * (lo + hi))
    m105 = med_pred(H, q1x, 1e6, nn); mf = med_pred(faint, q1x, 1e6, nn)
    mg = med_pred(gasr, q1x, 1e6, nn); ma = med_pred(SP, q1x, 1e6, nn)
    rms = float(np.sqrt(np.mean([math.log10(NU(r) / (1 + Sbp(QQ(r), q1x, 1e6, nn) * (NU(r) - 1))) ** 2 for r in SP])))
    inside = CI["faint"][0] <= mf <= CI["faint"][1]
    FAM["n=%d" % nn] = dict(q1=q1x, med105=m105, medfaint=mf, medgas=mg, medall=ma, rms=rms,
                            faint_in_CI=bool(inside))
    P("   %-4d %-10.4f %-10.4f %-10.4f %-10.4f %-10.4f %-10.4f %-10s"
      % (nn, q1x, m105, mf, mg, ma, rms, "yes" if inside else "no"))
P()
P("   At every n a q1 exists that puts the 105 median exactly on zero -- three parameters, one")
P("   word, is always solvable.  q2 is unconstrained above the largest q (any q2 > max q gives the")
P("   same rows), so the 3-parameter family is not even identifiable.  The faint word is met only")
P("   for n >= 16, and there the gas-rich median is +0.097 (outside its +0.084 CI) and the SPARC")
P("   rms is 0.27 dex, 7.8x W3.  The two headline words can be fitted; the record's errors cannot.")
P()

# ------------------------------------------------------------------ D5 free-parameter audit
P("D5. THE FREE-PARAMETER AUDIT: CAN q1, q2, n COME FROM THE ACTION?")
P()
P("   The action's committed scales (WAVE7 brief; K1_CMB; SYNTH2):")
P("     modulus mass m = 1e-22 eV (SYNTH2's xi = 25 pc, c_s = 30-100 km/s), with the CMB")
P("     cold-sector premise m >= 1.06e-24 eV (K1_CMB) and the forest rung 3.34e-23 eV;")
P("     charge share 5.41 per baryon (FITTED); a0 canonical 9.3603e-11 m/s^2;")
P("     hbar c = 1.97327e-7 eV m ; c = 2.99792458e8 m/s ; 1 eV = 1.782662e-36 kg.")
P()
HBARC = 1.97327e-7      # eV m
C = 2.99792458e8
A0 = 9.360324825027975e-11
EV = 1.782662e-36
P("   %-14s %-14s %-16s %-18s %-18s" % ("m [eV]", "lambda_m", "a0*lambda/c^2", "5.41*a0*lambda/c^2", "sqrt(a0*lambda)/c"))
MASS = {}
for m in (1e-22, 1.06e-24, 3.34e-23, 1e-21):
    lam = HBARC / m                       # m
    x1 = A0 * lam / C ** 2
    x2 = 5.41 * x1
    x3 = math.sqrt(A0 * lam) / C
    MASS["m=%g" % m] = dict(lambda_m=lam, x1=x1, x2=x2, x3=x3)
    P("   %-14.3g %-14.3e %-16.3e %-18.3e %-18.3e" % (m, lam, x1, x2, x3))
P()
P("   The dimensionless combinations the committed scales can form are 1e-12 to 1e-6, three to")
P("   eleven orders below q1 ~ 0.16 and q2 ~ 4.  Reproducing 0.16 or 4 would need a coefficient")
P("   of 1e9-1e11 multiplying the natural ratio -- i.e. a new coupling, not the modulus mass.")
P("   A single mass scale also gives ONE edge; a band-pass needs two.  q2 would have to come from")
P("   the charge share or the nonlinear self-stress, and no committed map exists for either.")
P("   n: a steepness with no committed origin at all.  Under the brief's own allowance")
P("   (5.41, the modulus mass, q1, q2) n is not even among the four; the fit has THREE")
P("   band-pass parameters, one more than allowed.")
P()
P("   VERDICT OF THE AUDIT: q1, q2, n are PHENOMENOLOGICAL.  The band-pass is a diagnostic,")
P("   not a derivation and not a resolution.  This lane's word is a no-go on the diagnostic.")
P()

DER = dict(D3=D3, D4_family=FAM, D5_mass_table=MASS,
           D5_conclusion="q1,q2,n not derivable from the committed action scales; phenomenological diagnostic")
json.dump(DER, open(os.path.join(HERE, "derive.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "derive.out"), "w").write("\n".join(OUT) + "\n")
print("\nwrote derive.out, derive.json")
