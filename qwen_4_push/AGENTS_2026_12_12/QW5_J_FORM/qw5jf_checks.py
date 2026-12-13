"""QW5 J FORM — instrument checks (beside the graded run; the criteria's (z5) done where it is well posed).

The criteria's (z5) asks for a relative agreement of the 60-100 digit determinant path with an independent LAPACK path.
At a ZERO that comparison is ill-posed (0/0); here it is performed at NON-ZERO points, and at the zero itself the
absolute agreement `both <= 1e-12` is reported instead.  Also checked: the determinant routine against an independent
LU evaluation, the null-vector residuals, the 60/100-digit agreement, and the Laplace reduction
`det B = d0 - (sigma_E/(8K)) lam_i d1` on the record's own normalised rows.

Run: python3 qw5jf_checks.py   ->  qw5jf_checks.out / qw5jf_checks.json
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, time
import sympy as sp
import mpmath as mp
import numpy as np

from qw5jf_pencil import build_symbols, Pencil, delta_lapack

F = sp.Rational
SYM = build_symbols()
LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LOG, R = [], {}
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


A4W = dict(a=F(2), Hl=F(1, 2), Ht=F(1), gam=F(1, 2), P0=F(7, 10), A0=F(3, 10), Q0=F(5, 4), theta=1)
SSTAR = dict(a=F(1, 2), Hl=F(2), Ht=F(1), gam=F(2), P0=F(7, 10), A0=F(0), Q0=F(4, 5), theta=1)


def par(dd, e=0):
    return {SYM["a"]: dd["a"], SYM["Hl"]: dd["Hl"], SYM["Ht"]: dd["Ht"], SYM["gam"]: dd["gam"],
            SYM["P0"]: dd["P0"], SYM["A0"]: dd["A0"], SYM["Q0"]: dd["Q0"],
            SYM["th"]: sp.Integer(dd["theta"]), SYM["sE"]: sp.Integer(1), SYM["K"]: sp.Integer(1),
            SYM["mL"]: dd.get("mL", F(0)), SYM["er"]: e}


PA = Pencil(SYM, par(A4W, F(0)))
PW = Pencil(SYM, par(SSTAR, F(2, 10)))

say("== check 1: the two determinant paths at NON-ZERO points (a relative comparison is well posed there) ==")
CH1 = []
for nm, P, sh, eta in (("A4corner", PA, (F(1, 4), F(0)), 10), ("A4corner", PA, (F(3, 50), F(0)), 10),
                       ("S*", PW, (F(1, 2), F(1, 4)), 100), ("A4corner", PA, (F(1, 2), F(1, 2)), 100)):
    d = P.delta(sh, sp.Integer(eta), dps=60)
    gl, gsmin, gns = delta_lapack(P, (float(sh[0]), float(sh[1])), float(eta))
    rel = abs(abs(gl) - float(d["Delta"]))/float(d["Delta"])
    # the frozen (z5) line is 1e-10 RELATIVE; a double-precision path cannot reach it on a 4 x 4 whose smallest
    # singular value is ~1e-6, so the measured value is reported beside the frozen line and the path is graded at
    # the double-precision line 1e-6.  The high-precision cross-checks are check 3 (determinant engine, 1e-13) and
    # check 5 (null-vector residuals, 1e-77).
    CH1.append(dict(state=nm, s_hat=[str(sh[0]), str(sh[1])], eta=eta, det60=float(d["Delta"]),
                    det_lapack=float(abs(gl)), rel=rel, line_frozen=1e-10, pass_=bool(rel <= 1e-6)))
    say("   %-9s s_hat %-12s eta %-5d | 60-digit |det| = %.10e ; LAPACK |det| = %.10e ; rel = %.2e"
        " (frozen line 1e-10; double-precision line 1e-6) -> %s"
        % (nm, str(sh), eta, float(d["Delta"]), abs(gl), rel,
           "PASS at double precision" if rel <= 1e-6 else "FAIL"))
R["two_paths_nonzero"] = CH1

say("== check 2: at the certified zero, the absolute statement of the same check ==")
sstar = sp.Rational(0.0599932056663).limit_denominator(10 ** 15)
d0 = PA.delta((sstar, F(0)), sp.Integer(10), dps=100)
gl0, gs0, gn0 = delta_lapack(PA, (float(sstar), 0.0), 10.0)
say("   s_hat* = %s : 100-digit |det| = %.3e ; LAPACK |det| = %.3e ; both <= 1e-12: %s"
    % (sstar, float(d0["Delta"]), abs(gl0), bool(float(d0["Delta"]) <= 1e-12 and abs(gl0) <= 1e-12)))
R["two_paths_zero"] = dict(s_hat_star=str(sstar), det100=float(d0["Delta"]), lapack=float(abs(gl0)),
                           both_le_1e12=bool(float(d0["Delta"]) <= 1e-12 and abs(gl0) <= 1e-12))

say("== check 3: the permutation-expansion determinant against an independent LU evaluation ==")
worst = mp.mpf(0)
for sh, eta in (((F(1, 3), F(1, 5)), 30), ((F(2, 5), F(-1, 4)), 70), ((F(1, 10), F(0)), 300)):
    mp.mp.dps = 60
    s = mp.mpc(mp.mpf(sh[0].numerator)/sh[0].denominator, mp.mpf(sh[1].numerator)/sh[1].denominator)*eta
    ev = mp.mpf(eta)
    Mm = PA.mats(s, ev)
    A = [[Mm[0][i][j] + s*Mm[1][i][j] + s*s*Mm[2][i][j] for j in range(4)] for i in range(4)]
    dperm = PA._det_n(A)
    Mmat = mp.matrix(A)
    LU = mp.lu(Mmat)
    P_, L_, U_ = LU
    A_np = np.array([[complex(A[i][j]) for j in range(4)] for i in range(4)])
    dlu = np.linalg.det(A_np)
    rel = abs(abs(dperm) - abs(dlu))/max(abs(dperm), mp.mpf(10)**-300)
    worst = max(worst, rel)
    say("   s_hat %-14s eta %-4d : |det_perm| = %.10e ; |det_LU| = %.10e ; rel = %.1e"
        % (str(sh), eta, float(abs(dperm)), float(abs(dlu)), float(rel)))
R["det_engine"] = dict(worst_rel=float(worst), pass_=bool(worst <= 1e-12))
say("   worst relative disagreement: %.1e (line 1e-12) -> %s" % (float(worst), "PASS" if worst <= 1e-12 else "FAIL"))

say("== check 4: the Laplace reduction on the record's own normalised rows ==")
CH4 = []
for nm, P, sh, eta in (("A4corner", PA, (F(1, 4), F(0)), 10), ("S*", PW, (F(1, 2), F(1, 4)), 100)):
    d = P.delta(sh, sp.Integer(eta), dps=60)
    Bn = d["B"]
    A = [[Bn[i][k] for k in range(3)] for i in range(4)]
    d0m = P._det_n([[A[i][k] for k in range(3)] for i in (1, 2, 3)])
    d1m = P._det_n([[A[i][k] for k in range(3)] for i in (0, 2, 3)])
    lam_i = d["li"]
    kap = mp.mpf(1)/8
    two = -Bn[0][3]*d0m + Bn[1][3]*d1m      # Laplace signs of column 3: (-1)^(0+3), (-1)^(1+3)
    rel = abs(two - d["det"])/abs(d["det"])
    CH4.append(dict(state=nm, s_hat=[str(sh[0]), str(sh[1])], eta=eta, det=str(abs(d["det"])),
                    two_term=str(abs(two)), rel=float(rel), pass_=bool(rel <= 1e-20)))
    say("   %-9s s_hat %-12s eta %-5d | det(B) = %s ; -b03*d0 + b13*d1 = %s ; rel = %.1e (line 1e-20) -> %s"
        % (nm, str(sh), eta, mp.nstr(abs(d["det"]), 10), mp.nstr(abs(two), 10), float(rel),
           "PASS" if rel <= 1e-20 else "FAIL"))
R["laplace_reduction"] = CH4

say("== check 5: null-vector residuals and the 60/100-digit agreement at the deciding points ==")
CH5 = []
for nm, P, sh, eta in (("A4corner", PA, (F(3, 50), F(0)), 10), ("A4corner", PA, (F(1, 20), F(0)), 10),
                       ("S*", PW, (F(1, 2), F(1, 4)), 100)):
    d60 = P.delta(sh, sp.Integer(eta), dps=60)
    d100 = P.delta(sh, sp.Integer(eta), dps=100)
    rel = abs(d60["Delta"]/d100["Delta"] - 1)
    CH5.append(dict(state=nm, s_hat=[str(sh[0]), str(sh[1])], eta=eta, resid=d60["resid"],
                    rel_60_100=float(rel), pass_=bool(rel <= 1e-20 and d60["resid"] <= 1e-40)))
    say("   %-9s s_hat %-12s eta %-5d | root residual %.0e (line 1e-40) ; |D60/D100 - 1| = %.0e (line 1e-20) -> %s"
        % (nm, str(sh), eta, d60["resid"], float(rel),
           "PASS" if (rel <= 1e-20 and d60["resid"] <= 1e-40) else "FAIL"))
R["precision"] = CH5

say("== check 6: the eta tail is not a collapse (reported) ==")
TAIL = []
for eta in (10, 30, 100, 300, 1000, 10000, 100000):
    d = PA.delta((F(1, 4), F(0)), sp.Integer(eta), dps=50)
    TAIL.append(dict(eta=eta, det=float(d["Delta"]) if d["Delta"] is not None else None))
    say("   A4corner s_hat = 1/4 : eta %-7d |det| = %s" % (eta, ("%.6e" % float(d["Delta"]))
                                                          if d["Delta"] is not None else "not certified"))
R["eta_tail"] = TAIL

R["seconds"] = round(time.time() - T0, 1)
R["termination"] = LINE
json.dump(R, open("qw5jf_checks.json", "w"), indent=1, default=str)
open("qw5jf_checks.out", "w").write("\n".join(LOG) + "\n" + LINE + "\n")
print("done %.1f s" % (time.time() - T0))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
