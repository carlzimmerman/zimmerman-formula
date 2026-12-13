"""QW4 HCK1 JUNCTION — verification that the re-instantiated model is the record's (delivered numbers).
V1 exact polynomial against the float pencil `det M` at moderate scales; V2 the A5 eta = 100 KL value and
ratio; V3 the A5 `lop` QZ path at eta = 100 on the frozen scan. Run: python3 qw4_verify.py
"""
import sys, json, time
from fractions import Fraction as F
import sympy as sp
import numpy as np

from qw4_core import *
from qw4_pencil import build_symbols, Pencil, ev_mp, nullvec, det4_mp

LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

T0 = time.time()
out = {"lane": "QW4_HCK1_JUNCTION", "kind": "verification"}
SYM = build_symbols()
a, Hl, Ht, gam, P0, A0, Q0, th, sE, K, mL, er = [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")]
SSTAR = [sp.Rational(1,2), sp.Rational(2), sp.Rational(1), sp.Rational(2), sp.Rational(7,10), sp.Rational(0), sp.Rational(4,5)]
KEYS = ["a", "Hl", "Ht", "gam", "P0", "A0", "Q0"]
PAR = {SYM["sE"]: sp.Rational(1), SYM["K"]: sp.Rational(1), SYM["mL"]: sp.Rational(0),
       SYM["th"]: sp.Rational(1), SYM["er"]: sp.Rational(1,5)}
for k, v in zip(KEYS, SSTAR): PAR[SYM[k]] = v
pen = Pencil(SYM, PAR)
say("== build", round(time.time()-T0, 1), "s")

# V1: exact det polynomial against the float det at moderate scales
fM = [sp.lambdify([SYM["s"], SYM["eta"]] + [a,Hl,Ht,gam,P0,A0,Q0,th,sE,K,mL,er], m, "numpy")
      for m in (SYM["M0s"], SYM["M1s"], SYM["M2s"])]
PARF = [0.5, 2.0, 1.0, 2.0, 0.7, 0.0, 0.8, 1.0, 1.0, 1.0, 0.0, 0.2]
worst = 0.0; rows = []
for (sv, ev) in [((F(5), F(0)), (F(10), F(0))), ((F(1,2), F(3,2)), (F(5), F(0))), ((F(2), F(1)), (F(4), F(0)))]:
    poly = pen.det_poly(sv, ev)
    M0, M1, M2 = [np.array(f(float(sv[0])+1j*float(sv[1]), float(ev[0]), *PARF), dtype=complex) for f in fM]
    for tv in (0.0, 1.0, -2.0):
        ex = peval(poly, GR(F(tv)))
        fl = np.linalg.det(M0 + tv*M1 + tv*tv*M2)
        rel = abs(complex(float(ex.re), float(ex.im)) - fl)/max(abs(fl), 1e-300)
        worst = max(worst, rel); rows.append((str(sv), str(ev), tv, rel))
say(f"== V1 exact polynomial vs float det M at 9 (point, lambda): worst relative {worst:.3e} (threshold 1e-10)")
out["V1"] = dict(worst=worst, pass_=bool(worst <= 1e-10), rows=rows)

# V2: the A5 eta = 100 value and ratio
d100 = pen.delta((F(100), F(0)), (F(100), F(0)), 60)
rel_a5 = abs(float(d100["Delta"])/2.283478e-3 - 1)
say(f"== V2 certified Delta at eta 100, s-hat (1,0): {mp.nstr(d100['Delta'],10)} vs A5's printed 2.283478e-03,"
    f" relative {rel_a5:.2e} (threshold 1e-6) -> {'PASS' if rel_a5 <= 1e-6 else 'FAIL'}")
out["V2"] = dict(Delta=str(d100["Delta"]), a5=2.283478e-3, rel=rel_a5, pass_=bool(rel_a5 <= 1e-6))

# V3: the A5 lop path at eta = 100 on the frozen scan
from scipy.linalg import ordqz
fM012 = sp.lambdify([SYM["s"], SYM["eta"]] + [a,Hl,Ht,gam,P0,A0,Q0,th,sE,K,mL,er], [SYM["M0s"], SYM["M1s"], SYM["M2s"]], "numpy")
fB01 = sp.lambdify([SYM["s"], SYM["eta"]] + [a,Hl,Ht,gam,P0,A0,Q0,th,sE,K,mL,er],
                   [SYM["Rext"].applyfunc(lambda e_: sp.expand(e_).coeff(SYM["lam"], 0)),
                    SYM["Rext"].applyfunc(lambda e_: sp.expand(e_).coeff(SYM["lam"], 1))], "numpy")
fRi = sp.lambdify([SYM["s"], SYM["li"], SYM["eta"]] + [a,Hl,Ht,gam,P0,A0,Q0,th,sE,K,mL,er], sp.Matrix(SYM["rows_int"]), "numpy")
def lop_qz(svc, evc):
    m0, m1, m2 = [np.array(m_, dtype=complex) for m_ in fM012(svc, evc, *PARF)]
    I4, Z4 = np.eye(4), np.zeros((4,4))
    A_ = np.block([[Z4, I4], [-m0, -m1]]); Bm = np.block([[I4, Z4], [Z4, m2]])
    def stable(al, be):
        al, be = np.asarray(al), np.asarray(be)
        fin = np.abs(be) > 1e-12*np.maximum(np.abs(al), 1)
        return np.logical_and(fin, (al/np.where(fin, be, 1)).real < 0)
    try:
        AA, BB, al, be, Qz, Zz = ordqz(A_, Bm, sort=stable, output="complex")
    except ValueError:
        return None
    sdim = int(sum(1 for x_, y_ in zip(al, be) if stable(x_, y_)))
    if sdim != 3: return None
    Zs = Zz[:, :3]
    b0, b1 = [np.array(m_, dtype=complex) for m_ in fB01(svc, evc, *PARF)]
    cols = np.hstack([b0, b1]) @ Zs
    lin = np.sqrt(svc**2 + evc**2 + 0j)
    if lin.real < 0: lin = -lin
    ci = np.array(fRi(svc, lin, evc, *PARF), dtype=complex).ravel()[:4]
    Bq = np.hstack([cols, ci[:, None]/max(np.linalg.norm(ci), 1e-300)])
    rs = np.linalg.norm(Bq, axis=1, keepdims=True); rs[rs == 0] = 1
    return abs(np.linalg.det(Bq/rs))
vals = []
for re_ in np.linspace(0.05, 1.0, 8):
    for im_ in np.linspace(-1.5, 1.5, 13):
        vals.append(lop_qz(complex(re_, im_)*100.0, 100.0))
ok = [v for v in vals if v is not None]
ratio_qz = min(ok)/float(np.median(ok))
say(f"== V3 A5 lop at eta 100: valid {len(ok)}/104; min/median {ratio_qz:.6f} (A5's printed 0.9981845291749781);"
    f" relative {abs(ratio_qz/0.9981845291749781 - 1):.2e} (threshold 1e-4)")
out["V3"] = dict(n_valid=len(ok), ratio=ratio_qz, a5=0.9981845291749781,
                 rel=abs(ratio_qz/0.9981845291749781 - 1),
                 pass_=bool(abs(ratio_qz/0.9981845291749781 - 1) <= 1e-4))

# V4: basis invariance of abs(Delta) (an orthonormal basis of the stable subspace is unique up to a unitary;
# abs(det) must not depend on the basis chosen, nor on the order of the mode vectors)
def delta_basis(sv, ev, mix=None, reverse=False):
    mp.mp.dps = 80
    p = pen.det_poly(sv, ev)
    roots = mp_polyroots(p, 60)
    svm = mp.mpc(mp.mpf(sv[0].numerator)/sv[0].denominator, mp.mpf(sv[1].numerator)/sv[1].denominator)
    evm = mp.mpc(mp.mpf(ev[0].numerator)/ev[0].denominator, mp.mpf(ev[1].numerator)/ev[1].denominator)
    Mm = [[[ev_mp(PEN_MS[j][r][c], (svm, evm)) for c in range(4)] for r in range(4)] for j in range(3)]
    stable = [z for z in roots if z.real < 0]
    if reverse: stable = list(reversed(stable))
    Z = []
    for z in stable:
        A = [[Mm[0][r][c] + z*Mm[1][r][c] + z*z*Mm[2][r][c] for c in range(4)] for r in range(4)]
        v, nrm = nullvec(A)
        v = [c/nrm for c in v]
        Z.append(list(v) + [z*v[k] for k in range(4)])
    if mix is not None:
        Z = [[sum(mix[i][j]*Z[j][k] for j in range(3)) for k in range(8)] for i in range(3)]
    Q = []
    for zz in Z:
        vv = list(zz)
        for q in Q:
            ip = sum(mp.conj(q[k])*vv[k] for k in range(8))
            vv = [vv[k] - ip*q[k] for k in range(8)]
        nn = mp.sqrt(sum(abs(x)**2 for x in vv)); Q.append([x/nn for x in vv])
    b0 = [[ev_mp(PEN_RB0[i][j], (svm, evm)) for j in range(4)] for i in range(4)]
    b1 = [[ev_mp(PEN_RB1[i][j], (svm, evm)) for j in range(4)] for i in range(4)]
    cols = [[sum(b0[i][j]*q[j] for j in range(4)) + sum(b1[i][j]*q[4+j] for j in range(4)) for i in range(4)] for q in Q]
    li = mp.sqrt(svm**2 + evm**2); li = li if li.real >= 0 else -li
    ci = [ev_mp(PEN_RI[j], (svm, evm, li)) for j in range(4)]
    nci = mp.sqrt(sum(abs(x)**2 for x in ci)); cols.append([c/nci for c in ci])
    B = [[cols[k][i] for k in range(4)] for i in range(4)]
    rs = [mp.sqrt(sum(abs(B[i][k])**2 for k in range(4))) for i in range(4)]
    Bn = [[B[i][k]/rs[i] for k in range(4)] for i in range(4)]
    return abs(det4_mp(Bn))

PEN_MS = pen.Ms; PEN_RB0 = pen.RB0; PEN_RB1 = pen.RB1; PEN_RI = pen.RI
sv4 = (F(1000), F(0)); ev4 = (F(1000), F(0))
d_std = delta_basis(sv4, ev4)
d_rev = delta_basis(sv4, ev4, reverse=True)
# a fixed 3x3 unitary mix: discrete Fourier matrix / sqrt(3)
import cmath
mixM = [[mp.mpc(cmath.exp(2j*cmath.pi*i*j/3))/mp.sqrt(3) for j in range(3)] for i in range(3)]
d_mix = delta_basis(sv4, ev4, mix=mixM)
rel_unit = float(abs(d_rev/d_std - 1)); rel_mix = float(abs(d_mix/d_std - 1))
worst_unit = max(rel_unit, rel_mix)
say(f"== V4 basis invariance of abs(Delta) at eta 1000, s-hat (1,0): reversed order rel {rel_unit:.2e};"
    f" unitary mix rel {rel_mix:.2e}; threshold 1e-20 -> {'PASS' if worst_unit <= 1e-20 else 'FAIL'}")
out["V4"] = dict(Delta=str(d_std), rel_reversed=rel_unit, rel_unitary_mix=rel_mix, worst=worst_unit,
                 pass_=bool(worst_unit <= 1e-20))

out["seconds"] = time.time()-T0
json.dump(out, open("qw4_verify.json", "w"), indent=1, default=str)
open("qw4_verify.out", "w").write("\n".join(LOG) + "\n")
say("done", round(time.time()-T0, 1), "s")
# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
