"""QW4 HCK1 JUNCTION — Q2: the KL ladder past eta = 1000, the coalescence question, and the A5 rows.
Frozen criteria sections 4 and 5. Run: python3 qw4_kl.py
"""
import sys, json, time
from fractions import Fraction as F
import sympy as sp
import numpy as np

from qw4_core import *
from qw4_pencil import build_symbols, Pencil

LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

T0 = time.time()
out = {"lane": "QW4_HCK1_JUNCTION", "question": "Q2 KL ladder past eta=1000"}
SYM = build_symbols()
a, Hl, Ht, gam, P0, A0, Q0, th, sE, K, mL, er = [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")]
say("== build", round(time.time()-T0, 1), "s")

SSTAR = [sp.Rational(1,2), sp.Rational(2), sp.Rational(1), sp.Rational(2), sp.Rational(7,10),
         sp.Rational(0), sp.Rational(4,5)]
KEYS = ["a", "Hl", "Ht", "gam", "P0", "A0", "Q0"]
def state_par(vals, theta=1, e=sp.Rational(1,5), mLv=0):
    par = {SYM["sE"]: sp.Rational(1), SYM["K"]: sp.Rational(1), SYM["mL"]: sp.Rational(mLv),
           SYM["th"]: sp.Rational(theta), SYM["er"]: sp.Rational(e)}
    for k, v in zip(KEYS, vals): par[SYM[k]] = sp.Rational(v)
    return par
penS = Pencil(SYM, state_par(SSTAR))

RE = np.linspace(0.05, 1.0, 8); IM = np.linspace(-1.5, 1.5, 13)
def frac(x): return F(float(x)).limit_denominator(10**6)
SCAN = [(frac(r), frac(i)) for r in RE for i in IM]

# ---------------------------------------------------------------- ladder E
LADDER = (100, 1000, 1250, 1500, 1750, 2000, 2500, 3000, 4000, 5000, 7500, 10000)
say("== Q2 ladder: S*, the frozen 8x13 scan, Delta at 60 digits; rule: zero iff min < 1e-6 x median")
LAD = {}
for etav in LADDER:
    t0 = time.time(); vals = []
    nbad = 0
    for sh in SCAN:
        r = penS.delta((F(etav)*sh[0], F(etav)*sh[1]), (F(etav), F(0)), 60)
        if r["nB"] != 3 or not r["certB"]: nbad += 1
        vals.append((float(r["Delta"]), float(sh[0]), float(sh[1])))
    arr = np.array([v[0] for v in vals]); med = float(np.median(arr)); mn = min(vals)
    ratio = mn[0]/med
    # local refinement around the minimiser on a fine grid (bounded by the frozen box)
    best = mn
    for dr in np.linspace(-0.02, 0.02, 9):
        for di in np.linspace(-0.05, 0.05, 11):
            re2 = min(1.0, max(0.05, mn[1]+dr)); im2 = min(1.5, max(-1.5, mn[2]+di))
            sh2 = (frac(re2), frac(im2))
            r2 = penS.delta((F(etav)*sh2[0], F(etav)*sh2[1]), (F(etav), F(0)), 60)
            if float(r2["Delta"]) < best[0]: best = (float(r2["Delta"]), re2, im2)
    word = "KL HOLDS" if best[0] >= 1e-6*med else "KL FAILS"
    say(f"   eta {etav}: N!=3/uncertified {nbad}; min {mn[0]:.6e} at ({mn[1]:.3f},{mn[2]:.2f}); refined {best[0]:.6e} at "
        f"({best[1]:.3f},{best[2]:.2f}); median {med:.6e}; ratio {best[0]/med:.3e} (line 1e-06) -> {word} [{round(time.time()-t0,1)} s]")
    LAD[str(etav)] = dict(nbad=nbad, min=mn[0], argmin=[mn[1], mn[2]], refined=best[0], argmin_ref=[best[1], best[2]],
                          median=med, ratio=best[0]/med, word=word, npoints=len(vals))
out["ladder"] = LAD

# ---------------------------------------------------------------- precision stability
say("== precision stability at each eta's refined minimiser (60 vs 100 digits; line 1e-25)")
STAB = {}
for etav in LADDER:
    rec = LAD[str(etav)]
    sh = (frac(rec["argmin_ref"][0]), frac(rec["argmin_ref"][1]))
    d60 = penS.delta((F(etav)*sh[0], F(etav)*sh[1]), (F(etav), F(0)), 60)
    d100 = penS.delta((F(etav)*sh[0], F(etav)*sh[1]), (F(etav), F(0)), 100)
    rel = abs(float(d60["Delta"]/d100["Delta"]) - 1)
    ok = rel <= 1e-25
    STAB[str(etav)] = dict(Delta60=str(d60["Delta"]), Delta100=str(d100["Delta"]), rel=rel, pass_=bool(ok))
    say(f"   eta {etav}: Delta(60) {mp.nstr(d60['Delta'],10)} Delta(100) {mp.nstr(d100['Delta'],10)} rel {rel:.2e} ->",
        "STABLE" if ok else "NOT CERTIFIED")
out["precision"] = STAB

# ---------------------------------------------------------------- coalescence locus
say("== coalescence locus: s^2 = (H_l/H_t - 1) eta^2 (H_l/H_t = 2 -> s-hat = (1,0)); exact double root?")
COAL = {}
r2 = sp.Symbol("r2", positive=True)     # stands for sqrt(2); Q(sqrt 2) = Q[r2]/(r2^2 - 2)
for etav in LADDER:
    poly = penS.det_poly((F(etav), F(0)), (F(etav), F(0)))
    lam = sp.Symbol("lam")
    expr = sum(sp.Rational(c.re.numerator)/c.re.denominator*lam**k for k, c in enumerate(poly)
               if c.im == 0)
    # lambda0 = -eta sqrt(2); write p(lambda0) = A + B sqrt(2) and require A = B = 0
    sub = sp.expand(expr.subs(lam, -r2*sp.Integer(etav)))
    pol = sp.Poly(sub, r2)
    A_ = pol.coeff_monomial(1); B_ = pol.coeff_monomial(r2)
    rest = sp.simplify(pol.as_expr() - A_ - B_*r2)
    at0 = (sp.simplify(A_) == 0) and (sp.simplify(B_) == 0) and (rest == 0)
    subd = sp.expand(sp.diff(expr, lam).subs(lam, -r2*sp.Integer(etav)))
    pold = sp.Poly(subd, r2)
    Ad = pold.coeff_monomial(1); Bd = pold.coeff_monomial(r2)
    restd = sp.simplify(pold.as_expr() - Ad - Bd*r2)
    at0d = (sp.simplify(Ad) == 0) and (sp.simplify(Bd) == 0) and (restd == 0)
    g = pgcd(poly, pdiff(poly))
    rec = LAD[str(etav)]
    med = rec["median"]
    d = penS.delta((F(etav), F(0)), (F(etav), F(0)), 60)
    COAL[str(etav)] = dict(p_at_locus=bool(at0), dp_at_locus=bool(at0d), gcd_deg=len(g)-1,
                           Delta_J=str(d["Delta"]), ratio=float(d["Delta"])/med, nB=d["nB"], cert=d["certB"])
    say(f"   eta {etav}: p(lambda0) = 0: {at0}; p'(lambda0) = 0: {at0d}; deg gcd(p,p') = {len(g)-1}; "
        f"Delta_J {mp.nstr(d['Delta'],8)} / median {float(d['Delta'])/med:.3e} ->",
        "EXACT DOUBLE ROOT" if (at0 and at0d) else "NO EXACT DOUBLE ROOT (avoided crossing)")
out["coalescence"] = COAL

# ---------------------------------------------------------------- A5 rows re-checked
say("== A5 rows re-checked (R-S1, R-ghost, Row L, Row S, Row F); measured vs threshold printed separately")
ROWS = {}
# Row F: A = -h.grad ln Q with Q = Q(t)
tt = sp.Symbol("t", real=True); X1, X2, X3 = sp.symbols("X1 X2 X3", real=True)
QF = sp.Function("QF")(tt)
AF = [sp.simplify(-sp.diff(sp.log(QF), xx)) for xx in (X1, X2, X3)]
rowF = all(v == 0 for v in AF)
say("   Row F (FRW): spatial components of A:", AF, "-> vanish:", rowF, "(PASS iff True)")
ROWS["F"] = dict(A=[str(v) for v in AF], pass_=bool(rowF))
# Row L: compensated static law
def K0p(A): return A/(1 + A)
def muL(epsv, comp):
    xs_ = np.logspace(-3, 2, 200); vals = []; convex = True
    from scipy.optimize import brentq
    for A in xs_:
        if comp:
            Ag = np.logspace(-4, np.log10(101), 4000)
            fg = K0p(Ag) - epsv*Ag
            if np.any(np.diff(fg) <= 0): convex = False
            def Astar(p): return brentq(lambda z: K0p(z) - epsv*z - p, 1e-12, 101.0, xtol=1e-16, rtol=1e-15)
            fz = lambda z: K0p(z) - epsv*z
            try:
                pr = brentq(lambda p: Astar(p) - A, fz(A/2), fz(min(2*A, 101.0)), xtol=1e-17, rtol=1e-15)
            except Exception:
                convex = False; pr = np.nan
            vals.append(1 - (epsv*A + pr)/A)
        else:
            vals.append(1 - (epsv*A + K0p(A))/A)
    mu0 = xs_/(1 + xs_)
    return float(np.nanmax(np.abs(np.array(vals)/mu0 - 1))), convex
epsL = 1/(2*(1 + 100)**2)
relL, convL = muL(epsL, True)
relL1, _ = muL(epsL, False)
relL2, convL2 = muL(4/(1 + 100)**2, True)
rowL = (relL <= 1e-8) and convL
biteL1 = relL1 >= 1e-3
biteL2 = (relL2 >= 1e-3) or (not convL2)
say(f"   Row L: compensated max rel change {relL:.3e} (line 1e-08), convex {convL} -> {'PASS' if rowL else 'FAIL'};"
    f" L1 uncompensated {relL1:.3e} (line 1e-03) -> {'BITES' if biteL1 else 'NO BITE'};"
    f" L2 beyond convexity {relL2:.3e}, convex {convL2} -> {'BITES' if biteL2 else 'NO BITE'}")
ROWS["L"] = dict(rel=relL, convex=bool(convL), pass_=bool(rowL), L1=relL1, L1_bites=bool(biteL1), L2=relL2,
                 L2_convex=bool(convL2), L2_bites=bool(biteL2))
# Row S: static response
kL = np.logspace(-3, 1, 2000)
def rowS_rel(e):
    kap = kL**2/2
    chi_e = e + (1 - e)/(1 + kap*(1 - e)); chi0 = 1/(1 + kap)
    return float(np.max(np.abs(chi_e - chi0)/chi0))
from scipy.optimize import brentq
eS = 10**brentq(lambda lg: np.log10(rowS_rel(10**lg)) + 6, -14, -0.5)
say(f"   Row S: largest e = eps H with rel change <= 1e-06: e = {eS:.3e} (measured {rowS_rel(eS):.2e});"
    f" A5's printed 1.96e-08 -> {'PASS' if abs(eS/1.96e-8 - 1) < 0.05 else 'MOVED'}")
ROWS["S"] = dict(e_max=float(eS), rel_at_e=rowS_rel(eS), a5=1.96e-8)

# R-ghost: kinetic coefficients of the 1+1 symbol (P0 = A0 = 0), A5's clock-block leading coefficient
lam_s, kx = sp.symbols("lam_s kx")
Msym = SYM["M"]
Mc = Msym.subs({SYM["eta"]: 0, SYM["lam"]: sp.I*kx, SYM["P0"]: 0, SYM["A0"]: 0})
clock = sp.Matrix(2, 2, lambda i, j: Mc[i, j])
dc = sp.factor(sp.expand(clock.det()))
kin2_sym = sp.factor(sp.Poly(sp.expand(dc), SYM["s"]).all_coeffs()[0])
# full 4x4 diagonal s^2 coefficients at eta = lam = 0
M0eta0 = Msym.subs({SYM["eta"]: 0, SYM["lam"]: 0})
diag = [sp.simplify(sp.Poly(sp.expand(M0eta0[i, i]), SYM["s"]).all_coeffs()[0]) if sp.expand(M0eta0[i,i]).has(SYM["s"]) else 0 for i in range(4)]
pnames = [a, Hl, Ht, gam, P0, A0, Q0, th, sE, K, mL, er]
fkin2 = sp.lambdify(pnames + [kx], kin2_sym, "numpy")
fdia = sp.lambdify(pnames, diag, "numpy")
kin_vals = []; diag_vals = []; ghost_bad = []
PAR_S = [float(SSTAR[0]), 2.0, 1.0, 2.0, 0.7, 0.0, 0.8, 1.0, 1.0, 1.0, 0.0, 0.2]
for gv in itertools.product([0.5, 2.0], [0.5, 2.0], [0.5, 2.0], [0.0, 0.7], [0.0, 0.3], [0.8, 1.25]):
    for thv in (0, 1):
        pv = [gv[0], gv[1], 1.0, gv[2], gv[3], gv[4], gv[5], float(thv), 1.0, 1.0, 0.0, 0.2]
        kv = float(fkin2(*pv, 10.0)); dv = [float(x) for x in fdia(*pv)]
        kin_vals.append(kv); diag_vals.append(dv)
kin_vals.append(float(fkin2(*PAR_S, 10.0)))
diag_vals.append([float(x) for x in fdia(*PAR_S)])
def _ok(d):
    nz = [x for x in d if x != 0]
    return all((x > 0) == (nz[0] > 0) for x in nz)
ghost_bad = [i for i, (k_, d_) in enumerate(zip(kin_vals, diag_vals)) if (k_ <= 0) or (not _ok(d_))]
say(f"   R-ghost over {len(kin_vals)} grid states (64 x theta + S*): A5 clock-block leading coefficient"
    f" {kin_vals[-1]:.6e} (healthy > 0); diagonal s^2 coefficients {['%.4g' % x for x in diag_vals[-1]]};"
    f" states failing: {len(ghost_bad)}")
ROWS["ghost"] = dict(kin2=kin_vals[-1], diag=diag_vals[-1], ngrid=len(kin_vals), n_failing=len(ghost_bad),
                     pass_=bool(not ghost_bad))

# R-S1: bulk growth classes on the A5 grid, e in {0.05, 0.2}
say("== R-S1 (bulk dispersion): growth G(k) = max Re s root of det M(s, k) on the A5 grid")
detS = sp.Poly(sp.expand(Msym.subs(SYM["lam"], sp.I*kx).det(method="berkowitz")), SYM["s"])
coefS = sp.lambdify([kx, SYM["eta"]] + pnames, detS.all_coeffs(), "numpy")
import itertools
def growth(par, kk, ang):
    cfs = np.array(coefS(kk*np.cos(ang), kk*np.sin(ang), *par), dtype=complex)
    cfs = cfs[np.argmax(np.abs(cfs) > 0):]
    return max(np.roots(cfs).real)
bad = []; classes = {}
for ev_ in (0.05, 0.2):
  for mlv in (0.0, 1.0):
    for vals in itertools.product([0.5, 2.0], [0.5, 2.0], [0.5, 2.0], [0.0, 0.7], [0.0, 0.3], [0.8, 1.25]):
        for thv in (0, 1):
            par = [vals[0], vals[1], 1.0, vals[2], vals[3], vals[4], vals[5], float(thv), 1.0, 1.0, mlv, ev_]
            G3 = max(growth(par, 1e3, ang) for ang in (0, np.pi/4, np.pi/2))
            G4 = max(growth(par, 1e4, ang) for ang in (0, np.pi/4, np.pi/2))
            if G4 > 1e-3*1e4 and abs(G4/1e4 - G3/1e3) <= 0.05*G4/1e4: cls = "UNBOUNDED"
            elif G4 <= 1.1*max(G3, 0) + 1e-9: cls = "BOUNDED"
            else: cls = "UNCLEAR"
            classes.setdefault((ev_, thv), {}).setdefault(cls, 0)
            classes[(ev_, thv)][cls] += 1
            if cls != "BOUNDED": bad.append((ev_, thv, vals, cls, G3, G4))
for key in sorted(classes): say("   ", key, classes[key])
say("   R-S1 non-BOUNDED states:", len(bad), "->", "PASS (all BOUNDED)" if not bad else "FAIL")
ROWS["RS1"] = dict(classes={str(k): v for k, v in classes.items()}, n_unbounded=len(bad), pass_=bool(not bad))
out["rows"] = ROWS

# ---------------------------------------------------------------- beside: the A5 QZ path vs the certified path
say("== beside (not graded): A5's float QZ Lopatinskii path against the certified path, S*, eta = 1000")
from scipy.linalg import ordqz
kx = sp.Symbol("kx")
fM012 = sp.lambdify([SYM["s"], SYM["eta"]] + [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")],
                    [SYM["M0s"], SYM["M1s"], SYM["M2s"]], "numpy")
fB01 = sp.lambdify([SYM["s"], SYM["eta"]] + [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")],
                   [SYM["Rext"].applyfunc(lambda e_: sp.expand(e_).coeff(SYM["lam"], 0)),
                    SYM["Rext"].applyfunc(lambda e_: sp.expand(e_).coeff(SYM["lam"], 1))], "numpy")
fRi = sp.lambdify([SYM["s"], SYM["li"], SYM["eta"]] + [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")],
                  sp.Matrix(SYM["rows_int"]), "numpy")
PARF = [0.5, 2.0, 1.0, 2.0, 0.7, 0.0, 0.8, 1.0, 1.0, 1.0, 0.0, 0.2]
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
        return None, -1
    sdim = int(sum(1 for x_, y_ in zip(al, be) if stable(x_, y_)))
    if sdim != 3: return None, sdim
    Zs = Zz[:, :3]
    b0, b1 = [np.array(m_, dtype=complex) for m_ in fB01(svc, evc, *PARF)]
    cols = np.hstack([b0, b1]) @ Zs
    lin = np.sqrt(svc**2 + evc**2 + 0j)
    if lin.real < 0: lin = -lin
    ci = np.array(fRi(svc, lin, evc, *PARF), dtype=complex).ravel()[:4]
    Bq = np.hstack([cols, ci[:, None]/max(np.linalg.norm(ci), 1e-300)])
    rs = np.linalg.norm(Bq, axis=1, keepdims=True); rs[rs == 0] = 1
    return abs(np.linalg.det(Bq/rs)), sdim
cmp_rows = []; nmis = 0; nbig = 0
for sh in SCAN:
    q, sd = lop_qz(complex(float(sh[0]), float(sh[1]))*1000.0, 1000.0)
    c = penS.delta((F(1000)*sh[0], F(1000)*sh[1]), (F(1000), F(0)), 60)
    if q is None: nmis += 1; continue
    rel = abs(float(c["Delta"])/q - 1)
    if rel > 1e-2: nbig += 1
    cmp_rows.append((float(sh[0]), float(sh[1]), q, float(c["Delta"]), rel))
say(f"   104 scan points: QZ count mismatches {nmis}; among the {len(cmp_rows)} QZ-valid points, relative difference"
    f" > 1e-02 at {nbig} points; worst {max(r[4] for r in cmp_rows):.3e}")
out["qz_compare"] = dict(npoints=104, count_mismatch=nmis, n_rel_gt_1e_2=nbig,
                         worst_rel=max(r[4] for r in cmp_rows), rows=cmp_rows)

# ---------------------------------------------------------------- beside: junction on the four (P0, A0) corners
say("== beside (not graded): the ratio min|Delta|/median on the four (P0, A0) corners, theta = 1, Q0 = 0.8")
BES = {}
for p0v, a0v in ((0,0), (0, sp.Rational(3,10)), (sp.Rational(7,10), 0), (sp.Rational(7,10), sp.Rational(3,10))):
    vals_ = [sp.Rational(1,2), sp.Rational(2), sp.Rational(1), sp.Rational(2), p0v, a0v, sp.Rational(4,5)]
    pen_ = Pencil(SYM, state_par(vals_))
    for etav in (1000, 3000, 10000):
        vv = []
        for sh in SCAN:
            r = pen_.delta((F(etav)*sh[0], F(etav)*sh[1]), (F(etav), F(0)), 50)
            vv.append(float("inf") if r["Delta"] is None else float(r["Delta"]))
        arr = np.array(vv); med_ = float(np.median(arr)); mn_ = float(arr.min())
        BES[f"P0={float(p0v)}_A0={float(a0v)}_eta{etav}"] = dict(min=mn_, median=med_, ratio=mn_/med_)
        say(f"   P0 {float(p0v):.2f} A0 {float(a0v):.2f} eta {etav}: min {mn_:.3e} median {med_:.3e} ratio {mn_/med_:.3e}")
out["beside_corners"] = BES

# ---------------------------------------------------------------- verdict
lad_ok = all(LAD[str(e)]["word"] == "KL HOLDS" for e in LADDER)
count_ok = all(LAD[str(e)]["nbad"] == 0 for e in LADDER)
prec_ok = all(STAB[str(e)]["pass_"] for e in LADDER)
coal_ok = all(COAL[str(e)]["ratio"] >= 1e-6 for e in LADDER)
say("== Q2 verdict inputs: KL HOLDS every eta:", lad_ok, "; counts exact every eta:", count_ok,
    "; precision stable:", prec_ok, "; coalescence Delta_J above line:", coal_ok)
word = ("JUNCTION PRESERVED" if (lad_ok and count_ok and prec_ok and coal_ok) else
        ("JUNCTION BREAKS" if not lad_ok else "NOT SETTLED"))
say("Q2 WORD:", word)
out["Q2_word"] = word

out["seconds"] = time.time()-T0
json.dump(out, open("qw4_kl.json", "w"), indent=1, default=str)
open("qw4_kl.out", "w").write("\n".join(LOG) + "\n")
say("done", round(time.time()-T0, 1), "s")

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
