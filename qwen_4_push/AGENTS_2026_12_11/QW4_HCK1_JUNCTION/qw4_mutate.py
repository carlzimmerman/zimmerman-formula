"""QW4 HCK1 JUNCTION — MUTATE twins (FROZEN_CRITERIA.md section 6).
M1t transverse kinetic sign flipped (frozen); M1l longitudinal kinetic sign flipped (added when M1t
turned out non-detectable: the transverse field carries no time kinetic term at eta = 0);
M2 superluminal metric proxy c_h = 2; M3 eps beyond the convexity bound.
Run: python3 qw4_mutate.py
"""
import sys, json, time, itertools
from fractions import Fraction as F
import sympy as sp
import numpy as np

from qw4_core import *
from qw4_pencil import build_symbols, Pencil

LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

T0 = time.time()
out = {"lane": "QW4_HCK1_JUNCTION", "kind": "MUTATE"}
SSTAR = [sp.Rational(1,2), sp.Rational(2), sp.Rational(1), sp.Rational(2), sp.Rational(7,10),
         sp.Rational(0), sp.Rational(4,5)]
KEYS = ["a", "Hl", "Ht", "gam", "P0", "A0", "Q0"]

def par_of(SYM, vals=SSTAR, theta=1, e=sp.Rational(1,5)):
    par = {SYM["sE"]: sp.Rational(1), SYM["K"]: sp.Rational(1), SYM["mL"]: sp.Rational(0),
           SYM["th"]: sp.Rational(theta), SYM["er"]: sp.Rational(e)}
    for k, v in zip(KEYS, vals): par[SYM[k]] = sp.Rational(v)
    return par

def kin_clock(SYM):
    """A5's R-ghost coefficient: leading s coefficient of the 2x2 (phi,ux) clock block at eta=0, lam=i kx."""
    kx = sp.Symbol("kx")
    Mc = SYM["M"].subs({SYM["eta"]: 0, SYM["lam"]: sp.I*kx, SYM["P0"]: 0, SYM["A0"]: 0})
    clock = sp.Matrix(2, 2, lambda i, j: Mc[i, j])
    dc = sp.expand(clock.det())
    return sp.factor(sp.Poly(dc, SYM["s"]).all_coeffs()[0])

def diag_kin(SYM):
    """The four diagonal s^2 coefficients of M at eta = lam = 0 (zero where a field has no time kinetic)."""
    M0 = SYM["M"].subs({SYM["eta"]: 0, SYM["lam"]: 0})
    d = []
    for i in range(4):
        e_ = sp.expand(M0[i, i])
        d.append(sp.Poly(e_, SYM["s"]).all_coeffs()[0] if e_.has(SYM["s"]) else sp.Integer(0))
    return d

def c_h_squared(SYM):
    """Characteristic speed^2 of the h sector: coefficient of (k^2+eta^2) / coefficient of s^2 in M[3,3]."""
    kx = sp.Symbol("kx"); et = sp.Symbol("et")
    e_ = sp.expand(SYM["M"][3, 3].subs({SYM["lam"]: sp.I*kx, SYM["eta"]: et}))
    s2 = sp.Poly(e_, SYM["s"]).all_coeffs()[0]
    rest = sp.expand(e_ - s2*SYM["s"]**2)
    pol = sp.Poly(rest, kx, et)
    ck = pol.coeff_monomial(kx**2); ce = pol.coeff_monomial(et**2)
    return sp.simplify(ck/s2), sp.simplify(ce/s2)

def max_speed(SYM, par_float, k=1e4):
    """Fastest spectral propagation speed: max |Im s|/k over the dispersion roots (1 = light speed here)."""
    kx = sp.Symbol("kx")
    detS = sp.Poly(sp.expand(SYM["M"].subs(SYM["lam"], sp.I*kx).det(method="berkowitz")), SYM["s"])
    pnames = [SYM[k_] for k_ in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")]
    f = sp.lambdify([kx, SYM["eta"]] + pnames, detS.all_coeffs(), "numpy")
    v = 0.0
    for ang in (0, np.pi/4, np.pi/2):
        c = np.array(f(k*np.cos(ang), k*np.sin(ang), *par_float), dtype=complex)
        c = c[np.argmax(np.abs(c) > 0):]
        for z in np.roots(c):
            v = max(v, abs(z.imag)/k)
    return float(v)

def growth_class(SYM, par_float, kk=1e4, kk2=1e3):
    kx = sp.Symbol("kx")
    detS = sp.Poly(sp.expand(SYM["M"].subs(SYM["lam"], sp.I*kx).det(method="berkowitz")), SYM["s"])
    pnames = [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")]
    f = sp.lambdify([kx, SYM["eta"]] + pnames, detS.all_coeffs(), "numpy")
    def G(k, ang):
        c = np.array(f(k*np.cos(ang), k*np.sin(ang), *par_float), dtype=complex)
        c = c[np.argmax(np.abs(c) > 0):]
        return max(np.roots(c).real)
    G3 = max(G(kk2, a) for a in (0, np.pi/4, np.pi/2))
    G4 = max(G(kk, a) for a in (0, np.pi/4, np.pi/2))
    if G4 > 1e-3*kk and abs(G4/kk - G3/kk2) <= 0.05*G4/kk:
        return "UNBOUNDED", G3, G4
    if G4 <= 1.1*max(G3, 0) + 1e-9:
        return "BOUNDED", G3, G4
    return "UNCLEAR", G3, G4

SUB = [(float(r), float(i)) for r in np.linspace(0.05, 1.0, 8) for i in (-1.5, 0.0, 1.5)]
def kl_subset(PEN, etav=1000):
    vals = []
    for re_, im_ in SUB:
        sh = (F(re_).limit_denominator(10**6), F(im_).limit_denominator(10**6))
        r = PEN.delta((F(etav)*sh[0], F(etav)*sh[1]), (F(etav), F(0)), 50)
        vals.append((float(r["Delta"]) if r["Delta"] is not None else float("inf"), float(r["nB"]), r["nstable"]))
    arr = np.array([v[0] for v in vals])
    return dict(min=float(arr.min()), median=float(np.median(arr)), ratio=float(arr.min()/np.median(arr)),
                npoints=len(vals), nB=[v[1] for v in vals], nstable=[v[2] for v in vals],
                n_count_error=sum(1 for v in vals if v[2] != 3))

# ---------------------------------------------------------------- healthy reference
say("== healthy model (the record's L2): reference values for every graded check")
SYM = build_symbols()
PAR = par_of(SYM)
pen = Pencil(SYM, PAR)
kin_sym = kin_clock(SYM); kin_v = float(kin_sym.subs(PAR).subs({sp.Symbol("kx"): 10.0}))
diag = [sp.simplify(d.subs(PAR)) for d in diag_kin(SYM)]
diagv = [float(x) for x in diag]
ch2 = [float(sp.simplify(c.subs(PAR))) for c in c_h_squared(SYM)]
PARF = [0.5, 2.0, 1.0, 2.0, 0.7, 0.0, 0.8, 1.0, 1.0, 1.0, 0.0, 0.2]
cls, G3, G4 = growth_class(SYM, PARF)
kl0 = kl_subset(pen)
say(f"   R-ghost kin {kin_v:.6e} (> 0); diagonal s^2 coefficients {['%.6g' % x for x in diagv]}")
vmax0 = max_speed(SYM, PARF)
say(f"   spectral fastest speed v_max = {vmax0:.6f} (1 = light speed; superluminal iff > 1);"
    f" diagonal h proxy c_h^2 = {ch2[0]:.4f} (contaminated by h-phi mixing, not the graded number)")
say(f"   R-S1 class {cls} (G(1e3) {G3:.4g}, G(1e4) {G4:.4g}); KL subset ratio {kl0['ratio']:.3e} (line 1e-06)")
out["healthy"] = dict(kin=kin_v, diag=diagv, ch2=ch2, vmax=vmax0, rs1=cls, G3=G3, G4=G4, kl=kl0)

# ---------------------------------------------------------------- M1t / M1l ghosts
for tag, mut in (("M1t", "W_uy"), ("M1l", "W_ux"), ("M1g", "g_h")):
    say(f"== {tag} ghost twin: {mut}")
    S2 = build_symbols(mut)
    P2 = par_of(S2)
    k2 = float(kin_clock(S2).subs(P2).subs({sp.Symbol("kx"): 10.0}))
    d2 = [float(sp.simplify(x.subs(P2))) for x in diag_kin(S2)]
    c2 = [float(sp.simplify(x.subs(P2))) for x in c_h_squared(S2)]
    cls2, g3, g4 = growth_class(S2, PARF)
    r2 = kl_subset(Pencil(S2, P2))
    sign_flip = any((abs(x) > 0) and ((x > 0) != (y > 0)) for x, y in zip(d2, diagv))
    ghost_bite = (k2 < 0) or sign_flip or (cls2 == "UNBOUNDED")
    say(f"   kin {k2:.6e} (threshold > 0) -> {'NEGATIVE (BITES)' if k2 < 0 else 'still positive'};"
        f" diagonal {['%.6g' % x for x in d2]} (healthy {['%.6g' % x for x in diagv]}, sign flip {sign_flip});"
        f" R-S1 {cls2}")
    say(f"   KL subset ratio {r2['ratio']:.3e}; c_h^2 {c2[0]:.4f}")
    out[tag] = dict(kin=k2, diag=d2, rs1=cls2, kl=r2, ch2=c2,
                    bites=bool(ghost_bite or cls2 != cls))
    say("   GHOST CHECK:", "BITES" if out[tag]["bites"] else "NO BITE")

# ---------------------------------------------------------------- M2 superluminal
say("== M2 superluminal twin: metric proxy (h_t^2 - 4|grad h|^2), c_h = 2")
S3 = build_symbols("ch2")
P3 = par_of(S3)
c3 = [float(sp.simplify(x.subs(P3))) for x in c_h_squared(S3)]
k3 = float(kin_clock(S3).subs(P3).subs({sp.Symbol("kx"): 10.0}))
cls3, g3, g4 = growth_class(S3, PARF)
r3 = kl_subset(Pencil(S3, P3))
rel_kl = abs(r3["ratio"]/kl0["ratio"] - 1)
vmax3 = max_speed(S3, PARF)
say(f"   spectral fastest speed v_max = {vmax3:.6f} (threshold <= 1) -> {'SUPERLUMINAL (BITES)' if vmax3 > 1 + 1e-9 else 'subluminal'}")
say(f"   planted gradient/time coefficient ratio (from L2): 4.0; diagonal proxy {c3[0]:.4f}")
say(f"   R-S1 {cls3}; KL ratio {r3['ratio']:.3e} (healthy {kl0['ratio']:.3e}, rel change {rel_kl:.3e}); kin {k3:.3e}")
out["M2"] = dict(ch2=c3, vmax=vmax3, kin=k3, rs1=cls3, kl=r3, rel_kl=float(rel_kl),
                 bites_speed=bool(vmax3 > 1 + 1e-9), bites_kl=bool(rel_kl > 0.5),
                 bites_rs1=bool(cls3 != cls))

# ---------------------------------------------------------------- M3 convexity
say("== M3 convexity twin: eps = 4/(K(1+100)^2) beyond A5's bound eps <= 1/(K(1+u_max)^2)")
K0p = lambda A: A/(1 + A)
def convex_and_rel(epsv):
    Ag = np.logspace(-4, np.log10(101), 4000)
    convex = bool(np.all(np.diff(K0p(Ag) - epsv*Ag) > 0))
    from scipy.optimize import brentq
    xs_ = np.logspace(-3, 2, 200); vals = []
    for A in xs_:
        fz = lambda z: K0p(z) - epsv*z
        try:
            pr = brentq(lambda p: brentq(lambda z: K0p(z) - epsv*z - p, 1e-12, 101.0, xtol=1e-16) - A,
                        fz(A/2), fz(min(2*A, 101.0)), xtol=1e-17, rtol=1e-15)
            vals.append(1 - (epsv*A + pr)/A)
        except Exception:
            vals.append(np.nan)
    mu0 = xs_/(1 + xs_)
    return convex, float(np.nanmax(np.abs(np.array(vals)/mu0 - 1)))
eps_ok = 1/(2*(1 + 100)**2)
eps_bad = 4/(1 + 100)**2
c_ok, rel_ok = convex_and_rel(eps_ok)
c_bad, rel_bad = convex_and_rel(eps_bad)
say(f"   eps = 1/(2K(1+100)^2): convex {c_ok}, Row L rel change {rel_ok:.3e} (line 1e-08)")
say(f"   eps = 4/(K(1+100)^2): convex {c_bad}, Row L rel change {rel_bad:.3e} (line 1e-03) ->",
    "BITES" if ((not c_bad) or rel_bad >= 1e-3) else "NO BITE")
out["M3"] = dict(eps_ok=eps_ok, convex_ok=c_ok, rel_ok=rel_ok, eps_bad=eps_bad, convex_bad=c_bad, rel_bad=rel_bad,
                 bites=bool((not c_bad) or rel_bad >= 1e-3))

out["seconds"] = time.time()-T0
json.dump(out, open("qw4_mutate.json", "w"), indent=1, default=str)
open("qw4_mutate.out", "w").write("\n".join(LOG) + "\n")
say("done", round(time.time()-T0, 1), "s")

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
