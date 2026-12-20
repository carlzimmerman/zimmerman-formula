#!/usr/bin/env python3
"""SPC2 post-run information (written AFTER the graded run; changes no check or word).

The P3 window report lists 12 points where F1's numeric root finder (mpmath polyroots, dps 300) raised NoConvergence:
eta/gamma_L = 0.5 and 0.1, y = 0, both footings, all three angles. This script factors the same exact principal symbol
square-free in X = c^2 (sympy sqf_list) at those points (and at 0.99 for comparison), and prints each factor's degree,
multiplicity and roots. An exact repeated root (scalar front = vector front at y = 0) is what polyroots fails on.
  OMP_NUM_THREADS=1 nice -n 10 python3 -B spc2_p3_exact_info.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [os.path.join(HERE, "spc2_fronts.py")]
src = open(sys.argv[0]).read().split("CAND = [")[0]
g = {"__name__": "spc2info", "__file__": sys.argv[0]}
exec(compile(src, sys.argv[0], "exec"), g)
mp, sp, Mloc, omega = g["mp"], g["sp"], g["Mloc"], g["omega"]
from spc2_symbol import PARS
SYM = {s.name: s for s in Mloc.free_symbols}
c, kk, TH, X = sp.Symbol("c_front"), sp.Symbol("k_front"), sp.Symbol("theta_front"), sp.Symbol("X")
M0 = Mloc.subs({omega: c * kk}).subs({SYM["k"]: kk, SYM["theta"]: TH})
lines = []
for e in ("0.5", "0.1", "0.99"):
    for foot in ("canonical", "alt"):
        for th in (mp.mpf(0), mp.pi / 4, mp.pi / 2):
            par = g["params"](foot, mp.mpf(0), mp.mpf(e), th)
            with mp.workdps(120):
                sub = {SYM[n]: (sp.Integer(0) if mp.mpf(par[n]) == 0 else sp.Rational(mp.nstr(mp.mpf(par[n]), 110)))
                       for n in PARS}
                ct, st = (sp.Rational(mp.nstr(f(th), 110)) if abs(f(th)) > mp.mpf("1e-100") else sp.Integer(0)
                          for f in (mp.cos, mp.sin))
            Mn = M0.subs(sub).subs({sp.cos(TH): ct, sp.sin(TH): st})
            P = sp.Poly(sp.expand(Mn.det(method="berkowitz")), kk)
            LC = sp.Poly(sp.expand(sp.expand(P.LC()).subs(c, sp.sqrt(X))), X)
            fac = sp.sqf_list(LC)[1]
            desc = [(sp.Poly(q, X).degree(), m, [str(sp.N(r, 20)) for r in sp.Poly(q, X).nroots(n=40)]) for q, m in fac]
            tot = sum(d * m for d, m, _ in desc)
            ok = tot == 5 and all(sp.im(sp.N(r, 40)) == 0 and sp.N(r, 40) > 0 for q, m in fac
                                  for r in sp.Poly(q, X).nroots(n=40))
            s = (f"eta/gamma_L={e} {foot} y=0 theta={mp.nstr(th, 4)}: deg_k={P.degree()}, factors (degree, multiplicity, "
                 f"roots X) {desc}; five real positive roots counted with multiplicity: {ok}")
            print(s, flush=True); lines.append(s)
open(os.path.join(HERE, "spc2_p3_exact_info.out"), "w").write("\n".join(lines) + "\n")
