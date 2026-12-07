#!/usr/bin/env python3
"""CAN1 information only (after the 4b word printed; changes no word): what the 4b instability is.
Reads omega^2 from can1_symbolic.json. Adopts nothing."""
import json, os, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "can1_symbolic.json")))
k, K, ML, MT, al, S0, muK, th, r0 = sp.symbols("k K M_L M_T alpha S0 mu_K theta rho0")
w2 = sp.sympify(d["4b"]["omega2"], locals=dict(k=k, K=K, M_L=ML, M_T=MT, alpha=al, S0=S0, mu_K=muK, theta=th, rho0=r0))
out = []
P = lambda s: (print(s), out.append(s))
P(f"omega^2 = {sp.factor(w2)}")
P(f"large k, alpha > 0: omega^2 -> {sp.simplify(sp.limit(w2, k, sp.oo))}  (bounded; sign of rho0)")
P(f"large k, alpha = 0: omega^2 -> {sp.simplify(sp.limit(w2.subs(al, 0), k, sp.oo))}")
iso = sp.simplify(w2.subs({ML: 1, MT: 1, th: 0, muK: 0}))
P(f"M = 1, theta = 0, mu_K = 0: omega^2 = {sp.factor(iso)}  (adopted S0 = 1, alpha = 0: {sp.simplify(iso.subs({S0: 1, al: 0}))})")
P(f"  -> for rho0 < 0 the S0 < 1 and alpha > 0 terms each turn the adopted marginal omega^2 = 0 negative;"
  f" the rate is bounded by sqrt(K |rho0| M / S0) (free-fall rate x sqrt(M/S0)), not Hadamard")
adopt = sp.simplify(w2.subs({S0: 1, al: 0, ML: sp.Symbol('M'), MT: sp.Symbol('M'), th: 0, muK: 0}))
P(f"adopted form B at M_L = M_T = M: omega^2 = {sp.factor(adopt)}  (rho0 < 0 and M > 1: negative already in form B)")
open(os.path.join(HERE, "can1_info_4b.out"), "w").write("\n".join(out) + "\n")
