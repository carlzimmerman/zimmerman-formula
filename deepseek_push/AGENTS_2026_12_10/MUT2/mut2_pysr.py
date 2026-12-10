#!/usr/bin/env python3
"""MUT2 PySR proposals over the action's invariant terms.

Targets (all read from the committed record, no gate word):
  the seven DR4 bins' required uniform S (TWOKEY/twokey_structure's exact root find)
  at (u = log10 T_med, v = log10 q_cos,med);
  the 105 HUDs S = 0 (their q_cos at L1, T at L1);
  SPARC S = 1; Pal 4 corner S = 1; the Sun S = 0; the Arm pairs S ~ 1.
A 2-D expression in (u,v) and a 1-D expression in u are proposed, each kept only if it has
at most 4 fitted constants.  The GA then re-grades every proposal exactly.
"""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
import mut2_screen as SC

P = M.M1.P
t0 = time.time()
# ---- the target table (TWOKEY twokey_structure.out, exact root find on the committed template)
BINS = [  # RB, SB, S_req canonical, q_cos_med, T_med
    (0.0310, 0.0164, 0.5835, 11.1599, 4.98e-24),
    (0.0291, 0.0155, 0.2965, 4.4664, 1.25e-24),
    (0.0810, 0.0254, 0.5453, 1.9207, 3.59e-25),
    (0.0627, 0.0280, 0.3642, 0.9590, 1.26e-25),
    (0.0726, 0.0401, 0.4117, 0.4486, 4.01e-26),
    (0.0494, 0.0643, 0.2810, 0.2270, 1.46e-26),
    (0.1035, 0.0839, 0.5968, 0.1146, 5.19e-27),
]
hud, sp = M._G10.setdefault("rows", M._g10c_rows())
# anchors
q105 = float(np.median([x["g_L1"] / M.A0["canonical"] for x in hud]))
qsp = float(np.median([x["g_L1"] / M.A0["canonical"] for x in sp]))
T105 = float(np.median([x["T_L1"] for x in hud])) + M.M1.T_HOST
Tsp = float(np.median([x["T_L1"] for x in sp])) + M.M1.T_HOST
U = [math.log10(b[4]) for b in BINS]; V = [math.log10(b[3]) for b in BINS]; Y = [b[2] for b in BINS]
U += [math.log10(T105), math.log10(Tsp), math.log10(3.16e-26), math.log10(1e2), math.log10(4.2e-26)]
V += [math.log10(q105), math.log10(qsp), -2.0, -1.0, -1.5]
Y += [0.0, 1.0, 1.0, 0.0, 1.0]
# weights: the bins and the two G10c anchors count
Wt = np.array([3.0] * 7 + [4.0, 4.0, 0.5, 0.2, 0.5])
U = np.array(U); V = np.array(V); Y = np.array(Y); Wt = np.array(Wt)

def run(X, y, w, nvar, label):
    from pysr import PySRRegressor
    kw = dict(niterations=60, populations=15, population_size=50, maxdepth=4,
              binary_operators=["+", "-", "*", "/"], unary_operators=["exp", "square", "log"],
              parsimony=0.003, model_selection="best", verbosity=0, progress=False,
              deterministic=True, parallelism="serial", random_state=7, temp_equation_file=True,
              constraints={}, nested_constraints={})
    if nvar == 2:
        r = PySRRegressor(**kw)
        # standardised features so the constant optimiser can work at O(1)
        r.fit(np.column_stack([(np.asarray(X[0]) + 30.0) / 3.0, (np.asarray(X[1]) + 2.0) / 2.0]), y)
        model = r.get_best(); expr = r.sympy()
        import sympy as sp
        uu, vv = sp.symbols("u v")
        expr = expr.subs({sp.Symbol("x0"): (uu + 30.0) / 3.0, sp.Symbol("x1"): (vv + 2.0) / 2.0})
        expr = sp.simplify(expr)
        src = str(expr)
        nconst = len([1 for a in sp.preorder_traversal(expr) if a.is_number and not a.is_integer])
    else:
        r = PySRRegressor(**kw)
        r.fit(((np.asarray(X[0]) + 30.0) / 3.0).reshape(-1, 1), y)
        model = r.get_best(); expr = r.sympy()
        import sympy as sp
        uu, vv = sp.symbols("u v")
        expr = expr.subs({sp.Symbol("x0"): (uu + 30.0) / 3.0, sp.Symbol("x1"): (vv + 2.0) / 2.0})
        expr = sp.simplify(expr)
        src = str(expr)
        nconst = len([1 for a in sp.preorder_traversal(expr) if a.is_number and not a.is_integer])
    return dict(label=label, expr=src, complexity=int(model["complexity"]), loss=float(model["loss"]),
                score=float(model.get("score", float("nan"))), n_const=nconst)

def constants_of(expr, nvar):
    import sympy as sp
    syms = sp.symbols("u v") if nvar == 2 else sp.symbols("u")
    fn = sp.lambdify(syms, expr, "numpy")
    return fn

PROP = {"anchors": dict(u=U.tolist(), v=V.tolist(), S=Y.tolist()), "proposals": {}}
P("PySR 2-D proposal ...")
try:
    p2 = run([U, V], Y, Wt, 2, "pysr2d")
    P(f"  2-D: {p2['expr']}  (complexity {p2['complexity']}, {p2['n_const']} constants, loss {p2['loss']:.4f})")
    PROP["proposals"]["pysr2d"] = p2
except Exception as e:
    P(f"  2-D PySR failed: {e!r}")
P("PySR 1-D proposal (u alone) ...")
try:
    p1 = run([U], Y, Wt, 1, "pysr1d")
    P(f"  1-D: {p1['expr']}  (complexity {p1['complexity']}, {p1['n_const']} constants, loss {p1['loss']:.4f})")
    PROP["proposals"]["pysr1d"] = p1
except Exception as e:
    P(f"  1-D PySR failed: {e!r}")
PROP["seconds"] = time.time() - t0
json.dump(PROP, open(os.path.join(HERE, "pysr_proposals.json"), "w"), indent=1, default=float)
P(f"written pysr_proposals.json; {time.time() - t0:.0f} s")
