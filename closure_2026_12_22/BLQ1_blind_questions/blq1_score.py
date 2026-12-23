#!/usr/bin/env python3
"""BLQ1: scores proposed formulas. Constants are fitted on the shown half only; the score is taken on the held-back half and, for the real data, on 178 fresh Apertif discs.
python3 -B blq1_score.py formulas.json real|twin   formulas.json: {"name": {"f": "expression in r a b A B c0 c1 c2", "c": [start values]}}
Loss of an object = mean |log10(y / f)| over its points; objects weigh the same. Difference to the best standard formula is paired by object.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, numpy as np
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
from scipy.optimize import minimize
import blq1_data as D
np.seterr(all="ignore")
STD = {"S1 y^2/(c0+y)=a+b": dict(f="0.5*(a+b+sqrt((a+b)**2+4*abs(c0)*(a+b)))", c=[2.0]),
       "S2 the same, a times c1": dict(f="0.5*(abs(c1)*a+b+sqrt((abs(c1)*a+b)**2+4*abs(c0)*abs(abs(c1)*a+b)))", c=[2.0, 1.0]),
       "S3 (a+b)/(1-exp(-sqrt((a+b)/c0)))": dict(f="(a+b)/(1-exp(-sqrt((a+b)/abs(c0))))", c=[2.5])}
NS = {k: getattr(np, k) for k in ("sqrt", "exp", "log", "log10", "tanh", "arctan", "arcsinh", "minimum", "maximum", "where", "abs", "sinh", "cosh", "power", "expm1", "log1p")}
def pack(O):
    P = {k: np.concatenate([o[k] if np.ndim(o[k]) else np.full(len(o["r"]), o[k]) for o in O]) for k in ("r", "a", "b", "A", "B", "y")}
    P["i"] = np.concatenate([np.full(len(o["r"]), i) for i, o in enumerate(O)]); P["n"] = np.bincount(P["i"]); return P
def res(F, c, P):
    v = eval(F["f"], {"__builtins__": {}}, dict(NS, **{k: P[k] for k in "rabABy" if k != "y"}, **{f"c{j}": x for j, x in enumerate(c)})) * np.ones(len(P["y"]))
    return np.where((v > 0) & np.isfinite(v), np.log10(P["y"] / np.where(v > 0, v, 1)), 3.0)
loss = lambda F, c, P: np.bincount(P["i"], np.minimum(abs(res(F, c, P)), 3.0)) / P["n"]
def fit(F, P):
    c0 = np.array(F["c"], float)
    if not len(c0): return c0
    best = None
    for s in (1.0, 0.4, 2.5):
        m = minimize(lambda c: loss(F, c, P).mean(), c0 * s, method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-4, fatol=1e-6)); best = m if best is None or m.fun < best.fun else best
    return best.x
def fresh():
    A = json.load(open(os.path.join(D.REPO, "_external_data", "dsc1_cache", "apertif_1.0000.json"))); O = []
    for i in range(len(A["n"])):
        r = A["r"][i]; a, b = A["st"][i] / r / D.LAM, A["gs"][i] / r / D.LAM
        if a > 0 and a + b > 0 and A["Mg"][i] > 0 and A["inc"][i] >= 30: O.append(dict(n=A["n"][i], r=np.array([r / D.RS]), a=np.array([a]), b=np.array([b]), y=np.array([A["V"][i] ** 2 / r / D.LAM]), A=A["Ms"][i] * D.G / D.LAM / D.RS ** 2, B=A["Mg"][i] * D.G / D.LAM / D.RS ** 2))
    return O
def run(forms, kind):
    O = D.load(); O = D.twin(O) if kind == "twin" else O; S, H = pack([o for o in O if D.half(o["n"]) == 0]), pack([o for o in O if D.half(o["n"]) == 1]); X = pack(fresh() if kind == "real" else D.twin(fresh(), 777)); out = {}
    for n, F in {**STD, **forms}.items():
        c = fit(F, S); q = dict(c=[float(x) for x in c], shown=loss(F, c, S), held=loss(F, c, H)); q["share"] = None
        if X is not None: q["fresh"] = loss(F, c, X); rr = res(F, c, X); q["fresh0"] = abs(rr - np.median(rr))
        out[n] = q
    base = min(STD, key=lambda n: out[n]["shown"].mean()); print(f"{kind}: shown {len(S['n'])}, held back {len(H['n'])}" + (f", fresh {len(X['n'])}" if X else "") + f"; standard to beat (best on the shown half): {base}")
    print(f"{'formula':52s} {'constants':>26s} {'shown':>7s} {'held':>7s} {'gain':>8s} {'errors':>6s}   fresh    gain  errors | level free: gain errors | BOTH: errors")
    for n, q in out.items():
        g = lambda k: (lambda d: (d.mean(), d.mean() / (d.std(ddof=1) / np.sqrt(len(d)) + 1e-12)))(out[base][k] - q[k]); a = g("held"); line = f"{n[:52]:52s} {' '.join(f'{x:.3g}' for x in q['c']):>26s} {q['shown'].mean():7.4f} {q['held'].mean():7.4f} {a[0]:+8.4f} {a[1]:+6.1f}"
        if X: b = g("fresh"); d = g("fresh0"); line += f" {q['fresh'].mean():7.4f} {b[0]:+7.4f} {b[1]:+6.1f} |            {d[0]:+7.4f} {d[1]:+6.1f} |      {(lambda z: z.mean() / (z.std(ddof=1) / np.sqrt(len(z)) + 1e-12))(np.concatenate([out[base]['held'] - q['held'], out[base]['fresh0'] - q['fresh0']])):+6.1f}"
        print(line)
if __name__ == "__main__": run(json.load(open(sys.argv[1])) if sys.argv[1] != "none" else {}, sys.argv[2])
