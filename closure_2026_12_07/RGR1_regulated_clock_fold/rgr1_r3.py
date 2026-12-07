"""RGR1 (c) R3 extended (D3): DOF1's nonlinear frozen-coefficient (N, P) block (dof1_r3.py at 6e392b3abc) with the c2
term's Hessian e2 |k|^4 / (2 K N0) in the N-N entry. Identity det A = -det(M_full) S' checked exactly at 200 random
rational points; then the frozen 20,000-point sweep of S' for e2 > 0 and e2 < 0; then (c)'s word as frozen, reading
the Dirac rows written by rgr1_dof.py. Criteria 282acda9b1, D3 59cf2cef19. Adopts nothing.
Run: PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_r3.py
"""
import json
import os
import random
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def log(s):
    print(s, flush=True)
    OUT.append(s)


K, N0, mu, gam, a0 = sp.symbols("K N0 mu_K gamma_L a0", positive=True)
p, Fp1, Fp2 = sp.symbols("p Fp Fpp", nonnegative=True)
k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
e2 = sp.Symbol("e2", real=True)
kv = sp.Matrix([k1, k2, k3])
Ph = sp.Matrix([1, 0, 0])
Wp = p / (K * (1 - p / a0)); Wpp = 1 / (K * (1 - p / a0) ** 2)
MT = K ** 2 * Wp / p; ML = K ** 2 * Wpp
Mfull = N0 * (ML * Ph * Ph.T + MT * (sp.eye(3) - Ph * Ph.T) + gam * Fp2 * kv * kv.T)
kap = 1 + gam * Fp1
ksq = (kv.T * kv)[0]
a_ent = mu ** 2 / (K * N0 ** 3) + e2 * ksq ** 2 / (2 * K * N0)
A = sp.zeros(4, 4); A[0, 0] = a_ent
for j in range(3):
    A[0, j + 1] = -sp.I * kap * kv[j] - K * Wp * Ph[j]
    A[j + 1, 0] = sp.I * kap * kv[j] - K * Wp * Ph[j]
for i in range(3):
    for j in range(3):
        A[i + 1, j + 1] = -Mfull[i, j]
SYMS = (K, N0, mu, gam, a0, p, Fp1, Fp2, k1, k2, k3, e2)

# exact identity at rational points
rnd = random.Random(11)
R = lambda lo, hi: sp.Rational(rnd.randint(int(lo * 1000), int(hi * 1000)), 1000)
worst = 0
for i in range(200):
    pt = dict(zip(SYMS, [sp.Integer(1), R(0.5, 2), R(0, 3), R(0.001, 5), sp.Integer(1), R(0.001, 0.999), R(0, 3),
                         R(0, 3), R(-3, 3), R(-3, 3), R(-3, 3), R(-5, 5)]))
    An = A.subs(pt); Mn = Mfull.subs(pt)
    Sn = (a_ent + kap ** 2 * (kv.T * Mfull.inv() * kv)[0] + (K * Wp) ** 2 * (Ph.T * Mfull.inv() * Ph)[0]).subs(pt) \
        if False else (a_ent.subs(pt) + (kap ** 2).subs(pt) * (kv.T.subs(pt) * Mn.inv() * kv.subs(pt))[0]
                       + ((K * Wp) ** 2).subs(pt) * (Ph.T * Mn.inv() * Ph)[0])
    res = sp.nsimplify(sp.expand(An.det() + Mn.det() * Sn))
    worst = max(worst, abs(res))
log(f"R3 identity det A + det(M_full) S' at 200 exact rational points: worst |residual| = {worst}")

Minv = Mfull.inv()
Sp_ = a_ent + kap ** 2 * (kv.T * Minv * kv)[0] + (K * Wp) ** 2 * (Ph.T * Minv * Ph)[0]
Sf = sp.lambdify(SYMS, Sp_, "numpy")
rng = np.random.default_rng(7)
sweep = {}
for e2v in (1.0, -1.0):
    neg = 0; tot = 0; smin = np.inf
    for _ in range(20000):
        args = (1.0, rng.uniform(0.5, 2.0), rng.choice([0.0, 10 ** rng.uniform(-3, 9)]), 10 ** rng.uniform(-6, 6), 1.0,
                rng.uniform(1e-6, 0.999999), rng.choice([0.0, 10 ** rng.uniform(-6, 3)]),
                rng.choice([0.0, 1.0, rng.uniform(0, 3)]), *(rng.normal(size=3) * 10 ** rng.uniform(-4, 4)),
                e2v * 10 ** rng.uniform(-6, 6))
        v = float(np.real(Sf(*args)))
        if v <= 0 and e2v > 0:   # re-evaluate exactly before counting (DOF1's practice)
            ex = Sp_.subs(dict(zip(SYMS, [sp.nsimplify(float(q_), rational=True) for q_ in args])))
            v = float(sp.N(ex, 60))
        tot += 1; smin = min(smin, v)
        if v <= 0:
            neg += 1
    sweep[str(e2v)] = {"points": tot, "S_nonpositive": neg, "S_min": smin}
    log(f"R3 sweep e2 sign {e2v:+.0f}: {tot} points, S' <= 0 at {neg}, min {smin:.3e}")
r3_word = "NO RANK CHANGE" if (sweep["1.0"]["S_nonpositive"] == 0 and worst == 0) else "RANK CHANGE"
log(f"R3 (e2 > 0): {r3_word}")

d = json.load(open(os.path.join(HERE, "rgr1_dof.json")))
rows = {r["row"]: r for r in d["rows"]}
healthy = [r for n_, r in rows.items() if n_.startswith("+c") and "e2=-1" not in n_]
count3 = len(healthy) == 7 and all(r["dof_R1"] == ["3"] and r["dof_R2"] == ["3"] for r in healthy)
twin = rows.get("TW et=1 mu2=0 F''=0")
twin_bites = twin is not None and twin["dof_R1"] != ["3"]
ka = d.get("known_answers_pass")
cword = "COUNT 3 HOLDS" if count3 else "COUNT CHANGES"
if not (ka and twin_bites):
    word = f"NOT EVALUABLE (known answers {ka}, twin bites {twin_bites}); as run: {cword}"
else:
    word = f"DONE AT DOF1's LEVEL: {cword}; R3 (e2 > 0): {r3_word}; fully nonlinear constraint algebra NOT DONE"
log(f"healthy-sign graded rows read: {len(healthy)}; known answers {ka}; twin {twin['dof_R1'] if twin else None}")
log(f"(c) WORD: {word}")
json.dump({"identity_worst_residual": str(worst), "sweep": sweep, "r3_word": r3_word, "word_c": word,
           "healthy_rows": [r["row"] for r in healthy]}, open(os.path.join(HERE, "rgr1_r3.json"), "w"), indent=1)
open(os.path.join(HERE, "rgr1_r3.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0)
