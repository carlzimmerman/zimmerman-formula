"""RGR1 (c): unitary-gauge constraint count of form B plus the regulators, on DOF1's engine (rgr1_dof_lib.py is DOF1's
dof1_lib.py at 6e392b3abc plus the marked RGR1 block). Linear Dirac-Bergmann per Fourier mode on Minkowski (R1) and the
gauge-fixed determinant degree (R2), DOF1's known answers first; then DOF1's nonlinear (N, P) block symbol (R3) with the
c2 term. Criteria RGR1_CRITERIA.md (282acda9b1). Adopts nothing.
Run:  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_dof.py            (exit 0 when the known answers pass)
      PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_dof.py --mutate   (GR expected 3: must exit 1)
"""
import json
import os
import signal
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rgr1_dof_lib import build_L, matrices, dirac, det_route, kk   # noqa: E402

MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
t0 = time.time()
w = sp.Symbol("omega")
mu2, g2, N0, c2, c1, et = sp.symbols("mu2 g2 N0 c2 c1 et")
al, be, lh = sp.symbols("alpha beta lamh")
out = {"rows": [], "mutate": MUT}
OUTL = []
KS = [sp.Integer(1), sp.Rational(2, 3), sp.Rational(5, 2)]
SPATIAL = ["H13", "H23", "H33"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUTL.append(s)


def dump(code):
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(os.path.join(HERE, f"rgr1_dof{TAG}.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, f"rgr1_dof{TAG}.out"), "w").write("\n".join(OUTL) + "\n")
    sys.exit(code)


signal.signal(signal.SIGTERM, lambda *a: (log("SIGTERM: partial output written"), dump(2)))


def run(name, built, subs, gauge, expect=None, ks=KS):
    qs, qds, L2 = built
    res = []
    for kv in ks:
        s = dict(subs); s[kk] = kv
        M, C, V = matrices(qs, qds, L2, s)
        r = dirac(M, C, V)
        D, deg = det_route(M, C, V, qs, gauge)
        res.append({"k": str(kv), "dirac": {k_: str(v) for k_, v in r.items()}, "dof_R1": str(r["dof_doubled"] / 2),
                    "deg_det": deg, "dof_R2": str(sp.Rational(deg, 4)) if deg >= 0 else "det=0", "det": str(D)})
    dofs = sorted(set(x["dof_R1"] for x in res)); dofs2 = sorted(set(x["dof_R2"] for x in res))
    ok = None if expect is None else (dofs == [str(expect)] and dofs2 == [str(expect)])
    row = {"row": name, "subs": {str(k_): str(v) for k_, v in subs.items()}, "dof_R1": dofs, "dof_R2": dofs2,
           "expect": None if expect is None else str(expect), "pass": ok, "per_k": res}
    out["rows"].append(row)
    d0 = res[0]["dirac"]
    log(f"{name:52s} R1 {dofs} R2 {dofs2} expect {expect} {'' if ok is None else ('PASS' if ok else 'FAIL')}  "
        f"[{d0['primary']} prim, {d0['constraints']} cons, FC {d0['FC']}, SC {d0['SC']}, stages {d0['stages']}]  "
        f"({time.time() - t0:.0f}s)")
    return row


def spectrum(name, built, subs, gauge):
    qs, qds, L2 = built
    M, C, V = matrices(qs, qds, L2, subs)
    D, deg = det_route(M, C, V, qs, gauge)
    out.setdefault("spectra", {})[name] = str(D)
    log(f"  SPECTRUM {name}: {D}")
    return D


# ------------------------------------------------------------------ known answers (DOF1's)
log("== known answers (DOF1)")
GR = build_L({"model": "GR"})
run("KA1 GR Minkowski", GR, {}, SPATIAL + ["s3"], expect=3 if MUT else 2)
KH = build_L({"model": "khrono", "alpha": al, "beta": be, "lamh": lh})
a_, b_, l_ = sp.Rational(1, 3), sp.Rational(1, 5), sp.Rational(1, 7)
run("KA3 khronometric (1/3, 1/5, 1/7)", KH, {al: a_, be: b_, lh: l_}, SPATIAL, expect=3)
D = spectrum("KA3", KH, {al: a_, be: b_, lh: l_}, SPATIAL)
cs2 = (b_ + l_) * (2 - a_) / (a_ * (1 - b_) * (2 + b_ + 3 * l_))
roots = set(sp.simplify(r_ ** 2 / kk ** 2) for r_ in sp.solve(sp.numer(sp.together(D)), w) if r_ != 0)
ka3s = sp.nsimplify(cs2) in roots
out["rows"].append({"row": "KA3 BPS c_s^2", "roots": [str(x) for x in roots], "cs2": str(cs2), "pass": ka3s})
log(f"  KA3 speeds {roots}; BPS c_s^2 {cs2}: {'PASS' if ka3s else 'FAIL'}")
log("== building form B (form U) + regulators (symbols c2, c1, et)")
B = build_L({"model": "formB", "form": "U", "mu2": mu2, "g2": g2, "N0": N0, "c2": c2, "c1": c1, "et": et})
log(f"   built ({time.time() - t0:.0f}s)")
off = {c2: 0, c1: 0, et: 0, N0: 1}
run("KA-D form B (a) mu_K=0, F''=0 (DOF1: 3)", B, {**off, mu2: 0, g2: 0}, SPATIAL, expect=3)
run("KA-D form B (c) P9 mu2=1, F''=0 (DOF1: 3)", B, {**off, mu2: 1, g2: 0}, SPATIAL, expect=3)
ka_ok = all(r["pass"] for r in out["rows"] if r.get("pass") is not None)
out["known_answers_pass"] = ka_ok
log("KNOWN ANSWERS", "PASS" if ka_ok else "FAIL")
if not ka_ok:
    dump(1)

# ------------------------------------------------------------------ graded rows
log("== graded rows")
G = []
for e2 in (1, -1):
    for m_, g_ in ((0, 0), (1, 0), (0, 1), (1, 1)) if e2 == 1 else ((0, 0), (1, 0)):
        G.append((f"+c2 e2={e2:+d} mu2={m_} F''={g_}", {c2: e2, c1: 0, et: 0, N0: 1, mu2: m_, g2: g_}, e2))
for m_ in (0, 1):
    G.append((f"+c1 e1=1/3 mu2={m_} F''=0", {c2: 0, c1: sp.Rational(1, 3), et: 0, N0: 1, mu2: m_, g2: 0}, 0))
G.append(("+c2 e2=+1 +c1 e1=1/3 mu2=1 F''=0", {c2: 1, c1: sp.Rational(1, 3), et: 0, N0: 1, mu2: 1, g2: 0}, 1))
grows = {}
for name, s, e2 in G:
    grows[name] = (run(name, B, s, SPATIAL), e2)
for name, s in (("SPEC +c2 e2=+1 mu2=0", {c2: 1, c1: 0, et: 0, N0: 1, mu2: 0, g2: 0}),
                ("SPEC +c2 e2=+1 mu2=1", {c2: 1, c1: 0, et: 0, N0: 1, mu2: 1, g2: 0}),
                ("SPEC +c2 e2=-1 mu2=1", {c2: -1, c1: 0, et: 0, N0: 1, mu2: 1, g2: 0}),
                ("SPEC +c1 e1=1/3 mu2=0", {c2: 0, c1: sp.Rational(1, 3), et: 0, N0: 1, mu2: 0, g2: 0})):
    spectrum(name, B, s, SPATIAL)
log("== twin: lapse velocity et (d_t ln N)^2")
tw = run("TW et=1 mu2=0 F''=0", B, {c2: 0, c1: 0, et: 1, N0: 1, mu2: 0, g2: 0}, SPATIAL)
spectrum("TW et=1", B, {c2: 0, c1: 0, et: 1, N0: 1, mu2: 0, g2: 0}, SPATIAL)
twin_bites = tw["dof_R1"] != ["3"]
log(f"  twin changes the count: {twin_bites}")

# ------------------------------------------------------------------ static identification of the C2 sign (information)
log("== static sector: Schur complement of V onto the lapse (information)")
qs, qds, L2 = B
ident = {}
for e2 in (1, -1):
    s = {c2: e2, c1: 0, et: 0, N0: 1, mu2: 0, g2: 0}
    M, C, V = matrices(qs, qds, L2, s)
    names = [q.name for q in qs]
    keep = [i for i, n in enumerate(names) if n.split("_", 1)[1] not in SPATIAL + ["s1", "s2", "s3"]]
    Vk = V.extract(keep, keep)
    kn = [names[i] for i in keep]
    iN = [j for j, n in enumerate(kn) if n.split("_", 1)[1] == "n"]
    ir = [j for j in range(len(kn)) if j not in iN]
    Vrr = Vk.extract(ir, ir)
    try:
        Veff = sp.simplify(Vk.extract(iN, iN) - Vk.extract(iN, ir) * Vrr.inv() * Vk.extract(ir, iN))
        ident[e2] = str(sp.factor(Veff[0, 0]))
    except Exception as ex:                       # singular block
        ident[e2] = f"NOT IDENTIFIED (V_rr singular, rank {Vrr.rank()} of {Vrr.shape[0]}): {type(ex).__name__}"
    log(f"  e2 = {e2:+d}: V_eff(n) = {ident[e2]}")
out["static_identification"] = ident

# ------------------------------------------------------------------ R3 extended (nonlinear (N, P) block, c2 in the N-N entry)
log("== R3 extended: S' = S + e2 |k|^4 / (2 K N0) (Hessian of N0 e2 (lap dN / N0)^2 / (4K))")
K, N0s, mu, gam, a0 = sp.symbols("K N0 mu_K gamma_L a0", positive=True)
p, Fp1, Fp2 = sp.symbols("p Fp Fpp", nonnegative=True)
k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
e2s = sp.Symbol("e2", real=True)
kv = sp.Matrix([k1, k2, k3])
Ph = sp.Matrix([1, 0, 0])
Wp = p / (K * (1 - p / a0)); Wpp = 1 / (K * (1 - p / a0) ** 2)
MTn = K ** 2 * Wp / p; MLn = K ** 2 * Wpp
Mfull = N0s * (MLn * Ph * Ph.T + MTn * (sp.eye(3) - Ph * Ph.T) + gam * Fp2 * kv * kv.T)
kap = 1 + gam * Fp1
ksq = (kv.T * kv)[0]
a_ent = mu ** 2 / (K * N0s ** 3) + e2s * ksq ** 2 / (2 * K * N0s)
A = sp.zeros(4, 4); A[0, 0] = a_ent
for j in range(3):
    A[0, j + 1] = -sp.I * kap * kv[j] - K * Wp * Ph[j]
    A[j + 1, 0] = sp.I * kap * kv[j] - K * Wp * Ph[j]
for i in range(3):
    for j in range(3):
        A[i + 1, j + 1] = -Mfull[i, j]
Minv = Mfull.inv()
Sp_ = a_ent + kap ** 2 * (kv.T * Minv * kv)[0] + (K * Wp) ** 2 * (Ph.T * Minv * Ph)[0]
idres = sp.simplify(A.det() + Mfull.det() * Sp_)
log(f"  det A + det(Mfull) S' = {idres}")
Sf = sp.lambdify((K, N0s, mu, gam, a0, p, Fp1, Fp2, k1, k2, k3, e2s), Sp_, "numpy")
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
        tot += 1; smin = min(smin, v)
        if v <= 0:
            neg += 1
    sweep[str(e2v)] = {"points": tot, "S_nonpositive": neg, "S_min": smin}
    log(f"  e2 sign {e2v:+.0f}: {tot} points, S' <= 0 at {neg}, min {smin:.3e}")
out["R3"] = {"identity_residual": str(idres), "sweep": sweep}

# ------------------------------------------------------------------ word
healthy_rows = [r for r, e2 in grows.values() if e2 >= 0]
count3 = all(r["dof_R1"] == ["3"] and r["dof_R2"] == ["3"] for r in healthy_rows)
changed = [r["row"] for r in healthy_rows if not (r["dof_R1"] == ["3"] and r["dof_R2"] == ["3"])]
neg_rows = {r["row"]: (r["dof_R1"], r["dof_R2"]) for r, e2 in grows.values() if e2 < 0}
r3_word = "NO RANK CHANGE" if sweep["1.0"]["S_nonpositive"] == 0 else "RANK CHANGE"
cword = ("COUNT 3 HOLDS" if count3 else f"COUNT CHANGES ({changed})")
if not twin_bites:
    final = f"NOT EVALUABLE (twin did not change the count); as run: {cword}"
else:
    final = f"DONE AT DOF1's LEVEL: {cword}; R3 (e2 > 0): {r3_word}; fully nonlinear constraint algebra NOT DONE"
log("")
log(f"e2 < 0 rows (information): {neg_rows}; R3 e2 < 0: S' <= 0 at {sweep['-1.0']['S_nonpositive']} points")
log(f"(c) WORD: {final}")
out["word_c"] = final
dump(0)
