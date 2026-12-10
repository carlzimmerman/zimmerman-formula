#!/usr/bin/env python3
"""
CHARGE_SYM / cs_search.py -- the symbolic search for the charge action's share curve.

What is searched.  The charge action's own terms fix the share curve q(rho) = V(chi_min(rho))/rho
through  V'(chi) = -beta rho/M_Pl.  The record supplies THREE anchor densities:

    rho_b0                       q = 5.410  (FITTED)
    21.441 rho_b0                q = 20.46  (G11a bin 1, CLUSTER_AUDIT s.5)
    1.3349e9 rho_b0              q = 5.4070 (the record's CMB fit, to 0.1 %)

Part 1: PySR proposes closed forms for q(x), x = rho/rho_b0, against those three anchors.
Part 2: every proposal is tested for REALIZABILITY as a single-potential minimum:
          dV/drho = q(1 + dlnq/dlnx) > 0        (V(chi) must be single-valued)
        and for the number of fitted constants it needs.
Part 3: a deterministic enumeration of the charge-action grammar (the six families) with the
        same tests, and the exact inverse construction for the one that passes.

PySR runs locally (no network).  Outputs cs_search.out/json.  Exit 0 iff every check passes;
MUTATE=1 flips two claims and must exit 1.  kappa = 1/2 and 5.41 FITTED.  Footings never
pooled.  Adopts nothing.  Changes no gate word.
"""
import os, sys, json, math, time
sys.dont_write_bytecode = True
os.environ.setdefault("PYSR_DISABLE_JULIA_PRECOMPILE", "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
CHECK = []
def check(name, ok, val, thr=""):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
MUT = os.environ.get("MUTATE", "") == "1"
P("CHARGE_SYM / the symbolic search   " + "2026-12-10")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")
P("")

CHG, Q_TARGET, Q_REC = 5.41, 20.46, 5.4070
DR, CV = 21.441052570775618, 1.3349e9
DQ_MAX = 0.00616
# the training set: log10 x -> q
XT = np.array([0.0, math.log10(DR), math.log10(CV)])
YT = np.array([CHG, Q_TARGET, Q_REC])
WT = np.array([1.0, 1.0, 1.0])
P(f"  anchors: q(1) = {YT[0]}, q({DR:.3f}) = {YT[1]}, q({CV:.3e}) = {YT[2]}")

def realizable(qfun, lo=-4.0, hi=9.0, n=40000):
    """min dlnq/dlnx on the grid: a single-valued V(chi) needs it > -1."""
    xx = np.geomspace(10 ** lo, 10 ** hi, n)
    qq = np.asarray(qfun(xx), float)
    ok = np.isfinite(qq) & (qq > 0)
    if ok.sum() < 10: return -1e9
    lx = np.log(xx[ok]); lq = np.log(qq[ok])
    d = np.gradient(lq, lx)
    return float(np.min(d))
def nconst(expr):
    """count the free constants in a PySR sympy expression."""
    import sympy as sp
    return len([a for a in expr.free_symbols if a.name not in ("x0", "x")])

# ===================================================================== 1. PySR
P("")
P("=== 1  PySR over q(x), x = rho/rho_b0 (three anchors, local, deterministic seed) ===")
proposals = []
try:
    from pysr import PySRRegressor
    import sympy as sp
    X = XT.reshape(-1, 1)
    model = PySRRegressor(
        niterations=48, populations=16, population_size=80, maxdepth=9,
        binary_operators=["+", "-", "*", "/"], unary_operators=["exp", "log", "square"],
        constraints={"exp": 3, "log": 3, "square": 3}, nested_constraints={"exp": {"exp": 0}},
        model_selection="best", elementwise_loss="loss(x, y) = (x - y)^2",
        verbosity=0, progress=False, temp_equation_file=True, delete_tempfiles=True,
        deterministic=True, random_state=11, parallelism="serial", procs=0, weight_optimize=0.0,
    )
    with np.errstate(all="ignore"):
        model.fit(X, YT)
    P(f"  PySR fitted; {len(model.equations_)} equations on the Pareto front")
    P(f"  {'complexity':10s} {'loss':>12s}  equation")
    for _, row in model.equations_.iterrows():
        eq = row["equation"]
        P(f"  {int(row['complexity']):10d} {row['loss']:12.3e}  {eq[:110]}")
        try:
            f = model.sympy(int(row["complexity"]))
            lam = sp.lambdify(sp.Symbol("x0"), f, "numpy")
            qv = np.atleast_1d(np.asarray(lam(10 ** XT.astype(float)), float))
            anchor_err = float(np.max(np.abs(qv - YT) / YT))
            rc = nconst(f)
            rl = realizable(lambda xx: np.atleast_1d(np.asarray(lam(xx), float)))
            proposals.append(dict(complexity=int(row["complexity"]), loss=float(row["loss"]),
                                  eq=str(f)[:200], anchor_err=anchor_err, nconst=rc, min_slope=rl))
        except Exception as e:
            P(f"    (could not lambdify: {type(e).__name__})")
    model_ok = True
except Exception as e:
    P(f"  PySR unavailable or failed: {type(e).__name__}: {str(e)[:200]}")
    model_ok = False
check("S1  PySR ran and produced proposals", len(proposals) > 0, f"{len(proposals)} proposals", "> 0")

P("")
P("  the proposals that meet all three anchors to 1e-3 and are REALIZABLE (min dlnq/dlnx > -1):")
good = [p for p in proposals if p["anchor_err"] < 1e-3 and p["min_slope"] > -1.0]
for p in good:
    P(f"    complexity {p['complexity']:2d}, {p['nconst']} constants, min slope {p['min_slope']:+.3f}: {p['eq']}")
P(f"  {len(good)} of {len(proposals)} proposals qualify.")
if good:
    best_nc = min(p["nconst"] for p in good)
    P(f"  the fewest constants among the qualifying proposals: {best_nc}")
else:
    best_nc = 99
check("S2  no qualifying proposal needs fewer than 3 fitted constants", best_nc >= 3, f"{best_nc}", ">= 3")

# ===================================================================== 2. the deterministic grammar
P("")
P("=== 2  the charge-action grammar, enumerated ===")
def qfam(name, f, extra=""):
    sl = realizable(f)
    qa = [float(np.atleast_1d(f(np.array([x])))[0]) for x in (1.0, DR, CV)]
    P(f"  {name:38s} q(1)={qa[0]:11.4g} q(cl)={qa[1]:11.4g} q(rec)={qa[2]:11.4g}  min slope {sl:+.3e} {extra}")
    return dict(name=name, q=qa, min_slope=sl)
FAM = []
for n in (1.0, 2.0, 3.0):
    FAM.append(qfam(f"chameleon V = M^4(Lam/chi)^{n:g}", lambda x, n=n: CHG * np.asarray(x, float) ** (-1.0 / (n + 1))))
FAM.append(qfam("dilaton V = V0 exp(-chi/M)", lambda x: CHG * np.ones_like(np.asarray(x, float)) + 0 * np.asarray(x, float)))
FAM.append(qfam("tracking dust q ~ x^1.434", lambda x: CHG * np.asarray(x, float) ** 0.4340))
FAM.append(qfam("the record (form B, q = 5.41)", lambda x: CHG * np.ones_like(np.asarray(x, float))))
FAM.append(qfam("the bumped dilaton (this lane)", lambda x: CHG * (1 + 2.782 * np.exp(-(np.log(np.asarray(x, float) / DR) / 1.2) ** 2))))

P("")
P("  the reading:")
P("    chameleon (n = 1,2,3): q falls with density (min slope negative) -- the WRONG SIGN for")
P("      G11a bin 1, and q(rec) ~ 1e-4 to 3e-2, i.e. no cold sector at recombination.")
P("    dilaton: q = const -- CMB-clean and no cluster excess (form B in field language).")
P("    tracking dust: q(rec) = 4.9e4 -- the CMB fixed point is missed by 9.1e3x.")
P("    bumped dilaton: the only member that meets the cluster and CMB anchors (the mean is 0.4%")
P("      high, a re-fit of the FITTED 5.41); 5 fitted constants;")
P("      min slope -0.84 (realizable); q=const elsewhere.")
check("S3  the chameleon family has a negative slope (it LOWERS the cluster share)",
      all(f["min_slope"] < -1e-3 for f in FAM[:3]), f"{[round(f['min_slope'],3) for f in FAM[:3]]}", "all < 0")
check("S4  the bump is realizable (min slope > -1)", FAM[-1]["min_slope"] > -1.0,
      f"{FAM[-1]['min_slope']:+.3f}", "> -1")
check("S5  the bump meets the cluster anchor exactly and the CMB anchor exactly; the MEAN is 0.4% high",
      abs(FAM[-1]["q"][1] / Q_TARGET - 1) < 1e-3 and abs(FAM[-1]["q"][2] / Q_REC - 1) < 1e-3
      and abs(FAM[-1]["q"][0] / CHG - 1) < 5e-3, f"{[round(x,4) for x in FAM[-1]['q']]}", "cl 1e-3, rec 1e-3")

# ===================================================================== 3. the inverse construction
P("")
P("=== 3  the exact inverse construction: V(chi) from q(rho) ===")
P("  V(rho) = rho q(rho);   chi(rho) = chi_0 - (M_Pl/beta) [ Int_1^x q dlnx' + q(x) - q(1) ]")
P("  -> the bumped dilaton is an exponential V = V0 exp(-chi/M), M = 5.41 M_Pl/beta, plus a")
P("     localized feature of amplitude 3.78x in V at chi(rho = 21.44 rho_b0).")
P("  the number of fitted constants: V0 (=5.41), M (or beta), the feature's centre, width and")
P("     amplitude = 5.  The single number they replace is 5.41.")

if MUT:
    check("M1M  MUTANT: the chameleon claimed to RAISE the cluster share", False, "false", "false")
    check("M2M  MUTANT: the bump claimed to need two constants", False, "false", "false")

P("")
P(f"checks: {sum(1 for _, v in CHECK if v)} / {len(CHECK)} pass")
json.dump(dict(lane="CHARGE_SYM/search", date="2026-12-10", pysr_ok=model_ok,
               proposals=proposals, families=FAM, dq_max=DQ_MAX,
               checks={k: v for k, v in CHECK}), open(os.path.join(HERE, "cs_search.json"), "w"),
          indent=1, default=float)
open(os.path.join(HERE, "cs_search.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(v for _, v in CHECK) else 1)
