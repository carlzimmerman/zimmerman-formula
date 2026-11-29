#!/usr/bin/env python3
"""GLR1 Part B (FROZEN_CRITERIA.md section 7): does patch-keyed N with mass-dependent retention f_kept(M_b) fix RRG1's
s_k ~ M_b^b? Analytic: b' = b - alpha e, e = d ln C_R(<R_k) / d ln X_s, X_s = 5.41 / f_kept.
SRH1's srh1_lens.py prefix is executed read-only from its own path (as RRG1 does); RRG1's and RTN1's files are read only.
    nice -n 19 python3 -I -B glr1_partB.py   -> glr1_partB.out / .json
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, subprocess, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
T0 = time.time(); OUT = []; RES = dict(lane="GLR1", part="B")
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
P("GLR1 Part B: retention-keyed charge against RRG1's s_k slope. kappa = 1/2 FITTED; not theory closed.")
# ---- 1. is there a retention LAW f_kept(M_b) on the record? (grep, read-only)
pat = r"f_kept|f_ret\b|retention law|retained fraction|F_b\(M"
try:
    g = subprocess.run(["grep", "-rlE", pat, "--include=*.md", "--include=*.py", "--include=*.json",
                        os.path.join(REPO, "closure_2026_11_21"), os.path.join(REPO, "closure_2026_11_20"), os.path.join(REPO, "closure_2026_11_10"),
                        os.path.join(REPO, "foundation")], capture_output=True, text=True, timeout=120).stdout.split()
except Exception as ex:
    g = [f"grep failed: {ex}"]
g = [os.path.relpath(x, REPO) for x in g if "GLR1" not in x]
P(f"grep -rlE '{pat}' (closure 11-10 / 11-20 / 11-21, foundation): {len(g)} files: " + "; ".join(g[:12]))
P("  reading: none of these gives f_kept as a function of M_b for galaxies; the record holds F_b constant (RRG1: 0.0909 at every mass;")
P("  RTN1: a bracket F_b in [0.0909, 1]; RB1: clusters retain 0.96-1.10). So the retention law below is an OUTSIDE ASSUMPTION.")
RES["grep"] = g
# ---- 2. RRG1's slope b (fit of log s_k on log M_b, z 0, per footing and k)
rr = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
B = {}
for ft in ("canonical", "alt"):
    for k in (2, 3):
        rows = sorted([v for v in rr.values() if v["footing"] == ft and v["k"] == k and v["z"] == 0.0], key=lambda v: v["logMb"])
        lm = np.array([v["logMb"] for v in rows]); ls = np.log10([v["s_k"] for v in rows])
        b, a = np.polyfit(lm, ls, 1); B[(ft, k)] = dict(b=float(b), logMb_s1=float(-a / b), rows=rows)
        P(f"RRG1 [{ft}] k {k}: log s_k = {a:+.4f} + {b:.4f} log M_b (s_k = 1 at log M_b {-a / b:.2f})")
# ---- 3. elasticities e
e1 = (math.log(1.0) / math.log(11.0), math.log(2.0) / math.log(11.0))
P(f"e1 (RTN1 RESULT.md:28-29, law-off infall: 11 x the charge -> 1.0-2.0 x inside R_k, z 0): e = {e1[0]:.3f} to {e1[1]:.3f}")
SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S)
halo, m_nfw = S["halo"], S["m_nfw"]
def CR(Xs, xs, xta, xk): return Xs * float(m_nfw(min(xk, xta) / xs)) / float(m_nfw(xta / xs))
E2 = {}
for (ft, k), d in B.items():
    es = []
    for v in d["rows"]:
        Xs, xs, xta, xf, rM = halo(ft, v["logMb"], 0.0); assert abs(Xs - v["X_s"]) < 1e-9 * Xs
        c = xta / xs; eps = 1e-4; Xp = Xs * (1 + eps); xtap = xta * (1 + eps) ** (1 / 3); xsp = xtap / c   # M_ta ~ X (halo()), fixed concentration
        es.append(math.log(CR(Xp, xsp, xtap, v["x_k"]) / CR(Xs, xs, xta, v["x_k"])) / math.log(1 + eps))
    E2[(ft, k)] = es
    P(f"e2 [{ft}] k {k} (RRG1's NFW layout, fixed R_k and concentration, x_ta ~ X_s^(1/3)): e = {min(es):.3f} to {max(es):.3f} over log M_b 8-11.5")
# ---- 4. b' = b - alpha e
ALPHAS = (0.25, 0.325, 0.40)
words = {}
for (ft, k), d in B.items():
    b = d["b"]; e2 = float(np.mean(E2[(ft, k)]))
    for ename, e in (("e1 low", e1[0]), ("e1 high", e1[1]), ("e2 mean", e2), ("e3 = 1", 1.0)):
        for al in ALPHAS:
            bp = b - al * e
            size = "NO EFFECT" if e == 0 else ("FLATTENS" if abs(bp) <= 0.03 else ("HELPS" if abs(bp) < abs(b) else "HURTS"))
            sign = "SIGN RIGHT" if bp < b else ("NO CHANGE" if bp == b else "SIGN WRONG")
            words[f"{ft}|k{k}|{ename}|alpha {al}"] = dict(b=b, e=e, b_prime=bp, sign=sign, size=size)
    P(f"[{ft}] k {k}: b = {b:.4f}; b' = b - alpha e (alpha 0.25 / 0.325 / 0.40):")
    for ename, e in (("e1 low", e1[0]), ("e1 high", e1[1]), ("e2 mean", e2), ("e3 = 1", 1.0)):
        P(f"    {ename:8s} e {e:.3f}: " + " / ".join(f"{words[f'{ft}|k{k}|{ename}|alpha {al}']['b_prime']:+.4f} {words[f'{ft}|k{k}|{ename}|alpha {al}']['size']}" for al in ALPHAS)
          + f"  ({words[f'{ft}|k{k}|{ename}|alpha 0.25']['sign']})")
    al_flat = b / e2; P(f"    alpha that flattens exactly on e2: {al_flat:.3f}; on e3: {b:.3f}; on e1 high: {b / e1[1]:.3f}")
# implied charge per kept baryon at log M_b 8 if f_kept = 0.0909 at the s_k = 1 mass
for al in ALPHAS:
    piv = np.mean([d["logMb_s1"] for d in B.values()]); Xs8 = 59.486 * 10 ** (al * (piv - 8.0)); Xs115 = 59.486 * 10 ** (al * (piv - 11.5))
    P(f"implied (pivot f_kept = 0.0909 at log M_b {piv:.2f}), alpha {al}: X_s = {Xs8:.0f} M_b at log M_b 8 (f_kept {5.41 / Xs8:.4f}), {Xs115:.1f} at 11.5 (f_kept {min(5.41 / Xs115, 9.99):.3f}{' > 1: impossible' if 5.41 / Xs115 > 1 else ''})")
RES["b"] = {f"{k[0]}|k{k[1]}": v["b"] for k, v in B.items()}
RES["e1"] = e1; RES["e2"] = {f"{k[0]}|k{k[1]}": v for k, v in E2.items()}; RES["words"] = words
allsign = all(w["sign"] == "SIGN RIGHT" for k_, w in words.items() if not k_.split("|")[2].startswith("e1 low"))
sizes = sorted(set(w["size"] for w in words.values()))
P(f"\nWORDS: SIGN RIGHT wherever e > 0 ({allsign}); SIZE spans {sizes} across the e bracket; DEGENERATE WITH F_b: the fix enters only through X_s = 5.41 / f_kept, i.e. RRG1's F_b made mass-dependent.")
P(f"runtime {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v_) for k, v_ in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v_) for v_ in o]
    if isinstance(o, (np.floating, float)): return float(o)
    return o
json.dump(clean(RES), open(os.path.join(HERE, "glr1_partB.json"), "w"), indent=1)
open(os.path.join(HERE, "glr1_partB.out"), "w").write("\n".join(OUT) + "\n")
