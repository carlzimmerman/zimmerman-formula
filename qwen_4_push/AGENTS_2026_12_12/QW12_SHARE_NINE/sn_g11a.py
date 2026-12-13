#!/usr/bin/env python3
"""QW12_SHARE_NINE row G11a: FBR1's grader (fbr1_g11a.py, read-only: its text exec'd up to its graded runs, which
includes its own known answers KA-R0..R4 and the SI second route), one change: the layout's cold mass outside x_set is
rescaled so its value at x_ta becomes X_layout * X/5.41, continuous at x_set; inside x_set the law is untouched.
Word by FBR1's own word_of on variant c (CENTRAL -> PASSES, FAVOURABLE -> NOT DECIDED, else FAILS).
  nice -n 10 python3 -B sn_g11a.py   -> sn_g11a.json / sn_g11a.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import contextlib, io, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FBR = os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9", "fbr1_g11a.py")
TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
T0 = time.time()
src = open(FBR).read(); cut = src.index("# ---------------- graded runs")
NF = {"__file__": FBR, "__name__": "fbr1_lib"}; _a = sys.argv; sys.argv = [FBR]
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(compile(src[:cut], FBR, "exec"), NF)
sys.argv = _a
for line in NF["LOG"]: P("  [FBR1] " + line)
E = NF["E"]; NS = NF["NS"]; M3_ORIG = E.M3
SCALE = {"X": 5.41, "inv": False}
def M3_scaled(p, x):
    m = np.asarray(M3_ORIG(p, x), float)
    X = SCALE["X"]; r = (5.41 / X) if SCALE["inv"] else (X / 5.41)
    if abs(r - 1) < 1e-15: return m
    xs = p["xset"]; Xl = p["X"]; m3s = float(M3_ORIG(p, xs))
    k = (Xl * r - m3s) / (Xl - m3s)
    xx = np.asarray(x, float)
    return np.where(xx > xs, m3s + k * (m - m3s), m)
E.M3 = M3_scaled
GROUPS = NS["GROUPS"]; RR = NS["RR"]
def grade(f):
    NS["_cache"].clear()   # D1: KRR1's harness caches ESDs by (model, f, k, sup, mult, t1, lg); the rescale is not in its key
    outs, cc = NS["corner_set"]("B", f, 3, "R6c")
    r = {nm: NS["grade"](outs[nm]) for nm in ("CENTRAL", "FAVOURABLE")}
    w = "PASSES" if r["CENTRAL"]["pass_"] else ("NOT DECIDED" if r["FAVOURABLE"]["pass_"] else "FAILS")
    return r, w
REC = {"canonical": 546.7336303534371, "alt": 548.9640197837648}
res = dict(lane="QW12_SHARE_NINE", row="G11a", runs={}, words={})
P("QW12_SHARE_NINE G11a: FBR1 grader, rule 6's layout variant c, outer cold mass rescaled to X_layout * X/5.41")
for f in NF["FOOTS"]:
    for X in (5.41, 7.0, 8.0, 8.9683, 9.8998):
        SCALE.update(X=X, inv=False); r, w = grade(f)
        c = r["CENTRAL"]
        res["runs"][f"{f}|{X}"] = dict(CENTRAL={g: dict(logA=c[g]["logA"], nsig=c[g]["nsig"], pass_=c[g]["pass_"]) for g in GROUPS},
                                       chi2=c["chi2"], n=c["n"], p=c["p"], fav_pass=r["FAVOURABLE"]["pass_"])
        res["words"][f"{f}|{X}"] = w
        tag = ""
        if X == 5.41:
            d = abs(c["chi2"] / REC[f] - 1); res[f"K4|{f}"] = dict(chi2=c["chi2"], record=REC[f], rel=d, pass_=d <= 1e-6)
            tag = f"  K4 vs committed {REC[f]:.4f} rel {d:.1e} -> {'PASS' if d <= 1e-6 else 'FAIL'}"
        P(f"  [{f}] X {X:<7}: " + " ".join(f"{g} {c[g]['logA']:+.3f}({c[g]['nsig']:+.1f}s){'' if c[g]['pass_'] else '*'}" for g in GROUPS)
          + f" | chi2 {c['chi2']:.1f}/{c['n']} -> {w}{tag}   [{time.time()-T0:.0f} s]")
    SCALE.update(X=9.8998, inv=True); r, w = grade(f)
    g1 = r["CENTRAL"]["G1M"]["logA"]; real = res["runs"][f"{f}|9.8998"]["CENTRAL"]["G1M"]["logA"]
    base = res["runs"][f"{f}|5.41"]["CENTRAL"]["G1M"]["logA"]
    det = (g1 - base) * (real - base) < 0
    res[f"T3|{f}"] = dict(G1M_twin=g1, G1M_real=real, G1M_base=base, detected=bool(det))
    P(f"  T3 [{f}] inverted rescale (5.41/9.8998): G1M logA {g1:+.3f} vs base {base:+.3f}, real {real:+.3f} -> {'DETECTED' if det else 'MISSED'}")
SCALE.update(X=5.41, inv=False)
P(f"done [{time.time()-T0:.0f} s]"); P(TERM)
json.dump(res, open(os.path.join(HERE, "sn_g11a.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, "sn_g11a.out"), "w").write("\n".join(LOG) + "\n")
