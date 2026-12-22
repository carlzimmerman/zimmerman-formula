#!/usr/bin/env python3
"""R6W1: scorecard row 17 re-read with rule 6 as worded (Carl's decision 2026-12-21, 23d3fe1fec). Executes RNP1's rnp1_groups.py read-only up to its runs; the only change is the
cold mass inside R_3: the law's unscaled halo, no extra share. python3 -B r6w1.py -> r6w1.json / .out. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, math, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); SRC = os.path.join(REPO, "closure_2026_11_30", "RNP1_no_power_rows_reread", "rnp1_groups.py"); T = open(SRC).read(); T = T[:T.index("# ---- runs\n")]
def sub(a, b):
    global T
    assert T.count(a) == 1, (T.count(a), a[:70]); T = T.replace(a, b)
sub('    Cin = CBf if CFG["rem_inside"]', '    if CFG.get("worded"): Cin = lambda r: phi(Mb_src(np.asarray(r, float)), np.asarray(r, float))\n    else: Cin = CBf if CFG["rem_inside"]'); i = T.index("def finish(code_):"); j = T.index("if not ka1:"); T = T[:i] + "def finish(code_): raise SystemExit('RNP1 check failed')\n" + T[j:]   # nothing is written into RNP1's folder
N = {"__file__": SRC, "__name__": "rnp1_ro"}; _a = sys.argv; sys.argv = [SRC]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(T, SRC, "exec"), N)
sys.argv = _a; import numpy as np
S, CFG, LOG, FOOTS = N["S"], N["CFG"], N["LOG"], N["FOOTS"]; OLD = json.load(open(os.path.join(os.path.dirname(SRC), "rnp1_groups.json")))["foot"]; OUT, RES = [], dict(lane="R6W1", decision="23d3fe1fec", note="Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.", foot={})
def P(s): print(s); OUT.append(s)
q_ = [l.rstrip("\n").split("\t") for l in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if not l.startswith("#")]; L = {r[0]: dict(zip(q_[0][1:], map(float, r[1:]))) for r in q_[1:]}
def run(ft, **k):
    LOG.clear(); CFG.clear(); CFG.update(dict(rule="model", r3fac=1.0, rem_inside=False), **k); S["make_system"] = N["make_adopted"]; c = S["gate_c"](ft, 0.0, fold="M200"); S["make_system"] = N["ORIG"]; return c, list(LOG)
P(f"split speeds below which the extra part is zero: " + " / ".join(f"{S['VST'][f]:.1f}" for f in FOOTS) + " km/s")
for ft in FOOTS:
    c0, _ = run(ft); k1 = max(abs(a / b - 1) for a, b in zip((c0["median"], c0["lo"], c0["hi"]), (OLD[ft]["primary"][x] for x in ("median", "lo", "hi")))); c, lg = run(ft, worded=True); lg = [x for x in lg if not x["above"]]; k2 = max(abs(float(x["CS"](np.array([x["Rset"] * (1 + 1e-12)]))[0]) / float(x["CS"](np.array([x["Rset"] * (1 - 1e-12)]))[0]) - 1) for x in lg); k3 = max(abs(float(x["CS"](np.array([x["rta"]]))[0]) / x["T"] - 1) for x in lg)
    ref = OLD[ft]["reference"]["label"]; w = N["word"](c["label"], ref) if "word" in N else ("NO VERDICT" if ref != "CONSISTENT" else "NO POWER" if c["label"] == "CONSISTENT" else "FAILS UNDER THE ADOPTED RULE")
    a0 = S["A0s"][ft] if "A0s" in S else N["A0s"][ft]; Q, Q2 = [], []
    for x in lg:                                                # R2500, FLP1's stars; the enclosed baryons there set the law's halo
        d = L[x["name"]]; Mb = d["Mgas2500_1e12"] * 1e12 + .75 * 1.7e12 * (d["M500_1e13"] / 10) ** .6; r = d["R2500_kpc"]; assert r < x["Rset"]; law = float(N["phi_si"](a0)(np.array([Mb]), np.array([r]))[0]); Q.append(d["M2500_1e13"] * 1e13 / (Mb + law)); Q2.append(d["M2500_1e13"] * 1e13 / (Mb + float(x["CS"](np.array([r]))[0])))
    f = {"canonical": 10 ** .322, "alt": 10 ** .294}[ft]; ok = dict(old_code=k1 <= 1e-6, junction=k2 <= 1e-6, turnaround=k3 <= 1e-9, flp1=abs(np.median(Q) - f) <= .05)
    RES["foot"][ft] = dict(q=[c["median"], c["lo"], c["hi"]], label=c["label"], word=w, Q2500=float(np.median(Q)), Q2500_group_profile=float(np.median(Q2)), n=len(lg), checks=ok, dev=[k1, k2, k3])
    P(f"[{ft}] known answers: RNP1's code {k1:.0e}, junction {k2:.0e}, turnaround {k3:.0e}, FLP1 {np.median(Q):.2f} against {f:.2f}: {'ALL PASS' if all(ok.values()) else 'FAIL ' + str(ok)}"); P(f"[{ft}] R500, rule 6 as worded: q {c['median']:.3f} [{c['lo']:.3f}, {c['hi']:.3f}] {c['label']} -> {w} (code's version {c0['median']:.3f} [{c0['lo']:.3f}, {c0['hi']:.3f}])"); P(f"[{ft}] R2500, measured over predicted mass: {np.median(Q):.2f} (n {len(lg)}); with SRJ1's own group gas profile {np.median(Q2):.2f}")
json.dump(RES, open(os.path.join(HERE, "r6w1.json"), "w"), indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o)); open(os.path.join(HERE, "r6w1.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
