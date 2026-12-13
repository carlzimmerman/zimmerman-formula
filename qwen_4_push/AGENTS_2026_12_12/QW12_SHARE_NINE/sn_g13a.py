#!/usr/bin/env python3
"""QW12_SHARE_NINE row G13a: QW10_G13A_THEORY's chain (qw10_chain.py, read-only: definitions exec'd from its own text,
its run section not executed), share slot x:X in both places (Mfair, f_c), native tail and tracking shape, both h cells,
ESH1's H-Z combination (QW10 qw10_decomp comb()). PASSES iff |L| <= 2 sL = 0.055652074 in both h cells.
  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 python3 -B sn_g13a.py  -> sn_g13a.json / sn_g13a.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
QW10 = os.path.join(os.path.dirname(HERE), "QW10_G13A_THEORY", "qw10_chain.py")
TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
src = open(QW10).read(); cut = src.index("# ---------------------------------------------------------------- the run")
NSQ = {"__file__": QW10, "__name__": "qw10_lib"}
exec(compile(src[:cut], QW10, "exec"), NSQ)
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
BAR = 2 * 0.027826037
L0REC = {0.672: 0.2392359240717483, 0.686: 0.2518749101795024}
V1REC = None
F = NSQ["F"]; NS, NZ = NSQ["NS"], NSQ["NZ"]; ZB = NSQ["ZB"]
def run(subs, twin_mfair_only=False):
    s = {t.split(":")[0]: t.split(":")[1] for t in subs}
    out = {}
    NSQ["_CACHE"].clear()
    old = (NS["NAT_RRAT"], NZ["NAT_RRAT"]); x = float(s.get("x", NSQ["X_CHAIN"]))
    NS["NAT_RRAT"] = x
    if not twin_mfair_only: NZ["NAT_RRAT"] = x
    try:
        for h in (0.672, 0.686):
            vs, ss = [], []
            for sname in ("H_z1", "H_z2", "H_z3"):
                R, d, sd = NSQ["dset"](sname)
                p = NSQ["stack"](ZB[sname], R, lambda c, r: NSQ["model_at"](c, r, 0.034, h, s))
                g = NSQ["grade"](R, d, sd, p); vs.append(g["out"]["L"]); ss.append(g["out"]["sL"])
            v = np.array(vs); sg = np.array(ss); w = 1 / sg ** 2
            m = float((w * v).sum() / w.sum()); sm = float(1 / math.sqrt(w.sum()))
            out[h] = dict(L=m, sL=sm, Z=m / sm)
    finally:
        NS["NAT_RRAT"], NZ["NAT_RRAT"] = old; NSQ["_CACHE"].clear()
    return out
T0 = time.time()
P("QW12_SHARE_NINE G13a: QW10 chain (read-only), H-Z combined, f* 0.034, bar |L| <= 2 sL =", f"{BAR:.9f}")
base = run([]); k3 = max(abs(base[h]["L"] - L0REC[h]) for h in base)
P(f"K3 BASE reproduces L0: h0672 {base[0.672]['L']:+.12f}, h0686 {base[0.686]['L']:+.12f}; max |d| {k3:.1e} -> {'PASS' if k3 < 1e-9 else 'FAIL'}")
if k3 >= 1e-9: sys.exit(1)
res = dict(lane="QW12_SHARE_NINE", row="G13a", bar=BAR, K3=k3, runs={}, words={})
for X in (5.41, 7.0, 8.0, 8.9683, 9.8998):
    for shape, extra in (("native", []), ("track", ["cont:track"])):
        r = run([f"x:{X}"] + extra)
        ok = all(abs(r[h]["L"]) <= BAR for h in r)
        res["runs"][f"{shape}|{X}"] = {str(h): v for h, v in r.items()}
        res["words"][f"{shape}|{X}"] = "PASSES" if ok else "FAILS"
        P(f"  X {X:<7} {shape:6s}: L h0672 {r[0.672]['L']:+.4f} (Z {r[0.672]['Z']:+.2f})  h0686 {r[0.686]['L']:+.4f} (Z {r[0.686]['Z']:+.2f})"
          f"  -> {'PASSES' if ok else 'FAILS'}   [{time.time()-T0:.0f} s]")
tw = run(["x:9.8998"], twin_mfair_only=True)
d = abs(tw[0.672]["L"] - res["runs"]["native|9.8998"]["0.672"]["L"])
res["T2"] = dict(twin_L=tw[0.672]["L"], dL=d, detected=d > 1e-3)
P(f"T2 twin (X 9.8998 in Mfair only, f_c held): L h0672 {tw[0.672]['L']:+.4f}; |dL| vs full {d:.4f} -> {'DETECTED' if d > 1e-3 else 'MISSED'}")
P("The chain's cold profile is footing-identical (QW10 K4 0.00e+00): the same numbers stand for canonical and alt, printed once, never pooled.")
P(f"done [{time.time()-T0:.0f} s]"); P(TERM)
json.dump(res, open(os.path.join(HERE, "sn_g13a.json"), "w"), indent=1)
open(os.path.join(HERE, "sn_g13a.out"), "w").write("\n".join(LOG) + "\n")
