#!/usr/bin/env python3
"""SPC1 post-run information (written AFTER the graded run, not graded; changes no check or word).

The graded S2 takes front speeds from kL* = 1e5 and 1e6 (CONE1's recipe). At the cosmic ray's own field y = 1e8 the
background terms (W1 = M_T/2 ~ 5e7) are not small against k^2 there. This script asks whether the phase speeds at much
higher k reach CONE1's closed form {gamma_L Delta/eta, gamma_F/eta x2, 1, 1}, i.e. whether every front is finite and
where the 1e5/1e6 extrapolation fails. It also reports the tensor deviation |omega/k - 1| k by k.
  OMP_NUM_THREADS=1 nice -n 10 python3 -B spc1_front_info.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [os.path.join(HERE, "spc1_branch.py")]
g = {"__name__": "spc1lib", "__file__": sys.argv[0]}
exec(compile(open(sys.argv[0]).read(), sys.argv[0], "exec"), g)
mp, bg, a0L, modes_ladder = g["mp"], g["bg"], g["a0L"], g["modes_ladder"]
lines, res = [], {}
def log(s):
    print(s, flush=True); lines.append(s)
KK = [mp.mpf(10) ** e for e in (5, 6, 9, 12, 18, 24, 30, 36, 42)]
for etaf in (mp.mpf("0.99"), 1 - mp.mpf("1e-12"), mp.mpf("0.1")):
    for foot in ("canonical", "alt"):
        for y in (mp.mpf("1e8"), mp.mpf("0.999") / mp.mpf("0.001"), mp.mpf(0)):
            for th in (mp.mpf(0), mp.pi / 4, mp.pi / 2):
                par = bg(a0L(foot), y=y, beta_v=mp.mpf("1e-3"), etaf=etaf, gFf=1, mu=0, theta=th)
                gl, et, gf = par["gamma_L"], par["eta"], par["gamma_F"]
                exp_ = sorted([gl * (1 + 4 * et * par["P0"] ** 2) / et, gf / et, gf / et, mp.mpf(1), mp.mpf(1)])
                rows = []
                for kk in KK:
                    mo, sm, k_, d0 = modes_ladder(par, kk)
                    if mo is None:
                        rows.append((mp.nstr(kk, 3), "failed", d0)); continue
                    w = sorted(mp.re(x) for x in sm["w2_over_k2"])
                    dev = max(abs(a / b - 1) for a, b in zip(w, exp_)) if len(w) == 5 else None
                    tdev = min(abs(mp.sqrt(x) - 1) for x in w)
                    rows.append((mp.nstr(kk, 3), mp.nstr(dev, 4) if dev is not None else "n!=5", mp.nstr(tdev, 4), d0))
                key = f"eta={mp.nstr(etaf, 13)}|{foot}|y={mp.nstr(y, 4)}|th={mp.nstr(th * 180 / mp.pi, 3)}"
                res[key] = rows
                log(f"{key}: (k, max rel dev from closed form, min |v-1|, dps) {rows}")
                mp.mp.dps = 120
open(os.path.join(HERE, "spc1_front_info.out"), "w").write("\n".join(lines) + "\n")
json.dump(res, open(os.path.join(HERE, "spc1_front_info.json"), "w"), indent=1, default=str)
