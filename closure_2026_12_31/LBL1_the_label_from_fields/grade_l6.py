#!/usr/bin/env python3
"""LBL1, no vote: the law at the place read as finely as the program's own forces (l = 6), beside l = 2 as frozen and RULES.md, same draw. Mass inside 4/3 Re, 10, 30, 100 kpc, log10 over the lone galaxy (orig, same draw),
at 1, 2, 3, 4 billion years, the mean of the last five outputs, and the time at which the inner mass goes below -0.035 and stays there (mean of five outputs running), or goes there first. python3 -B grade_l6.py"""
import glob, json, os, re
import numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "lbl1"); J = lambda f: json.load(open(f))["out"]; M = lambda o: np.array([x["all"][:4] for x in o]); E = {}
for f in sorted(glob.glob(D+"/runs_l6/L6_*_place_t.json")):
    g, o, d = re.match(r"L6_(\w+?)_(\w+)_d(\d)_place_t\.json", os.path.basename(f)).groups(); al = M(J(f"{D}/runs/P_{g}_alone_d{d}_orig.json")); print(f"{g} {o} draw {d}")
    for name, h in (("law at the place, l = 6", f), ("law at the place, l = 2", f"{D}/runs/P_{g}_{o}_d{d}_place_t.json"), ("RULES.md", f"{D}/runs/P_{g}_{o}_d{d}_orig.json")):
        if not os.path.exists(h): continue
        r = J(h); q = np.log10(M(r)/al); i = q[:, 0]; five = np.convolve(i, np.ones(5)/5, "valid"); t5 = np.arange(len(five))*.1+.2; low = five < -.035
        stay = next((t5[k] for k in range(len(low)) if low[k:].all()), None); first = next((t5[k] for k in range(len(low)) if low[k]), None); e = q[-5:].mean(0)
        E.setdefault(name, []).append(e[0])
        print(f"  {name:24s} | 4/3 Re at 1, 2, 3, 4: {' '.join(f'{i[k]:+.3f}' for k in (10, 20, 30, 40))} | mean of the last five: 4/3 Re {e[0]:+.3f}, 10 kpc {e[1]:+.3f}, 30 kpc {e[2]:+.3f}, 100 kpc {e[3]:+.3f} | lowest mean of five {five.min():+.3f} at {t5[five.argmin()]:.1f} | below -0.035 first at {'never' if first is None else f'{first:.1f}'}, for good from {'never' if stay is None else f'{stay:.1f}'} | galaxy's, cluster's, broken {' '.join(f'{x:.3f}' for x in r[-1]['share'])} | let go {r[-1]['letgo'][0]:.0f}, paid {r[-1]['letgo'][2]/max(r[-1]['letgo'][0], 1):.0f} a bit")
if E:
    a, b, c = (np.array(E[k]) for k in ("law at the place, l = 6", "law at the place, l = 2", "RULES.md")); print(f"the frozen page's two lines of test B (mean between -0.035 and +0.045; mean less RULES.md within 0.020), on the {len(a)} orbits above, no vote:")
    for n, v in (("l = 6", a), ("l = 2", b)): print(f"  {n}: mean {v.mean():+.4f}, less RULES.md {(v-c).mean():+.4f} +- {(v-c).std(ddof=1)/np.sqrt(len(v)):.4f}: {'inside both' if -.035 <= v.mean() <= .045 and abs((v-c).mean()) <= .020 else 'OUTSIDE'}")
