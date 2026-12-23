"""GWP1B: scores of the no-vote cluster probes. python3 probegrade.py -> probes.out"""
import os, sys
sys.argv = ['x', 'c']; src = open('score.py').read(); exec(src[:src.index("res = sys.argv")])
from probes import V, fn
out = open('probes.out', 'w')
def say(x): print(x); out.write(x + '\n')
say('s_c 250, tau 2, j 0.35, coarse. C at 100 and at 300 kpc | ln K/K_law at 100 kpc X-COP, CLASH | mean s at 100 kpc, km/s')
for v in V:
    for foot in A0:
        for e in (.4, .25):
            if not all(os.path.exists(fn(v, k, foot, e)) for k in KIND): continue
            d = {k: np.load(fn(v, k, foot, e)) for k in KIND}; k = {q: np.log((x['K'] / Klaw(x['b'])).mean(0)) for q, x in d.items()}
            say(f"{v:26s} {foot:9s} e {e}: C100 {stat(foot, k['XCOP'][1], k['CLASH'][1])[1]:+.2f} C300 {stat(foot, k['XCOP'][4], k['CLASH'][4], 300.)[1]:+.2f} | {k['XCOP'][1]:.2f} {k['CLASH'][1]:.2f} | {d['XCOP']['S'].mean(0)[1]:.0f} {d['CLASH']['S'].mean(0)[1]:.0f}")
