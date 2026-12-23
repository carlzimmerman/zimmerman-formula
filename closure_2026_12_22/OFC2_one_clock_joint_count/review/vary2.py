"""review, second batch: outer hydrostatic masses raised; galaxy depth from R_3 stacked with one weakness. no vote"""
import io, os, sys, contextlib
HR = os.path.dirname(os.path.abspath(__file__)); src = open(HR + "/vary.py").read().split('run("as counted')[0]
exec(compile(src.replace("__file__", repr(HR + "/vary.py")), "vary", "exec"))
import numpy as np
run("depth from R_3; common .3", dict(cm=.3), zero=True)
run("depth from R_3; core -20%", dict(low=.8), zero=True)
run("depth from R_3; pairs /1.56", zero=True, Ts=1 / 1.56)
run("depth from R_3; OPR6B; pairs weigh 1.0", zero=True, H=Hb, T=pal(1.0))
for c in CD.values():
    r5 = c['R500']; w = np.clip(np.log(X / 300.) / np.log(r5 / 300.), 0, 1); c['M'] = c['M'] * (1 + .2 * w)
cache.clear()
run("total mass +20% at R500, from no change at 300 kpc")
