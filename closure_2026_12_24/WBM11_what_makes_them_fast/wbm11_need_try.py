#!/usr/bin/env python3
"""WBM11: does the reading of k from speeds give back what is planted? Made-up pairs only.   python3 -B wbm11_need_try.py central|none"""
from wbm11_need import *
N = Need(("N", "cN"), sys.argv[1]); g = np.random.default_rng(3); print("hidden stars:", sys.argv[1], " ln middle speed per step at k 1 and 2, new wide:", N.Y["N"][0].round(3), N.Y["N"][-1].round(3))
E = {l: N.errors(l, N.draw(l, 1.25, g), g) for l in N.P}
for k in (1., 1.25, 1.5):
    x = np.array([N.fit({l: N.mid(l, N.draw(l, k, g)) for l in N.P}, E)[:2] for _ in range(10)]); print("   planted k^2 %.2f: found %.2f +- %.2f, chi2 %.1f for %d" % (k * k, x[:, 0].mean(), x[:, 0].std(ddof=1), x[:, 1].mean(), sum(len(v) for v in E.values()) - 3), flush=True)
