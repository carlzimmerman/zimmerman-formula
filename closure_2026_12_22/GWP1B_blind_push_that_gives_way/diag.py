"""GWP1B: what is a cluster under rule B? Final snapshot of the runs. python3 diag.py RES -> diag_RES.out"""
from model import *
from grid import name
import sys
res = sys.argv[1]; out = open(f'diag_{res}.out', 'w')
def say(x): print(x); out.write(x + '\n')
say('zone kpc | cold mass (1e12) | mass over the control without push | share with s > s_c | mean push/pull | common inward speed km/s | random speed: radial part, sideways part (each in one direction)')
Z = [(10, 50), (50, 100), (100, 200), (200, 300), (300, 500), (500, 1000), (1000, 2000), (2000, 3000)]
for foot in A0:
    for sc, tau in ((250., 2.), (250., 4.)):
        for k in KIND:
            fn = name(res, k, foot, sc, tau, .35, .4); fc = name(res, k, 'canonical', 0., 0., .35, .4)
            if not (os.path.exists(fn) and os.path.exists(fc)): continue
            d, c = np.load(fn), np.load(fc); r, v, m, L = d['r'], d['v'], d['m'], d['L']; q = np.argsort(r); Mc = np.zeros(len(r)); Mc[q] = np.cumsum(m[q])
            b = np.interp(r, RAD, d['b'][-1]) * A0[foot]; pull = G * Mc / r ** 2 + b
            say(f'-- {foot} s_c {sc:g} tau {tau:g} e 0.4 j 0.35 {k}')
            for a, z in Z:
                w = (r > a) & (r < z); w2 = (c['r'] > a) & (c['r'] < z); M = m[w].sum(); av = lambda x: (m[w] * x).sum() / M; V = av(v[w])
                say(f'   {a}-{z}: {M:7.1f} | {M / c["m"][w2].sum():.2f} | {av(d["fs"][w] > sc):.3f} | {av(d["fE"][w] * A0[foot] / pull[w]):.3f} | {-V / VK:.0f} | {np.sqrt(av(v[w] ** 2) - V * V) / VK:.0f}, {np.sqrt(av((L[w] / r[w]) ** 2) / 2) / VK:.0f}')
