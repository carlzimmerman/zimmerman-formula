"""Step 8d: what dispersion the law gives for what is held (q = 1), same places and weights, against the plain dispersion."""
import json, os, numpy as np, core as c, real
P, D = real.load()
for f in c.A0:
    o = json.load(open(os.path.join(c.HERE, 'tmp', 'main_%s_0.json' % f)))
    for nm, lo, hi in (('slow', 70, 190), ('middle', 190, 225), ('fast', 225, 450)):
        S = c.Sample(P, hostcut=(P['h5_S'] > lo) & (P['h5_S'] <= hi) & (P['h5_m'] > 10.9)); w = 1/S.n[S.h]; H = c.held(S, f)*10**S.H['m']; b = o['p'][nm][3]
        x = [np.sqrt(np.average(c.s2_law(q*H[S.h], S.R, b + 1, c.A0[f]), weights=w)) for q in (1., np.exp(o['p'][nm][0]))]; print('%-9s %-6s law on what is held: %.0f km/s; at the fitted q: %.0f km/s' % (f, nm, *x))
