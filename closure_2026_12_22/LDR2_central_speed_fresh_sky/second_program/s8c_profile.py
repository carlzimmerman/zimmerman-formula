"""Step 8c: does the companions' number slope hold outside 300 kpc, and what would a steeper outside do to q?"""
import numpy as np, core as c, real
P, D = real.load(); a0 = c.A0['canonical']; CL = dict(slow=(70, 190), middle=(190, 225), fast=(225, 450)); rng = np.random.default_rng(8)
for nm, (lo, hi) in CL.items():
    t = nm + ' number slope (projected):'
    for a, b in ((30., 300.), (30., 150.), (150., 600.), (300., 600.)):
        S = c.Sample(P, rmin=a, rmax=b, hostcut=(P['h5_S'] > lo) & (P['h5_S'] <= hi) & (P['h5_m'] > 10.9)); dv = D['dv5'][S.idx]; w = 1/S.n[S.h]; f = c.fit(S, dv, None, w, 1., free_sigma=True); n = len(S.hu); e = [c.fit(S, dv, None, w*np.bincount(rng.integers(0, n, n), minlength=n)[S.pos], 1., free_sigma=True, start=f['p']) for _ in range(20)]
        t += '  %d-%d kpc %.2f +- %.2f (dispersion %.0f +- %.0f);' % (a, b, f['b'], np.std([x['b'] for x in e]), 100*np.exp(f['lnq']), 100*np.std([np.exp(x['lnq']) for x in e]))
    print(t, flush=True)
# a density r^-gi inside, r^-go outside a bend, same mean projected slope 1.10 over 30-300 kpc; law on 3.4e11 suns
lr = np.linspace(np.log(20), np.log(3e5), 6000); r = np.exp(lr); Mb = 3.4e11; rM = np.sqrt(c.G*Mb*c.MS/a0)/c.KPC; gN = (rM/r)**2; g = (gN/2 + np.sqrt(gN**2/4 + gN))*a0*c.KPC/1e6      # km2/s2 per kpc
Rs = np.array([40., 70, 100, 150, 200, 280]); wR = Rs**.0/Rs.size
def los(nu):
    out, sd = [], []
    for R in Rs:
        k = r > R; rr = np.linspace(0, 14, 6000); rc = R*np.cosh(rr); nn = np.exp(np.interp(np.log(rc), lr, np.log(nu), right=-700)); gg = np.interp(np.log(rc), lr, g*r)/rc; sh = R*np.sinh(rr)
        num = np.trapz(nn*gg*sh*sh, rr) if hasattr(np, 'trapz') else np.trapezoid(nn*gg*sh*sh, rr); den = np.trapz(nn*rc, rr) if hasattr(np, 'trapz') else np.trapezoid(nn*rc, rr); out.append(num/den); sd.append(den)
    return np.array(out), -np.polyfit(np.log(Rs), np.log(sd), 1)[0]
s0, b0 = los(r**-2.1); print('check: single slope 2.1: projected %.2f, mean dispersion %.1f, table %.1f' % (b0, np.sqrt(s0.mean()), np.sqrt(c.s2_law(np.full(6, Mb), Rs, 2.1, a0).mean())))
for go, bend in ((3., 1000.), (3., 500.), (3., 300.), (4., 500.)):
    gi = min(np.arange(.8, 2.2, .02), key=lambda x: abs(los(r**-x*(1 + (r/bend)**2)**(-(go - x)/2))[1] - 1.10)); s, b = los(r**-gi*(1 + (r/bend)**2)**(-(go - gi)/2)); x = s.mean()/s0.mean(); print('outer slope %.0f beyond %d kpc (inner %.2f, projected %.2f): dispersion squared %.3f of the single slope; a q read as 0.57 would be about %.2f' % (go, bend, gi, b, x, .57/x**2))
