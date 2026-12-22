"""Step 4b: planted answers on the real hosts and places. Never opens a file with real speeds.
usage: s4b_mocks.py canonical|alt"""
import os, sys, time, numpy as np, core as c
t0 = time.time(); foot = sys.argv[1]; a0 = c.A0[foot]
P = np.load(os.path.join(c.HERE, 'tmp', 'pairs_fresh.npz')); rng = np.random.default_rng(11)
CL = dict(slow=(70, 190), middle=(190, 225), fast=(225, 450))
def draw(S, Mb, comp, gam):
    """speeds of companions placed in depth from the density, thermal motion of that depth; unrelated pairs flat"""
    n = len(S.R); z = S.R*rng.standard_t(gam - 1, n)/np.sqrt(gam - 1); r = np.sqrt(S.R**2 + z**2)
    lg = np.linspace(-3, 6, 400); M0 = 1e11; rM0 = np.sqrt(c.G*M0*c.MS/a0); F = c.sr2_point(np.full(400, M0), 10**lg*rM0/c.KPC, gam, a0)/(a0*rM0/1e6)
    rM = np.sqrt(c.G*Mb*c.MS/a0); s2 = np.interp(np.log10(r*c.KPC/rM), lg, F)*a0*rM/1e6
    v = rng.normal(size=n)*np.sqrt(s2 + c.EPAIR**2); return np.where(comp, v, rng.uniform(-2000, 2000, n))
NM = 60; smp, pl = {}, {}
for nm, (lo, hi) in CL.items():
    sH = P['h5_S']; mH = P['h5_m']; S = c.Sample(P, hostcut=(sH > lo) & (sH <= hi) & (mH > 10.9)); w = 1/S.n[S.h]
    H = c.held(S, foot)*10**S.H['m']; S.Mb1 = H[S.h]
    f = c.fit(S, None, S.Mb1, w, a0, start=[0, .5, 1., 1.])
    smp[nm] = S; pl[nm] = f; K = np.exp(f['k0'] + f['k1']*(S.m - 11.2)); x = K*(S.R/c.R0)**-f['b']; S.phi = x/(1 + x)
    h = c.held(S, foot)[S.hu]; mm = S.H['m'][S.hu]
    print('%s %-6s hosts %d pairs %d | places alone: slope %.2f, share of companions %.2f | mean log M %.3f, mean Sigma_Re %.0f, held H: mean %.2f (W %.2f)' % (foot, nm, len(S.hu), len(S.R), f['b'], S.phi.mean(), mm.mean(), S.H['S'][S.hu].mean(), h.mean(), h.mean() - .95))
for nm, S in smp.items():      # keep the planted slopes in a sensible range: the places alone fix them poorly
    pl[nm]['bpl'] = float(np.clip(pl[nm]['b'], .8, 1.6))
for world in (dict(slow=1., middle=1.5, fast=3.), dict(slow=3., middle=1., fast=1.)):
    got = {nm: [] for nm in CL}; bb = {nm: [] for nm in CL}
    for t in range(NM):
        for nm, S in smp.items():
            comp = rng.random(len(S.R)) < S.phi; dv = draw(S, world[nm]*S.Mb1, comp, pl[nm]['b'] + 1); f = c.fit(S, dv, S.Mb1, 1/S.n[S.h], a0, start=[np.log(world[nm]) + .3, pl[nm]['k0'], pl[nm]['k1'], pl[nm]['b'] + .1])
            got[nm].append(f['lnq']); bb[nm].append(f['b'])
    for nm in CL:
        x = np.array(got[nm]); print('%s planted q %.1f in %-6s: back %.3f (median %.3f), ratio %.3f +- %.3f, scatter of one ln q %.3f; slope planted %.2f back %.2f +- %.2f' % (foot, world[nm], nm, np.exp(x.mean()), np.exp(np.median(x)), np.exp(x.mean())/world[nm], x.std()/np.sqrt(NM), x.std(), pl[nm]['b'], np.mean(bb[nm]), np.std(bb[nm])))
    d = np.array(got['fast']) - np.array(got['slow']); print('%s   ln(fast/slow): planted %.3f back %.3f scatter %.3f' % (foot, np.log(world['fast']/world['slow']), d.mean(), d.std()), ' seconds %.0f' % (time.time() - t0))
# do host redraws give the scatter that the mocks show?
for nm, S in smp.items():
    er = []
    for t in range(4):
        q = dict(slow=1., middle=1.5, fast=3.)[nm]; comp = rng.random(len(S.R)) < S.phi; dv = draw(S, q*S.Mb1, comp, pl[nm]['b'] + 1); x = []
        for k in range(40):
            mult = np.bincount(rng.integers(0, len(S.hu), len(S.hu)), minlength=len(S.hu))[S.pos]; x.append(c.fit(S, dv, S.Mb1, mult/S.n[S.h], a0, start=[np.log(q), pl[nm]['k0'], pl[nm]['k1'], pl[nm]['b']])['lnq'])
        er.append(np.std(x))
    print('%s %-6s error of ln q from redrawn hosts, four mocks: %s, mean %.3f' % (foot, nm, np.round(er, 3), np.mean(er)))
print('seconds %.0f' % (time.time() - t0))
