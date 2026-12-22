"""Shared by the steps that read real speeds: one selection -> q of slow, middle, fast, and the matched ratio, with redrawn hosts."""
import os, json, numpy as np, core as c
MOCK = 1.0     # mocks scatter no more than the redraws say (step 4b): no enlargement
def load(sky='fresh'):
    return np.load(os.path.join(c.HERE, 'tmp', 'pairs_%s.npz' % sky)), np.load(os.path.join(c.HERE, 'tmp', 'dv_%s.npz' % sky))
def run(P, D, foot, tag='5', lines=(190, 225), mlo=10.9, mhi=11.8, nd=40, seed=0, hostcut=None, rmin=30., rmax=300., vmax=2000., one=None, gas=0.9, gas_slow=None, wtag='main',
        beta=0., pairw=False, twobody=False, cfib=c.CFIB, epair=c.EPAIR, tilt=False, paircut=None, free_sigma=False, smin=70, middle=True, shuffle=None):
    a0 = c.A0[foot]; rng = np.random.default_rng(100 + seed); H = {k: P['h%s_%s' % (tag, k)] for k in ('m', 'S')}
    base = (H['m'] > mlo) & (H['m'] < mhi) & (H['S'] > smin)
    if hostcut is not None: base &= hostcut
    dv0 = D['dv' + tag]; pc = np.abs(dv0) < vmax
    if paircut is not None: pc &= paircut
    S = c.Sample(P, tag, rmin, rmax, vmax, hostcut=base, paircut=pc, cfib=cfib); dv = dv0[S.idx]
    cls = np.digitize(H['S'], lines); hc = cls[S.hu]; hm = H['m'][S.hu]; n = S.n[S.hu].astype(float)
    def once(mult, wd, start=None):
        held = c.held(S, foot, wtag, wd, one, gas)
        if gas_slow is not None: held = held + np.where(cls == 0, gas_slow - gas, 0)
        Mb = (held*10**S.H['m'])[S.h]; eta = None
        if twobody:
            mu = np.minimum(10**(S.mc - S.m), .5); eta = (2/3)*(1 + mu)*((1 + mu)**1.5 - 1 - mu**1.5)/mu
        r = {}
        per = np.ones(len(n)) if pairw else 1/n
        for i, nm in enumerate(('slow', 'middle', 'fast')):
            if nm == 'middle' and not middle: continue
            w = ((hc == i)*mult*per)[S.pos]; r[nm] = c.fit(S, dv, Mb, w, a0, beta, free_sigma, eta, None if start is None else start[nm], tilt=tilt, epair=epair)['p']
        wa, wb, mix = c.match_weights(hm, hc == 0, hc == 2, mult*(n if pairw else 1), mult*(n if pairw else 1))
        for nm, x in (('slow_m', wa), ('fast_m', wb)): r[nm] = c.fit(S, dv, Mb, (x/n)[S.pos], a0, beta, free_sigma, eta, None if start is None else start[nm], tilt=tilt, epair=epair)['p']
        r['mix'] = mix; return r
    r0 = once(np.ones(len(n)), None); names = [k for k in r0 if k != 'mix']; dr = {k: [] for k in names}
    for t in range(nd):
        mult = np.bincount(rng.integers(0, len(n), len(n)), minlength=len(n)).astype(float); x = once(mult, rng.integers(0, 200) if one is None else None, r0)
        for k in names: dr[k].append(x[k])
    out = dict(foot=foot, n=[int((hc == i).sum()) for i in range(3)], pairs=[int((hc[S.pos] == i).sum()) for i in range(3)], mix=list(map(float, r0['mix'])), p={k: list(map(float, r0[k])) for k in names}, dr={k: np.array(dr[k]).tolist() for k in names})
    held = c.held(S, foot, wtag, None, one, gas); out['held'] = [float(held[S.hu][hc == i].mean()) for i in range(3)]; out['lm'] = [float(hm[hc == i].mean()) for i in range(3)]
    return out
def words(o, dr=None):
    """A, B, C and the sentence, from ln q and the redraws"""
    dr = o['dr'] if dr is None else dr; g = lambda k: (np.exp(o['p'][k][0]), np.std(np.array(dr[k])[:, 0]))
    (qs, es), (qf, ef) = g('slow'), g('fast'); A = 'KEEP' if qs*(1 + 2*es) < 1.5 else 'LEAVE' if qs*(1 - 2*es) > 1.5 else 'OPEN'; B = 'LEAVE' if qf*(1 - 2*ef) > 1.5 else 'KEEP' if qf*(1 + 2*ef) < 1.5 else 'OPEN'
    d = o['p']['fast_m'][0] - o['p']['slow_m'][0]; e = np.std(np.array(dr['fast_m'])[:, 0] - np.array(dr['slow_m'])[:, 0]); C = d/e
    W = 'THE CENTRE SORTS THEM' if A == 'KEEP' and B == 'LEAVE' and C > 3 else 'NOT CONFIRMED' if A == 'LEAVE' or B == 'KEEP' or C < 2 else 'NOT SETTLED'
    return A, B, d, e, C, W
def line(name, o, dr=None):
    D = o['dr'] if dr is None else dr; s = ''
    for k in ('slow', 'middle', 'fast'):
        if k in o['p']: s += ' %s %.2f +- %.2f;' % (k, np.exp(o['p'][k][0]), np.exp(o['p'][k][0])*np.std(np.array(D[k])[:, 0]))
    A, B, d, e, C, W = words(o, D); return '%-9s %-34s%s ln(fast/slow) %.2f +- %.2f (%.1f) | A %s, B %s: %s | pairs %s' % (o['foot'], name, s, d, e, C, A, B, W, o['pairs'])
