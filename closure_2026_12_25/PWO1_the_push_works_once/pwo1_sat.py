"""PWO1, test 4: satellites whose charge is on orbits, in the host's pull, no push at all (FROZEN_CRITERIA.md section 3.4). HPS1B's program, text read only: its list, host, bodies, mesh and lines; five lines replaced (DEPARTURES.md, D10).
python3 -B pwo1_sat.py alone|run FOOT [workers] [hours of the mesh: Tcap in Gyr] ; python3 -B pwo1_sat.py grade -> pwo1_sat.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, os, sys, time
import numpy as np
from multiprocessing import Pool
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(H + '/../..'); E = ROOT + '/_external_data/pwo1/sat'; os.makedirs(E, exist_ok=True); SRC = ROOT + '/closure_2026_12_24/HPS1B_blind_host_push/hps1b.py'
def rep(s, a, b): assert s.count(a) == 1, (s.count(a), a[:60]); return s.replace(a, b)
def held(b, x, seed=11):
    """speeds even in all directions that hold the charge of body b in its own whole pull: Jeans, Gaussian, never above the speed of escape"""
    r, g = b.r, b.g; k = r <= b.re; dM = np.gradient(b.Mc, r); rho = np.where(k, np.maximum(dM, 0), 0) / (4 * np.pi * r * r); q = rho * g; P = np.concatenate([np.cumsum((.5 * (q[1:] + q[:-1]) * np.diff(r))[::-1])[::-1], [0]]); s = np.sqrt(P / np.maximum(rho, 1e-300)) * k
    psi = np.concatenate([np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1], [0]]) + g[-1] * r[-1]; R = np.sqrt((x**2).sum(1)); sg, ve = np.interp(R, r, s), np.sqrt(2 * np.interp(R, r, psi)); rng = np.random.default_rng(seed); v = rng.normal(size=x.shape) * sg[:, None]
    for _ in range(50):
        bad = np.sqrt((v**2).sum(1)) > .95 * ve
        if not bad.any(): break
        v[bad] = rng.normal(size=(bad.sum(), 3)) * sg[bad][:, None]
    return v - v.mean(0)
M = {'__file__': SRC, '__name__': 'hps1b', 'held': held}
t = open(SRC).read(); t = rep(t, 'vc=np.zeros_like(xc)+v0;', 'vc=held(b,xc)+v0;'); t = rep(t, 'hh=m.push(rho,m.ywall(Mi,ci,he),he); its.append(m.it); hh=m.nodes(hh-he.astype(f4)[:,None,None,None])*f4(b.a0)', 'm.it=0; m.err=0.; its.append(0); hh=0*g'); t = rep(t, "if off_>10: end='lump';break", ''); t = rep(t, 'bad=R>2*Rh or S<.6*sat[\'sig\'] or off_>10', 'bad=R>2*Rh or S<.6*sat[\'sig\']'); MEND = 'm' if os.environ.get('PWO1_MEND') else ''      # DEPARTURES.md, D19: the mesh pushes a lone body about; with PWO1_MEND=1 the body's own forces are made to sum to nothing at every step
if MEND: t = rep(t, '        if host: H.add(xc,ac,1-lam,1.); H.add(xs,as_); H.add(xo_,ab)', '        A=(mc@ac+b.GMb/G*ab.mean(0))/(mc.sum()+b.GMb/G); ac-=A; as_-=A; ab-=A\n        if host: H.add(xc,ac,1-lam,1.); H.add(xs,as_); H.add(xo_,ab)')
exec(compile(t, SRC, 'exec'), M)
fn = lambda f, n, k: E + '/%s%s_%s_%s.json' % (MEND, k, f, n)
def one(a):
    f, i, k, cap = a; s = M['satellites']()[i]; p = fn(f, s['name'], k)
    if os.path.exists(p): return
    t0 = time.time(); o = M['run'](s, f, 'H', lam=0., host=k != 'alone', Talone=1., Tcap=cap); o['sec'] = time.time() - t0; o['Rh'] = s['Rh']; o['sig'] = s['sig']; json.dump({a: (float(b) if isinstance(b, (np.floating, float)) else bool(b) if isinstance(b, np.bool_) else b) for a, b in o.items()}, open(p, 'w'))
    print('%4.0f s %-9s %-24s T %.2f read at %.2f R %.2f S %.2f left %.2f %s %s' % (o['sec'], f, s['name'], o['T'], o['tmesh'], o['R'] / s['Rh'], o['S'] / s['sig'], o['left'], o['end'], 'BROKEN ' + o['why'] if o['broken'] else ''), flush=True)
if __name__ == '__main__':
    n = len(M['satellites']())
    if sys.argv[1] in ('alone', 'run'):
        os.nice(12); f = sys.argv[2]; cap = float(sys.argv[4]) if len(sys.argv) > 4 else 2.
        with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 5) as p:
            for _ in p.imap_unordered(one, [(f, i, sys.argv[1], cap) for i in range(n)], 1): pass
        print('done')
    if sys.argv[1] == 'grade':
        OUT = []; say = lambda x='': (print(x), OUT.append(x)); NOW = 13.783; W = {}; TT = (1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10.); word = lambda q: 'TAKES THEM APART' if q > .5 else 'STRAINS THEM' if q >= .25 else 'ALLOWS THEM'; torn = lambda o: o['R'] > 2 * o['Rh'] or o['S'] < .6 * o['sig'] or o['left'] < .1
        say('PWO1, test 4: satellites with their charge on all-round orbits, in the host\'s pull, no push, followed to today (at most 10 billion years, in today\'s host all the time). Torn: size over twice, or spread under 0.6 of the measured one, or stars and charge parted')
        for f in ('canonical', 'alt'):
            a = [json.load(open(fn(f, s['name'], 'alone'))) for s in M['satellites']() if os.path.exists(fn(f, s['name'], 'alone'))]; r = [json.load(open(fn(f, s['name'], 'run'))) for s in M['satellites']() if os.path.exists(fn(f, s['name'], 'run'))]; r = [o for o in r if o['T'] > .01]
            if a: q = [max(abs(o['R'] / o['R0'] - 1), abs(o['S'] / o['S0'] - 1)) for o in a]; say('%s known answer 6, %s: %d bodies alone for 1 billion years keep size and spread, the worst to %.0f per cent (line 15); their centres wander by themselves, middle %.2f, most %.2f kpc' % ('PASS' if max(q) <= .15 else 'FAIL', f, len(a), 100 * max(q), np.median([o['off'] for o in a]), max(o['off'] for o in a)))
            if not r: continue
            n = len(r); b = [o['name'] for o in r if torn(o)]; l = [o['name'] for o in r if o['broken']]; say('  %-9s %d inside the host; torn %d %s; by the letter of HPS1\'s line, which also counts being 10 kpc from where a point would be on its orbit, %d %s' % (f, n, len(b), b, len(l), l))
            for o in sorted(r, key=lambda o: -o['T']): say('      %-20s inside for %5.2f, read at %5.2f: size %.2f of today\'s, spread %.2f of the measured, charge still with it %.2f, off a point\'s orbit by %.1f kpc%s' % (o['name'], o['T'], o['tmesh'], o['R'] / o['Rh'], o['S'] / o['sig'], o['left'], o['off'], ' TORN' if torn(o) else ''))
            for t in TT: early = [o['name'] for o in r if o['T'] > NOW - t and o['T'] < 9.99 or (o['T'] >= 9.99 and NOW - t < 9.99)]; k = len(set(early) | set(l)); kb = len(set(early) | set(b)); W['%s|T%g' % (f, t)] = bool(k / n < .25); say('    form T %-5g already inside while still calm %2d; with those broken by the letter %2d of %d: %s, %s (beside, with the torn ones only: %d, %s)' % (t, len(early), k, n, word(k / n), 'PASS' if k / n < .25 else 'no', kb, 'PASS' if kb / n < .25 else 'no'))
            al = [o['name'] for o in r if o['T'] >= 9.99]; say('    beside: %d have been inside for all of the 10 billion years followed; if they were there from the start they would count as broken at every value of form T: %d of %d, %s' % (len(al), len(set(al) | set(l)), n, word(len(set(al) | set(l)) / n)))
            W[f + '|G'] = bool(len(l) / n < .25); say('    form G: each came in after its own hand-over: %d of %d broken by the letter: %s, %s (beside, torn only: %d, %s)' % (len(l), n, word(len(l) / n), 'PASS' if len(l) / n < .25 else 'no', len(b), 'PASS' if len(b) / n < .25 else 'no'))
        json.dump(W, open(E + '/words%s.json' % ('_mended' if MEND else ''), 'w')); say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(H + '/pwo1_sat%s.out' % ('_mended' if MEND else ''), 'w').write('\n'.join(OUT) + '\n')
