"""PWO1, test 3: the Milky Way (FROZEN_CRITERIA.md section 3.3). python3 -B pwo1_mw.py run SET FOOT [workers] [sS]; SET = known, vote, late; then python3 -B pwo1_mw.py grade -> pwo1_mw.out.
Hand-over before 3 billion years: round shells (pwo1_orbits) to 3, then FDS1's flat program without a push. Later: FDS1's flat program with the hand-over inside (pwo1_hand_flat.h), from FDS1's own shells at 3.
Without a push the few bits near the centre take small steps of their own (DEPARTURES.md, D8).
Then MWF1's fit (its text exec'd, read only): 46 data, ordinary matter free, the cold charge's pulls as the run leaves them in its last billion years.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import fcntl, os, re, subprocess, sys, time
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import pwo1_gal as g
E, ROOT = g.E, os.path.abspath(g.H + '/../..'); F = ROOT + '/_external_data/fds1'; W = E + '/mw'; os.makedirs(W, exist_ok=True); LOG = W + '/runs.txt'; GR = [(r, a) for r in (20, 60) for a in (.5, 1.)]; ENV = dict(os.environ, VECLIB_MAXIMUM_THREADS='1')
def J(f, r, a, T, s=1., mode=0, dt=.0005, seed=1, nc=0, ef=1., ads=.05): return dict(f=f, r=r, a=a, T=T, s=s, mode=mode, dt=dt, seed=seed, nc=nc or 60000, ef=ef, ads=ads)
key = lambda j: '%(f)s|%(r)g|%(a)g|T%(T)g|s%(s)g|m%(mode)d|e%(ef)g|dt%(dt)g|o%(ads)g|r%(seed)d|n%(nc)d' % j
done = lambda: dict(l.rstrip('\n').split('\t') for l in open(LOG)) if os.path.exists(LOG) else {}
mb = lambda: 4 * np.pi * np.load(F + '/map.npy').sum()
def call(a, **e): return subprocess.run(['nice', '-n', '12'] + a, capture_output=True, text=True, env=dict(ENV, **e))
def dump(j):
    """the round halo on GWP14's law, shells at 1.65, 2.65 and 3 billion years (at full strength those at 3 are FDS1's own file)"""
    st = W + '/dump_%s_%g_%g_s%g' % (j['f'], j['r'], j['a'], j['s'])
    with open(st + '.lock', 'w') as l:
        fcntl.flock(l, 2)
        if not os.path.exists(st + '_3.txt'): call([E + '/halo', 'mb=%.6e' % mb(), 'n=6000', 'loose=0', 'own=2', 'k=500', 'q=.15', 'wb=900', 'a0=%g' % g.A0[j['f']], 'push=%g' % j['s'], 'rat=%g' % j['r'], 'aa=%g' % j['a'], 'tg=3', 'tau=1.5'], PWO1_T='1.65,2.65,3', PWO1_OUT=st, PWO1_STOP='1')
    return st
def one(j):
    k = key(j)
    if k in done(): return
    t0 = time.time(); C = ['a0=%g' % g.A0[j['f']], 'matter=' + F + '/matter.txt', 'nc=%d' % j['nc'], 'rat=%g' % j['r'], 'tg=3', 'tau=1.5', 'seed=%d' % j['seed'], 'ads=%g' % j['ads']]; h = ''
    if j['T'] == 0: a = [E + '/flat'] + C + ['push=0', 'k=0', 'dt=%g' % j['dt'], 'shells=' + F + '/shells_%s_%g_%g_3_1.5_3.txt' % (j['f'], j['r'], j['a'])]      # known answer 5: FDS1's run without a push
    elif j['T'] < 3:
        st = dump(j); n = W + '/' + k.replace('|', '_') + '.shells'; o = call([E + '/orbits', 'in=%s_%g.txt' % (st, j['T']), 'mb=%.6e' % mb(), 'a0=%g' % g.A0[j['f']], 's=%g' % j['s'], 'tg=3', 'tau=1.5', 't=3', 'mode=%d' % j['mode'], 'ef=%g' % j['ef'], 'seed=%d' % j['seed'], 'out=' + n]).stdout; h = ' '.join(re.findall(r'(?:push|need|rpush|mpush)=\S+', o)); a = [E + '/flat'] + C + ['push=0', 'k=0', 'dt=%g' % j['dt'], 'shells=' + n]
    else:
        assert j['s'] == 1 or os.path.exists(dump(j) + '_3.txt'); n = F + '/shells_%s_%g_%g_3_1.5_3.txt' % (j['f'], j['r'], j['a'])
        if j['s'] != 1: raise SystemExit('a weaker push inside the flat program is not built')
        a = [E + '/flat'] + C + ['hand=%g' % j['T'], 'dtf=%g' % j['dt'], 'hmode=%d' % j['mode'], 'efh=%g' % j['ef'], 'shells=' + n]
    o = call(a).stdout; r = [l for l in o.splitlines() if l.startswith('RUN ')]; h = h or ' '.join(re.findall(r'HAND.*', o)).replace('\t', ' ')
    if len(r) != 1: print('NOTHING FROM', k, o[-300:], flush=True); return
    with open(LOG, 'a') as f: fcntl.flock(f, 2); f.write(k + '\t' + r[0] + ' || ' + h + '\n')
    print('%5.0f s %s %s' % (time.time() - t0, k, ' '.join(re.findall(r'\bV\d+=\S+|share=\S+', r[0]))), flush=True)
def sets(n, f, s=1.):
    if n == 'known': return [J(f, 20, .5, 0, dt=.00025, ads=0), J(f, 20, .5, 0)]      # as FDS1 ran it; then with this lane's own small steps near the centre
    if n == 'bits': return [J(f, 60, .5, 2.65, nc=180000)]      # beside: as many bits per unit of supply as FDS1
    if n == 'late': return [J(f, 20, 1., T, s) for T in (7.25, 10.)]      # DEPARTURES.md, D20: the growth that passes at 3.75 and 4.75, at 7.25 and beyond
    if n == 'vote': return [J(f, r, a, T, s) for T in (1.65, 2.65, 3.75, 4.75) for r, a in GR] + [J(f, 20, .5, 7.25, s)]
FIT = {}
def fitter():
    if not FIT: p = ROOT + '/closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/mwf1.py'; FIT.update(__file__=p, __name__='mwf1'); exec(compile(open(p).read().split('\nif __name__')[0], p, 'exec'), FIT)
    return FIT
def fit(cold):
    """MWF1's own fit with the run's cold pulls in place of its halo: 14 numbers, 11 down at 1.1 kpc, then inward at 8.122, 20, 50 kpc"""
    m = fitter(); c = np.array(cold); add = np.r_[c[11:], np.zeros(11), c[:11]]; old = m['pred']; m['pred'] = lambda kind, foot, p, q=None, eps=.003: m['newton'](p) + add if kind == 'run' else old(kind, foot, p, q, eps)
    try: return m['fit']('run', 'canonical')
    finally: m['pred'] = old
cold = lambda l: [float(x) for x in re.search(r'cold=([-0-9.,e+]+)', l)[1].split(',')]
if __name__ == '__main__':
    if sys.argv[1] == 'run':
        s = [float(x[1:]) for x in sys.argv if re.match(r's[.\d]+$', x)]; w = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4].isdigit() else 6
        with ThreadPoolExecutor(w) as p: list(p.map(one, sets(sys.argv[2], sys.argv[3], *s)))
        print('done')
    else:
        OUT = []; say = lambda x='': (print(x), OUT.append(x)); m = fitter(); D = done(); say('PWO1, test 3: the Milky Way with a growing flat disc; MWF1\'s fit, 46 data, ordinary matter free')
        for kd, f in (('halo', None), ('round', 'canonical'), ('round', 'alt')): say('  known answer 5, %s %s: %s' % (kd, f or '', m['line'](m['fit'](kd, f))))
        for f in ('canonical', 'alt'):
            for k in sorted(k for k in D if k.startswith(f + '|')): o = fit(cold(D[k])); v = re.findall(r'\b(V\d+=\S+|share=\S+)', D[k]); say('  %-52s %s | %s | %s' % (k, ' '.join(v), m['line'](o), D[k].split(' || ')[1]))
        say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_mw.out', 'w').write('\n'.join(OUT) + '\n')
