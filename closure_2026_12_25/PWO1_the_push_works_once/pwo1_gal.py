"""PWO1, test 1: round galaxies (FROZEN_CRITERIA.md section 3). python3 -B pwo1_gal.py SET FOOT [workers]; SET = vote, strength, sab, rows, beside, given1, given1.5; SET-first: the stage before the hand-over alone. Each run is one line in _external_data/pwo1/gal.txt and is never run twice.
First stage: the record's round program under GWP14's law, all shells written out at the hand-over times. Second stage: pwo1_orbits. Shells: 6000 at supply 20, 12000 at supply 60.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import fcntl, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.abspath(H + '/../../_external_data/pwo1'); LOG = E + '/gal.txt'
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; MM = (1e9, 1e10, 1e11, 3e11); G3 = ((1.5, .3), (3., 1.5), (6., 2.5)); HI = [(r, a, g) for r in (20, 60) for a in (.5, 1.) for g in G3]
TT = (1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10.); GD = {0: (1.65, 3.75, 7.25), 1: (2.65, 4.75, 8.25), 3: (4.75, 7.25, 10.)}; STR = (.7, .5)
OM = .0224 * 6.41 / .674**2; hub = lambda t: (lambda H0, a: (OM / a**3 + 1 - OM)**.5)(1, (OM / (1 - OM))**(1 / 3) * __import__('math').sinh(1.5 * (1 - OM)**.5 * .674 / 9.7779 * t)**(2 / 3))      # H over today's
def J(f, M, i, T, s=1., mode=0, ef=1., seed=1, fine=0, a0t=0): return dict(f=f, M=M, i=i, T=T, s=s, mode=mode, ef=ef, seed=seed, fine=fine, a0t=a0t)
key = lambda j: '%(f)s|%(M)g|%(i)d|%(T)g|s%(s)g|m%(mode)d|e%(ef)g|r%(seed)d|x%(fine)d|a%(a0t)d' % j
def done():
    if not os.path.exists(LOG): return {}
    return {a: b for a, b in (l.rstrip('\n').split('\t') for l in open(LOG))}
def num(line):
    d = dict(re.findall(r'(\w+)=([-+0-9.eE,]+)', line)); return {k: [float(x) for x in v.split(',')] if ',' in v else float(v) for k, v in d.items()}
stem = lambda j: '%s/dump/%s_%g_%d_s%g_r%d_x%d_a%s' % (E, j['f'], j['M'], j['i'], j['s'], j['seed'], j['fine'], '%g' % j['T'] if j['a0t'] else '0')
def first(js):
    """one run under GWP14's law, stopped at the last hand-over asked for"""
    j = js[0]; T = sorted({x['T'] for x in js}); st = stem(j); T = [t for t in T if not os.path.exists('%s_%g.txt' % (st, t))]
    if not T: return
    r, a, (tg, tau) = HI[j['i']]; n = (6000 if r == 20 else 12000) * (2 if j['fine'] else 1); s = j['s'] * (hub(j['T']) if j['a0t'] else 1)      # row (f): alt's own a0 at the hand-over, held through the first stage
    subprocess.run(['nice', '-n', '12', E + '/halo', 'mb=%g' % j['M'], 'n=%d' % n, 'loose=0', 'own=2', 'k=500', 'q=.15', 'wb=900', 'a0=%g' % A0[j['f']], 'push=%.8g' % s, 'rat=%g' % r, 'aa=%g' % a, 'tg=%g' % tg, 'tau=%g' % tau, 'seed=%d' % j['seed']] + (['ad=.025', 'cap=2e-4'] if j['fine'] else []), env=dict(os.environ, PWO1_T=','.join('%g' % t for t in T), PWO1_OUT=st, PWO1_STOP='1'), stdout=subprocess.DEVNULL, check=True)
def second(j):
    r, a, (tg, tau) = HI[j['i']]; s = j['s'] * (hub(j['T']) if j['a0t'] else 1)
    o = subprocess.run(['nice', '-n', '12', E + '/orbits', 'in=%s_%g.txt' % (stem(j), j['T']), 'mb=%g' % j['M'], 'a0=%g' % A0[j['f']], 's=%.8g' % s, 'tg=%g' % tg, 'tau=%g' % tau, 'mode=%d' % j['mode'], 'ef=%g' % j['ef'], 'seed=%d' % j['seed']] + (['ad=.025', 'cap=2e-4', 'win=20'] if j['fine'] else []), capture_output=True, text=True).stdout; l = [x for x in o.splitlines() if x.startswith('RUN ')]; assert len(l) == 1, (key(j), o[-300:])
    with open(LOG, 'a') as g: fcntl.flock(g, 2); g.write(key(j) + '\t' + l[0] + '\n')
def run(js, w, only=False):
    D = done(); js = [j for j in js if key(j) not in D]; gr = {}; [gr.setdefault(stem(j), []).append(j) for j in js]; t = time.time(); n = [0]
    def one(g):
        first(g); [second(j) for j in g if not only]; n[0] += len(g); print('%4d of %d runs, %5.0f s | %s' % (n[0], len(js), time.time() - t, key(g[0])[:24]), flush=True)
    with ThreadPoolExecutor(w) as p: list(p.map(one, sorted(gr.values(), key=lambda g: -len(g))))
def sets(name, f, best=None):
    if name == 'vote': return [J(f, M, i, T) for M in MM for i in range(12) for T in TT]
    if name == 'strength': return [J(f, M, i, T, s=s) for s in STR for M in MM for i in range(12) for T in sorted({GD[0][i % 3], GD[1][i % 3], 2.65, 4.75})]

    T = lambda i: GD[best[1]][i % 3] if best[0] == 'G' else best[1]; R = [(M, i) for M in (1e10, 1e11) for i in range(12)]
    if name == 'sab': return [J(f, 1e11, i, T(i), mode=m) for m in (1, 2, 5, 8) for i in range(12)]      # 5 and 8: row (e), and row (e) with all motion along the radius (DEPARTURES.md, D2)
    if name == 'rows': return [J(f, M, i, T(i), **o) for o in [dict(seed=2), dict(fine=1), dict(mode=3), dict(mode=4), dict(mode=5)] + ([dict(a0t=1)] if f == 'alt' else []) for M, i in R]
    if name.startswith('given'): return [J(f, M, i, T, mode=6, ef=float(name[5:])) for M in MM for i in range(12) for T in TT]      # after the vote was under way, no vote: the right motion given by decree, 1 = round orbits' energy, 1.5 = even in all directions in a flat rotation curve
    if name == 'beside': return [J(f, M, i, T(i), ef=e) for e in (.75, 1.25, 1.5, 2., 3.) for M, i in R]
if __name__ == '__main__':
    name, f = sys.argv[1:3]; w = int(sys.argv[3]) if len(sys.argv) > 3 else 8; b = (sys.argv[4][0], float(sys.argv[4][1:]) if sys.argv[4][0] == 'T' else int(sys.argv[4][1:])) if len(sys.argv) > 4 else None; run(sets(name.replace('-first', ''), f, b), w, name.endswith('-first')); print('done')
