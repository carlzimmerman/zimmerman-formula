"""HOD1: the runs. python3 -B hod1_run.py SET[,SET] [workers]. Every run is kept in _external_data/hod1/runs.txt, one line each, and never run twice.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import fcntl, os, subprocess, sys, time
from multiprocessing.pool import ThreadPool
import hod1_build as B
E = B.E; LOG = E + '/runs.txt'; FT = ('canonical', 'alt'); SPL = 3000; MASS = (1e8, 1e9, 1e10, 1e11, 1e12)
FORM = {'F': ('fv', (60, 120, 180, 240, 300)), 'Y': ('fy', (.05, .1, .2, .4, .8)), 'S': ('fs', (.5, 1, 2, 3, 4))}; FL = ['%s%g' % (n, v) for n, (k, V) in FORM.items() for v in V]
MORE = ['Y1.6', 'Y3.2', 'S6', 'S8']  # addendum A
HALO = dict(n=6000, loose=0, own=2, k=500, q=.15, wb=900)
def fl(s): return {} if s == '0' else {FORM[s[0]][0]: float(s[1:])}  # 'Y0.4' -> dict(fy=.4); '0' -> no floor
def ball(f, fw, mb, tag='ball', **o): return dict(kind='round', tag=tag, foot=f, floor=fw, mb=mb, o=dict(HALO, rat=20, aa=.5) | o)
def disc(f, fw, rat=20, aa=1, tag='disc', tg=3., tau=1.5, nc=0, h={}, **o): return dict(kind='flat', tag=tag, foot=f, floor=fw, rat=rat, aa=aa, tg=tg, tau=tau, h=h, o=dict(nc=nc or SPL * rat, dt=.00025) | o)
def key(j): return '|'.join([j['kind'], j['tag'], j['foot'], j['floor'], '%g' % j.get('mb', 0), '%g,%g,%g,%g' % tuple(j.get(x, 0) for x in ('rat', 'aa', 'tg', 'tau')), ','.join('%s=%g' % x for x in sorted((j['o'] | {'h_' + a: b for a, b in j.get('h', {}).items()}).items()))])
def arg(o): return ['%s=%.10g' % x for x in o.items()]
def sh(a): return subprocess.run(['nice', '-n', '5'] + a, capture_output=True, text=True, env=dict(os.environ, VECLIB_MAXIMUM_THREADS='1')).stdout
def total(): return float('%.6e' % sum(float(l.split()[2]) for l in open(B.MATTER)))
def shells(j):
    o = dict(HALO, mb=total(), rat=j['rat'], aa=j['aa'], tg=j['tg'], tau=j['tau']) | fl(j['floor']) | {k: v for k, v in j['o'].items() if k in ('k', 'bn')} | j['h']
    n = E + '/shells_%s_%s.txt' % (j['foot'], '_'.join('%s%g' % x for x in sorted(o.items()) if x[0] not in ('n', 'loose', 'own', 'q', 'wb', 'mb')))
    if not os.path.exists(n): t = n + '.%d_%s' % (os.getpid(), id(j)); sh([E + '/round', B.A0[j['foot']]] + arg(o) + ['tend=3', 'prof=' + t]); os.replace(t, n)
    return n
SETS = {'ball0': [ball(f, '0', m) for f in FT for m in MASS], 'ball': [ball(f, w, m) for w in FL for f in FT for m in MASS],
 'known': [disc(f, '0', tag='zero', dt=.0005) for f in FT] + [disc(f, 'F1e+06', tag='never') for f in FT] + [disc(f, 'Y0.2', tag='rnd', flat=0) for f in FT] + [ball(f, 'Y0.2', 0, tag='rnd', aa=1, tg=3, tau=1.5) for f in FT],
 'moreball': [ball(f, w, m) for w in MORE for f in FT for m in MASS], 'more': [disc(f, w) for w in MORE for f in FT],
 'first': [disc(f, w) for w in FL for f in FT]}
GROW = [(20, .5), (20, 1), (60, .5), (60, 1)]
def grow(f, w): return [disc(f, w, r, a) for r, a in GROW if (r, a) != (20, 1)]
def rows(f, w, r=20): return [disc(f, w, r, tag='step', dt=.000125), disc(f, w, r, tag='bits', nc=2 * SPL * r), disc(f, w, r, tag='grid', hr=.15, hz=.1, outer=1, dt=.000125), disc(f, w, r, tag='third', k=500 / 3), disc(f, w, r, tag='late', tg=6., tau=2.5), disc(f, w, r, tag='bounce', bn=1)]
def jobs(s):
    """'first', or 'grow:canonical:Y1.6', 'rows:alt:S6'"""
    q = s.split(':'); return SETS[s] if len(q) == 1 else {'grow': grow, 'rows': rows}[q[0]](q[1], q[2])
def done(): return {l.split('\t')[0]: l.rstrip('\n').split('\t')[1] for l in open(LOG)} if os.path.exists(LOG) else {}
def one(j):
    k = key(j)
    if k in done(): return
    t = time.time()
    if j['kind'] == 'round': a = [E + '/round', B.A0[j['foot']]] + arg(dict(mb=j['mb'] or total()) | j['o'] | fl(j['floor']))
    else: a = [E + '/flat', B.A0[j['foot']], 'matter=' + B.MATTER, 'shells=' + shells(j)] + arg(dict(rat=j['rat'], tg=j['tg'], tau=j['tau']) | j['o'] | fl(j['floor']))
    r = [l for l in sh(a).splitlines() if l.startswith('RUN ')]
    if len(r) != 1: print('NOTHING FROM', k, flush=True); return
    with open(LOG, 'a') as f: fcntl.flock(f, 2); f.write(k + '\t' + r[0] + '\n')
    print('%5.0f s %s %s' % (time.time() - t, k, r[0][:110]), flush=True)
if __name__ == '__main__':
    J = [j for s in sys.argv[1].split(',') for j in jobs(s)]
    with ThreadPool(int(sys.argv[2]) if len(sys.argv) > 2 else 8) as p: p.map(one, J, 1)
