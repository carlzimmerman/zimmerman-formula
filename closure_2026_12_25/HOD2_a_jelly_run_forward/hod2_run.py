"""HOD2: the runs. python3 -B hod2_run.py SET[,SET] [workers]. One line each in _external_data/hod2/runs.txt, never run twice. Halo shells from HOD1's round program, no floor.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import fcntl, os, sys, time
from multiprocessing.pool import ThreadPool
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '../HOD1_what_could_hold_it_off_the_disc'))
import hod1_run as R1
E = os.path.abspath(H + '/../../_external_data/hod2'); LOG = E + '/runs.txt'; FT = R1.FT; GROW = R1.GROW
def disc(f, tag='jelly', rat=20, aa=1, tg=3., tau=1.5, nc=0, h={}, **o): return dict(tag=tag, foot=f, floor='0', rat=rat, aa=aa, tg=tg, tau=tau, h=h, o=dict(al=1, nc=nc or R1.SPL * rat, dt=.0005) | o)
def still(f, al, **o): return dict(tag='still', foot=f, rat=0, aa=0, tg=0, tau=0, o=dict(al=al, rest=2, noset=1, nc=30000, dt=.0005, settle=.3, t=7) | o)
def key(j): return '|'.join([j['tag'], j['foot'], '%g,%g,%g,%g' % tuple(j[x] for x in ('rat', 'aa', 'tg', 'tau')), ','.join('%s=%g' % x for x in sorted((j['o'] | {'h_' + a: b for a, b in j.get('h', {}).items()}).items()))])
SETS = {'still': [still(f, a) for a in (1, 30) for f in FT],
 'known': [disc(f, 'zero', al=0) for f in FT] + [disc(f, 'round', flat=0) for f in FT] + [disc(f, 'melts', vt=0) for f in FT],
 'vote': [disc(f, rat=r, aa=a) for r, a in ((20, 1), (20, .5), (60, 1), (60, .5)) for f in FT],
 'rows': [j for f in FT for j in (disc(f, 'softer', al=.3), disc(f, 'firmer', al=3), disc(f, 'set15', vs=15, vt=15), disc(f, 'set60', vs=60, vt=60), disc(f, 'bits', nc=2 * R1.SPL * 20), disc(f, 'grid', he=.6), disc(f, 'late', tg=6., tau=2.5), disc(f, 'slow', tg=6., tau=10.), disc(f, 'third', k=500 / 3))]}
SETS['tail'] = SETS['rows'][:13:-1]  # the last four rows from the end, to share the work; a finished run is skipped
SETS['added'] = [disc('alt', 'grid', aa=.5, he=.6), disc('alt', seed=2), disc('alt', seed=3), disc('alt', 'grid', rat=60, he=.6), disc('alt', 'grid', rat=60, aa=.5, he=.6), disc('alt', 'third', aa=.5, k=500 / 3), disc('alt', 'third', rat=60, k=500 / 3)]  # addendum A
SETS['finest'] = [disc('alt', 'finest', aa=.5, he=.4, nc=120000), disc('alt', 'grid2', aa=.5, he=.6, nc=120000), disc('alt', 'finest', rat=60, he=.4), disc('alt', 'finest', rat=60, aa=.5, he=.4)]  # addendum B
SETS['beside'] = [disc('alt', 'beside', aa=.5, he=.3, nc=240000, dt=.00025)]  # after addendum B, no line hangs on it
SETS['pair'] = [disc('canonical', 'grid', aa=.5, he=.6), disc('canonical', 'finest', aa=.5, he=.4, nc=120000)]  # to set beside the blind program, no line of the word hangs on it
SETS['canon'] = [disc('canonical', 'finest', he=.4, nc=120000), disc('canonical', 'finest', rat=60, he=.4), disc('canonical', 'finest', rat=60, aa=.5, he=.4)]  # addendum C
def done(): return {l.split('\t')[0]: l.rstrip('\n').split('\t')[1] for l in open(LOG)} if os.path.exists(LOG) else {}
def one(j):
    k = key(j)
    if k in done(): return
    t = time.time(); a = [E + '/flat', R1.B.A0[j['foot']], 'matter=' + R1.B.MATTER]
    if j['tag'] != 'still': a += ['shells=' + R1.shells(j)] + R1.arg(dict(rat=j['rat'], tg=j['tg'], tau=j['tau']))
    s = R1.sh(a + R1.arg(j['o'])); l = [x for x in s.split('\n') if x.startswith('RUN')]
    if not l: print('NO RESULT', k, s[-200:], flush=True); return
    with open(LOG, 'a') as g: fcntl.flock(g, fcntl.LOCK_EX); g.write(k + '\t' + l[0] + '\n')
    print('%5.0f s %s %s' % (time.time() - t, k, l[0][:200]), flush=True)
if __name__ == '__main__':
    J = [j for s in sys.argv[1].split(',') for j in SETS[s]]; ThreadPool(int(sys.argv[2]) if len(sys.argv) > 2 else 4).map(one, J, chunksize=1)
