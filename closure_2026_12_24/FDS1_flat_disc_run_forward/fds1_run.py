"""FDS1: the runs. python3 -B fds1_run.py SET [workers]; SET = tests, vote, rows, more, scan, spin, twin, fine. Every run is kept in _external_data/fds1/runs.txt, one line each, and never run twice.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import fcntl, os, subprocess, sys, time
from multiprocessing.pool import ThreadPool
import fds1_build as B
E = B.E; LOG = E + '/runs.txt'; FT = ('canonical', 'alt'); GR = [(r, a) for r in (20, 60) for a in (.5, 1)]; SPL = 3000  # bits per unit of supply: one weight of bit for all
def job(f, rat=20, aa=.5, tg=3., tau=1.5, tag='', nc=0, **o): return dict(foot=f, rat=rat, aa=aa, tg=tg, tau=tau, tag=tag, nc=nc or SPL * rat, o=o)
def key(j): return '%(tag)s|%(foot)s|%(rat)g|%(aa)g|%(tg)g|%(tau)g|%(nc)g|' % j + ','.join('%s=%g' % x for x in sorted(j['o'].items()))
SETS = {
 'vote': [job(f, r, a, tag='vote') for f in FT for r, a in GR],
 'tests': [job(f, tag='rest', nc=40000, rest=1) for f in FT] + [job(f, tag='round', flat=0) for f in FT] + [job(f, tag='round', rat=60, aa=1, flat=0) for f in FT] + [job(f, tag='nopush', push=0, k=0, dt=.00025) for f in FT] + [job(f, tag='nomeet', k=0, dt=.00025) for f in FT],
 'rows': [x for f in FT for r in (20, 60) for x in (job(f, r, 1, tag='grid', hr=.15, hz=.1, dt=.00025, outer=1), job(f, r, 1, tag='bits', nc=2 * SPL * r), job(f, r, 1, tag='third', k=500 / 3), job(f, r, 1, tg=6, tau=2.5, tag='late'))],
 'more': [job(f, 20, 1, tag='step', dt=.00025) for f in FT] + [job(f, 20, 1, tag='seed', seed=2) for f in FT],
 'scan': [job(f, 20, 1, tag='scan', k=k, dt=.00025) for f in FT for k in (0, 1, 5, 15, 50)],
 'spin': [job(f, 20, 1, tag='spin', spin=x) for f in FT for x in (.3, 1)],
 'twin': [job(f, 20, 1, tag='twin', k=0, dt=.00025) for f in FT],
 'fine': [job('canonical', 20, 1, tag='fine', k=0, dt=.000125), job('canonical', tag='restk0', nc=40000, rest=1, k=0, dt=.00025), job('canonical', tag='restk0', nc=40000, rest=1, k=0, dt=.000125), job('canonical', 20, 1, tag='thirdhalf', k=500 / 3, dt=.00025)]}  # the blind program's own case without meetings: same shells, full meetings until 3 billion years; D13: half the step wherever meetings are few or absent
def done(): return {l.split('\t')[0]: l.rstrip('\n').split('\t')[1] for l in open(LOG)} if os.path.exists(LOG) else {}
def one(j):
    k = key(j)
    if k in done(): return
    t = time.time(); a = [E + '/fds1', B.A0[j['foot']], 'matter=' + E + '/matter.txt', 'nc=%d' % j['nc'], 'rat=%g' % j['rat'], 'tg=%g' % j['tg'], 'tau=%g' % j['tau']] + ['%s=%.10g' % x for x in j['o'].items()]
    if not j['o'].get('rest'): a.append('shells=' + B.shells(j['foot'], j['rat'], j['aa'], j['tg'], j['tau'], k=j['o'].get('k', 500) if j['tag'] in ('third', 'thirdhalf', 'scan') else 500))
    p = subprocess.run(a, capture_output=True, text=True, env=dict(os.environ, VECLIB_MAXIMUM_THREADS='1')); r = [l for l in p.stdout.splitlines() if l.startswith('RUN ')]
    if len(r) != 1: print('NOTHING FROM', k, p.returncode, p.stdout[-300:], flush=True); return
    with open(LOG, 'a') as f: fcntl.flock(f, 2); f.write(k + '\t' + r[0] + '\n')
    print('%5.0f s %s %s' % (time.time() - t, k, r[0][:120]), flush=True)
if __name__ == '__main__':
    with ThreadPool(int(sys.argv[2]) if len(sys.argv) > 2 else 8) as p: p.map(one, [j for s in sys.argv[1].split(',') for j in SETS[s]], 1)
