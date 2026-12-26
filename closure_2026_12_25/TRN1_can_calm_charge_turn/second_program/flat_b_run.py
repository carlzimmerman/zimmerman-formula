"""TRN1B: runs of flat_b. python3 -B flat_b_run.py [workers] ; one line a run in flat_b_runs.txt, never run twice"""
import fcntl, os, subprocess, sys, time
import numpy as np
from multiprocessing.pool import ThreadPool
from flat import Disc
H = os.path.dirname(os.path.abspath(__file__)); LOG = H+'/flat_b_runs.txt'; A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}
def matter(M):
    f = H+'/matter_%.0e.txt' % M; d = Disc(M, 1.)
    if not os.path.exists(f):
        with open(f, 'w') as g:
            R = np.r_[0, np.geomspace(.03, 4*d.RH, 260)]; Rm = .5*(R[1:]+R[:-1]); A = np.pi*(R[1:]**2-R[:-1]**2); q = (np.arange(12)+.5)/12
            for hz, S, T in ((.15*d.Rd, d.ss, d.Ms), (.5, d.sg, d.Mg)):
                m = S(Rm)*A; m *= T/m.sum()
                for r, x in zip(Rm, m):
                    for u in q: g.write('%.6g %.6g %.8g\n' % (r, -hz*np.log(1-u), x/12))
    return f, d
def one(j):
    M, foot, lam, extra = j; mf, d = matter(M); k = '%.0e|%s|%g|%s' % (M, foot, lam, extra)
    if os.path.exists(LOG) and any(l.split('\t')[0] == k for l in open(LOG)): return
    x = dict(e.split('=') for e in extra.split()) if extra else {}; aa = x.pop('agr', '1'); rat = x.pop('rat', '20'); sh = H+'/shells_%.0e_%s_%s_%s.txt' % (M, foot, aa, rat); env = dict(os.environ, VECLIB_MAXIMUM_THREADS='1', OMP_NUM_THREADS='1')
    if not os.path.exists(sh): subprocess.run(['nice', '-n', '10', H+'/start_b', 'mb=%.6e' % M, 'n=6000', 'loose=0', 'own=2', 'k=500', 'q=.15', 'wb=900', A0[foot], 'rat='+rat, 'aa='+aa, 'tg=3', 'tau=1.5', 'tend=1', 'prof='+sh+'.%d' % os.getpid()], stdout=subprocess.DEVNULL, check=True, env=env); os.replace(sh+'.%d' % os.getpid(), sh)
    a = ['nice', '-n', '10', H+'/flat_b', A0[foot], 'matter='+mf, 'shells='+sh, 'rat='+rat, 't0=1', 'tg=3', 'tau=1.5', 'nc=60000', 'lam=%g' % lam, 'agr='+aa, 'rl=%.3f' % d.RL]+['%s=%s' % y for y in x.items()]; t = time.time(); p = subprocess.run(a, capture_output=True, text=True, env=env); r = [l for l in p.stdout.splitlines() if l.startswith('RUN')]
    if len(r) != 1: print('NOTHING FROM', k, p.returncode, p.stdout[-300:], flush=True); return
    with open(LOG, 'a') as f: fcntl.flock(f, 2); f.write(k+'\t'+r[0]+'\n')
    i = r[0].index('LAST'); print('%5.0f s %s %s' % (time.time()-t, k, r[0][i:i+230]), flush=True)
if __name__ == '__main__':
    F = ('canonical', 'alt'); jobs = [(M, f, l, '') for l in (.035, 0, .07) for M in (3e10, 3e9) for f in F]+[(3e10, 'canonical', .035, e) for e in ('same=1', 'agr=0.5', 'seed=2', 'nc=120000')]
    with ThreadPool(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as p: p.map(one, jobs, 1)
