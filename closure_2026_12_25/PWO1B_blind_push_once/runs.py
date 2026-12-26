"""PWO1B test 1 runs. python3 -B runs.py PROCS SET...   SET = main[:MASSES]:FOOT | s0.7[:MASSES]:FOOT | s0.5[:MASSES]:FOOT | sab:FOOT | row:NAME:FOOT[:TIMES]. One line per run in _external_data/pwo1b/runs.txt, none run twice.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys, threading
from multiprocessing.pool import ThreadPool
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, '..', '..', '_external_data', 'pwo1b'); LOG = E + '/runs.txt'
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; TT = (1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10); MS = ('1e11', '1e10', '3e11', '1e9'); NS = {'1e9': 6000, '1e10': 6000, '1e11': 6000, '3e11': 10000}
HI = [(q, a, g, t) for q in (20, 60) for a in (.5, 1) for g, t in ((1.5, .3), (3, 1.5), (6, 2.5))]; LK = threading.Lock()
def done(): return {l.split('\t')[0] for l in open(LOG)} if os.path.exists(LOG) else set()
DONE = done()
def put(k, o):
    with LK: open(LOG, 'a').write(k + '\t' + o + '\n'); DONE.add(k)
def sh(a): p = subprocess.run(['nice', '-n', '15'] + a, capture_output=True, text=True); return (p.stdout.strip().splitlines() or ['STOP %d %s' % (p.returncode, p.stderr[-200:])])[-1]
def stage(f, M, i, s=1., n=0, seed=1, cap=0, times=TT, run_on=True):
    """first stage; returns the name of its states"""
    q, a, g, t = HI[i]; n = n or NS[M]; nm = '%s_%s_%d_s%g_n%d_r%d%s' % (f, M, i, s, n, seed, '_c' if cap else ''); k = 'STAGE|' + nm
    if k not in DONE:
        o = sh([E + '/gal', 'mb=' + M, 'n=%d' % n, 'a0=%.6g' % (A0[f] * s), 'k=500', 'q=.15', 'wb=900', 'both0=1', 'seed=%d' % seed, 'rat=%g' % q, 'aa=%g' % a, 'tg=%g' % g, 'tau=%g' % t, 'dump=' + E + '/st/' + nm, 'at=' + ','.join('%g' % x for x in times)] + (['cap=2e-4', 'tf=5e-4', 'ad=.025'] if cap else []) + ([] if run_on else ['tend=%g' % (max(times) + 1e-6)])); put(k, o)
    return nm
def free(nm, f, i, T, mode=0, s=1., seed=1, ex=()):
    k = 'FREE|%s|%g|m%d|r%d%s' % (nm, T, mode, seed, '|' + ','.join(ex) if ex else '')
    if k in DONE: return
    q, a, g, t = HI[i]; put(k, sh([E + '/free', 'in=%s/st/%s_%g.bin' % (E, nm, T), 'a0=%.6g' % A0[f], 's=%g' % s, 'tg=%g' % g, 'tau=%g' % t, 'mode=%d' % mode, 'seed=%d' % (seed * 100 + i), 'eta=.05'] + list(ex)))
def job(j): 
    try: j()
    except Exception as e: print('ERR', e, flush=True)
def sets(x):
    p = x.split(':'); w, f = p[0], p[-1]; ms = p[1].split(',') if len(p) == 3 else MS
    if w == 'main': return [lambda M=M, i=i: [free(stage(f, M, i), f, i, T) for T in TT] for M in ms for i in range(12)]
    if w[0] == 's' and w != 'sab': s = float(w[1:]); return [lambda M=M, i=i: [free(stage(f, M, i, s, times=(1.65, 2.65, 3.75, 4.75, 7.25, 8.25), run_on=False), f, i, T, s=s) for T in ((2.65, 4.75) + ((1.65,), (3.75,), (7.25, 8.25))[i % 3])] for M in ms for i in range(12)]
    if w == 'sab': return [lambda i=i, m=m: [free(stage(f, '1e11', i), f, i, T, mode=m) for T in ([float(z) for z in p[1].split(',')] if len(p) == 3 else TT)] for m in (1, 2) for i in range(12)]
    if w == 'chk': # finer (twice the shells, half the steps) and another seed, form G delay 1, supply 20, s from the name
        s = float(p[1]); tt = (2.65, 4.75, 8.25)
        return [lambda M=M, i=i: free(stage(f, M, i, s, n=12000, cap=1, times=(tt[i % 3],), run_on=False), f, i, tt[i % 3], s=s, ex=('dt=5e-4',)) for M in ('1e11', '1e10') for i in range(6)] + [lambda M=M, i=i: free(stage(f, M, i, s, seed=2, times=(tt[i % 3],), run_on=False), f, i, tt[i % 3], s=s, seed=2) for M in ('1e11', '1e10') for i in range(6)]
    if w == 'row': # row:NAME:TIMES:FOOT ; TIMES by comma, or three by slash for the growth times
        nm, ts = p[1], p[2]; tt = lambda i: [float(ts.split('/')[i % 3])] if '/' in ts else [float(z) for z in ts.split(',')]
        o = []
        for M in ('1e11', '1e10'):
            for i in range(12):
                for T in tt(i):
                    if nm in ('side', 'depth', 'full'): o.append(lambda M=M, i=i, T=T: free(stage(f, M, i), f, i, T, mode=dict(side=3, depth=4, full=5)[nm]))
                    if nm == 'seed': o.append(lambda M=M, i=i, T=T: free(stage(f, M, i, seed=2, times=(T,), run_on=False), f, i, T, seed=2))
                    if nm == 'fine': o.append(lambda M=M, i=i, T=T: free(stage(f, M, i, n=12000, cap=1, times=(T,), run_on=False), f, i, T, ex=('dt=5e-4',)))
        return o
if __name__ == '__main__':
    os.makedirs(E + '/st', exist_ok=True)
    with ThreadPool(int(sys.argv[1])) as P: P.map(job, [j for x in sys.argv[2:] for j in sets(x)], 1)
