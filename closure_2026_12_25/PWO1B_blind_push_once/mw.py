"""PWO1B test 3 runs: the Milky Way's flat disc with the hand-over. python3 -B mw.py PROCS [FOOT...]; outputs in _external_data/pwo1b/mw/
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
from multiprocessing.pool import ThreadPool
os.environ['VECLIB_MAXIMUM_THREADS'] = '1'; H = os.path.dirname(os.path.abspath(__file__)); X = os.path.abspath(os.path.join(H, '..', '..', '_external_data')); E = X + '/pwo1b'; W = E + '/mw'
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; GR = [(20, .5), (20, 1), (60, .5), (60, 1)]
def sh(a, o=None):
    p = subprocess.run(['nice', '-n', '15'] + a, capture_output=True, text=True)
    if o: open(o, 'w').write(p.stdout + '\n' + p.stderr[-500:])
    return p
def one(j):
    f, r, a, T = j[:4]; ex = list(j[4:]); nm = '%s_%g_%g_T%g' % (f, r, a, T) + ''.join('_' + x.replace('=', '') for x in ex); out = W + '/' + nm; a0 = 'a0=%.6g' % A0[f]
    if os.path.exists(out + '.end'): return
    if T < 3:
        st = W + '/st_%s_%g_%g' % (f, r, a); s = out + '.shells'
        if not os.path.exists('%s_%g.bin' % (st, T)): sh([E + '/gal', 'mb=5.68722e10', 'n=6000', a0, 'k=500', 'q=.15', 'wb=900', 'both0=1', 'rat=%g' % r, 'aa=%g' % a, 'tg=3', 'tau=1.5', 'dump=' + st, 'at=%g' % T, 'tend=%g' % (T + 1e-6)])
        o = sh([E + '/free', 'in=%s_%g.bin' % (st, T), a0, 'tg=3', 'tau=1.5', 'tend=3', 'dt=5e-4', 'eta=.05', 'shells=' + s, 'seed=7']).stdout; open(out + '.hand', 'w').write(o); g = ['push=0', 'K=0', 'dt=.001']
    else: s = X + '/fds1/shells_%s_%g_%g_3_1.5_3.txt' % (f, r, a); g = ['hand=%g' % T, 'dt=.0005', 'dt2=.001']
    sh([E + '/flat', 'shells=' + s, 'matter=' + X + '/fds1/matter.txt', a0, 'supply=%g' % r, 'out=' + out] + g + ex, out + '.txt'); print(nm, 'done', flush=True)
if __name__ == '__main__':
    J = [(f, r, a, T) for f in sys.argv[2:] or A0 for T in (4.75, 2.65, 3.75, 1.65) for r, a in GR] + [(f, 20, 1, 7.25) for f in sys.argv[2:] or A0]
    if sys.argv[2:3] == ['check']: J = [('canonical', 20, 1, 4.75, 'seed=2'), ('canonical', 20, 1, 4.75, 'dt2=.0005'), ('canonical', 20, 1, 4.75, 'N=120000')]
    if sys.argv[2:3] == ['check2']: J = [('alt', 20, 1, 4.75, 'dt2=.0005'), ('alt', 20, 1, 4.75, 'seed=2'), ('canonical', 20, 1, 3.75, 'dt2=.0005')]
    with ThreadPool(int(sys.argv[1])) as P: P.map(one, J, 1)
