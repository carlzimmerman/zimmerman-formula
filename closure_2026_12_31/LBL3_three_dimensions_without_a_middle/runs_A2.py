# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3, beyond ADDENDUM_A.md (DEPARTURES.md, numbers 18 to 21): the torn galaxy far out carried to ten billion years, a far orbit that tears more, and part B once more with draw 2. Never more than two programs at a time, those with the given numbers counted in; what has a log already is not begun again.   python3 -B runs_A2.py PID ..."""
import os, sys, time, subprocess
from runs_A import D, R, SET
JOBS = [('way', '1e11', 'o1500_600', 1, 10), ('way', '3e10', 'o1500_300', 1, 5), ('off', '3e10', 'o1500_300', 1, 5), ('way', '1e11', 'o1000_150', 2, 10), ('way', '1e11', 'o1500_300', 1, 5), ('way', '1e11', 'alone', 2, 10), ('off', '1e11', 'o1500_300', 1, 5)]
def there(p):
    try: os.kill(p, 0); return True
    except OSError: return False
if __name__ == '__main__':
    old = [int(p) for p in sys.argv[1:]]
    env = dict(os.environ, OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); run = {}; todo = list(JOBS)
    while todo or run:
        for k in [k for k in run if run[k].poll() is not None]: print(time.strftime('%H:%M:%S'), 'done', k, run[k].returncode, flush=True); del run[k]
        if os.path.exists(os.path.join(R, 'stop3')): todo = []
        while todo and len(run) + sum(there(p) for p in old) < 2:
            s, g, o, d, t = todo.pop(0); n = '%s_%s_%s_N10000_d%d%s' % (s, g, o, d, '' if t == 5 else '_%dGyr' % t); f = os.path.join(R, n)
            if os.path.exists(f + '.log'): continue
            run[n] = subprocess.Popen(['nice', '-n', '10', os.path.join(D, 'lbl3_A'), 'ic=' + os.path.join(D, 'ic_%s_10000_%d.bin' % (g, d)), 'cl=' + os.path.join(D, 'cluster.tab'), 'orb=' + o, 'seed=%d' % d, 'tend=%d' % t, 'snap=%d' % (5 if t == 5 else 10), 'out=' + f + '.json'] + SET[s], stdout=open(f + '.log', 'w'), stderr=subprocess.STDOUT, env=env); print(time.strftime('%H:%M:%S'), 'start', n, run[n].pid, flush=True)
        time.sleep(1)
    print(time.strftime('%H:%M:%S'), 'nothing left', flush=True)
