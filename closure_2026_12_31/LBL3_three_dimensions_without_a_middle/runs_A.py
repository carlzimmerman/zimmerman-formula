# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3, ADDENDUM_A.md: the runs, two at a time, in the order of the page.   python3 -B runs_A.py"""
import os, time, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', '..', '_external_data', 'lbl3'); R = os.path.join(D, 'runs_A'); OLD = os.path.join(D, 'runs')
EDGE = {'1e11': 147.2, '3e10': 80.6}   # kpc, where the halo of the law ends at the start
SET = {'way': ['way=1'], 'off': []}
def name(s, g, o, t=5): return '%s_%s_%s_N10000_d1%s' % (s, g, o, '' if t == 5 else '_%dGyr' % t)
def snap(f, k):
    """every cold bit at k tenths of a billion years: distance from the stars, kind (1 calm, 2 the cluster's, 3 broken), has it a way down, the whole table"""
    q = np.fromfile(f + '.json.snap%03d' % k); h, b = q[:8], q[8:].reshape(-1, 32); return np.sqrt(((b[:, :3] - h[2:5]) ** 2).sum(1)), b[:, 6].astype(int), b[:, 31] >= 10, b
def torn(g, f, k): r, s, w, b = snap(f, k); return float(np.mean(r > 1.5 * EDGE[g]))
FIRST = [(s, g, 'round1500', 5) for g in ('1e11', '3e10') for s in ('way', 'off')]
SECOND = [(s, g, 'o1500_600', 5) for g in ('1e11', '3e10') for s in ('way', 'off')]
LONG = [('way', '1e11', 'o1000_150', 10), ('way', '1e11', 'alone', 10), ('way', '3e10', 'round500', 10), ('way', '3e10', 'alone', 10)]
def little(g):
    """less than a tenth torn off on the round orbit with way down on? None: not known yet"""
    f = os.path.join(R, name('way', g, 'round1500')); return torn(g, f, 50) < .1 if os.path.exists(f + '.json') else None
def work():
    os.makedirs(R, exist_ok=True); env = dict(os.environ, OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); run = {}; todo = FIRST + SECOND + LONG; put = set()
    while todo or run:
        for k in [k for k in run if run[k].poll() is not None]: print(time.strftime('%H:%M:%S'), 'done', name(*k), run[k].returncode, flush=True); del run[k]
        if os.path.exists(os.path.join(R, 'stop')): todo = []
        for j in list(todo):
            if len(run) >= 2: break
            s, g, o, t = j
            if o == 'o1500_600' and j not in put:
                q = little(g)
                if q is None: continue
                if not q: todo.remove(j); todo.append(j); put.add(j); print(time.strftime('%H:%M:%S'), name(*j), 'goes to the end: a tenth or more is torn off on the round orbit', flush=True); continue
            n = name(*j); f = os.path.join(R, n); todo.remove(j)
            a = ['ic=' + os.path.join(D, 'ic_%s_10000_1.bin' % g), 'cl=' + os.path.join(D, 'cluster.tab'), 'orb=' + o, 'seed=1', 'tend=%d' % t, 'snap=%d' % (5 if t == 5 else 10), 'out=' + f + '.json'] + SET[s]
            run[j] = subprocess.Popen(['nice', '-n', '10', os.path.join(D, 'lbl3_A'), *a], stdout=open(f + '.log', 'w'), stderr=subprocess.STDOUT, env=env); print(time.strftime('%H:%M:%S'), 'start', n, run[j].pid, flush=True)
        time.sleep(1)
    print(time.strftime('%H:%M:%S'), 'nothing left', flush=True)
if __name__ == '__main__': work()
