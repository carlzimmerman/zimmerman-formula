"""GWP2B, no vote: how much does C move with the number of shells alone? Voting setting, history 0.4, step 0.05. python3 scatter.py PROCS -> scatter.out"""
import sys
from multiprocessing import Pool
from grid import *
NN = (18000, 19000, 20000, 21000, 22000, 24000, 40000)
fn = lambda n, k, f, e: name('f', k, f, e, 'vote') if n == 20000 else name('t', k, f, e, 'vote') if n == 40000 else os.path.join(EXT, f'scat_{n}_{k}_{f}_{e}.npz')
def go(c):
    n, k, f, e = c
    if os.path.exists(fn(*c)): return
    o = cluster(k, f, 2., .35, e, n=n, no=n // 5, eta=.05); np.savez(fn(*c), K=o[0], b=o[1]); print(c, flush=True)
if __name__ == '__main__':
    os.nice(10); T = [(n, k, f, .4) for n in NN for f in A0 for k in KIND]
    with Pool(int(sys.argv[1])) as p: p.map(go, T, 1)
    from score import stat
    out = open('scatter.out', 'w')
    for f in A0:
        for n in NN:
            k = {q: np.log((d['K'] / Klaw(d['b'])).mean(0)) for q in KIND for d in [np.load(fn(n, q, f, .4))]}
            s = f'{f} {n} shells: C at 100, 150, 200, 300 kpc ' + ' '.join(f"{stat(f, k['XCOP'][i], k['CLASH'][i], RAD[i])[1]:+.2f}" for i in (1, 2, 3, 4)); print(s); out.write(s + '\n')
