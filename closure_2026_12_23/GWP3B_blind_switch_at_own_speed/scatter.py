"""GWP3B, no vote: does the shell number turn OWN's cluster word on canonical? python3 scatter.py PROCS -> scatter.out"""
import sys
from multiprocessing import Pool
from grid import *
NN, ES, F = (18000, 20000, 22000, 40000), (.4, .25, .6), 'canonical'
fn = lambda n, k, e: name('f', k, F, e, 'own') if n == 20000 else os.path.join(EXT, f'scat_{n}_{k}_{F}_{e}.npz')
def go(c):
    n, k, e = c
    if os.path.exists(fn(*c)): return
    o = cluster(k, F, 2., .35, e, n=n, no=n // 5, eta=.05, sc=SET['own'](F)); np.savez(fn(*c), K=o[0], b=o[1]); print(c, flush=True)
if __name__ == '__main__':
    os.nice(5)
    with Pool(int(sys.argv[1])) as p: p.map(go, [(n, k, e) for n in NN for e in ES for k in KIND], 1)
    from score import stat, word
    out = open('scatter.out', 'w')
    for n in NN:
        c = {}
        for e in ES:
            k = {q: np.log((d['K'] / Klaw(d['b'])).mean(0)) for q in KIND for d in [np.load(fn(n, q, e))]}; c[e] = tuple(stat(F, k['XCOP'][i], k['CLASH'][i], RAD[i])[1:4] for i in (1, 4))
        s = f'OWN {F} {n} shells: {word(c)} | ' + ' | '.join(f'e {e}: C100 {a[0]:+.2f} (X-COP alone {a[1]:+.2f}, CLASH alone {a[2]:+.2f}) C300 {b[0]:+.2f}' for e, (a, b) in c.items()); print(s); out.write(s + '\n')
