"""Does my forward model reproduce the paper's own predictive dispersions (figure 13) at its best mass?  Which beta0 does that need?"""
import sys, json, time, numpy as np
from lmcsim import *
from orblib import place
V = json.load(open('fig13_violins.json')); vio = {}
for q in V:
    sv, row, r, side = q['survey'], q['row'], q['r'], q['side']
    if row < 2:
        if sv == 'DESI': key, qd, E = 'SD', ('N', 'S')[row], BINS['SD']; tag = 'DESI'
        else: key = 'SD' if sv == 'SDSS-V' else ('H3N', 'H3S')[row]; qd = {(0, 'L'): 'Q1', (0, 'R'): 'Q2', (1, 'L'): 'Q3', (1, 'R'): 'Q4'}[(row, side)]; E = BINS[key]; tag = sv
        comp = 'r'
    else: key = 'H3T' if sv == 'H3+' else 'SD'; comp = 'lb'[row-2]; qd = 'all'; E = BINS[key]; tag = sv
    i = int(np.argmin([abs(.5*(a+b)-r) for a, b in E])); vio[(tag, key, comp, qd, i)] = (q['med'], q['sd'])
assert len(vio) == 64
json.dump({'|'.join(map(str, k)): v for k, v in vio.items()}, open('fig13_table.json', 'w'))
def sim(dens, M200, beta, ML, N, seed, v0=237.64, lam=1.0):
    mw = MW(M200, v0=v0); rng = np.random.default_rng(seed); r, vr, v1, v2, w = initial(dens, mw, beta, N, rng); X, Vv = place(r, vr, v1, v2, rng); F = Force(mw, ML, lam=lam); x, v, it = evolve(X, Vv, F); return x, v, w
if __name__ == '__main__':
    rd = float(sys.argv[1]); t0 = time.time()
    for beta in [float(b) for b in sys.argv[2].split(',')]:
        x, v, w = sim(Formula(rd), 5.41e11, beta, 2.44e11, 100000, 7); D, ne = datavector(observe(x, v), w)
        R = [(D[(k[1], k[2], k[3], k[4])], m, s) for k, (m, s) in vio.items() if k[2] == 'r']; A = np.array(R)
        H = [(k[4], k[2], D[(k[1], k[2], k[3], k[4])], m) for k, (m, s) in vio.items() if k[0] == 'H3+' and k[2] != 'r']
        print(f'rd={rd:.0f} beta0={beta}: radial, mine/paper: mean {np.mean(A[:,0]/A[:,1]):.3f} scatter {np.std(A[:,0]/A[:,1]):.3f};  H3+ tangential (mine true | paper incl. errors): ' + ' '.join(f'{c}{i}:{a:.0f}|{b:.0f}' for i, c, a, b in H) + f'   {time.time()-t0:.0f} s', flush=True)
        if len(sys.argv) > 3:
            for k, (m, s) in vio.items():
                if k[2] == 'r': print('      ', k, f'mine {D[(k[1], k[2], k[3], k[4])]:.1f}  paper {m:.1f}')
