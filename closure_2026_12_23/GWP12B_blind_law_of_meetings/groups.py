"""GWP12B (from GWP9B's groups.py): the 20 groups of QX5 (Lovisari et al. 2015) at R2500 and R500. python3 groups.py PROCS -> groups.out
The two bodies of GWP7's line: one typical group (geometric mean of the 20), without stars and with stars equal to gas. Beside, no vote: three sizes (7 lightest, 7 middle, 6 heaviest) at history 0.4.
Ordinary mass inside r: power law through the mean gas points; beyond R500 a power law to the cosmic share M_t = 1.4 M500 / 6.41 at the edge, 2000 kpc x (M_t / 144e12)^(1/3). z 0.03. The run's total over the law's
(mean of the last 2 Gyr) lifts every group at the same R2500, R500. A body's number = mean over groups and both radii of log10(measured / model)."""
import os, sys; from multiprocessing import Pool
from model import *; from grid import setting
REPO = os.path.join(HERE, '..', '..'); q = open(os.path.join(REPO, 'closure_2026_11_06', 'QX5_cluster_terms', 'qx5.py')).read()
Q = dict(os=os, DATA=os.path.join(REPO, 'real_research', 'data')); exec(q[q.index('def groups():'):q.index('XC, SP, EL, LE, GR = ')], Q)
GR = sorted(Q['groups'](), key=lambda g: g['M5']); BINS = [GR[:7], GR[7:14], GR[14:], GR]; gm = lambda x: float(np.exp(np.mean(np.log(x))))
def body(b, fst):
    B = BINS[b]; R25, R5, g25, g5, M5 = [gm([f(g) for g in B]) for f in (lambda g: g['R25'], lambda g: g['R5'], lambda g: g['pts'][0]['M_gas'], lambda g: g['g5'], lambda g: g['M5'])]
    Mt = 1.4 * M5 / 6.41 / 1e12; Rb = 2000 * (Mt / 144.0) ** (1 / 3); m = np.array([g25, g5]) * (1 + fst) / 1e12; s = np.log(m[1] / m[0]) / np.log(R5 / R25)
    x = np.linspace(0, 2000, 16001); x[0] = 1e-9; r = x * Rb / 2000; y = m[0] * (r / R25) ** s; w = r > R5
    y[w] = np.exp(np.interp(np.log(r[w]), np.log([R5, Rb]), np.log([m[1], Mt]))); return np.minimum(y / Mt, 1), Mt, np.array([R25, R5]), m, Rb
V = {'vote': {}, 'seed2': dict(seed=2), 'nopush': dict(push=0)}
fn = lambda v, b, fst, f, e: os.path.join(EXT, f'grp_{v}_{b}_{fst:g}_{f}_{e}.npz')
def one(c):
    v, b, fst, f, e = c
    if os.path.exists(fn(*c)): return
    t, Mt, R, m, Rb = body(b, fst); o = cluster('XCOP', f, e, table=t, Mt=Mt, R=R, z=.03, **setting(f, V[v]))
    np.savez(fn(*c), K=o[0], b=o[1], mb=o[2], eng=call.eng, led=call.led); print(c, flush=True)
def law(y): return .5 * (y + np.sqrt(y * y + 4 * y))
def shift(v, bs, s, f, e):
    """mean log10(measured / model) with bodies bs (indices of BINS); also at each radius, and the lifts"""
    a, d, tx = A0[f], [], []
    for b in bs:
        o = np.load(fn(v, b, s, f, e)); up = np.log10(((o['K'] + o['b']) / law(o['b'])).mean(0)); tx.append((up, o['eng'][-1]))
        for x in BINS[b]:
            for i, p in enumerate(x['pts']): d.append(np.log10(p['M_obs'] / (law(G * p['M_gas'] * (1 + s) / 1e12 / p['r_kpc'] ** 2 / a) * a * p['r_kpc'] ** 2 / G * 1e12)) - up[i])
    return np.mean(d), np.mean(d[0::2]), np.mean(d[1::2]), tx
def agree(v, bs, f, e):
    lo, hi = sorted(shift(v, bs, s, f, e)[0] for s in (0., 1.)); return lo <= .1 and hi >= -.1
have = lambda v, bs, f, e: all(os.path.exists(fn(v, b, s, f, e)) for b in bs for s in (0., 1.))
if __name__ == '__main__':
    os.nice(10); T = [(v, 3, s, f, e) for v, E in (('vote', (.4, .25, .6)), ('nopush', (.4, .25, .6)), ('seed2', (.4,))) for e in E for f in A0 for s in (0., 1.)] + [(v, b, s, f, .4) for v in ('vote', 'nopush') for f in A0 for b in range(3) for s in (0., 1.)]
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, T, 1): pass
    out = open('groups.out', 'w')
    def say(x): print(x); out.write(x + '\n')
    for b in range(4): t, Mt, R, m, Rb = body(b, 0.); say(f'body {b}{" (typical, votes)" if b == 3 else ""}: M_t {Mt:.2f}e12, edge {Rb:.0f} kpc, R2500 {R[0]:.0f}, R500 {R[1]:.0f}, gas there {m[0]:.2f}, {m[1]:.2f}e12')
    for f in A0:
        for v in V:
            for bs in ((3,), (0, 1, 2)):
                for e in (.4, .25, .6):
                    if not have(v, bs, f, e): continue
                    a, b = (shift(v, bs, s, f, e) for s in (0., 1.)); mid = (a[0] + b[0]) / 2; ap = abs(a[0] - b[0])
                    say(f"{f} {v} {'typical body' if bs == (3,) else 'three sizes'} e {e}: no stars {a[0]:+.3f}, stars = gas {b[0]:+.3f}: {'AGREE' if agree(v, bs, f, e) else 'MISS'}; middle {mid:+.3f}, apart {ap:.3f}{', WEAK by the page' if ap > .3 or abs(mid) > .1 else ''} | at R2500 {a[1]:+.3f}, {b[1]:+.3f}; at R500 {a[2]:+.3f}, {b[2]:+.3f} | " +
                        '; '.join(f'lift over the law {u[0]:+.2f} {u[1]:+.2f}' + (f', free inside R500 {1 - g[6]:.2f}, of all turned {g[7]:.2f}' if v != 'nopush' else '') for u, g in a[3] + b[3]))
