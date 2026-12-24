"""KNP1B: GWP14B's groups.py with this lane's variants. GWP14B: the 20 groups of QX5 (Lovisari et al. 2015) at R2500 and R500, by GWP13's page. python3 groups.py PROCS VARIANTS -> groups.out
Two bodies: geometric mean of the 20 groups' gas at R2500 and R500, a power law between and inside, growing as r out to 2000 kpc, z 0.02 (GWP1's); 1 gas alone, 2 gas doubled for stars equal to gas.
A group's model mass = its ordinary mass + (the run's K over the law's at its own radius) x the law's cold mass at its own ordinary mass and radius. Miss = mean over all points of log10(measured / model)."""
import os, sys; from multiprocessing import Pool
from model import *; from grid import setting, ROWS, EE, STORED, OLD
REPO = os.path.join(HERE, '..', '..'); q = open(os.path.join(REPO, 'closure_2026_11_06', 'QX5_cluster_terms', 'qx5.py')).read()
Q = dict(os=os, DATA=os.path.join(REPO, 'real_research', 'data')); exec(q[q.index('def groups():'):q.index('XC, SP, EL, LE, GR = ')], Q)
GR = sorted(Q['groups'](), key=lambda g: g['M5']); gm = lambda x: float(np.exp(np.mean(np.log(x))))
GRID = np.geomspace(100., 1200., 41)
def body(st):
    r1, r2, g1, g2 = [gm([f(g) for g in GR]) for f in (lambda g: g['R25'], lambda g: g['R5'], lambda g: g['pts'][0]['M_gas'], lambda g: g['g5'])]
    m1, m2 = g1 * st / 1e12, g2 * st / 1e12; s = np.log(m2 / m1) / np.log(r2 / r1); x = np.linspace(0, 2000, 16001); x[0] = 1e-9
    y = np.where(x <= r2, m2 * (x / r2) ** s, m2 * x / r2); return y / y[-1], y[-1], r1, r2, m1, m2
V = {'vote': {}, 'nopush': dict(allfree=1), **ROWS}
fn = lambda v, st, f, e: os.path.join(OLD if v in STORED else EXT, f'grp_{v}_{st}_{f}_{e}.npz')
def one(c):
    v, st, f, e = c
    if os.path.exists(fn(*c)) or v in STORED: return
    t, Mt = body(st)[:2]; o = cluster('XCOP', f, e, table=t, Mt=Mt, Rb0=2000., R=GRID, z=.02, **setting(f, V[v]))
    np.savez(fn(*c), K=o[0], b=o[1], mb=o[2], eng=call.eng, led=call.led); print(c, flush=True)
def miss(v, st, f, e):
    """miss over all points, at R2500, at R500; ln K/K_law there; free share inside R500 of the mean group and of all turned"""
    a = A0[f]; o = np.load(fn(v, st, f, e)); q = (o['K'] / Klaw(o['b'])).mean(0); d = []
    for x in GR:
        for p in x['pts']:
            u = a * p['r_kpc'] ** 2 / G; b = p['M_gas'] * st / 1e12 / u; d.append(np.log10(p['M_obs'] / 1e12 / u / (b + np.interp(p['r_kpc'], GRID, q) * Klaw(b))))
    r1, r2 = body(st)[2:4]; return np.mean(d), np.mean(d[0::2]), np.mean(d[1::2]), np.log(np.interp([r1, r2], GRID, q)), 1 - o['eng'][-1][6], o['eng'][-1][7], o['led']
have = lambda v, f, e: all(os.path.exists(fn(v, st, f, e)) for st in (1, 2))
if __name__ == '__main__':
    os.nice(5); T = [(v, st, f, e) for v, E in [('vote', EE), ('nopush', EE)] + [(v, (.4, .25)) for v in ROWS] if v in sys.argv[2:] for e in E for f in A0 for st in (1, 2)]
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, T, 1): pass
    out = open('groups.out', 'w')
    def say(x): print(x); out.write(x + '\n')
    for st in (1, 2): t, Mt, r1, r2, m1, m2 = body(st); say(f'body {st}: {Mt:.2f}e12 ordinary inside 2000 kpc; R2500 {r1:.0f}, R500 {r2:.0f} kpc, ordinary mass there {m1:.2f}, {m2:.2f}e12')
    for f in A0:
        for v in V:
            for e in EE:
                if not have(v, f, e): continue
                a, b = miss(v, 1, f, e), miss(v, 2, f, e); mid = (a[0] + b[0]) / 2; ap = abs(a[0] - b[0]); lo, hi = sorted((a[0], b[0]))
                w = 'AGREE' if lo <= .1 and hi >= -.1 else 'MISS'
                say(f"{f} {v} e {e}: gas alone {a[0]:+.3f}, doubled {b[0]:+.3f}: {w}; middle {mid:+.3f}, apart {ap:.3f}{', WEAK by the line at 0.4' if ap > .3 or abs(mid) > .1 else ''} | at R2500 {a[1]:+.3f}, {b[1]:+.3f}; at R500 {a[2]:+.3f}, {b[2]:+.3f} | " + '; '.join(f'ln K/K_law {q[3][0]:+.2f} {q[3][1]:+.2f}' + ('' if v == 'nopush' else f', free inside 1200 kpc {q[4]:.2f}, of all turned {q[5]:.2f}, meetings soft {q[6][2]:.0f} breaking {q[6][3]:.0f} on free {q[6][5]:.0f}') for q in (a, b)))
