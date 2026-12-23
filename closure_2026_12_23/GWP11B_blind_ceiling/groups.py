"""GWP11B (from GWP2B's groups.py), beside the vote: the 20 groups of QX5 (Lovisari et al. 2015) at R2500 and R500. python3 groups.py PROCS -> groups.out
Three typical bodies (the 7 lightest, 7 middle, 6 heaviest by M500), each with no stars and with stars equal to gas. Ordinary mass inside r: power law through the mean gas points;
beyond R500 a power law to the cosmic share M_t = 1.4 M500 / 6.41 at the body's edge, 2000 kpc x (M_t / 144e12)^(1/3). z 0.03. The run's total over the law's (mean of the last 2 Gyr) lifts every group of its bin
at the same R2500, R500. Bracket = mean over groups and both radii of log10(measured / model)."""
import os, sys; from multiprocessing import Pool
from model import *
REPO = os.path.join(HERE, '..', '..'); q = open(os.path.join(REPO, 'closure_2026_11_06', 'QX5_cluster_terms', 'qx5.py')).read()
Q = dict(os=os, DATA=os.path.join(REPO, 'real_research', 'data')); exec(q[q.index('def groups():'):q.index('XC, SP, EL, LE, GR = ')], Q)
GR = sorted(Q['groups'](), key=lambda g: g['M5']); BINS = [GR[:7], GR[7:14], GR[14:]]; gm = lambda x: float(np.exp(np.mean(np.log(x))))
def body(b, fst):
    B = BINS[b]; R25, R5, g25, g5, M5 = [gm([f(g) for g in B]) for f in (lambda g: g['R25'], lambda g: g['R5'], lambda g: g['pts'][0]['M_gas'], lambda g: g['g5'], lambda g: g['M5'])]
    Mt = 1.4 * M5 / 6.41 / 1e12; Rb = 2000 * (Mt / 144.0) ** (1 / 3); m = np.array([g25, g5]) * (1 + fst) / 1e12; s = np.log(m[1] / m[0]) / np.log(R5 / R25)
    x = np.linspace(0, 2000, 16001); x[0] = 1e-9; r = x * Rb / 2000; y = m[0] * (r / R25) ** s; w = r > R5
    y[w] = np.exp(np.interp(np.log(r[w]), np.log([R5, Rb]), np.log([m[1], Mt]))); return np.minimum(y / Mt, 1), Mt, np.array([R25, R5]), m, Rb
V = {'vote': {}, 'nopush': dict(push=0)}
fn = lambda v, b, fst, f, e: os.path.join(EXT, f'grp_{v}_{b}_{fst:g}_{f}_{e}.npz')
def one(c):
    v, b, fst, f, e = c
    if os.path.exists(fn(*c)): return
    t, Mt, R, m, Rb = body(b, fst); o = cluster('XCOP', f, 2. if v == 'vote' else 0., .35, e, n=20000, no=4000, eta=.05, table=t, Mt=Mt, R=R, z=.03, sc=SET['own'](f), **V[v])
    np.savez(fn(*c), K=o[0], b=o[1], mb=o[2], S=o[5], eng=call.eng); print(c, flush=True)
def law(y): return .5 * (y + np.sqrt(y * y + 4 * y))
if __name__ == '__main__':
    os.nice(5); T = [(v, b, s, f, e) for v in V for e in (.4, .25, .6) for f in A0 for b in range(3) for s in (0., 1.)]
    with Pool(int(sys.argv[1])) as p:
        for _ in p.imap_unordered(one, T, 1): pass
    out = open('groups.out', 'w')
    def say(x): print(x); out.write(x + '\n')
    for b in range(3): t, Mt, R, m, Rb = body(b, 0.); say(f'body {b}: M_t {Mt:.2f}e12, edge {Rb:.0f} kpc, R2500 {R[0]:.0f}, R500 {R[1]:.0f}, gas there {m[0]:.2f}, {m[1]:.2f}e12')
    for f in A0:
        a = A0[f]; q = {}
        for s in (0., 1.): q[s] = np.mean([np.log10(p['M_obs'] / (law((g := G * p['M_gas'] * (1 + s) / 1e12 / p['r_kpc'] ** 2 / a)) * a * p['r_kpc'] ** 2 / G * 1e12)) for x in GR for p in x['pts']])
        say(f'\n{f}: the law alone {q[1.]:+.3f} (stars = gas) to {q[0.]:+.3f} (no stars)')
        for v in V:
            for e in (.4, .25, .6):
                r, tx = {}, []
                for s in (0., 1.):
                    if not all(os.path.exists(fn(v, b, s, f, e)) for b in range(3)): break
                    d = []
                    for b in range(3):
                        o = np.load(fn(v, b, s, f, e)); up = np.log10(((o['K'] + o['b']) / law(o['b'])).mean(0)); tx.append(f'body {b} stars {s:g}: {up[0]:+.3f} {up[1]:+.3f}, s {o["S"].mean(0)[0]:.0f} {o["S"].mean(0)[1]:.0f}, joined {o["mb"][-1] / body(b, s)[1]:.2f}' + (f', free inside {o["eng"][:, 11].mean():.0f} kpc, calm share inside 300 kpc {o["eng"][:, 5].mean():.2f}' if v == 'vote' else ''))
                        for x in BINS[b]:
                            for i, p in enumerate(x['pts']): d.append(np.log10(p['M_obs'] / (law(G * p['M_gas'] * (1 + s) / 1e12 / p['r_kpc'] ** 2 / a) * a * p['r_kpc'] ** 2 / G * 1e12)) - up[i])
                    r[s] = (np.mean(d), np.mean(d[0::2]), np.mean(d[1::2]), np.mean(d[:28]), np.mean(d[28:]))
                if len(r) < 2: continue
                lo, hi = sorted((r[0.][0], r[1.][0])); w = 'GROUPS AGREE' if lo <= .1 and hi >= -.1 else 'GROUPS MISS, ' + ('too light' if lo > .1 else 'too heavy')
                say(f'{f} {v} e {e}: bracket {r[1.][0]:+.3f} (stars = gas) to {r[0.][0]:+.3f} (no stars): {w} | at R2500 alone {r[1.][1]:+.3f} to {r[0.][1]:+.3f}; at R500 alone {r[1.][2]:+.3f} to {r[0.][2]:+.3f}; the 14 lighter groups {r[1.][3]:+.3f} to {r[0.][3]:+.3f}, the 6 heavier {r[1.][4]:+.3f} to {r[0.][4]:+.3f}'); say('      lift over the law, dex, at R2500 and R500; s km/s: ' + ' | '.join(tx))
