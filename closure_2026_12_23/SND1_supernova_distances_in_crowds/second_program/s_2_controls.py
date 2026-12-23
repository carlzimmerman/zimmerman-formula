"""Controls. The misses are dealt out again; no real slope is printed."""
from s_lib import *
s = load(); L = s.dropna(subset=['rL']).reset_index(drop=True); g = np.random.default_rng(11); S = 2000
def ctrl(name, q, cols, plant):
    A0, c0, m = one(q, []); e = q.e.values; z = m/e; A = np.c_[base(q.d), q[cols].values]
    P = np.argsort(g.random((S, len(q))), 1)
    r = z[P]*e+(q[cols].values@np.array(plant, float))[None]
    c = np.concatenate([fit(np.broadcast_to(A, (250,)+A.shape), r[i:i+250], np.broadcast_to(e, (250, len(q)))) for i in range(0, S, 250)])[:, 3:]
    ok = all(abs(c.mean(0)-plant) < 4*c.std(0)/S**.5+.02*abs(np.array(plant)))
    print(f'{name:34s} N={len(q)} '+'  '.join(f'{k}: planted {p:+.3f} back {a:+.4f} spread {b:.4f}' for k, p, a, b in zip(cols, plant, c.mean(0), c.std(0))), 'PASS' if ok else 'FAIL', flush=True)
ctrl('beta alone, nothing planted', L, ['rL'], [0]); ctrl('beta alone, 1 planted', L, ['rL'], [1])
ctrl('t alone, nothing planted', s, ['y'], [0]); ctrl('t alone, -0.04 planted', s, ['y'], [-.04])
for p in ([0, 0], [1, 0], [0, -.04], [1, -.04]): ctrl('joint', L, ['rL', 'y'], p)
ctrl('r2 alone, nothing planted', s, ['r2'], [0]); ctrl('r2 alone, 1 planted', s, ['r2'], [1])
ctrl('r_L and r2 together', L, ['rL', 'r2'], [1, 0]); ctrl('r_L and r2 together', L, ['rL', 'r2'], [0, 1])
