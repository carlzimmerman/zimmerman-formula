"""OPR8: the push on a pair of galaxies with halos soft where held (criteria sections 3 and 4). push(d, b1, b2, Q1, Q2, m6_1, m6_2, a0, mu, th, fix, mode) in Msun, to be taken from M_1 + M_2 as MGP1 does. d kpc, b baryons, Q light's extra mass inside d, m6 rule 6's halo over b.
mode: 'one' = MGP1's own push (one stiffness); 'soft' = this lane; 'none' / 'full' = overlapping pairs get no push / the push without decay; 'held' = only held charge pushes; 'inf' = halos by rule 6, links only where the halos touch."""
import os, numpy as np; SC = os.environ["OPR8_SCRATCH"]; G = 4.30091727e-6; _Z = np.load(SC + "/amp.npz"); QG = np.array([5e-4, 2e-3, 8e-3, .03, .1, .3, .6]); DG = np.array([.1, .2, .3, .45, .65, .9, 1.4, 2., 3., 5.]); _T = {}
def two(t):
    if t not in _T:
        z = np.load(f"{SC}/two_{t:g}.npz")["C"]; C = z[..., 0].copy(); C[~(abs(z[..., 1] / z[..., 0] - 1) < .05)] = np.nan; E = np.isnan(C)       # check (c): cells whose two forces differ by 5 per cent or more do not count
        for i in range(1, len(QG)): C[i, -1] = C[i - 1, -1] if np.isnan(C[i, -1]) else C[i, -1]
        for i in range(len(QG)):                                                             # a cell with more charge than fits takes the value of the next larger distance
            for j in range(len(DG) - 2, -1, -1):
                if np.isnan(C[i, j]): C[i, j] = C[i, j + 1]
        assert np.all(np.isfinite(C)); _T[t] = np.log(C), E
    return _T[t]
def bil(q, x, t):
    C, E = two(t); lq, lx = np.log(QG), np.log(DG); a = np.clip(np.interp(np.log(q), lq, np.arange(len(lq))), 0, len(lq) - 1 - 1e-9); b = np.clip(np.interp(np.log(x), lx, np.arange(len(lx))), 0, len(lx) - 1 - 1e-9); i, j = a.astype(int), b.astype(int); u, v = a - i, b - j; return np.exp((1 - u) * ((1 - v) * C[i, j] + v * C[i, j + 1]) + u * ((1 - v) * C[i + 1, j] + v * C[i + 1, j + 1])), E[i + (u > .5), j + (v > .5)]
amp = lambda q, t: np.exp(np.interp(np.log(q), _Z[f"lq{t:g}"], _Z[f"la{t:g}"]))
def mterm(b, t, foot, mu): return np.interp(np.log10(b), _Z["lb"], _Z[f"halo{t:g}_{foot}_{mu:g}"][:, 1])
def push(d, b1, b2, Q1, Q2, m1, m2, mt1, mt2, a0, mu, t, fix, mode, info=False):
    if fix is None:
        h1, h2 = np.minimum(m1, d * np.sqrt(a0 / (G * np.maximum(Q2, 1e6)))), np.minimum(m2, d * np.sqrt(a0 / (G * np.maximum(Q1, 1e6))))
        if mode not in ("one", "inf"): h1, h2 = np.minimum(h1, mt1), np.minimum(h2, mt2)
    else: h1 = h2 = np.full(len(d), float(fix))
    x = mu / 1e3 * d
    if mode == "one": return (1 + x) * np.exp(-x) * (Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1))
    q1, q2 = h1 * b1, h2 * b2; R = np.sqrt(G / a0) * (np.sqrt(q1 * (1 + h1)) + np.sqrt(q2 * (1 + h2))); ov = d < R
    if mode == "inf": return np.where(ov, Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1), 0.)
    k = G * (mu / 1e3) ** 2 / a0; q1_, q2_ = np.maximum(q1, 1e6), np.maximum(q2, 1e6); a1, a2 = amp(k * q1_, t), amp(k * q2_, t); C, E = bil(k * np.sqrt(q1_ * q2_), np.maximum(x, 1e-3), t); H = (1 + x) * np.exp(-x) * C
    s = lambda q, Q, a: (np.minimum(q, Q) * a) if mode == "held" else np.minimum(q, Q) * a + np.maximum(Q - q, 0)
    p = H * (a1 * h1 / (1 + h1) * s(q2, Q2, a2) + a2 * h2 / (1 + h2) * s(q1, Q1, a1))
    if mode == "none": p = np.where(ov, 0., p)
    if mode == "full": p = np.where(ov, Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1), p)
    return (p, ov, E, p / np.maximum((1 + x) * np.exp(-x) * (Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1)), 1e-30), h1, h2) if info else p
