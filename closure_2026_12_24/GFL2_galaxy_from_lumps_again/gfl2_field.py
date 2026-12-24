"""GFL2: the push on calm charge from the action's own field equation, on a grid, in place of the stand-in that is exact for round bodies only.
In units of a0. The push p is a gradient, p = -E(|D|) D/|D|, and div D = div g, where g is the calm charge's own pull less that of the mean. So D = g + C with div C = 0,
and D makes the integral of W(|D|), W' = E, least among all such fields (W is convex). Solved by splitting: q = D pointwise, C by projection in Fourier space, lam the multiplier,
which is a pure gradient at every round and becomes p. E is TCL2's: nothing up to the limit D0, then max(D0, E/(1+E)) + eta E = D.
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
import math, numpy as np, mlx.core as mx
def yes(s, D0, eta, b):
    """|q| and E(|q|) with |q| + E(|q|)/b = s"""
    k = eta + 1 / b; B = 1 + k - s; E3 = (-B + mx.sqrt(B * B + 4 * k * s)) / (2 * k); E2 = (s - D0) / k                 # on the smooth branch; on the ramp at the limit D = D0 + eta E
    E = mx.where(E3 / (1 + E3) < D0, E2, E3); E = mx.where(s <= D0, 0. * s, E); return s - E / b, E
class Grid:
    def __init__(s, n, side):
        s.n, s.L = n, side; k = 2 * math.pi * np.fft.fftfreq(n, side / n); kz = 2 * math.pi * np.fft.rfftfreq(n, side / n); k = np.where(np.abs(k) > math.pi * n / side * .9999, 0., k); kz = np.where(np.abs(kz) > math.pi * n / side * .9999, 0., kz); K = np.stack(np.meshgrid(k, k, kz, indexing="ij"), 0).astype(np.float32); s.K = mx.array(K); k2 = (K ** 2).sum(0); s.k2 = mx.array(np.where(k2 > 0, 1 / np.maximum(k2, 1e-30), 0.).astype(np.float32)); u = (np.arange(n) + .5) * side / n - side / 2; s.u = u; s.nodes = np.stack(np.meshgrid(u, u, u, indexing="ij"), -1).reshape(-1, 3)
    def grad(s, f):
        """the gradient part of a field, shape (3, n, n, n); an even part belongs to the rest"""
        h = mx.fft.rfftn(f, axes=(1, 2, 3)); d = (s.K * h).sum(0) * s.k2; return mx.fft.irfftn(s.K * d, s=(s.n,) * 3, axes=(1, 2, 3))
def solve(gr, g, D0, eta=.003, b=2., rounds=200, tol=0., C=None, lam=None, each=0):
    """g: (3, n, n, n) in units of a0. Returns the push p, the stand-in's push, C, lam, and the last change of the push over its size (root mean square)"""
    g = mx.array(np.asarray(g, np.float32)) if not isinstance(g, mx.array) else g; C = 0. * g if C is None else C; size = lambda f: mx.sqrt((f * f).sum()); q1 = mx.sqrt((g * g).sum(0)) + 1e-12; _, E = yes(q1, D0, eta, 1e9); alg = -(E / q1) * g; lam = gr.grad(alg) if lam is None else lam; ch = []
    for r in range(rounds):
        s = g + C - lam / b; a = mx.sqrt((s * s).sum(0)) + 1e-12; q, _ = yes(a, D0, eta, b); q = (q / a) * s; y = q - g + lam / b; gy = gr.grad(y); C = y - gy; new = b * gy; e = size(new - lam) / (size(new) + 1e-12); lam = new; mx.eval(C, lam, e)
        if each and (r + 1) % each == 0: ch.append(float(e))
        if tol and float(e) < tol: break
    return lam, alg, C, float(e), r + 1, ch
def cloud(gr, f, x):
    """a field of the grid (numpy, (3, n, n, n)) at places x, straight between nodes; nothing outside"""
    h = gr.L / gr.n; y = (np.asarray(x) - gr.u[0]) / h; i = np.floor(y).astype(int); ok = ((i >= 0) & (i < gr.n - 1)).all(1); out = np.zeros((len(y), 3)); i, w = i[ok], (y - i)[ok]; r = np.zeros((len(i), 3))
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): W = np.where(a, w[:, 0], 1 - w[:, 0]) * np.where(b, w[:, 1], 1 - w[:, 1]) * np.where(c, w[:, 2], 1 - w[:, 2]); r += W[:, None] * f[:, i[:, 0] + a, i[:, 1] + b, i[:, 2] + c].T
    out[ok] = r; return out
