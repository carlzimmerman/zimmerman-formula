"""GFL2B: the push's field equation on a cube of nodes, my own solver.
Wanted: h = a0 E(|D|) D/|D|, h without curl, div D = div D0 (D = 4 pi G P / a0, D0 the calm charge's plain pull turned round, over a0).
So D = D0 + Q with Q free of divergence, and h a gradient. Two rules that are each easy alone: at every node D and h hang together by E;
in waves, h has only its along part and Q only its across part. The program goes to and fro between them (Douglas and Rachford's way):
  one side:   given w, find D and E with D + lam E(D) = |w|  (a closed form)
  other side: given r = D - lam h, take D' = D0 + the across part of (r - D0)
  w moves by D' - D until the two agree. lam sets the pace, not the answer; it goes round a few values, large ones for strong pulls and small ones for the limp zone just over the threshold."""
import numpy as np, mlx.core as mx
EPSP = .003
def Epush(D, D0, e=EPSP, xp=np):
    """E of FTC2 section 3: 0 below D0; max(D0, E/(1+E)) + e E = D above"""
    y = D0 / (1 - D0) if D0 < 1 else 1e30
    E = xp.maximum(D - D0, 0) / e; B = 1 + e - D; s = xp.sqrt(B * B + 4 * e * D)
    E2 = xp.where(B > 0, 2 * D / (xp.abs(B) + s), (s - B) / (2 * e)); return xp.where(E > y, E2, E)
class Waves:
    def __init__(s, N):
        s.N = N; k = 2 * np.pi * np.fft.fftfreq(N); k[N // 2] = 0; kr = 2 * np.pi * np.fft.rfftfreq(N); kr[-1] = 0
        s.k = [mx.array(q.astype(np.float32)) for q in (k[:, None, None], k[None, :, None], kr[None, None, :])]; k2 = k[:, None, None] ** 2 + k[None, :, None] ** 2 + kr[None, None, :] ** 2
        s.i2 = mx.array(np.where(k2 > 0, 1 / np.where(k2 > 0, k2, 1), 0).astype(np.float32))
    def along(s, a):
        """the gradient part of a (list of three arrays)"""
        f = [mx.fft.rfftn(q) for q in a]; t = (s.k[0] * f[0] + s.k[1] * f[1] + s.k[2] * f[2]) * s.i2; return [mx.fft.irfftn(k * t, s=(s.N,) * 3, axes=(0, 1, 2)) for k in s.k]
_W = {}
def solve(D0v, thr, w=None, lams=(.2, .05, .0125), rel=1.6, nmax=400, tol=1e-4, every=15):
    """D0v: three arrays N^3, plain pull turned round over a0; thr: the threshold. Returns h/a0 (three arrays), (D, h) to begin from the next time, rounds, last change over the size of h"""
    N = D0v[0].shape[0]; W = _W.setdefault(N, Waves(N)); lam = lams[0]; last = None; err = 1.; j = 0
    w = [a + 0 for a in D0v] if w is None else [a + lam * b for a, b in zip(*w)]
    def split(w, lam): r = mx.sqrt(w[0] ** 2 + w[1] ** 2 + w[2] ** 2) + 1e-12; E = Epush(r, thr, EPSP + lam, mx) / r; return [E * a for a in w]
    for n in range(1, nmax + 1):
        h = split(w, lam); g = W.along([a - 2 * lam * b - d for a, b, d in zip(w, h, D0v)])
        w = [a - rel * (lam * b + q) for a, b, q in zip(w, h, g)]         # D' - D = (r - along(r - D0)) - (w - lam h), r = w - 2 lam h
        mx.eval(w)
        if n % every == 0:
            h = split(w, lam); D = [a - lam * b for a, b in zip(w, h)]; j += 1; lam = lams[j % len(lams)]; w = [a + lam * b for a, b in zip(D, h)]
            if j % len(lams) == 0:
                if last is not None: err = float(mx.sqrt(sum(mx.sum((a - b) ** 2) for a, b in zip(h, last)) / (sum(mx.sum(a * a) for a in h) + 1e-20)))
                last = h
                if err < tol: break
    h = split(w, lam); D = [a - lam * b for a, b in zip(w, h)]; h = W.along(h); mx.eval(h, D); return h, (D, h), n, err
