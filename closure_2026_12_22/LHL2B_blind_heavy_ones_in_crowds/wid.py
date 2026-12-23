"""LHL2B: widths from histograms of |dv| (20 km/s bins): a bell curve plus a flat share, maximum likelihood; optional two bells.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import numpy as np; from scipy.special import erf
DB = 20.; SG = np.exp(np.linspace(np.log(50), np.log(1500), 171)); FG = np.r_[0, np.exp(np.linspace(np.log(.002), np.log(.98), 80))]; _T = {}
def table(W, w2):
    k = (W, w2)
    if k not in _T:
        e = np.arange(0, W + 1, DB); g = lambda s: np.diff(erf(e / (s[:, None] * 2 ** .5))) / erf(W / (s * 2 ** .5))[:, None]; b = g(SG) if w2 is None else (1 - w2[0]) * g(SG) + w2[0] * g(SG * w2[1])
        _T[k] = np.log(np.maximum((1 - FG[None, :, None]) * b[:, None, :] + FG[None, :, None] / (len(e) - 1), 1e-60))
    return _T[k]
def fit(H, W=2000., w2=None):
    """H (..., bins) -> ln width, flat share. Grid, then parabolas in ln s after a parabola in the share"""
    sh = H.shape[:-1]; H = H.reshape(-1, H.shape[-1])[:, :int(W / DB)].astype(float); T = table(W, w2); nS, nF, nB = T.shape; ls = np.log(SG); o1 = np.zeros(len(H)); o2 = np.zeros(len(H))
    for a in range(0, len(H), 500):
        L = np.einsum("hb,xb->hx", H[a:a + 500], T.reshape(-1, nB), optimize=True).reshape(-1, nS, nF); r = np.arange(len(L))[:, None]; S = np.arange(nS)[None]; j = L.argmax(2); jj = np.clip(j, 1, nF - 2); y0, y1, y2 = L[r, S, jj - 1], L[r, S, jj], L[r, S, jj + 1]; x0, x1, x2 = FG[jj - 1], FG[jj], FG[jj + 1]
        d1, d2 = (y1 - y0) / (x1 - x0), (y2 - y1) / (x2 - x1); cu = (d2 - d1) / (x2 - x0); ok = cu < 0; xm = np.where(ok, .5 * (x0 + x1) - d1 / (2 * np.where(ok, cu, -1)), FG[j]); xm = np.clip(xm, np.where(j == 0, 0, x0), x2); pk = y0 + d1 * (xm - x0) + cu * (xm - x0) * (xm - x1); pk = np.where(ok, np.maximum(pk, L[r, S, j]), L[r, S, j])
        i = np.clip(pk.argmax(1), 1, nS - 2); q = np.arange(len(L)); a0, a1, a2 = pk[q, i - 1], pk[q, i], pk[q, i + 1]; den = a0 - 2 * a1 + a2; o1[a:a + 500] = ls[i] + np.clip(np.where(den < 0, .5 * (a0 - a2) / np.where(den < 0, den, -1), 0), -1, 1) * (ls[1] - ls[0]); o2[a:a + 500] = xm[q, i]
    return o1.reshape(sh), o2.reshape(sh)
