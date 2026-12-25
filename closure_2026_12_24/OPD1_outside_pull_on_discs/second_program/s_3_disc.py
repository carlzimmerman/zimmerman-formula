"""A made-up disc for each real one: line width with and without an outside pull, on a ladder of pulls."""
from s_1_tools import *
from scipy.special import i0e, i1e, k0e, k1e
import time; t0 = time.time(); d, M, F = sur.load(); G = 4.30091e-6; KP = rfs.T3.KMS2KPC
LAD = np.r_[0, np.geomspace(3e-4, 4, 15)]; NR, NP = 36, 60; NB, DV = 640, 2.; phi = (np.arange(NP) + .5) * np.pi / 2 / NP; cp = np.cos(phi)
def v2disc(M0, R, Rd): y = R / 2 / Rd; return 2 * G * M0 / Rd * y * y * (i0e(y) * k0e(y) - i1e(y) * k1e(y))
def widths(q, Dcol='Dm'):
    sh = 2 * np.log10(q[Dcol].values / q.D.values); ms, mhi = 10 ** (q.lms.values + sh), 10 ** (q.lmhi.values + sh); edge = 10 ** (.506 * np.log10(mhi) - 3.293) / 2
    Rd = np.clip(q.d26.values / 2 / 60 * np.pi / 180 * q[Dcol].values * 1e3 / 3.5, .2, None); Rg = edge / 2.4           # stars: 3.5 scale lengths to the edge at 26 mag; gas: 1 Msun/pc^2 at its edge
    x = (np.arange(NR) + .5) / NR * 1.5; R = edge[:, None] * x; v2 = v2disc(ms[:, None], R, Rd[:, None]) + v2disc(1.33 * mhi[:, None], R, Rg[:, None])
    z = np.maximum(v2 / R / (A12 * KP), 1e-6); W = x * np.exp(-2.4 * x); W /= W.sum(); si = np.sin(np.radians(q.inc.values)); f = np.fft.rfftfreq(2 * NB, DV); ker = np.exp(-2 * (np.pi * f * 9.) ** 2); out = np.empty((2, len(q), len(LAD)))
    for a, e in enumerate(LAD):
        U = np.sqrt(v2 * nu(z, e)) * si[:, None]; b = np.abs(U[:, :, None] * cp) / DV; i = np.minimum(b.astype(int), NB - 2); g = b - i; row = np.arange(len(q))[:, None, None] * (NB + 1); wt = np.broadcast_to(W[None, :, None], b.shape)
        h = (np.bincount((row + i).ravel(), (wt * (1 - g)).ravel(), len(q) * (NB + 1)) + np.bincount((row + i + 1).ravel(), (wt * g).ravel(), len(q) * (NB + 1))).reshape(len(q), NB + 1); full = np.zeros((len(q), 2 * NB)); full[:, :NB] = h[:, :NB]; full[:, 0] *= 2; full[:, -1:NB:-1] = h[:, 1:NB]
        s = np.fft.irfft(np.fft.rfft(full, axis=1) * ker, axis=1)[:, :NB]; top = s.max(1)
        for c, lev in enumerate((.2, .5)):
            t = lev * top[:, None]; j = NB - 1 - np.argmax((s >= t)[:, ::-1], 1); r = np.arange(len(q)); out[c, r, a] = 2 * DV * (j + (s[r, j] - t[:, 0]) / (s[r, j] - s[r, np.minimum(j + 1, NB - 1)]))
    ze = np.maximum((v2disc(ms, edge / 2, Rd) + v2disc(1.33 * mhi, edge / 2, Rg)) / (edge / 2) / (A12 * KP), 1e-6)
    zo = (v2disc(ms, edge, Rd) + v2disc(1.33 * mhi, edge, Rg)) / edge / (A12 * KP); return out, ze, zo
if __name__ == '__main__':
    print('checks of the rule: no pull %.6f; tiny z, e = 0.1: %.4f against %.4f' % (nu(.3, 0.) / (.5 + np.sqrt(.25 + 1 / .3)), nu(1e-7, .1), 1.1 / .1 / (1 + 1 / 1.1)))
    P = [widths(d.iloc[a:a + 400]) for a in range(0, len(d), 400)]; out = np.concatenate([p[0] for p in P], 1); ze, zo = (np.concatenate([p[k] for p in P]) for k in (1, 2))
    dw = np.log10(out / out[:, :, :1]); np.savez(os.path.join(EXT, 'disc.npz'), lad=LAD, dw=dw.astype(np.float32), zhalf=ze, zedge=zo)
    lr = np.log10(d.W20.values / out[0, :, 0]); print('made-up W20 against the real width: middle of log real / made-up %+.3f, spread %.3f (no slope on pull made)' % (np.median(lr), 1.4826 * np.median(np.abs(lr - np.median(lr)))))
    print('own ordinary pull at half the gas edge, middle %.3f a0, at the edge %.3f' % (np.median(ze), np.median(zo)))
    for e in (.02, .05, .1, .3): k = np.argmin(np.abs(LAD - e)); print('pull %.3f a0: log W20 changes by %+.4f in the middle, %+.4f to %+.4f for eight in ten' % (LAD[k], np.median(dw[0, :, k]), *np.percentile(dw[0, :, k], [10, 90])))
    print('seconds %.0f' % (time.time() - t0))
