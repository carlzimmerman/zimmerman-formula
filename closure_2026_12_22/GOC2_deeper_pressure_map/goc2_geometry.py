#!/usr/bin/env python3
"""GOC2 checks of the machinery that need no cluster: pixel positions against healpy, smoothing against a plain two-dimensional one, and the filtered model pictures against a second route
(profile planted on whole rings at healpy's positions, filtered by a plain FFT of the ring, averaged in the same annuli).   python3 goc2_geometry.py -> goc2_geometry.out (about 15 s)"""
from goc2_lib import *; import healpy as hp; from scipy import fft
OUT = []; P = lambda s: (OUT.append(s), print(s, flush=True))
if __name__ == "__main__":
    F = Field(); R = np.load(os.path.join(WORK, "rings.npz"))["ring"]; rs = np.random.default_rng(4); i = rs.integers(0, len(F.dec), 4000); j = (rs.random(4000) * F.len[i]).astype(int); w = 0.0; dy = 0.0
    for a, b in zip(i, j):
        p0, n, z, a0 = X2.ring(int(R[a])); f = F.phi0[a] + F.dphi[a] * b; k = int(round((f - a0) / (2 * math.pi / n))) % n; v = hp.pix2vec(X2.NS, p0 + k); u = (F.cd[a] * math.cos(f), F.cd[a] * math.sin(f), F.sd[a]); w = max(w, math.degrees(2 * math.asin(min(1, math.dist(u, v) / 2))) * 60)
    P(f"1. Pixel positions, 4,000 at random, against healpy: largest difference {w:.1e} arcmin = {w / .43:.1e} pixel: {'PASS' if w / .43 < .01 else 'FAIL'}")
    pr = shells3d(2.6); sg = .09; h = .02; g = np.arange(-6.5, 6.5 + h / 2, h); rr = np.hypot(*np.meshgrid(g, g)); k = fft.fftfreq(len(g), h) * 2 * math.pi; e = []
    for q in range(6): im = np.interp(rr, XG, pr[:, q]); s2 = fft.ifft2(fft.fft2(im) * np.exp(-.5 * sg ** 2 * (k[:, None] ** 2 + k[None, :] ** 2))).real; m = len(g) // 2; row_ = s2[m, m:m + 250]; mine = np.interp(np.arange(250) * h, FG, smooth(pr, sg)[:, q]); e.append(abs(row_ - mine).max() / mine.max())
    P(f"2. Smoothing against a plain two-dimensional one (sigma 0.09 R500), largest difference over the peak, shells 1 to 6: {' '.join(f'{x:.1e}' for x in e)}: {'PASS' if max(e) < .01 else 'FAIL'}"); worst = 0
    for ra, de, th in ((20.3, -55.2, 7.0), (-31.1, -66.4, 4.0), (5.5, -46.0, 10.0)):
        sp = smooth(pr, SB2 / th); o = look(F, ra, de, th, prof=sp, noy=True)[4]; c = hp.ang2vec(math.radians(90 - de), math.radians(ra % 360)); S = np.zeros((2, NB, sp.shape[1])); N = np.zeros(NB)
        for a in np.where(abs(F.dec - de) < 8 * th / 60 + .02)[0]:
            p0, n, z, a0 = X2.ring(int(R[a])); v = np.array(hp.pix2vec(X2.NS, p0 + np.arange(n))); d = 2 * np.degrees(np.arcsin(np.clip(np.linalg.norm(v.T - c, axis=1) / 2, 0, 1))) * 60 / th; Y = prof_at(sp, d); Y[d > 12] = 0; G = np.fft.rfftfreq(n, 1 / n); ft = fft.rfft(Y, axis=0); k = np.searchsorted(XE, d, side="right") - 1; g = d < 8; N += np.bincount(k[g], minlength=NB)[:NB]
            for q, cut in enumerate(((230., 290.), (300., 360.))): Yf = fft.irfft(ft * np.interp(G, np.arange(MM + 1), highpass(*cut))[:, None], n, axis=0); np.add.at(S[q], k[g], Yf[g])
        S /= N[None, :, None]; worst = max(worst, (abs(S - o) / o.max(1, keepdims=True)).max())
    P(f"3. Filtered model pictures against the second route, three places, both filters, eight shells: largest difference over the peak {worst:.1e}: {'PASS' if worst < .01 else 'FAIL'}")
    # what the filter leaves of each shell
    sp = smooth(pr, SB2 / 7.0); o = look(F, 20.3, -55.2, 7.0, prof=sp, noy=True)[4][0]; f = lambda a, b: np.linspace(a, b, 30); raw = np.array([[np.average(np.interp(f(a, b), FG, sp[:, q]), weights=f(a, b)) for q in range(8)] for a, b in zip(XE[:-1], XE[1:])]); P("4. What the filter leaves, theta500 7 arcmin, ring means x 1000 per full share (before | after), rings from 0 to 8 R500")
    for nme, q in (("0-.3", [0, 1]), (".3-1", [2]), ("1-2", [3, 4]), ("2-4", [5, 6])): P(f"   shell {nme:5s} " + " ".join(f"{1e3 * x:5.0f}" for x in raw[:, q].sum(1)) + "\n             | " + " ".join(f"{1e3 * x:5.0f}" for x in o[:, q].sum(1)))
    open(os.path.join(HERE, "goc2_geometry.out"), "w").write("\n".join(OUT) + "\n")
