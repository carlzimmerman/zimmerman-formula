"""RLH1, a look added after A1: is the cloud's measured size on the VLA map that of the law or that of a halo?
Measured (arXiv:2612.06403): beam 61.2 x 45.3 arcsec, map noise 4.06e18 per cm^2, peak 5.1 sigma, area above 3.5 sigma = 0.83 beam areas (a point source would give 0.38).
Each model is put through the beam, given noise with the beam's shape 3000 times and measured the same way. Usage: python3 -I rlh1_size.py"""
import sys, os, math, json
L = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); sys.argv = ["x"]; exec(src)
from scipy.ndimage import label
rng = np.random.default_rng(20261222); PX, NP, NS = 6., 64, 3000; ax = (np.arange(NP) - NP // 2) * PX; XX, YY = np.meshgrid(ax, ax); pa = math.radians(-13); u, v = XX * math.sin(pa) + YY * math.cos(pa), XX * math.cos(pa) - YY * math.sin(pa); LN2 = 4 * math.log(2)
B = np.exp(-LN2 * (u ** 2 / 61.2 ** 2 + v ** 2 / 45.3 ** 2)); FB = np.fft.rfft2(np.fft.ifftshift(B / B.sum())); AB = math.pi * 61.2 * 45.3 / LN2; RS = 4.06e18; near = np.hypot(XX, YY) <= 60
W_ = np.fft.irfft2(np.fft.rfft2(rng.standard_normal((NS, NP, NP))) * FB, s=(NP, NP)); W_ /= W_.std(); ST = np.zeros((3, 3, 3)); ST[1] = [[0, 1, 0], [1, 1, 1], [0, 1, 0]]; ID = np.arange(NS)
def look(sky):                                                                                          # peak and area above 3.5 sigma of the patch that holds the peak, 3000 times
    S = sky / RS + W_; q = np.where(near, S, -9).reshape(NS, -1); k = q.argmax(1); pk = q[ID, k]; ok = pk > 3.5; lab, _ = label(S[ok] > 3.5, ST); f = lab.reshape(lab.shape[0], -1); a = np.zeros(NS); a[ok] = (f == f[np.arange(len(f)), k[ok]][:, None]).sum(1) * PX * PX / AB; return pk, a
def sky(c, D):
    sg = c.W / 2.355; w = math.erf(17 / math.sqrt(2) / sg); t = np.hypot(XX, YY) / 60 * AM(D); return np.fft.irfft2(np.fft.rfft2(np.interp(t, RR, c.N, right=0)) * FB, s=(NP, NP)) * w
def like(pk, a): return float(np.mean(np.exp(-.5 * ((pk - 5.1) / .25) ** 2 - .5 * ((a - .83) / .12) ** 2)) / (2 * math.pi * .25 * .12))
eta = share("HM01", "A")[0]; pt = np.zeros((NP, NP)); pt[NP // 2, NP // 2] = 1; q = np.fft.irfft2(np.fft.rfft2(pt) * FB, s=(NP, NP)); q = q / q.max() * 5.1; print(f"known answer: a point source at 5.1 sigma without noise covers {(q > 3.5).sum() * PX * PX / AB:.2f} beam areas (paper 0.38)")
DS = np.array([2.6, 3.0, 3.4, 3.8, 4.2, 4.6, 5.0]); R = {}
def rest(c, D): return ((c.seen(WF, D) - 3.52e18) / .43e18) ** 2 + ((c.mass(5 * D / 3.6) / (2.36e5 * D * D) - .160) / .015) ** 2 + ((c.W - 30.7) / 2.7) ** 2 + ((D - 3.6) / .7) ** 2
def fit(cl, tag, npar):
    z = sorted(((rest(c, D), i, D) for i, c in enumerate(cl) for D in DS)); out = []
    for r_, i, D in z:
        if r_ > z[0][0] + 9 or len(out) >= 45: break
        pk, a = look(sky(cl[i], D)); p = like(pk, a); s = abs(pk - 5.1) < .4; out.append((r_ - 2 * math.log(max(p, 1e-6)), r_, p, i, D, float(np.mean(pk >= 5.1)), float(np.median(a[s])) if s.sum() > 10 else float("nan"), float(np.mean(a[s] <= .83)) if s.sum() > 10 else float("nan"), float(np.median(pk))))
    b = min(out); R[tag] = b; print(f"{tag:26s} -2lnL {b[0]:6.2f} (other data {b[1]:.2f}, map density {b[2]:.3f}), D {b[4]}: usual peak {b[8]:.1f} sigma, a peak of 5.1 or more in {b[5]:.2f} of maps; given such a peak, usual area {b[6]:.2f}, {b[7]:.2f} of maps are as small as 0.83"); return b
n0 = np.geomspace(2.5e-3, 1.6e-2, 16)
for ft, a0 in A0.items(): r, Y, M = solve(n0, a0); cl = [Cloud(r, Y[:, k], eta) for k in range(len(n0))]; b = fit(cl, f"law {ft}", 1); print(f"{'':26s} n0 {n0[b[3]]:.3g}, true patch {cl[b[3]].fw:.2f} kpc = {cl[b[3]].fw / b[4] / 1e3 * 206265:.0f} arcsec")
KEEP = CS2; CS2 = KEEP / .72
for cc in (3., 4.8, 7.6, 10., 13., 19.):
    def ms(m): r, y, _ = nfw(10 ** m, cc); return Cloud(r, y, eta)
    def edge(w, lo=8.8, hi=11.4):
        for _ in range(16): m = (lo + hi) / 2; lo, hi = (m, hi) if ms(m).M < w else (lo, m)
        return (lo + hi) / 2
    lm = np.linspace(edge(1.2e5), edge(2.5e6), 14); cl = [ms(m) for m in lm]; b = fit(cl, f"halo, concentration {cc}", 2); print(f"{'':26s} {10 ** lm[b[3]]:.3g} Msun, true patch {cl[b[3]].fw:.2f} kpc = {cl[b[3]].fw / b[4] / 1e3 * 206265:.0f} arcsec; pull of the cosmic concentration adds {(math.log10(cc / 13) / .16) ** 2:.1f}")
json.dump(R, open(os.path.join(L, "rlh1_size.json"), "w"), indent=1, default=float)
