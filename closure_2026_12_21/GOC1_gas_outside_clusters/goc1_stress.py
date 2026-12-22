#!/usr/bin/env python3
"""GOC1, post hoc: how far can effects the fit leaves out move the shares? Mock pressure profiles with a known answer and no noise, light bin.   python3 goc1_stress.py -> goc1_stress.out (10 s)"""
import sys; sys.argv = ["x"]
from goc1 import *
S = stack("real", "light"); c5 = c500(S.M, S.z); rng = np.random.default_rng(21); Bt = np.array([S.mean(rng.integers(len(S.w), size=len(S.w))) for _ in range(1000)]); Ci = np.linalg.inv(np.cov(Bt.T)); X = S.design(c5=c5); w = S.w / S.w.sum(); W = on_grid(S.sg, SG, w); dm = np.diff(nfwm(np.array(SHELLS["frozen"], float), c5)); B_ = np.tensordot(W, BG, 1)
rd = lambda a: ((a[:3] * dm[:3]).sum(), a[3], a[4])
def run(lab, prof): q = rd(solve(prof, Ci, X)[0]); P(f"   {lab:70s} s_in {q[0]:.2f}  s_out {q[1]:.2f}  s_far {q[2]:.2f}   out - in {q[1] - q[0]:+.2f}")
P("Written after goc1.out was read; changes no word. Noise-free profiles fed to the same fit with the same weights.\nPlanted: the same share, 0.40, at all radii (truth: out - in = 0)"); flat = lambda x: .4 + 0 * x; p0 = weight(flat, c5)
run("nothing else", B_ @ project(p0))
def misc(p, off):                                                                      # centres off by a Rayleigh distance with scale off (R500)
    s = project(p); r = XG; th = np.linspace(0, np.pi, 40); d = np.linspace(.05, 4, 40) * off; pw = d * np.exp(-d * d / (2 * off * off)); pw /= pw.sum(); o = np.zeros_like(r)
    for a, b in zip(d, pw): o += b * np.interp(np.sqrt(r[:, None] ** 2 + a * a + 2 * a * r[:, None] * np.cos(th)), XG, s).mean(1)
    return o
for off in (.05, .1, .2): run(f"cluster centres wrong by {off} R500 (typical)", B_ @ misc(p0, off))
BB = lambda f: np.array([beam(s) for s in SG * f]); 
for f in (.9, 1.1): run(f"true beam {f} x 1.6 arcmin", np.tensordot(W, BB(f), 1) @ project(p0))
run("centre 30 % too faint inside 0.3 R500 (radio sources)", B_ @ project(lambda x: p0(x) * np.where(x < .3, .7, 1.0)))
run("mixture: half the clusters share 0.2, half 0.6", .5 * B_ @ project(weight(lambda x: .2 + 0 * x, c5)) + .5 * B_ @ project(weight(lambda x: .6 + 0 * x, c5)))
run("true concentration x 0.7", B_ @ project(weight(flat, .7 * c5))); run("true concentration x 1.4", B_ @ project(weight(flat, 1.4 * c5)))
run("gas ends at 3 R500 (shock front) instead of 4 and beyond", B_ @ project(weight(lambda x: np.where(x < 3, .4, 0), c5)))
run("gas beyond R500 overpressured by 30 % (still flowing out)", B_ @ project(lambda x: p0(x) * np.where(x > 1, 1.3, 1.0)))
run("turbulence carries part of the weight (Nelson et al.)", B_ @ project(lambda x: p0(x) * NELSON(x)))
t2 = X[-2] / X[-2][8]; amp = (S.mean() - S.mean()[-1])[8]
run("neighbours' term 40 % larger inside 4 R500 than the linear theory's", B_ @ project(p0) + .1 * t2 * np.where(XE[:-1] < 4, 1.4, 1.0))
run("20 % of the clusters are chance alignments (no gas)", .8 * B_ @ project(p0))
P("Planted: 0.40 inside, 0.92 outside (truth: out - in = +0.52)"); p1 = weight(lambda x: np.where(x < 1, .4, .92), c5); run("nothing else", B_ @ project(p1)); run("turbulence carries part of the weight", B_ @ project(lambda x: p1(x) * NELSON(x))); run("cluster centres wrong by 0.1 R500", B_ @ misc(p1, .1)); run("true concentration x 0.7", B_ @ project(weight(lambda x: np.where(x < 1, .4, .92), .7 * c5)))
P("Planted: gas pushed out and piled up, 0.40 inside, full budget regained at 2, 4 or 8 R500")
for R in (2., 4., 7.9): m = nfwm(R, c5); out = (m - .92 * 0 - .4 * 1 - .08 * m) / (m - 1); run(f"regained at {R:.0f} R500: share outside {out:.2f}", B_ @ project(weight(lambda x: np.where(x < 1, .4, np.where(x < R, out, .92)), c5)))
open(os.path.join(HERE, "goc1_stress.out"), "w").write("\n".join(OUT) + "\n")
