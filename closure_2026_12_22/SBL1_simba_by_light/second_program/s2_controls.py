"""SBL1 second program, controls 1 to 3 and the check of the halo profile. No Simba signal is set beside data here. -> s2_controls.out"""
from s2_lib import *; from scipy.integrate import quad
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
bad = 0; IN = slice(0, 7)
P("1. WFI7's a_c from its rings (limit 0.01)")
for s in ("kids", "new"):
    J = json.load(open(os.path.join(W7, f"wfi7_{s}_real.json")))
    for i in range(3): r = J["rings"][f"{i}all"]; a = amp(np.array(r["Y"]), np.array(r["e"]), np.array(r["T"]), IN); d = a - J["all"]["a"][i][0]; bad += abs(d) > .01; P(f"   {s} class {i}: {a:.4f} against {J['all']['a'][i][0]:.4f}")
Y, e, A, E = data(); P("   joined, WFI7's: " + " ".join(f"{x:.3f}+-{y:.3f}" for x, y in zip(A, E)))
H, Hn = halo(True), halo(False)
P("2. single halos (limit 1 per cent)")
def wb(x):
    return np.array([(1 / 3 + 2 / 3 * 0) if abs(v - 1) < 1e-9 else (1 - (2 / np.sqrt(1 - v * v) * np.arctanh(np.sqrt((1 - v) / (1 + v))) if v < 1 else 2 / np.sqrt(v * v - 1) * np.arctan(np.sqrt((v - 1) / (1 + v))))) / (v * v - 1) * 2 for v in x]), np.array([4 / v ** 2 * ((2 / np.sqrt(1 - v * v) * np.arctanh(np.sqrt((1 - v) / (1 + v))) if v < 1 else 2 / np.sqrt(v * v - 1) * np.arctan(np.sqrt((v - 1) / (1 + v)))) + np.log(v / 2)) for v in x])
M, rs = np.array([5e12]), np.array([45.]); cv = np.array([9.]); S, B = wb(RP / rs[0]); mu = 4 * np.pi * (np.log(10.) - .9); t = (B - S) / mu * M[0] / rs[0] ** 2 / 1e6; g = Hn.light(M, rs, cv)[0]; q = np.abs(ringmean(g) / ringmean(t) - 1).max(); bad += q > .01; P(f"   NFW without edge against Wright and Brainerd's formula: largest difference {100 * q:.2f} per cent")
# the whole chain: a made-up box with one galaxy in one halo; its masses at the three overdensities from direct integration
b = Box(); b.L, b.a, b.vh, b.kp, b.E2 = 100., .8389, 92.2, 1e3 * .8389 / .7, 1.208
for Mv, c in ((1.2e12, 11.), (3e13, 5.)):
    rv = float(rvir(b, Mv)); r0 = rv / c; mr = lambda x: quad(lambda u: u * u * H.rho(u, c), 0, x, limit=400, epsrel=1e-10)[0]; mc = mr(c); star = 5e10 if Mv < 1e13 else 3e11; from scipy.optimize import brentq
    r = np.array([brentq(lambda x: np.log((Mv * mr(x / r0) / mc + star) / (4 / 3 * np.pi * x ** 3) / (d * RHOC * b.E2)), .02 * rv, 2 * rv) for d in (200, 500, 2500)]); b.r = r[None]; b.M = 4 / 3 * np.pi * b.r ** 3 * RHOC * b.E2 * np.array([200, 500, 2500]); b.tot = b.M[:, 0] * 1.3; b.gx = np.array([[99.9, 50., .1]]); b.hx = b.gx.copy(); b.gv = np.zeros((1, 3)); b.ms = np.array([star]); b.lm = np.log10(b.ms); b.par = np.array([0]); b.c0 = np.array([0]); b.cen = np.array([True])
    D = dress(b, H); o = signal(b, H, D, np.array([0]), b.lm, 0).sum(0)[0]
    def ex(R):
        x = R / r0; S = 2 * quad(lambda v: H.rho(x * np.cosh(v), c) * x * np.cosh(v), 0, 14, limit=400)[0]; I = 2 / x ** 2 * quad(lambda w: w * 2 * quad(lambda v: H.rho(w * np.cosh(v), c) * w * np.cosh(v), 0, 16, limit=200)[0], 1e-4, x, limit=200)[0]; return (I - S) * Mv / (4 * np.pi * mc) / r0 ** 2 / 1e6 + star / np.pi / R ** 2 / 1e6
    t = ringmean(np.array([ex(R) for R in RP])); q = np.abs(o / t - 1); bad += q.max() > .01; P(f"   chain, halo {Mv:.1e} c {c}: mass back {D[0][0] / Mv:.4f}, scale back {D[1][0] / r0:.4f}; signal differs by at most {100 * q.max():.2f} per cent")
y, m_, r_, c_ = 400., np.array([1e13]), np.array([80.]), np.array([7.]); a = H.light(m_, r_, c_, np.array([y]))[0]; i = np.array([0, 9, 20, 26, 32]); lg = np.geomspace(1e-3, 2000, 4000); S_ = H.project(lg, 7.)[0]; Sg = lambda d: np.interp(np.log(np.maximum(d / 80, 1e-3)), np.log(lg), S_) / float(np.interp(7., H.cv, H.mcv)) ; mc7 = 4 * np.pi * quad(lambda u: u * u * H.rho(u, 7.), 0, 7)[0]; Sg = lambda d: np.interp(np.log(np.maximum(d / 80, 1e-3)), np.log(lg), S_) / mc7 * 1e13 / 6400 / 1e6; ph = (np.arange(4000) + .5) / 4000 * np.pi; t = []
for R in RP[i]: rr = R * np.sqrt((np.arange(3000) + .5) / 3000); In = np.mean([Sg(np.sqrt(x * x + y * y - 2 * x * y * np.cos(ph))).mean() for x in rr]); t.append(In - Sg(np.sqrt(R * R + y * y - 2 * R * y * np.cos(ph))).mean())
t = np.array(t); q = np.abs(a[i] - t).max() / np.abs(t).max(); bad += q > .01; P(f"   halo 400 kpc off the axis, at {' '.join('%.0f' % R for R in RP[i])} kpc: {np.round(a[i], 3)} against direct sums {np.round(t, 3)}")
P("3. Simba's counts and halo masses (printed, no line)")
b = simba(); D = dress(b, H); V = 100. ** 3 / .7 ** 3; S = sky(); lt = np.log10(np.maximum(b.M[:, 0], 1.))
for x in (10., 10.5, 10.6, 10.9, 11., 11.2, 11.5, 11.7): P(f"   above {x}: {(b.lm > x).sum()} galaxies, {(b.lm > x).sum() / (100 / .68) ** 3:.2e} per Mpc^3 (box's own H0)" + "".join(f"; DESI {np.interp(x, S[f't{i}'], S[f'n{i}']):.2e}" for i in range(3) if S[f't{i}'][0] <= x and i == max(k for k in range(3) if S[f't{k}'][0] <= x)))
P("   from memory, not checked tonight: Baldry et al. 2012, Bernardi et al. 2013 give about 1e-3 above 11 (between 0.8 and 1.6e-3) and 1 to 3e-5 above 11.7")
for lo in (10.5, 10.75, 11., 11.25, 11.5): k = np.flatnonzero(b.cen & (np.abs(b.lm - lo) < .05)); m = b.M[b.par[k], 0]; P(f"   centrals of {lo}: {len(k)}, log of mean M200c {np.log10(m.mean()):.2f}, mean of log {np.log10(m[m > 0]).mean():.2f}")
P("   from memory: weak lensing of centrals of 10^11 gives about 12.7 to 13.0 (Mandelbaum et al. 2016: red 12.9, blue 12.5)")
P(f"   DESI lone galaxies by this program's rule: share {S['share0']:.3f} {S['share1']:.3f} {S['share2']:.3f} (WFI7: 0.44, 0.60, 0.80); mean star mass {S['mean0']:.3f} {S['mean1']:.3f} {S['mean2']:.3f}")
P("4. the profile against the halo's own masses")
D2 = dress(b, H, use=(0, 2)); h = np.flatnonzero(b.good & (b.c0 >= 0)); ms = b.ms[b.c0[h]]
for lo, hi in ((11.5, 12), (12, 12.5), (12.5, 13), (13, 13.5), (13.5, 14.5)):
    u = (lt[h] > lo) & (lt[h] < hi); k = h[u]; m5 = D2[0][k] * H.m3(b.r[k, 1] / D2[1][k], D2[2][k]) + ms[u]; ra = m5 / b.M[k, 1]; a3 = [np.median((D[0][k] * H.m3(b.r[k, q] / D[1][k], D[2][k]) + ms[u]) / b.M[k, q]) for q in range(3)]; hf = np.median((D[0][k] * H.m3(b.half[k] / D[1][k], D[2][k]) + ms[u]) / (.5 * b.tot[k])); P(f"   log M200c {lo} to {hi} ({u.sum()}): M500c foretold from the other two over the true one {np.median(ra):.3f}, spread {np.std(np.log10(ra)):.3f} dex; three-point fit over true M200c, M500c, M2500c {a3[0]:.3f} {a3[1]:.3f} {a3[2]:.3f}; mass inside the half-mass radius {hf:.3f}; median c200 {np.median(b.r[k, 0] / D[1][k]):.1f}")
P(f"controls 1 and 2: {'PASS' if not bad else 'FAIL'}"); open(os.path.join(HERE, "s2_controls.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(int(bad > 0))
