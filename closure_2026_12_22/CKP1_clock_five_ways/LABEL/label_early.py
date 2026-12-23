"""CKP1 LABEL P4: an even medium whose directions n differ from patch to patch (length xi). Its own push is not even: rate of change of the density contrast, source S = - div(n . grad Y) / (4 pi G rho), lap Y = 4 pi G rho n (weak pull, linear response; sign: like pushes like).
Then delta'' + (4/3t) delta' - (2/3) delta/t^2 = (2/3) S/t^2 (matter age, S held fixed): delta = -S + S (3/5 (t/t0)^(2/3) + 2/5 (t0/t)) .
Control: one direction everywhere gives S = 0 (printed; else exit 2). python3 -B label_early.py -> label_early.out"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); L = []; bad = 0
def P(s): print(s); L.append(s)
M = 96; k = 2 * np.pi * np.fft.fftfreq(M); KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij"); K2 = KX ** 2 + KY ** 2 + KZ ** 2; IK = np.where(K2 > 0, 1 / np.where(K2 > 0, K2, 1), 0); F, FI = np.fft.fftn, lambda a: np.fft.ifftn(a).real
def source(N, xi, seed):
    g = np.random.default_rng(seed); n = np.array([FI(F(g.normal(size=(M,) * 3)) * np.exp(-K2 * xi ** 2 / 2)) for _ in range(N)]); n /= np.sqrt((n ** 2).sum(0)); return S_of(n)
def S_of(n):
    acc = np.zeros((3,) + n.shape[1:])
    for a in n:
        y = -F(a) * IK
        for d, q in enumerate((KX, KY, KZ)): acc[d] += a * FI(1j * q * y)
    return -FI(sum(1j * q * F(acc[d]) for d, q in enumerate((KX, KY, KZ))))
one = S_of(np.array([np.ones((M,) * 3) * .6, np.ones((M,) * 3) * .8])); c = np.abs(one).max(); bad += c > 1e-12; P(f"control, one direction everywhere: largest S {c:.1e}")
for N in (1, 2, 3, 8):
    rm = []; lo = []
    for xi in (3., 5.):
        for s in (1, 2, 3):
            S = source(N, xi, s); rm.append(S.std()); p = np.abs(F(S)) ** 2 / M ** 3; kk = np.sqrt(K2); b = (kk > 0) & (kk < .5 / xi); x = kk[b] * xi; lo.append(np.sqrt((p[b] * kk[b] ** 3 / 2 / np.pi ** 2 / x ** 7).mean()))   # contrast per ln k = c (k xi)^3.5 if P goes as k^4
    P(f"N = {N}: spread of S {np.mean(rm):.2f} (+- {np.std(rm):.2f}); far above the patch size S per ln k = {np.mean(lo):.2f} (k xi)^3.5")
    if N == 3: S3, C3 = np.mean(rm), np.mean(lo)
D = lambda a, a0: .6 * a / a0 + .4 * (a0 / a) ** 1.5 - 1
P(f"N = 3: contrast at the patch size after the scale factor grew by 2, 3, 5: {S3 * D(2, 1):.2f}, {S3 * D(3, 1):.2f}, {S3 * D(5, 1):.2f}")
for zi in (3000, 100, 20):
    for k_ in (1., 5.):
        g = D(1 / 4., 1 / (1 + zi)); xi = (.1 / (C3 * g)) ** (1 / 3.5) / k_ * 1e3; P(f"patches from redshift {zi}: extra contrast at redshift 3 below 0.1 at k = {k_:g} per Mpc needs xi below {xi:.0f} kpc comoving (charge in a patch of that radius {4.19 * (xi / 1e3) ** 3 * 3.3e10:.1e} Msun)")
P("Termination line: CKP1 LABEL; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(HERE + "/label_early.out", "w").write("\n".join(L) + "\n"); sys.exit(2 if bad else 0)
