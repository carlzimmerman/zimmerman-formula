#!/usr/bin/env python3
"""Audit of OVL1 light: own minimiser of the static energy on the web (quasi-Newton on the smoothed energy, corner width eps -> 0; the lane uses operator splitting).
   python3 -W ignore -B light_solver.py [N=64] [run=first] [foot=canonical] [z=0.3] [seed=11] [ext=1] [it=600]     prints only"""
import os, sys, math, time, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np, scipy.fft as sf
from scipy.optimize import minimize
sys.dont_write_bytecode = True
ARG = dict(a.split("=") for a in sys.argv[1:])
LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
N, run, foot, z, seed = int(ARG.get("N", 64)), ARG.get("run", "first"), ARG.get("foot", "canonical"), float(ARG.get("z", 0.3)), int(ARG.get("seed", 11))
# units from first principles (SI)
G, c, Mpc = 6.6743e-11, 2.99792458e8, 3.0856775814913673e22
L, Om, h, fb = 120.0, 0.315, 0.674, 1 / 6.41
H0 = h * 1e5 / Mpc
a0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}[foot]
a = 1 / (1 + z)
rho0 = Om * 3 * H0 ** 2 / (8 * math.pi * G)              # comoving mean density
src = 4 * math.pi * G * rho0 * a ** -2 * Mpc / a0           # div_comoving(g / a0) per unit contrast, 1/Mpc
XI = {("first", "canonical"): (1.29e4, 8), ("first", "alt"): (1.17e4, 8), ("r4", "canonical"): (1.3e6, 4), ("r4", "alt"): (7e5, 4), ("open", "canonical"): (0, 8), ("open", "alt"): (0, 8)}
xi, n = XI[run, foot]
E2 = Om / a ** 3 + 1 - Om
K0 = 3 * H0 / c * Mpc
m2 = xi * K0 ** 2 * E2 ** (n / 2) * a * a
print(f"{run} {foot} z {z} N {N} seed {seed}: source per unit contrast {src:.5e} /Mpc; m^2 a^2 {m2:.4e} /Mpc^2")
d = np.load(os.path.join(LANE, "cache_light", f"pm_120_{seed}.npz"))[f"{z:g}"].astype(float)
q = 128 // N
d = d.reshape(N, q, N, q, N, q).mean((1, 3, 5))
k1, kr, ny = 2 * np.pi * np.fft.fftfreq(N, L / N), 2 * np.pi * np.arange(N // 2 + 1) / L, N // 2
I, J, K = np.meshgrid(np.arange(N), np.arange(N), np.arange(N // 2 + 1), indexing="ij")
bad = (I == ny) | (J == ny) | (K == ny)
kv = [k1[:, None, None] * ~bad, k1[None, :, None] * ~bad, kr[None, None] * ~bad]
k2 = kv[0] ** 2 + kv[1] ** 2 + kv[2] ** 2
km = np.sqrt(k2); good = k2 > 0
ik = np.where(good, 1 / np.where(good, km, 1), 0)
wt = np.where((K == 0) | (K == ny), 1.0, 2.0)
F = lambda x: sf.rfftn(x)
B = lambda x: sf.irfftn(x, s=(N,) * 3)
dh = F(d) * good
sh = dh * src
sys.argv = ["x"]
spec = importlib.util.spec_from_file_location("w", os.path.join(LANE, "ovl1_web.py")); w = importlib.util.module_from_spec(spec); spec.loader.exec_module(w); GG = w.G
print(f"   the lane's source per unit contrast: {GG['CG'] / a0 / a ** 2:.5e}")
v = np.random.default_rng(12).normal(size=3)
v *= GG["long_rms"](2 * math.pi / L) / a0 / np.linalg.norm(v)
e = v * GG["D"](a) / a ** 2 * float(ARG.get("ext", 1))
f0 = lambda x: x * x / 2 - x + np.log1p(x)                  # F
g0 = lambda x: x - np.log1p(x)                              # Fc
pe = np.where(good, 1 / np.maximum(np.sqrt(0.05 * k2 + m2 / 2), 1e-9), 0)


def energy(Yh, Eh, eps):
    y = [B(1j * k * Yh) + q_ for k, q_ in zip(kv, e)]
    u = [B(1j * k * Eh) for k in kv]
    ya = np.sqrt(sum(p * p for p in y)); ua = np.sqrt(sum(p * p for p in u) + eps ** 2)
    T = ya + ua - eps
    lin = (wt * (np.conj(sh) * Yh + fb * np.conj(sh) * Eh).real).sum() / N ** 6
    return (f0(T) + g0(ya) + m2 / 4 * B(Eh) ** 2).mean() + lin, y, u, ya, ua, T


def fg(x, eps):
    Yh, Eh = F(x[:N ** 3].reshape((N,) * 3)) * ik, F(x[N ** 3:].reshape((N,) * 3)) * pe
    U, y, u, ya, ua, T = energy(Yh, Eh, eps)
    f1 = T * T / (1 + T); cy = 1 / (1 + ya) + f1 / np.maximum(ya, 1e-14); cu = f1 / ua
    gY = -sum(1j * k * F(cy * p) for k, p in zip(kv, y)) + sh
    gE = -sum(1j * k * F(cu * p) for k, p in zip(kv, u)) + fb * sh + m2 / 2 * Eh
    return SC * U, SC * np.r_[B(gY * ik).ravel(), B(gE * pe).ravel()] / N ** 3


Yn = -sh * ik ** 2
rms = np.sqrt((wt * k2 * abs(Yn) ** 2).sum()) / N ** 3
SC = 1 / rms ** 2
kb = np.array([.0523, .08, .12, .16, .25, .4, .6, .85, 1.2])


def R(Lh):
    i = np.digitize(km, kb); ok = good & (i > 0) & (i < len(kb))
    s_ = lambda A: np.bincount(i[ok], weights=(wt * A)[ok], minlength=len(kb))[1:]
    return np.round(s_(k2 * abs(Lh) ** 2) / s_(k2 * abs(Yn) ** 2), 3)


print(f"   rms Newton pull {rms:.5f} a0, outside pull {np.linalg.norm(e):.5f}; R in k bins with edges {kb.tolist()}")
t0 = time.time()
s_ = dh * GG["CG"] / a0 / a ** 2
Yt, Et, o = w.Box(N, L).solve(s_, fb * s_, m2, ext=e, maxit=1500, ks=(0.2, 1.0), tol=5e-5)
print("   lane's solver    ", R(Yt + Et), f"energy {SC * energy(Yt, Et, 0)[0]:.7f}, law {o['law']:.2f}, {o['it']} steps, {time.time() - t0:.0f} s", flush=True)
x = np.r_[B(Yn * km).ravel(), np.zeros(N ** 3)]
for ep in ARG.get("eps", "0.3,0.1,0.03,0.01,0.003").split(","):
    eps = float(ep) * rms
    r = minimize(fg, x, args=(eps,), jac=True, method="L-BFGS-B", options=dict(maxiter=int(ARG.get("it", 600)), maxfun=9000, maxcor=12, ftol=1e-13, gtol=1e-12)); x = r.x
    Yh, Eh = F(x[:N ** 3].reshape((N,) * 3)) * ik, F(x[N ** 3:].reshape((N,) * 3)) * pe
    print(f"   own, corner {ep:>5s} rms", R(Yh + Eh), f"energy {SC * energy(Yh, Eh, 0)[0]:.7f}, {r.nit} steps, {time.time() - t0:.0f} s", flush=True)
