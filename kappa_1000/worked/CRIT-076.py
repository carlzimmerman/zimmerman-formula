"""CRIT-076: noise of the pull of lumps, its ratio to the energy, and thinning. python3 -B CRIT-076.py"""
import numpy as np
from scipy.integrate import quad
print("A. Variance from random lumps between nearest distance b = 1 and vessel L, per 4 pi n: settling flow (1/r) and pull (1/r^2)")
rng = np.random.default_rng(1)
for L in (10, 30, 100, 1000):
    r = np.exp(rng.random(400000) * np.log(L)); V = np.log(L)  # points spread evenly in log r, weighted by r^3
    print(f"   L = {L:5d}: flow {L-1:8.1f} (by random points {V*np.mean(r):8.1f}), pull {1-1/L:7.4f} (by random points {V*np.mean(r**-1.):7.4f})")
print("   The flow's noise grows with the vessel. The pull's does not: nothing has to cut it at large size.")
print("\nB. <g^2>/(G |energy density|) for made-up structure factors, on a 64^3 grid; energy = (1/2) <delta rho x potential>, G = 1")
n = 64; k = np.fft.fftfreq(n) * n * 2 * np.pi; kx, ky, kz = np.meshgrid(k, k, k, indexing="ij"); k2 = kx**2 + ky**2 + kz**2; k2[0, 0, 0] = 1
nyq = np.ones_like(k2); nyq[n//2] = 0; nyq[:, n//2] = 0; nyq[:, :, n//2] = 0
for name, S in (("k^-2", 1 / k2), ("k^0", 1 + 0 * k2), ("k^2 cut", k2 * np.exp(-k2 / 1e4)), ("one length", np.exp(-(k2**.5 - 60)**2 / 200))):
    d = np.fft.fftn(rng.normal(size=(n, n, n))) * S**.5 * nyq; d[0, 0, 0] = 0
    phi = -4 * np.pi * d / k2; r = np.fft.ifftn(d).real; f = np.fft.ifftn(phi).real
    g2 = sum(np.mean(np.fft.ifftn(-1j * q * phi).real**2) for q in (kx, ky, kz)); u = np.mean(r * f) / 2
    print(f"   S = {name:10s}: energy {'negative' if u < 0 else 'positive'}, ratio {g2/abs(u):9.5f}  (8 pi = {8*np.pi:.5f})")
print(f"   So kappa would be sqrt(8 pi) = {(8*np.pi)**.5:.3f} for the whole pull, sqrt(8 pi/3) = {(8*np.pi/3)**.5:.3f} for one direction, for EVERY structure factor.")
print("\nC. With the push at work: W(D) - g^2/(8 pi G) = a0^2/(4 pi G) (-ln(1-D) - D - D^2/2), kappa if this is the vacuum")
for D in (.0741, .2, .5, .8, .95): 
    e = D / (1 - D); s1 = -np.log(1 - D) - D - D * D / 2; s2 = quad(lambda z: z / (1 + z)**2, 0, e)[0] - D * D / 2
    print(f"   D = {D:6.4f}: s = {s1:10.3e} (by integration {s2:10.3e}), kappa = {(4*np.pi/s1)**.5:8.2f}")
print("\nD. Energy density at redshift 1 over today: settled lumps (a^-3) 8, a pattern frozen into space (a^-4) 16, dark energy 1")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
