"""LATE step 4: how much changes when a galaxy goes from an ordinary halo to the law. Moster et al. 2013 star mass to halo mass (z given), Dutton and Maccio 2014 concentration, NFW not squeezed; ordinary matter = 1.3 star masses, exponential disc read as a round body. python3 -B late_jump.py. Units SI inside."""
import os, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); G = 6.6743e-11; MS = 1.98892e30; KPC = 3.0856776e19; GYR = 3.15576e16; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); nf = lambda x: np.log1p(x) - x / (1 + x); L = []
def mstar(Mh, z): u = z / (1 + z); M1 = 10 ** (11.590 + 1.195 * u); N = .0351 - .0247 * u; b = 1.376 - .826 * u; g = .608 + .329 * u; return 2 * N * Mh / ((Mh / M1) ** -b + (Mh / M1) ** g)
def halo(ms, z):
    g = np.geomspace(1e10, 1e15, 20001); Mh = np.exp(np.interp(np.log(ms), np.log(mstar(g, z)), np.log(g))); H = 67.8e3 / 3.0856776e22 * np.sqrt(.307 * (1 + z) ** 3 + .693); R = (G * Mh * MS / (100 * H * H)) ** (1 / 3) / KPC; a = .520 + .385 * np.exp(-.617 * z ** 1.21); b = -.101 + .026 * z; return Mh, R, 10 ** (a + b * np.log10(Mh * .678 / 1e12))
body = lambda x: 1 - np.exp(-x) * (1 + x + x * x / 2); hd = lambda M: 3.2 * (M / 1e10) ** .35; law = lambda n: n / 2 + np.sqrt(n * n / 4 + n)
for z in (0., .2):
    L.append(f"redshift {z}: log10 of the pull of the ordinary halo plus galaxy over the law's; speed changes by half of it. In the last column the ordinary halo's own pull in the middle over a0 (canonical, alt); form B's push exists only below 1")
    for Mb in (3e9, 2e10, 1e11):
        Mh, R, c = halo(Mb / 1.3, z); r = np.r_[np.array([2.2, 4, 8]) * hd(Mb), 50, 100, 200]; f = lambda r: G * Mh * MS * nf(r / R * c) / nf(c) / (r * KPC) ** 2; gb = G * Mb * MS * body(r / hd(Mb)) / (r * KPC) ** 2; peak = f(1e-3 * R)
        for F, a in A0.items(): d = np.log10((gb + f(r)) / (a * law(gb / a))); L.append(f"  {F:9s} M_b {Mb:.0e} halo {Mh:.2e} c {c:.1f}: at {np.round(r, 1).tolist()} kpc " + " ".join(f"{x:+.2f}" for x in d) + f"; own pull in the middle {peak / a:.2f}, at 2.2 scale lengths {f(r[0]) / a:.2f}")
    L.append("")
# fastest possible change: time for a swing at r on the law, SYN25's clock of settling
for Mb in (3e9, 2e10, 1e11):
    r = np.array([10., 30, 100, 200]); gb = G * Mb * MS * body(r / hd(Mb)) / (r * KPC) ** 2; L.append(f"M_b {Mb:.0e}: free fall time from rest, pi/2/sqrt(2) sqrt(r/g) with the law's pull, canonical, at 10, 30, 100, 200 kpc: " + " ".join(f"{x:.2f}" for x in np.pi / 2 / 2 ** .5 * np.sqrt(r * KPC / (A0['canonical'] * law(gb / A0['canonical']))) / GYR) + " Gyr")
from scipy.integrate import quad
lb = lambda z: quad(lambda x: 977.792 / 70 / ((1 + x) * np.sqrt(.3 * (1 + x) ** 3 + .7)), 0, z)[0]; L.append("Gyr since redshift: " + ", ".join(f"{z} {lb(z):.2f}" for z in (.02, .05, .098, .1, .15, .2, .25, .3, .4, .5, .63, .7)))
# dark energy: flat, matter 0.3: speeding up began at (2 Omega_L/Omega_m)^(1/3) - 1, equality with matter at (Omega_L/Omega_m)^(1/3) - 1
L.append(f"speeding up begins at z {(2 * .7 / .3) ** (1 / 3) - 1:.2f}, dark energy equals matter at z {(.7 / .3) ** (1 / 3) - 1:.2f}, it is twice the matter at z {(.7 / .6) ** (1 / 3) - 1:.2f}"); print("\n".join(L)); open(HERE + "/late_jump.out", "w").write("\n".join(L) + "\n")
