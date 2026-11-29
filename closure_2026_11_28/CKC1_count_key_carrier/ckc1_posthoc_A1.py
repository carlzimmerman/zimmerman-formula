"""CKC1 amendment A1 (POST HOC, reported only): G-micro with the baryon-corrected BBKS shape (Sugiyama 1995 Gamma).
The frozen G-micro used BBKS with Gamma = Omega_m h and printed sigma8 = 1.166, a sanity miss. This re-run changes only
the shape parameter. Nothing graded depends on it. PROVISIONAL inputs as in the criteria.
Run: OMP_NUM_THREADS=1 nice -n 19 python3 -I -B ckc1_posthoc_A1.py -> ckc1_posthoc_A1.out / .json
Adopts nothing. kappa = 1/2 FITTED; not theory closed.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
h = 0.674
Ob = 0.0224 / h ** 2
Om = Ob * 6.41
OL = 1 - Om
Gam = Om * h * math.exp(-Ob - math.sqrt(2 * h) * Ob / Om)
As, ns, kp = 2.1e-9, 0.965, 0.05
H0 = h / 2997.92458
kk = np.logspace(-5, 11, 40000)


def T(k):
    q = k / (Gam * h)
    return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25


def Dz(z):
    a = 1 / (1 + z)
    Omz = Om / (Om + OL * a ** 3)
    OLz = 1 - Omz
    return 2.5 * Omz / (Omz ** (4 / 7) - OLz + (1 + Omz / 2) * (1 + OLz / 70)) / (1 + z)


D2 = (4 / 25) * As * (kk / kp) ** (ns - 1) * (kk / H0) ** 4 * T(kk) ** 2 / Om ** 2


def sigma(R, z):
    x = kk * R
    W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
    W = np.where(x < 1e-3, 1 - x ** 2 / 10, W)
    W = np.where(x > 1e4, 0.0, W)
    return math.sqrt(np.trapz(D2 * W ** 2, np.log(kk))) * Dz(z)


lines, res = [], {'Gamma': Gam, 'sigma8': sigma(8 / h, 0), 'rows': {}}
lines.append(f'Gamma (Sugiyama) = {Gam:.4f} (frozen run used Omega_m h = {Om*h:.4f}); sigma8 = {res["sigma8"]:.3f}')
rho_m0 = Om * 2.775e11 * h * h
for muo in [198.0, 8.89e6]:
    for z in [20, 6]:
        R = math.pi / muo * (1 + z)
        MJ = 4 / 3 * math.pi * rho_m0 * R ** 3
        sg = sigma(R, z)
        fc = math.erfc(1.686 / (math.sqrt(2) * sg))
        res['rows'][f'{muo:g}|{z}'] = dict(M_J=MJ, sigma=sg, f_coll=fc)
        lines.append(f'mu_out {muo:g}/Mpc z {z}: M_J {MJ:.3g} Msun sigma {sg:.3f} f_coll(PS) {fc:.3f}')
(HERE / 'ckc1_posthoc_A1.out').write_text('\n'.join(lines) + '\n')
(HERE / 'ckc1_posthoc_A1.json').write_text(json.dumps(res, indent=1))
print('\n'.join(lines))
