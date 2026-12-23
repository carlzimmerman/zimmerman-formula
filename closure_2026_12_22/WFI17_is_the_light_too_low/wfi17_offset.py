"""WFI17 part 4, a row: one simulated galaxy in four sits 30 kpc from the middle of its halo (seen on the sky, Rayleigh). How much weaker is the bent light at 60 to 300 kpc? No data.
python3 -B wfi17_offset.py -> wfi17_offset.out"""
import os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def nfw(R, M, c, z=.15):
    rc = 3 * (70 ** 2 * (.3 * (1 + z) ** 3 + .7)) / (8 * np.pi * 4.30091e-9); rs = (3 * M / (800 * np.pi * rc)) ** (1 / 3) * 1e3 / c; x = np.maximum(R / rs, 1e-4); lo = x < 1
    a = np.where(lo, np.arccosh(1 / np.where(lo, x, .5)) / np.sqrt(np.abs(1 - x * x) + 1e-12), np.arccos(1 / np.where(lo, 2., x)) / np.sqrt(np.abs(x * x - 1) + 1e-12))
    return M / (4 * np.pi * rs ** 2 * (np.log(1 + c) - c / (1 + c))) * 2 * (1 - a) / (x * x - 1)
g = np.geomspace(.5, 1500, 600); ph = np.linspace(0, np.pi, 181)
def ds(S): f = S * g; m = S[0] * g[0] ** 2 / 2 + np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(g))]; return 2 * m / g ** 2 - S
ED = np.geomspace(60, 300, 8); mid = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
for M, c in ((10 ** 12.5, 8.), (10 ** 12.9, 7.), (10 ** 13.6, 6.)):
    S0 = nfw(g, M, c); o = 0.
    for u in (np.arange(20) + .5) / 20: d = 30 / np.sqrt(np.pi / 2) * np.sqrt(-2 * np.log(1 - u)); r = np.sqrt(g[:, None] ** 2 + d * d + 2 * g[:, None] * d * np.cos(ph)); y = np.interp(r, g, S0); o = o + (.5 * (y[:, 1:] + y[:, :-1])).mean(1) / 20
    a, b = ds(S0), ds(o); q = np.interp(mid, g, b / a); w = (np.interp(mid, g, a) * mid) ** 2; OUT.append(f"log mass {np.log10(M):.1f}: every galaxy off, ring by ring {' '.join(f'{v:.3f}' for v in q)}; one in four, all rings {1 - .25 * (1 - (w * q).sum() / w.sum()):.4f}"); print(OUT[-1])
open(os.path.join(HERE, "wfi17_offset.out"), "w").write("\n".join(OUT) + "\n")
