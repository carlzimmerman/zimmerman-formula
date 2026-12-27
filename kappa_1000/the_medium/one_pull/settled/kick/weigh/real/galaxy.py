"""A round galaxy with the measured sizes of stars and cold gas, and the rest of its ordinary matter as thin hot gas. LINE_REAL.md has the reasons.
fits: from the 175 discs of SPARC (Lelli and others 2016), python3 galaxy.py prints them again. Masses in Msun, radii in kpc"""
import math, pathlib
import numpy as np
RE, RH, GS = (.255, .653), (.342, 1.336), (-.588, -.490)      # log half-light radius, log hydrogen radius, log gas over stars, each: slope in log10(M / 10^10.5), value there
ZONE, BETA, REST = 363., .4, 1.2      # zone's edge at 1e11 Msun (goes as M^(1/3)); hot gas falls as r^(-3 beta); its mass out to that edge over the named mass
disc = lambda x: 1 - (1 + x) * np.exp(-x)      # share of an exponential disc inside x scale lengths
def parts(M): x = math.log10(M) - 10.5; q = 10**(GS[0] * x + GS[1]); return M / (1 + q), M * q / (1 + q), 10**(RE[0] * x + RE[1]) / 1.678, .3 * 10**(RH[0] * x + RH[1])
def inside(r, M, size=1., rest=1.):
    """ordinary matter inside r"""
    s, g, hs, hg = parts(M); R = rest * ZONE * (M / 1e11)**(1 / 3); return s * disc(r / hs / size) + g * disc(r / hg / size) + REST * M * (r / R)**(3 - 3 * BETA)
def seat(m, M, size=1., rest=1.):
    """radius at which the matter with m inside it comes to rest: stars and cold gas first, the hot rest outside of them in the order it falls in"""
    r = np.geomspace(.01, 3e4, 6000); s, g, hs, hg = parts(M); n = s * disc(r / hs / size) + g * disc(r / hg / size); R = rest * ZONE * (M / 1e11)**(1 / 3); m = np.asarray(m, float)
    return np.where(m < .999 * M, np.interp(m, n, r), np.maximum(R * (np.maximum(m - M, 0) / (REST * M))**(1 / (3 - 3 * BETA)), np.interp(.999 * M, n, r)))
if __name__ == '__main__':
    p = pathlib.Path(__file__).resolve().parents[7] / 'real_research' / 'data' / 'SPARC_Lelli2016c.mrt'; o = []
    for l in p.read_text().split('\n')[90:]:
        w = l.split()
        if len(w) >= 18: L, Re, MH, RHI = (float(w[i]) for i in (7, 9, 13, 14)); o.append((math.log10((.5 * L + 1.33 * MH) * 1e9) - 10.5, math.log10(Re), math.log10(1.33 * MH / (.5 * L)), RHI))
    o = np.array(o); q = o[:, 0] > -2; h = q & (o[:, 3] > 0); print(f'{len(o)} discs, {q.sum()} over 10^8.5 Msun (stars at half a sun per sun of light at 3.6 microns, gas 1.33 times the hydrogen)')
    for n, y, k in (('half-light radius', o[:, 1], q), ('hydrogen radius', np.log10(np.maximum(o[:, 3], 1e-9)), h), ('gas over stars', o[:, 2], q)): f = np.polyfit(o[k, 0], y[k], 1); print(f'log {n}: slope {f[0]:.3f}, {f[1]:.3f} at 10^10.5; scatter {np.std(y[k] - np.polyval(f, o[k, 0])):.2f} dex')
    for x in (9., 10., 10.5, 11., 11.5, 12.):
        M = 10**x; s, g, hs, hg = parts(M); r = np.geomspace(.05, 3000, 4000); n = s * disc(r / hs) + g * disc(r / hg); a = inside(r, M); print(f'10^{x:g} Msun: stars {s / M:.2f}, half within {1.678 * hs:.1f} kpc; cold gas {g / M:.2f}, half within {1.678 * hg:.0f} kpc; of both, half within {np.interp(.5 * M, n, r):.1f}, nine tenths within {np.interp(.9 * M, n, r):.0f}; hot gas {REST:g} times all that, out to {ZONE * (M / 1e11)**(1 / 3):.0f} kpc, inside 50 kpc {np.interp(50, r, a - n) / M:.2f}')
