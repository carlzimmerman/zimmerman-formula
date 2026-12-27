"""Three ways to let a zone travel with its galaxy, by hand (LINE_TRAVEL.md). python3 ways.py
Galaxies and cluster are program one's (fall.py): 10^14.25 Msun of ordinary matter; galaxies 2, 1.5, 1 Mpc from its centre."""
import math, os, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; Z = H.parent; sys.path[:0] = [str(Z), str(Z.parent / 'clusters')]; mine = sys.argv[1:]; sys.argv = ['x', 'none']
import rest_one as O
import clusters as K
G, KMS = O.G, O.KMS; SI = 3.0857e19 / 3.15576e16**2      # kpc/Gyr^2 in m/s^2
law = lambda y, a: y / 2 + np.sqrt(y * y / 4 + a * y)
def heaviness(r, m, a=None):
    """how heavy a round lump reads at r from the pull and the tide there: g^3/(G s^2) = M(<r)/(1 - slope/3)^2"""
    if a is None: a = np.gradient(np.log(m), np.log(r)); a = np.convolve(np.pad(a, 6, 'edge'), np.ones(13) / 13, 'valid') if len(r) > 50 else a
    return m / np.maximum(1 - a / 3, .03)**2
def heat(c, D):
    """heat of the cluster's gas as (thermal speed)^2, kpc^2/Gyr^2, from its own balance: c^2 = integral of density x pull / density, gas density as the ordinary matter's"""
    r = np.geomspace(D, 6000, 400); m = c.g(r, 0) * r**2 / G; rho = np.gradient(m, r) / (4 * math.pi * r**2); rho = np.maximum(rho, 1e-9); g = c.g(r, 0) + c.g(r, 1); return float(np.trapz(rho * g, r) / rho[0]), float(rho[0])
def fall_speed(c, D, start=5000.): r = np.linspace(D, start, 4000); return math.sqrt(2 * float(np.trapz(c.g(r, 0) + c.g(r, 1), r)))
if __name__ == '__main__':
    print('== WAY 1: the clock itself goes along with the galaxy. It may only rest where it opens or closes by less than 0.008 km/s per kpc.')
    for V in (500., 1500.): print(f'   a bubble at {V:.0f} km/s in a clock at rest: ahead it closes, behind it opens, 3 V in all over the thickness of its edge; edge 30 kpc: {3 * V / 30:.0f} km/s per kpc, {3 * V / 30 / .008:.0f} times the limit; spread over 2,400 kpc, the whole cluster: {3 * V / 2400:.2f}, still {3 * V / 2400 / .008:.0f} times')
    print('== WAY 2: ordinary matter carries the mark "law on" with it.')
    for f in O.A0:
        c = O.cluster(f, 14.25); a0 = O.A0[f]
        for D in (2000., 1500., 1000.):
            T, rho = heat(c, D); V = fall_speed(c, D); o = []
            for x in O.RE:
                g = O.Galaxy(f, x, 'path'); r = np.geomspace(3, g.edge, 400); gas = np.maximum(np.interp(np.log(r), np.log(g.r), g.mb) - 10**x * r**2 / (r + O.RE[x] / 1.8153)**2, 0); dens = np.maximum(np.gradient(gas, r) / (4 * math.pi * r**2), 0); mb = np.interp(np.log(r), np.log(g.r), g.mb); hold = math.pi / 2 * dens * r * law(G * mb / r**2, a0); m = hold > rho * V**2; o.append(f'10^{x:g} ' + (f'{r[m].max():.0f}' if m.any() else 'under 3'))
            E, sh = float(c.g(np.array(D), 0) + c.g(np.array(D), 1)), float(c.g(np.array(D), 1)); lo, hi = 0., 10 * a0
            for _ in range(200): z = (lo + hi) / 2; lo, hi = (z, hi) if z < (3 * E - sh) / (2 + z / (a0 + z)) else (lo, z)
            y = z / a0; k = sh / a0; e1 = y * k - .5 * k * k; e2 = e1 - (y - math.log(1 + y)); p = rho * T; print(f'   {f}, {D:.0f} kpc: gas thinner than what the wind takes at {V * KMS:.0f} km/s: the galaxy keeps its own gas out to, kpc: ' + ', '.join(o) + f' | what the law on costs there, as a pressure on the marked gas, over the pressure of the cluster\'s gas: {e2 * a0**2 / (4 * math.pi * G) / p:.1f} (on the way there {e1 * a0**2 / (4 * math.pi * G) / p:.1f})')
    print('   and what is stripped keeps its mark: 0.42 of a cluster was in lumps with the law on at z = 1, about 0.77 at some time (../../clusters/README.md); the cluster must stay under 0.40 to 0.48.')
    print('== WAY 3: the law is on where the matter around reads light: g^3/(G s^2), g the pull and s the tide of ordinary matter at the place. log10 Msun:')
    for f in O.A0:
        z = np.load(O.OUT / f'gal_{f}.npz'); r = z['r']; w = (r > 10)
        print(f'   {f}, highest reading inside a lone galaxy\'s zone beyond 10 kpc, ordinary matter: ' + ', '.join(f'10^{x} {np.log10(heaviness(r, z[x + " 300"][0])[w & (r < min(300, float(z[x + " 300 edge"])))].max()):.2f}' for x in ('10', '10.5', '11', '11.5', '12')) + '; all matter, before the law came on: ' + ', '.join(f'10^{x} {np.log10(heaviness(r, z[x + " 0"][0] + z[x + " 0"][1])[w & (r < min(300, float(z[x + " 300 edge"])))].max()):.2f}' for x in ('10', '10.5', '11', '11.5', '12')))
    o = []
    for t in K.groups().values():
        q = []
        for m in (t['Mb'], t['M']): q += list(np.log10(heaviness(t['r'], m, np.diff(np.log(m))[0] / np.diff(np.log(t['r']))[0])))
        o.append(q)
    o = np.array(o); print(f'   20 groups at R2500: ordinary matter {o[:, 0].min():.2f} to {o[:, 0].max():.2f} (three lightest ' + ', '.join(f'{v:.2f}' for v in np.sort(o[:, 0])[:3]) + f'), all matter {o[:, 2].min():.2f} to {o[:, 2].max():.2f} (' + ', '.join(f'{v:.2f}' for v in np.sort(o[:, 2])[:3]) + ')')
    o = np.array([np.log10(heaviness(t['r'], t['Mb'])) for t in K.gas().values()]); print('   12 clusters by gas, ordinary matter, at 0.1, 0.2, 0.3 of R500, lightest: ' + ', '.join(f'{v:.2f}' for v in o.min(0)[:3])); o = np.array([np.log10(heaviness(t['r'], t['Mb']))[:2] for t in K.light().values()]); print('   20 clusters by light at 100, 200 kpc, lightest: ' + ', '.join(f'{v:.2f}' for v in o.min(0)))
    for f in O.A0:
        c = O.cluster(f, 14.25); a0 = O.A0[f]
        for D in (2000., 1500., 1000.):
            gb, gc = float(c.g(np.array(D), 0)), float(c.g(np.array(D), 1)); T, _ = heat(c, D); o = []
            for x in O.RE:
                g = O.Galaxy(f, x, 'path'); r = np.geomspace(3, g.edge, 600); mb = np.interp(np.log(r), np.log(g.r), g.mb); s = G * mb / r**3; M = np.maximum(gb, G * mb / r**2)**3 / (G * s**2); e = r[np.argmax(M > 10**12.15)]; s_ = float(np.interp(e, r, s)); A = gb + gc; push = 2 / 3 * 2 * A * gc / math.log(2) / s_; o.append(f'10^{x:g} {e:.0f} kpc, push {push / T:.0f}')
            print(f'   {f}, {D:.0f} kpc: the zone that goes along reaches about, and its edge pushes by hand, in units of the heat of the gas: ' + '; '.join(o))
