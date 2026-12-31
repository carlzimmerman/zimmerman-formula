"""Beside, after the reading, no vote: X-COP with all 12 clusters. Five have no star-mass file on disk (A1644, A2255, A3158, A3266, RXC1825);
for them stars are put at 0.15 of the gas mass, as HIFLUGCS's row. python3 -I beside_xcop12.py"""
import os, sys, json, pathlib
import numpy as np
from astropy.io import fits
H = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(H)); sys.argv = ['crr1.py', 'x']; import crr1 as C
def xcop12():
    R5 = json.load(open(C.DATA / 'xcop' / 'xcop_r500_ettori2019.json')); out = []
    for name in sorted(os.listdir(C.DATA / 'xcop')):
        p = C.DATA / 'xcop' / name
        if not (p / f'{name}_hydro_mass.fits').exists(): continue
        with fits.open(p / f'{name}_hydro_mass.fits') as h: hm = h[1].data.copy(); r500 = float(h[1].header['R500'])
        with fits.open(p / f'{name}_fgas_profile.fits') as h: gas = h[1].data.copy(); rg = float(h[1].header['R500'])
        r = r500 * 10**np.linspace(-1, 0, 10); M = C.li(hm['RADIUS'], hm['M_FORW'], r); eM = C.li(hm['RADIUS'], hm['EM_FORW'], r); Mg = C.li(gas['RADIUS'] * rg, gas['MGAS'], r)
        if (p / f'{name}_mstar.fits').exists():
            with fits.open(p / f'{name}_mstar.fits') as h: st = h[2].data.copy()
            Mst = C.li(st['RADIUS'], st['MSTAR'], r); own = True
        else: Mst = .15 * Mg; own = False
        k = np.isfinite(M + eM + Mg + Mst); r, M, eM, Mg, Mst = r[k], M[k], eM[k], Mg[k], Mst[k]; g = lambda m: C.G * m * C.MS / (r * C.KPC)**2; e = R5.get(name, {}); M5 = C.li(hm['RADIUS'], hm['M_FORW'], np.array([r500]))[0]
        out.append(dict(name=name + ('' if own else ' (stars 0.15 gas)'), r=r, gb=g(Mg + Mst), go=g(M), sig=np.maximum(eM / M / np.log(10), .02), coh=eM / M, M500=e.get('M500', np.nan) * 1e14, z=e.get('z', np.nan), fgas=float(Mg[-1] / M[-1]), Mb=float(Mg[-1] + Mst[-1]), V=float(np.sqrt(C.G * M5 * C.MS / (r500 * C.KPC)) / 1e3)))
    return out
G5 = C.scales(C.sparc(.5)); S = C.scales(xcop12()); o = C.words(S, G5, 'X-COP 12', ('M500', 'z', 'fgas')); C.show('X-COP, all 12 (beside, no vote)', o)
for q in S: print(f'   {q["name"]:28s} log A {q["la"]:+.3f} +- {q["ela"]:.3f}')
