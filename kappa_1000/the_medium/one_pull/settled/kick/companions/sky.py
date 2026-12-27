"""The real companions, taken once with CGS1's own sample program and set aside (no speed is printed here). python3 sky.py -> _external_data/kick_companions/sky.npz
Hosts: lone hydrogen galaxies with an optical redshift of their own, ordinary mass 10^9 to 10^11.4 Msun, 1,500 to 15,000 km/s, no galaxy within 500 kpc and 1,000 km/s whose stars weigh more than a third of the host. Companions: 15 to 420 kpc across, within 1,000 km/s, the radio beam's cut taken off (speeds here are optical; what the beam adds to the host's mass is a row)"""
import pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; ROOT = H.parents[5]; sys.path.insert(0, str(ROOT / 'closure_2026_12_24' / 'CGS1_companions_by_gas_share')); import cgs1_lib as L
O = ROOT / '_external_data' / 'kick_companions'; O.mkdir(exist_ok=True)
D, P, o = L.sample(mb=(9., 11.4), cz=(1500., 15000.), beam=0., iso=500., R=(15., 420.)); k = D['has'][P['i']]; P = {a: b[k] for a, b in P.items()}; h = D['lone'] & D['has']; N = L.neighbours()
# how far off is the nearest galaxy with more than a third of the host's mass in stars, out to 1,500 kpc (for a row)
u = L.xyz(D['ra'], D['dec']); t = L.cKDTree(N['u'][np.nan_to_num(N['lm']) > 8]); b = np.flatnonzero(np.nan_to_num(N['lm']) > 8); far = np.full(len(u), 1500.); idx = np.unique(P['i'])
for i in idx:
    q = b[t.query_ball_point(u[i], 2 * np.sin(1.5 / D['Dm'][i] / 2))]; q = q[(np.abs(N['cz'][q] - D['cz'][i]) < 1000) & (N['lm'][q] > D['mb'][i] - .5)]; R = L.arc(u[i], N['u'][q]) * D['Dm'][i] * 1e3 / 206264.8; R = R[R > 20]; far[i] = min(far[i], R.min(initial=1500.))
np.savez(O / 'sky.npz', mb=D['mb'], ms=D['ms'], lone=h, src=D['src'], cz=D['cz'], far=far, i=P['i'], R=P['R'], dv=P['dv'], psrc=P['src'], lm=P['lm'], s=P['s']); m = D['mb'][P['i']]
for a in np.arange(9., 11.3, .3): j = (m >= a) & (m < a + .3); l = P['lm'][j]; g = np.isfinite(l); print(f'log mass {a:.1f}: {(h & (D["mb"] >= a) & (D["mb"] < a + .3)).sum()} lone hosts, {j.sum()} companions, {g.mean():.2f} with a star mass, the middle one 10^{np.median(l[g]) - np.median(m[j]):.2f} of the host (stars over ordinary mass), a tenth above 10^{np.percentile(l[g] - m[j][g], 90):.2f}; distance {np.median(D["cz"][P["i"][j]]) / 70:.0f} Mpc')
