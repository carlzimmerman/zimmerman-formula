"""What can a galaxy notice of the expansion? Three small numbers at every SPARC galaxy's last measured place, beside the extra pull it shows.
Arithmetic on public tables, no fit, no vote."""
import math, os, pathlib
import numpy as np
root = pathlib.Path(os.environ.get('SPARC_DIR', pathlib.Path(__file__).resolve().parents[2] / 'closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc'))
c, G, Mpc = 299792458.0, 6.6743e-11, 3.0856775814913673e22
H = 67.4e3 / Mpc * math.sqrt(0.6847); Gyr = 3.15576e16
print(f'expansion rate of dark energy alone: 1/H = {1/H/Gyr:.1f} Gyr; its heat in time: 2 pi/H = {2*math.pi/H/Gyr:.0f} Gyr; c/H = {c/H/Mpc:.0f} Mpc')
R = []
for l in (root / 'SPARC_Lelli2016c.mrt').read_text().splitlines():
    p = l.split()
    if len(p) < 18 or not (p[1].lstrip('-').isdigit() and p[4].isdigit() and p[17].isdigit()): continue
    f = root / 'rotmod' / (p[0] + '_rotmod.dat')
    if not f.exists() or p[17] == '3' or float(p[5]) < 30: continue
    a = np.array([[float(z) for z in x.split()[:6]] for x in f.read_text().splitlines() if x.strip() and x[0] != '#']); a = a[(a[:, 1] > 0) & (a[:, 2] < 0.1 * a[:, 1])]
    if len(a) == 0: continue
    r, v, _, vg, vd, vb = a[-1]; w = v * 1e3 / (r * Mpc / 1e3); gn = (vg * abs(vg) + 0.5 * vd**2 + 0.7 * vb**2) / v**2
    if gn <= 0: continue
    R.append((2 * math.pi / w / Gyr, H / w, r * Mpc / 1e3 * H / c, v * 1e3 / c, 2 * math.pi * w / H / math.log(10), 1 / gn - 1))
R = np.array(R)
for n, k in (('one turn, Gyr', 0), ('H/w: growth of space per radian of the turn', 1), ('r H/c: size against the horizon', 2), ('v/c: share of light speed gained per radian', 3),
             ('heat at the turning rate: 10 to the minus', 4), ('extra pull over the pull of ordinary matter', 5)):
    x = R[:, k]; print(f'{n:48s} smallest {x.min():9.3g}   middle {np.median(x):9.3g}   largest {x.max():9.3g}')
e = R[:, 1:4].max(1); f = R[:, 5] / e; ok = R[:, 5] > 0
print(f'{len(R)} galaxies; {int((R[:,5]>0.5).sum())} show an extra pull above half of the ordinary one')
print(f'extra pull over the largest of the three small numbers: middle {np.median(f[ok]):.0f}, smallest {f[R[:,5]>0.5].min():.0f} among those; over the square of H/w: middle {np.median((R[:,5]/R[:,1]**2)[ok]):.1e}')
q = (.456, .053); print('0.158 as a number of the medium: s = energy over stiffness = 4 pi/kappa^2 =', ', '.join(f'{4*math.pi/k**2:.1f}' for k in (q[0], q[0]+2*q[1], q[0]-2*q[1])), '(middle, 2 errors)')
print('1/(2 pi) is s = 6 pi^2 =', round(6*math.pi**2, 1), '; 1/6 is s = 54 ; kappa 1/2 is s = 16 pi =', round(16*math.pi, 1))
# the shape as available work: dual energy y - ln(1+y) = work to be had from a body of fixed heat capacity at T0(1+y) in surroundings at T0
y = np.logspace(-3, 3, 7); T = np.linspace(1, 1 + y, 200001); print('available work, summed step by step, against y - ln(1+y): largest miss', f'{np.max(np.abs(((2 - 1/T[1:] - 1/T[:-1]) / 2 * np.diff(T, axis=0)).sum(0) / (y - np.log1p(y)) - 1)):.0e}')
print('kappa if pull and empty space heat by the same rule: added', round(math.sqrt(8*math.pi/3), 3), '; joined as sqrt(g^2 + c^2 H^2), extra pull at y = 0.01 is', f'{(lambda t: .01/t*(1-1/t))(math.sqrt(1+1e-4)):.1e}', 'where the law needs 0.0099')
