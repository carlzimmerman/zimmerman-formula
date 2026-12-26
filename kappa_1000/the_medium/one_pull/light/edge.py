"""Third look at where the resting zone ends, no law and no program: outside the zone everything falls freely, so the edge is where a freely falling patch stops stretching, d(r^2 v)/dr = 0. Same patches as runs.py. python3 edge.py"""
import math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
G, H0, OM = 4.49850e-6, .674 * .1022712, .315; OL = 1 - OM; RHO = 3 * H0**2 * OM / (8 * math.pi * G); tof = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5); H = pathlib.Path(__file__).resolve().parent
H = H.parents[3] / '_external_data' / 'one_pull_light'; A, B, F = np.load(H / 'runs_main.npz'), np.load(H / 'second_runs.npz'), np.load(H / 'runs_fine.npz'); a = 1 / 31.; Hi = H0 * math.sqrt(OM / a**3 + OL)
def patch(lm, share, z=.2):
    zc = float(np.interp(lm, [9, 10, 11, 12], [2.5, 2, 2, 1.5])); Mg = 10**lm * (1 + share); x = np.geomspace(.3, 60, 1200); p = 1.686 * (1 + zc) / 31. * math.sqrt(2) / np.sqrt(x**.3 + x * x); r = (3 * x * Mg / (4 * math.pi * RHO / a**3 * (1 + p)))**(1 / 3); v = Hi * r * (1 - p / 3); hit = lambda t, y: y[0] - .02 * r[k]; hit.terminal = True; R, V = [], []
    for k in range(0, 1200, 4):
        s = solve_ivp(lambda t, y: [y[1], -G * x[k] * Mg / y[0]**2 + OL * H0**2 * y[0]], (tof(30.), tof(z)), [r[k], v[k]], events=hit, rtol=1e-8, atol=1e-8)
        if s.status == 0: R.append(s.y[0, -1]); V.append(s.y[1, -1])
    R, V = np.array(R), np.array(V); j = np.argmax(np.where(V < 0, R, 0)); ta = R[j]; o = np.nonzero(np.diff(R) <= 0)[0]; i0 = o[-1] + 1 if len(o) else 0; q = np.gradient(R[i0:]**2 * V[i0:], R[i0:]); n = np.nonzero(q < 0)[0]; return ta, (R[i0:][n[-1]] if len(n) else math.nan)
for s in (5.41, 29.):
    print(f'cold {s:g}, z = 0.2: log mass: turns round / stops stretching | program one as read, with 480 shells, program two, kpc')
    for lm in (9.5, 10., 10.5, 11., 11.5): t, k = patch(lm, s); print(f'  {lm:g}: {t:.0f} / {k:.0f} | {A[f"canonical {s:g} {lm:.3f} 02"][0, 5]:.0f}, {F[f"canonical {s:g} {lm:.3f} 02"][0, 5]:.0f}, {B[f"canonical {s:g} {lm:.2f}"][0, 2]:.0f}')
