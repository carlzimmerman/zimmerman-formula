"""Does program one drag the zone along with its grid? (LINE_SWITCH.md, the check that came first)
fall.py with one change: no new place may ever light. Then a zone, whose places stand still, must be left behind whole, whatever the switch time. python3 dragged.py <main|quick|quicker> [...]
No pull is needed for this, so only the streaming of q is run, with the program's own lines, grid, steps and speeds."""
import math, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; __file__ = str(H / 'fall.py'); T = (H / 'fall.py').read_text(); exec(compile(T[:T.index("def tell(f, w, x, o):")], str(H / 'fall.py'), 'exec'))
def zone(x, tau, step, f='canonical', stop=1000.):
    g = Galaxy(f, x, 'path'); s = Sky(2 * g.edge, A0[f]); c = cluster(f, 14.25); d = np.hypot(s.X, s.P); q = (d < g.edge).astype(float); D, V, way = 5000., 0., 0.; vz = 4 / 3 * math.pi * g.edge**3; o = []; see = [4500., 4000., 3000., 2000., 1000.]; SZ = step
    while D > stop:
        dt = min(.02, SZ / max(V, 1)); V += dt * float(c.g(np.array(D), 0) + c.g(np.array(D), 1)); step = V * dt; D -= step; way += step
        k = np.clip(np.searchsorted(s.x, s.x + step) - 1, 0, s.nx - 2); w = ((s.x + step - s.x[k]) / (s.x[k + 1] - s.x[k]))[:, None]; q = np.where(s.X + step > s.x[-1], 0, (1 - np.minimum(w, 1)) * q[k] + np.minimum(w, 1) * q[k + 1])      # fall.py, word for word
        up = q > .5; q += (up - q) * (1 - math.exp(-dt / tau))      # fall.py without the price: nothing new lights
        if see and D <= see[0]:
            z = see.pop(0); true = 1 - 1.5 * (way / 2 / g.edge) + .5 * (way / 2 / g.edge)**3 if way < 2 * g.edge else 0.; o.append(f'{z:.0f}: {(s.V * ((q > .5) & (d < g.edge))).sum() * 2 * math.pi / vz:.3f} ({true:.3f})')
    return '; '.join(o)
print('share of the zone round the galaxy that is lit, though nothing may light; in brackets what is right (two balls so far apart)')
for w in sys.argv[1:]:
    for x in (10., 11., 11.5): print(f'   {w:8s} 10^{x:g}, distance from the cluster in kpc: ' + zone(x, ROWS[w].get('tau', TAU), ROWS[w].get('step', 6.)), flush=True)
