"""AFTER THE RESULT, no vote: W5's shortest time when the Galaxy's own pull at the Sun is counted, and the window without the smallest places. python3 posthoc.py"""
import math
import numpy as np
AU, YR, GS = 1.495978707e11, 3.15576e7, 1.32712e20; trap = getattr(np, 'trapezoid', None) or np.trapz
def lean(v, a0): n = np.linalg.norm(v, axis=-1, keepdims=True); u = n / a0; return v / n * a0 * (np.sqrt(u * u + 4 * u) - u) / 2
def worst(tau, a0, ge, phi):
    l = 3.7e5 * tau * YR; s = np.concatenate([[0], np.logspace(6, math.log10(l) + 1.7, 5000)]); w = np.exp(-s / l) / l; e = ge * a0 * np.array([math.cos(phi), math.sin(phi)])
    def at(P): q = np.stack([P[0] - s, np.full_like(s, P[1])], -1); d = np.hypot(q[:, 0], q[:, 1])[:, None] + 1e-3 * AU; return trap((lean(-GS * q / d**3 + e, a0) - lean(e[None], a0)).T * w, s)
    o = at(np.zeros(2)); return max(np.linalg.norm(at(a * AU * np.array([math.cos(t), math.sin(t)])) - o) / min(p, 5.2e-27 * a * AU) for a, p in ((1.524, 1.4e-15), (9.58, 7e-15)) for t in np.linspace(0, 2 * math.pi, 25))
for n, a0, t1 in (('canonical', 9.3603e-11, 64006), ('alt', 1.1312e-10, 64825)):
    for ge in (1e-6, 1.2):
        o = []
        for phi in ((0., math.pi / 2, math.pi) if ge > .1 else (0.,)):
            lo, hi = math.log(2e3), math.log(1e5)
            for _ in range(18): m = (lo + hi) / 2; lo, hi = (lo, m) if worst(math.exp(m), a0, ge, phi) < 1 else (m, hi)
            o.append(math.exp(hi))
        print(f'{n}: ordinary pull of the Galaxy {ge:g} a0 (along, across, against the motion): tau at least ' + ', '.join(f'{x:.0f}' for x in o) + f' years; window to 21140 years {21140/max(o):.1f} wide, without the smallest 1 per cent of places {min(t1, 46000 if n == "canonical" else 41500)/max(o):.1f} wide')
