"""PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
PA23, beside the vote: what each kind of meeting does to the Milky Way's 41 small satellites with a published orbit. GWP14's own sheet (its orbit list, flat curve 190 km/s, the law's own halo),
with the drag now following the speed as the force asks, and with the momentum a meeting really takes: the share q if they pass through each other, all of it on average if they bounce."""
import os, sys, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'closure_2026_12_23', 'GWP14_drag_and_breaking'))
from gwp14_satellites import T, G, CM, GYR
Z = [(float(x.split()[-2]), float(x.split()[-1])) for x in T.split('|')]
def F(w, form, s, b2=5.):
    u = w / 200.
    if form == 1: return max(u, .1) ** (1 - s)
    g = lambda b: b * b / (1 + 1.5 * b ** 1.65); return u * g(b2 / u ** 2) / g(b2)
def life(rp, ra, k, form, s, V=190., tmax=8.):
    r, vr, L = ra, 0., ra * math.sqrt(2 * V * V * math.log(ra / rp) / ((ra / rp) ** 2 - 1)); t = 0.; c0 = .5 * k * CM * 200 * V * V / (4 * math.pi * G)
    def f(r, vr, L): c = c0 * F(math.hypot(vr, L / r) / 1.0, form, s); return vr, L * L / r ** 3 - V * V / r - c / r ** 2 * vr, -c / r ** 2 * L
    while t < tmax:
        h = .004 * r / max(V, abs(vr)); a = f(r, vr, L); b = f(r + .5 * h * a[0], vr + .5 * h * a[1], L + .5 * h * a[2]); r, vr, L = r + h * b[0], vr + h * b[1], L + h * b[2]; t += h / GYR
        if r < 8: return t
    return tmax
if __name__ == '__main__':
    out = ["PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."]
    for n, k, form, s in (('GWP14 rule, k 75 (its sheet: 15 gone within 2 Gyr)', 75, 1, 1.), ('POL, passing through, q 0.15', 75, 1, 1.), ('YUK, passing through', 75, 2, 1.), ('DIP, passing through', 75, 1, 4 / 3), ('VDW, passing through', 75, 1, 2 / 3),
                          ('POL, bouncing, K 500', 500, 1, 1.), ('YUK, bouncing, K 500', 500, 2, 1.), ('YUK, bouncing, K 139 (dead stop, same heat)', 139, 2, 1.)):
        t = np.array([life(rp, ra, k, form, s) for rp, ra in Z]); out.append(f'{n:52s} gone within 1, 2, 4, 8 Gyr: ' + ' '.join(str(int((t < x).sum())) for x in (1, 2, 4, 8)) + ' of 41')
    print('\n'.join(out)); open(os.path.join(HERE, 'satellites.out'), 'w').write('\n'.join(out) + '\n')
