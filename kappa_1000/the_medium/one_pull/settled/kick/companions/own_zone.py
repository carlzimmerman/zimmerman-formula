"""Does a companion that brings its own settled zone gain the kick? (LINE_COMPANIONS.md)
The tie's energy is -eps/(4 pi G) times the volume where f(T) = 1. For a round lump T = g_N/r. Away from roundness T must be a number made from the tide (the matrix of second slopes of ordinary gravity's potential) that gives g_N/r back
for a round lump. Three such numbers: its largest eigenvalue, its middle one, and the mean of the two. All three are tried.
Any mix a x largest + (1 - a) x middle does it too, so a = 1, .75, .5, 0 are carried on.
Two round lumps, a host (mass 1) and a companion (mass m), a distance d apart; volume V(d), by sums over a fine grid round the axis. Gain of the companion, in units of v_k^2/2 per unit of its mass: [V(d) - V(far)] / (m / rho_mark).
compact: the companion's matter lies inside its own zone (half of it inside a quarter of the zone). loose: the same mass spread so thin (a third of the mark's mean density) that it has no zone.
python3 own_zone.py | own_zone.py table -> own_zone.npz: gain over place, for the tracers"""
import sys
import numpy as np
def lump(M, s, rs, n):
    """mass inside s and density over rho_mark of a round lump: M(<s) grows as s up to rs (n = 1) or as s^3 (n = 3), nothing outside. Units: mark's mean density 3/(4 pi), so T/mark = M(<s)/s^3"""
    x = np.minimum(s / rs, 1); m = M * x**n; return m, np.where(s < rs, n * m / np.maximum(s, 1e-12)**3 / 3, 0)
def field(d, m, kind, L=3.2, h=.01, w=.1):
    """volumes (host's edge at 1) for the choices a = 1, 0, .5, .75; the grid is finer round a small companion"""
    rc = m**(1 / 3); V = np.zeros(4)
    def add(z0, z1, R1, h, hole=None):
        z = np.arange(z0 + h / 2, z1, h); R = np.arange(h / 2, R1, h); Z, Q = np.meshgrid(z, R, indexing='ij'); dv = 2 * np.pi * Q * h * h
        if hole: dv = np.where((np.abs(Z - hole[0]) < hole[1]) & (Q < hole[1]), 0, dv)
        tz = tq = tzq = ta = 0
        for c, (M, rs, n) in ((0, (1., .5, 1)), (d, (m, .25 * rc, 1) if kind == 'compact' else (m, 3**(1 / 3) * rc, 3))):
            s = np.hypot(Z - c, Q); mi, rho = lump(M, s, rs, n); T = mi / s**3; k = 3 * rho - 3 * T; nz, nq = (Z - c) / s, Q / s; tz = tz + T + k * nz * nz; tq = tq + T + k * nq * nq; tzq = tzq + k * nz * nq; ta = ta + T
        a = (tz + tq) / 2; b = np.sqrt(((tz - tq) / 2)**2 + tzq**2); e = np.sort(np.stack([a + b, a - b, ta]), 0); f = lambda T: np.clip((T - (1 - w)) / (2 * w), 0, 1)
        return np.array([(f(x) * dv).sum() for x in (e[2], e[1], (e[2] + e[1]) / 2, .75 * e[2] + .25 * e[1])])
    b = min(2.5 * rc, .9); b = np.ceil(b / h) * h; c = np.round(d / h) * h; V += add(-1.6, max(1.6, d + 1.6), 1.6, h, (c, b)); V += add(c - b, c + b, b, h / 5); return V
if __name__ == '__main__':
    if sys.argv[1:] == ['table']:
        x = np.unique(np.round(np.r_[np.arange(.1, .6, .05), np.arange(.6, 1.4, .025), np.arange(1.4, 3.01, .1)], 3)); ms = np.array([.003, .01, .03, .1, .3]); g = np.array([[(field(d, m, 'compact') - field(6., m, 'compact')) / (4 * np.pi / 3 * m) for d in x] for m in ms])      # companion's mass, place, choice
        np.savez('own_zone.npz', x=x, m=ms, a=np.array([1., 0., .5, .75]), g=g); rough = np.abs(np.diff(g, 2, axis=1)).max(); print('table made; least and most gain by choice (a = 1, 0, .5, .75) and companion mass', ms); print(np.round(g.min(1), 2).tolist(), np.round(g.max(1), 2).tolist(), 'largest second difference', round(float(rough), 2)); sys.exit()
    print('gain of the companion in units of v_k^2/2 (1 = the full kick); T = largest / middle eigenvalue / mean of the two / three quarters largest')
    for m in (.1, .01, .003):
        for kind in ('loose', 'compact'):
            far = field(6., m, kind); u = 4 * np.pi / 3 * m
            print(f'companion of {m:g} of the host, {kind:7s}: ' + '; '.join(f'at {d:g} of the edge ' + '/'.join(f'{x:+.2f}' for x in (field(d, m, kind) - far) / u) for d in (2.5, 1.5, 1.2, 1., .8, .6, .4, .2)), flush=True)
