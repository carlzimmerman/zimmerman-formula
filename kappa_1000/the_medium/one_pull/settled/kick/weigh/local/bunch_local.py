"""N and I of LINE_LOCAL.md. python3 -W ignore bunch_local.py <one|two> <canonical|alt> [off: l = 0 and no reach, known answer against ../smooth]
one: ../smooth/bunch_one.py's lumps, waves and energy, but the weight read as the action reads it: on each level surface of W, 1/M = (turning / 4 pi)/(flux / 4 pi G) from slopes on the surface alone; beside it all matter inside that surface added up (I).
two: ../smooth/bunch_two.py's cube, cells put in order of W and their matter added up; one longer wave more."""
import math, pathlib, sys, types
import numpy as np
H = pathlib.Path(__file__).resolve().parent; S_ = H.parent / 'smooth'; sys.path[:0] = [str(H), str(S_)]; which, f, *off = sys.argv[1:]; SOFT, REACH = (0., 1e7) if off else (5., 200.)
import surfaces as U
import bunch_one as B
G = B.G
def far(lm, lo, hi, n):
    """all matter inside r on a wide range: beyond the lump's own table by its slope there"""
    a, b = lm.x[0], lm.x[-1]; u = np.linspace(math.log(lo), math.log(hi), n); c = np.clip(u, a, b); return np.exp(u), np.exp(lm(c) + np.where(u < a, np.clip(lm(a, 1), .5, 3), np.clip(lm(b, 1), 0, 1)) * (u - c))
class Lump(B.Lump):
    def __init__(s, *a, **k):
        super().__init__(*a, **k); r, m = far(a[0], .3, 20000, 6000); W, d = U.round_(r, m, SOFT, REACH); s.W0, s.W1 = (np.interp(s.x, np.log(r), y) for y in (W, d)); s.W2 = np.interp(s.x, np.log(r), np.gradient(d, np.log(r)) / r)
    def wave(s, l, L, ph):
        w = super().wave(l, L, ph); i = np.argmax(np.abs(np.polynomial.legendre.legval(s.mu, [0] * l + [1]))); P = np.polynomial.legendre.legval(s.mu, [0] * l + [1]); d = s.rho * w['d'][:, i] / P[i]; r = s.r; W = U.smooth(r, l, d * U._vol(r), SOFT, REACH); W1 = np.gradient(W, s.dx) / r; W2 = np.gradient(W1, s.dx) / r
        P1 = np.polynomial.legendre.legval(s.mu, np.polynomial.legendre.legder([0] * l + [1])) if l else 0 * s.mu; Pt = -np.sqrt(1 - s.mu**2) * P1; Ptt = -l * (l + 1) * P + s.mu * P1; o = lambda a, b: a[:, None] * b[None]
        w['W'] = dict(N=o(W, P), r=o(W1, P), t=o(W / r, Pt), rr=o(W2, P), rt=o(W1 / r - W / r**2, Pt), tt=o(W1 / r, P) + o(W / r**2, Ptt), ff=o(W1 / r, P) - o(W / r**2, s.mu * P1)); return w
    def read(s, w, e, how):
        if how != 'whole': return super().read(w, e, how)
        R = s.r[:, None]; v = w['W']; t = (s.W1 / s.r)[:, None]; N = s.W0[:, None] + e * v['N']; r, th = s.W1[:, None] + e * v['r'], e * v['t']; rr, rt, tt, ff = s.W2[:, None] + e * v['rr'], e * v['rt'], t + e * v['tt'], t + e * v['ff']; gr, gt = (G * s.m / s.r**2)[:, None] + e * w['gr'], e * w['gt']
        turn = R**2 * ff * (th**2 * rr - 2 * r * th * rt + r**2 * tt) / (r * r + th * th)**1.5 / r; flux = R**2 * (gr * r + gt * th) / r / G        # per solid angle: dA = r^2 |DW|/(dW/dr)
        q = s.rho[:, None] * (1 + e * w['d']) * 4 * math.pi * R**3; ray = s.m[0] + np.concatenate([0 * q[:1], np.cumsum(q[1:] + q[:-1], 0) * s.dx / 2]); c = np.linspace(N[0].max(), N[-1].min(), 1500); a = [np.zeros_like(c) for _ in range(3)]
        for j in range(len(s.mu)):
            for y, z in zip(a, (turn, flux, ray)): y += s.w[j] / 2 * np.interp(c, N[:, j], z[:, j])
        M = a[1] / a[0]; k = slice(30, -30); s.off = max(s.off, float(np.abs(M / a[2] - 1)[k].max())); s.turn = max(s.turn, float(np.abs(a[0] - 1)[k].max())); return B.CubicSpline(c, np.log(np.maximum.accumulate(M)))(np.clip(N, c[0], c[-1]))
word = lambda v, a=.3, b=1.: 'PASS' if v <= a else 'STRAINED' if v <= b else 'FAIL'
if which == 'one':
    best, off_ = {}, 0
    for name, (lm, fb, rad) in B.lumps(f).items():
        o = []; bad = turn = 0
        for r0 in rad:
            q = Lump(lm, fb, B.A0[f], r0); q.off = q.turn = 0.
            for l in B.LL:
                for L in (.1, .2, .4, 1., 1.5, 2.5, 5.):
                    for ph in (0., math.pi / 2):
                        w = q.wave(l, L, ph)
                        for z in B.SZ: o.append((q.number(w, z, 'whole'), r0, l, L, z))
            bad, turn = max(bad, q.off), max(turn, q.turn)
        by = {L: max(x for x in o if x[3] == L) for L in (.1, .2, .4, 1., 1.5, 2.5, 5.)}; off_ = max(off_, bad)
        for L, x in by.items(): best[L] = max(best.get(L, -9), x[0])
        print(f'[{f}] {name}: most gained over heat, by wavelength in e-folds ' + ', '.join(f'{L:g}: {x[0]:.3f} (l = {x[2]}, {x[1]:.0f} kpc)' for L, x in by.items()) + f' | weight read against matter added up, worst {100 * bad:.2f} per cent; turning off 4 pi by at most {100 * turn:.2f} | {len(o)} waves', flush=True)
    a, b = max(v for L, v in best.items() if L <= 1), max(best.values()); print(f'[{f}] N, program one: {b:.3f} {word(b)}; up to one e-fold, as the last page asked, {a:.3f} {word(a)}\n[{f}] I: worst {100 * off_:.2f} per cent {word(100 * off_, 2, 5)}')
else:
    from scipy import fft as F
    t = (S_ / 'bunch_two.py').read_text()
    for a, b in (("('old', 'across', 'whole')", "('whole',)"), ("for lam in (.25, .5, 1.)", "for lam in (.25, .5, 1.)" if off else "for lam in (.25, .5, 1., 2.)"), ("N = q['N0'] + e * N;", "N = q['Wt'] + e * w[4];"), ("return d, back(Nk * sm),", "RR3 = RR[:, None, None]**2 + RR[None, :, None]**2 + RR[None, None]**2; RR3[0, 0, 0] = 1.; Gw = U.kern(RR3, SOFT, REACH); Gw[0, 0, 0] = -G * (1 / SOFT - 1 / REACH) / (1 - (SOFT / REACH)**2) if SOFT else Gr[0, 0, 0]; Wt = back(F.rfftn(q['rho'] * d * q['dV'], (p, p, p), workers=2) * F.rfftn(Gw, workers=2))\n    return d, back(Nk * sm),"), ("if i <= j}\n", "if i <= j}, Wt\n"), ("    d, N, g1, T1 = w\n", "    d, N, g1, T1 = w[:4]\n")): assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
    m = types.ModuleType('bunch_two_local'); m.__file__ = str(S_ / 'bunch_two.py'); m.__dict__.update(U=U, SOFT=SOFT, REACH=REACH); exec(compile(t[:t.index("if __name__ == '__main__':")], 'bunch_two', 'exec'), m.__dict__); cube = m.cube
    def cube_(f, name, r0, n): q = cube(f, name, r0, n); r, mm = far(B.lumps(f)[name][0], .3, 20000, 6000); q['Wt'] = np.interp(np.log(np.maximum(q['r'], .3 * r0)), np.log(r), U.round_(r, mm, SOFT, REACH)[0]); return q
    m.cube = cube_; sys.argv = ['x', f]; m.__name__ = '__main__'; exec(compile(t[t.index("if __name__ == '__main__':"):], 'bunch_two main', 'exec'), m.__dict__)
