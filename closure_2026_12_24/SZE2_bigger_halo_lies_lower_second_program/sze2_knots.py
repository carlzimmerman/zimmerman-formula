"""SZE2 D12: is there calm charge in knots the law forbids? python3 -B sze2_knots.py test | python3 -B sze2_knots.py SET[,SET..]
A knot: a ball of calm charge on the line of the fall, or a ring round it (this program knows only R and z, so a lump off the line is a ring to it), radius 1.5 to 20 kpc, at least 30 bits,
its middle more than 10 kpc from both bodies of stars, whose own pull (ball G M/r^2; ring 2 G M/(2 pi Rc r)) is above 1.5 a0. If 5 per cent or more of the calm charge lies in knots at the end, the fall has no reading.
Prints no endings. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import gzip, os, re, sys
import numpy as np
from scipy.spatial import cKDTree
G = 4.49852e-6; BALLS = (1.5, 2, 3, 5, 8, 12, 20); LINE, SHARE, CLEAR, FEWEST = 1.5, .05, 10., 30
def unit(a0): return a0 * 3.15576e16 ** 2 / 3.08568e19
def knots(R, z, m, cores, a0, G=G):
    """share of the charge in knots, strongest own pull in a0"""
    a = unit(a0); X = np.c_[R, z]; T = cKDTree(X); ins = np.zeros(len(R), bool); top = 0.
    for r in BALLS:
        c = np.unique(np.floor(X / (r / 4)).astype(int), axis=0) * (r / 4) + r / 8
        ax = np.unique(np.floor(z[R < r] / (r / 4)).astype(int)) * (r / 4) + r / 8
        for ball, C in ((True, np.c_[np.zeros(len(ax)), ax]), (False, c[c[:, 0] >= r])):
            if not len(C): continue
            C = C[np.min([np.hypot(C[:, 0], C[:, 1] - b) for b in cores], axis=0) > CLEAR]
            if not len(C): continue
            n = T.query_ball_point(C, r, return_length=True); g = G * m * n / r ** 2 / a if ball else G * m * n / (np.pi * C[:, 0] * r) / a
            ok = n >= FEWEST
            if ok.any(): top = max(top, g[ok].max())
            C = C[ok & (g > LINE)]
            if len(C): ins |= cKDTree(C).query(X, distance_upper_bound=r)[0] <= r
    return ins.mean(), top
def core(z):
    c, w = np.median(z), 400.
    for _ in range(14):
        s = z[abs(z - c) < w]
        if len(s) < 50: break
        c = s.mean(); w *= .7
    return c
def places(p):
    q = p[:-4] + '.places.gz'
    return np.loadtxt(gzip.open(q, 'rt'), ndmin=2) if os.path.exists(q) else None
def look(p, a0):
    D = places(p)
    if D is None: return None
    s = open(p).read(); M = sum(map(float, re.search(r'at the end (\S+) and (\S+) calm', s).groups())); R, z, k, f, home = D[:, 0], D[:, 1], D[:, 5], D[:, 6], D[:, 8]; J = (k > 0) & (f > 0); m = M / J.sum()
    C = [core(z[(k == 0) & (home == q)]) for q in (1, 2) if ((k == 0) & (home == q)).any()]; both = knots(R[J], z[J], m, C, a0); one = [knots(R[J & (k == q)], z[J & (k == q)], m, C, a0) for q in (1, 2) if (J & (k == q)).sum() > 50]
    return dict(share=both[0], top=both[1], one=max(o[1] for o in one), forbidden=both[0] >= SHARE)
def test():
    from sze2_build import halo
    rn = np.random.default_rng(5); bad = 0; A = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
    def lay(r):
        u = 2 * rn.random(len(r)) - 1; return r * np.sqrt(1 - u * u), r * u
    def say(n, w, ok): print('  %-92s %s' % (n + ': ' + w, 'pass' if ok else 'FAIL')); return not ok
    for f in A:
        for M in ('5e9', '5e10', '1.5e11'):
            S = np.loadtxt(halo(f, M, 4)); S = S[(S[:, 4] > 0) & (S[:, 6] >= 1)]; W = S[:, 3].sum(); n = 40000; m = W / n; r = rn.choice(S[:, 0], n, p=S[:, 3] / W); r = r[r < 2000]; a = unit(A[f])
            H = [lay(r), lay(r)]; R = np.r_[H[0][0], H[1][0]]; z = np.r_[H[0][1] - 250, H[1][1] + 250]; s, t = knots(R, z, m, (-250, 250), A[f])
            bad += say('two halos of the law at rest, %s, %s Msun' % (f, M), 'share %.4f, strongest %.2f a0' % (s, t), s < .005)
            for pull, want in ((3., True), (1., False)):   # a ball of even density on the line, holding what gives this pull at its edge
                q = 5.; k = int(pull * a * q * q / (G * m)); x = lay(q * rn.random(k) ** (1 / 3)); s2, t2 = knots(np.r_[R, x[0]], np.r_[z, x[1]], m, (-250, 250), A[f]); e = k / (len(R) + k)
                if k >= FEWEST: bad += say('  and a ball of 5 kpc between them, own pull %.0f a0, %d bits' % (pull, k), 'share %.4f of %.4f laid, strongest %.2f' % (s2, e, t2), (s2 > .8 * e and t2 > 2.4) if want else s2 < .005 + s)
            q, Rc = 5., 60.; k = int(3 * a * np.pi * Rc * q / (G * m)); w, b = q * np.sqrt(rn.random(k)), 2 * np.pi * rn.random(k); s3, t3 = knots(np.r_[R, Rc + w * np.cos(b)], np.r_[z, w * np.sin(b)], m, (-250, 250), A[f]); e = k / (len(R) + k)
            if k >= FEWEST: bad += say('  and a ring 60 kpc from the line, own pull 3 a0, %d bits' % k, 'share %.4f of %.4f laid, strongest %.2f' % (s3, e, t3), s3 > .8 * e and t3 > 2.4)
            if k >= FEWEST: s4 = knots(np.r_[R, Rc + w * np.cos(b)], np.r_[z, w * np.sin(b)], m, (-250, 250), A[f], G=G / 3)[0]; bad += say('  sabotage: a third of the pull, the ring must be missed', 'share %.4f' % s4, s4 < .2 * e)
    print('ALL PASS' if not bad else '%d FAIL' % bad); return bad
if __name__ == '__main__':
    if sys.argv[1] == 'test': sys.exit(test() > 0)
    from sze2_run import SETS, TIER, path, read
    for s in sys.argv[1].split(','):
        for j in SETS[s][0]:
            for k in range(4):
                if read(path(s, j, k)):
                    d = look(path(s, j, k), {'canonical': 9.3603e-11, 'alt': 1.1312e-10}[j[0]]); print(s + TIER[k], *j, 'no places kept' if d is None else 'share %.4f strongest %.1f a0 (one mark alone %.1f) %s' % (d['share'], d['top'], d['one'], 'KNOTS, NO READING' if d['forbidden'] else 'none that count'), flush=True)
