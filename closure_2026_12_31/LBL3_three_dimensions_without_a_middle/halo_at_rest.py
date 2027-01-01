# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""LBL3, known answer 1 and 2: a lone halo at rest on the law. Push plus wall at the place of the bits against a0[E - bS'] of RULES.md, in shells;
   depth of push, depth of wall and climb against the round integrals.   python3 -B halo_at_rest.py DUMP GAL [sx sy sz]"""
import sys, numpy as np
import bodies as B
def read(f):
    b = np.fromfile(f); hd = b[:8]; return hd, b[8:].reshape(-1, 32)
def main(f, gal, sh=(0, 0, 0), quiet=False):
    hd, q = read(f); M, Re, a, re, Ms = B.law(gal); x = q[:, :3] - np.array(sh, float); r = np.sqrt((x ** 2).sum(1)); n = x / r[:, None]
    push = (q[:, 7:10] * n).sum(1); D = B.Dlaw(B.G * Ms(r) / (r * r * B.a0)); want = B.a0 * (B.E(D) - B.bSp(D))
    side = np.sqrt(np.maximum((q[:, 7:10] ** 2).sum(1) - push ** 2, 0))
    ed = np.unique(np.concatenate([[5, 7, 10, 14, 20, 28, 40, 56, 80, 112], [.9 * re]])); ed = ed[ed <= .9 * re * 1.0001]; w = 0; rows = []
    for lo, hi in zip(ed[:-1], ed[1:]):
        s = (r >= lo) & (r < hi)
        if s.sum() < 20: continue
        t = push[s].mean() / want[s].mean() - 1; rows.append((lo, hi, s.sum(), push[s].mean(), want[s].mean(), t, side[s].mean() / want[s].mean(), push[s].std() / want[s].mean())); w = max(w, abs(t))
    # depths
    R = np.geomspace(.01, 20 * re, 200000); d = np.where(R <= re, B.Dlaw(B.G * Ms(R) / (R * R * B.a0)), 0); d[R > re] = d[R <= re][-1] * (R[R <= re][-1] / R[R > re]) ** 2
    def out(y):
        c = B.cum(y, R); return c[-1] - c
    Y, W, P = out(B.a0 * B.E(d)), out(B.a0 * B.bSp(d)), out(B.a0 * d) + d[-1] * B.a0 * R[-1]
    s = r < .9 * re; yy = [np.mean(q[s, c]) / np.mean(np.interp(r[s], R, z)) - 1 for c, z in ((15, Y), (16, W), (13, P))]
    dd = (q[s, 14] / np.interp(r[s], R, d) - 1)
    if not quiet:
        for o in rows: print('  %5.1f to %5.1f kpc: %5d bits, push %8.1f want %8.1f  off %+.3f   sideways %.3f, scatter of one bit %.3f' % o)
        print('  depth of push %+.4f, of wall %+.4f, climb %+.4f off; field at the bits %+.4f off, scatter %.3f; wall at the middle %.0f, climb %.0f, push %.0f (km/s)^2' % (*yy, dd.mean(), dd.std(), W[0], P[0], Y[0]))
    print('PUSH worst shell %.4f (between 5 kpc and 0.9 of the edge, edge %.1f); depths worst %.4f' % (w, re, max(map(abs, yy))))
    return w
if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], [float(z) for z in sys.argv[3:6]] or (0, 0, 0))
