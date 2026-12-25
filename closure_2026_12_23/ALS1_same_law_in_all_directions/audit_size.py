"""Audit of RFS1 and ALS1, 24 December: how much of a true change of a0 do the programs give back? Raw widths are changed by the amount that a speed change of 0.22 x (change of log a0) makes through the programs' own rule from width to speed (log speed = 0.928 x log width, 0.896 for ALFALFA's old set). Then all steps are run again.
Beside the programs' way (misses pulled in to 3 spreads, then a plain fit) a joint robust fit (nothing pulled in beforehand; pull-in only by weights inside one fit). -> audit_size.out"""
from als1_lib import *; import rfs1_lib as R; f0, o0 = R.fresh, R.old; P1 = {"A": L.NUM["width_alfalfa"]["p1"]}; PF = L.NUM["width_fashi"]["p1"]; p = CLAIM[list(CLAIM)[0]][0]
def place(d): u = B.unit(d.ra, d.dec); D0 = np.asarray(cmb(d.ra, d.dec, d.cz)) / 70; return u, D0
def pats(d): u, D0 = place(d); D = np.maximum(D0 * 10 ** mapratio(d.ra, d.dec, D0 * 70), 5.); return [u @ p, (vel(u, D) ** 2).sum(1) / 3.6e5, crowd(d.ra, d.dec, D0, d.cz.values, arcmin=1., dv=300.)]
def run(j=None, a=.1):
    def put(D_):
        for k, d in D_.items():
            if j is not None:
                f = 10 ** (.216 * a * pats(d)[j] / P1.get(k, PF))
                for c in ("W", "W20", "W50"):
                    if c in d: d[c] = d[c] * f
        return D_
    R.fresh, R.old = lambda: put(f0()), lambda: put(o0()); return R.sets()
regs = lambda q: [q.u @ p, q.x, q.y]
def joint(Q):
    t = []
    for q in Q: Z = np.c_[q.S, q.P.X, L.dummies(q.g)]; n = np.sqrt((Z ** 2).sum(0)); t.append((np.c_[q.P.e, np.stack(regs(q), 1) * q.S[:, None]], Z[:, n > 1e-9] / n[n > 1e-9], 1 / q.sp))
    h = [np.ones(len(w)) for _, _, w in t]
    for _ in range(12):
        a, b, keep = 0, 0, []
        for (Y, Z, w), hh in zip(t, h): s = w * np.sqrt(hh); T = Y - Z @ np.linalg.lstsq(Z * s[:, None], Y * s[:, None], rcond=1e-10)[0]; keep.append((T, w)); V = T * s[:, None]; a = a + V[:, 1:].T @ V[:, 1:]; b = b + V[:, 1:].T @ V[:, 0]
        c = np.linalg.solve(a, b); h = [np.minimum(1, 1.5 / np.maximum(np.abs((T[:, 0] - T[:, 1:] @ c) * w), 1e-9)) for T, w in keep]
    return c
A = run(); m0, j0 = solve(*table_(A, regs)[:2]), joint(A); say("real misses, all three beside each other: programs' way  D %+.4f, speed b %+.4f, crowding %+.4f" % (m0[0] * np.log(10), m0[1], m0[2])); say("                                         joint robust fit D %+.4f, speed b %+.4f, crowding %+.4f" % (j0[0] * np.log(10), j0[1], j0[2]))
for j, n in enumerate(("direction of Zhou 2017", "speed squared", "crowding")): a = .1 if j != 1 else .045; C = run(j, a); say(f"{n:24s} share of a planted {a} dex that comes back: programs' way {(solve(*table_(C, regs)[:2])[j] - m0[j]) / a:.3f}, joint robust fit {(joint(C)[j] - j0[j]) / a:.3f}")
save("audit_size.out")
