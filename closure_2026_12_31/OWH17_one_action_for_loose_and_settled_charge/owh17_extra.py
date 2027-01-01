#!/usr/bin/env python3
"""OWH17, checks added after the freeze, none with a vote (DEPARTURES.md, D8).   nice -n 10 python3 -B owh17_extra.py   -> owh17_extra.out
1. Is A3's largest miss the finite mass of the bit? 64 cells, mass halved and doubled.  2. The push on loose charge among 100 galaxies, by differences of W written out anew, by a plain count, and averaged over spheres.  3. Three of the boxes with 169 waves in the place of 81.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import io, contextlib, tempfile, numpy as np, owh17_law as L, owh17_slow as S
HERE = os.path.dirname(os.path.abspath(__file__)); LG = []
def say(s=""): LG.append(s); print(s, flush=True)


def mass():
    say("\n1. Loose to halo 2, a bit in the loose lump (A3's worst line): y_2 - y_0 against the change of F over m, 64 cells")
    for m in (1e-3, 5e-4, 2.5e-4):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()): S.MB, S.HERE, S.LG, S.bad = m, d, [], []; S.main(64)
        o = [l for l in S.LG if "loose to halo 2" in l and "loose lump" in l][0]; say("  mass %.2e: %s" % (m, o.split("halo 2: ")[1]))


def crowd():
    say("\n2. 100 galaxies as in owh17_energy.py (another draw), canonical: push outward on loose charge, middle of 300 places, in a0"); r = np.random.default_rng(5); u = lambda m: (lambda v: v / np.linalg.norm(v, axis=1)[:, None])(r.normal(size=(m, 3))); G_, MS, Mpc, a0, N = 6.6743e-11, 1.98892e30, 3.0856776e22, L.FOOT["canonical"], 100
    g = u(N) * r.random(N)[:, None] ** (1 / 3); M = 10 ** r.uniform(np.log10(5e10), np.log10(5e12), N); x = u(300) * r.random(300)[:, None] ** (1 / 3); d = g[None] - x[:, None]; q = np.linalg.norm(d, axis=-1); rt = np.sqrt(G_ * M * MS / a0 / L.D0) / Mpc; K = d / q[..., None] * (G_ * M * MS / a0 / Mpc ** 2 / np.maximum(q, .3 * rt) ** 2)[..., None]; n0 = -x / np.linalg.norm(x, axis=1)[:, None]
    def W(A):
        a = np.linalg.norm(A, axis=-1); w = L.U(a).copy()
        for k in range(N): w += L.U(np.linalg.norm(A + K[:, k], axis=-1)) - L.U(a)
        return w
    for f in (.5, .8, .95, .99, 1.01, 1.2):
        A = f * L.D0 * n0; h = 2e-6; fd = (W(A + h * n0) - W(A - h * n0)) / (2 * h); G = L.field(np.concatenate([A[None], np.moveaxis(K, 1, 0)]).transpose(0, 2, 1), b=0.)[1][0].T; c = np.median((np.linalg.norm(A[:, None] + K, axis=-1) > L.D0).sum(1)); say("  loose pull %.2f of the threshold: %.3f by differences, %.3f by the slope; %d of 100 halos lift the sum over the threshold%s" % (f, np.median(fd), np.median((G * n0).sum(-1)), c, ", times 0.08: %.2f" % (.08 * c) if f < 1 else ""))


def spheres():
    say("\n   Averages over whole spheres. grad y_0 and a0 x W's slope with D_0 have the same divergence, so by Gauss's theorem the same mean outward part on every sphere: no estimate. Loose pull f x threshold inside 1 Mpc, 1/r^2 outside; mean of four draws (least to most), push outward in a0 at 0.3, 0.6, 0.9 Mpc")
    G_, MS, Mpc = 6.6743e-11, 1.98892e30, 3.0856776e22; r = np.random.default_rng(7); u = r.normal(size=(1500, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    def draw(N, seed): r = np.random.default_rng(seed); v = r.normal(size=(N, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; return v * r.random(N)[:, None] ** (1 / 3), 10 ** r.uniform(np.log10(5e10), np.log10(5e12), N)
    def slope(x, g, M, a0, f):
        q = np.linalg.norm(x, axis=-1); A = -x / q[:, None] * (f * L.D0 * np.minimum(1, q ** -2.))[:, None]; e = lambda T: T * (lambda t: L.E(t) / np.maximum(t, 1e-300))(np.linalg.norm(T, axis=-1))[:, None]; o = (1 - len(M)) * e(A)
        for gk, m in zip(g, M): d = gk - x; q = np.linalg.norm(d, axis=-1); rt = np.sqrt(G_ * m * MS / a0 / L.D0) / Mpc; o = o + e(A + d / q[:, None] * (G_ * m * MS / a0 / Mpc ** 2 / np.maximum(q, .3 * rt) ** 2)[:, None])
        return o
    for foot in ("canonical", "alt"):
        a0 = L.FOOT[foot]; say("   %s (all of a cluster of 5e14 Msun pulls inward with %.2f a0 at 1 Mpc, loose charge at the threshold with %.3f)" % (foot, G_ * 5e14 * MS / Mpc ** 2 / a0, L.D0))
        for N in (10, 100):
            for f in (.6, .8, .9, .95, .99, 1.01, 1.2): o = [[-(slope(R * u, *draw(N, s), a0, f) * u).sum(-1).mean() for s in range(4)] for R in (.3, .6, .9)]; say("     N = %3d, f = %.2f: %s" % (N, f, "; ".join("%+.3f (%+.3f to %+.3f)" % (np.mean(q), min(q), max(q)) for q in o)))


def boxes():
    say("\n3. owh17_box.py with 72 x 72 points and 169 waves, so 337 conditions"); s = open(os.path.join(HERE, "owh17_box.py")).read(); a = "n, KM, kap = 48, 4, 4."; i = s.index("((1, .05, 0)"); j = s.index("(4, 1.5, 0))") + len("(4, 1.5, 0))"); assert a in s
    with tempfile.TemporaryDirectory() as d: s = (s[:i] + "((1, .7, 0), (3, .7, 1.), (4, 1.5, 0))" + s[j:]).replace(a, "n, KM, kap = 72, 6, 4."); ns = {"__name__": "finer", "__file__": os.path.join(d, "x.py")}; exec(compile(s, "box", "exec"), ns); f = io.StringIO(); exec("def say(s=''): LG.append(s)", ns); ns["main"]()
    [say("  " + l) for l in ns["LG"] if l.startswith(("PASS", "FAIL"))]; say("  %s" % ("all as wanted" if not ns["bad"] else "not as wanted: " + ", ".join(ns["bad"])))


if __name__ == "__main__": say("OWH17, extra checks without a vote. " + L.END); mass(); crowd(); spheres(); boxes(); say("\n" + L.END); open(os.path.join(HERE, "owh17_extra.out"), "w").write("\n".join(LG) + "\n")
