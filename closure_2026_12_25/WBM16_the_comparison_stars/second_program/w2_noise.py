"""WBM16 second program, step 4: whole-star positions without any hidden star, through the same finder and halves.
 python3 -B w2_noise.py TURNS|MATCHED variant part parts sets        -> noise_<recipe>_<variant>_<part>.npz
 python3 -B w2_noise.py tune variant|pairs                              -> more_<variant>.npz: size of the random bend per bin of brightness
TURNS: left-overs of the 9-number path (put back to full size), signs turned block by block. MATCHED: the same plus a random bend, spread like the errors of the star's own bend, its size set in each bin so that the middle D of whole stars is the real one.
Visits used: those of the real star. Extra error: found anew each time."""
from w2_lib import *
from w2_world import *


def root(cov):
    """triangle root of (ee, en, nn)"""
    a = np.sqrt(cov[:, 0]); b = cov[:, 1] / a; return a, b, np.sqrt(np.maximum(cov[:, 2] - b * b, 0))


def make(S, T, v, rows, g, more, n, add=None, halves=True, firm=None, gauss=False):
    """n sets for the stars rows: D whole and in halves, (n, star). gauss: plain Gaussian errors of the star's own size in place of the turned left-overs. add: function (piece of rows, positions in rows, ok, set) -> path to add (hidden stars)"""
    D = np.zeros((n, len(rows)), np.float32); H = np.zeros((n, len(rows), 2), np.float32); A = np.zeros((n, len(rows), 2, 2), np.float32); x = np.zeros((n, len(rows)), np.float32); pos = np.full(len(S.ids), -1); pos[rows] = np.arange(len(rows))
    for q in S.pieces(rows):
        ok, X = S.design(q); _, e, r, use, blk = S.pad(q, S.V["e"], T[v + "|r"].astype(float), T[v + "|use"], S.blk); k = pos[q]; a, b, c = root(T[v + "|cov"][q]); sg = signs(g, S, q, n); m = np.sqrt(np.maximum(more[k], 0))
        for i in range(n):
            z = g.standard_normal((2, len(q))) * m; base = g.standard_normal(ok.shape) * np.where(ok, np.sqrt(e * e + T[v + "|s2"][q][:, None]), 0) if gauss else r * sg[i]; w = base + X[..., 5] * (a * z[0])[:, None] + X[..., 6] * (b * z[0] + c * z[1])[:, None]
            if add is not None: w = w + add(q, k, ok, i)
            o = whole(X, w, e, ok, use.astype(bool)); D[i, k] = o["D"]; x[i, k] = (o["R"][:, 5:9, 9] ** 2).sum(1) / o["iv"].sum(1)
            if firm is not None:
                for j in np.flatnonzero(o["D"] > 11): firm[i, k[j]] = firmness(X, w, o, blk, j)
            if halves:
                for h in (0, 1): H[i, k, h], A[i, k, h], good = half(X, w, o["iv"], blk % 2 == h, o["c9"], o["nu"])
    return D, H, A, x


def tune(Q, v, rows, b, real, sets=5, ratio=1.):
    """size of the random bend per bin: middle D of the sets = ratio x the real one"""
    S, T = Q.S, Q.T; g = np.random.default_rng(5); m0 = np.mean([middles(d, b) for d in make(S, T, v, rows, g, np.zeros(len(rows)), sets, halves=False)[0]], 0); more = np.maximum(real * ratio - m0, 0)
    for _ in range(2): m1 = np.mean([middles(d, b) for d in make(S, T, v, rows, g, more[b], sets, halves=False)[0]], 0); more = np.where(more > 0, np.maximum(more + (real * ratio - m1), 0), 0)
    return m0, more


if __name__ == "__main__":
    Q = Sample(); v = sys.argv[2]; Q.S.set_blocks(10. if v == "b10" else 4.); nol = Q.nol
    if sys.argv[1] == "tune" and v == "pairs":
        rows = np.unique(np.r_[Q.i, Q.j]); m0, more = tune(Q, "base", rows, Q.bP[rows], Q.k["base"][1]); np.savez(os.path.join(OUT, "more_pairs.npz"), turns=m0, more=more); say("our pairs: middle of D, real", np.round(Q.k["base"][1], 3), "\n  signs turned", np.round(m0, 3), "\n  random bend added", np.round(more, 3))
    elif sys.argv[1] == "tune":
        m0, more = tune(Q, v, nol, Q.bF[nol], Q.k[v][0]); np.savez(os.path.join(OUT, "more_%s.npz" % v), turns=m0, more=more); say(v, "middle of D, real", np.round(Q.k[v][0], 3), "\n  signs turned", np.round(m0, 3), "\n  random bend added", np.round(more, 3))
    else:
        rec, _, part, parts, sets = sys.argv[1:]; part, parts, sets = int(part), int(parts), int(sets); rows = nol[part::parts]; more = np.load(os.path.join(OUT, "more_%s.npz" % v))["more"][Q.bF[rows]] * (rec == "MATCHED"); D, H, A, x = make(Q.S, Q.T, v, rows, np.random.default_rng([16, part, rec == "MATCHED", {"base": 0, "b10": 1, "nom": 2}[v]]), more, sets)
        np.savez(os.path.join(OUT, "noise_%s_%s_%d.npz" % (rec, v, part)), rows=rows, D=D, H=H, **(dict(A=A) if rec == "TURNS" else {})); say(rec, v, part, "stars", len(rows), "sets", sets)
