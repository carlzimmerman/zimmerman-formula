"""WBM31, step 1: the census's companions put on the real visits of our stars, on noise without a hidden star, through the finder of WBM16's second program. No real bend and no real speed is read here.
 python3 -B wbm31_sky.py pairs|field first last     -> _external_data/wbm31/sky_<where>_<first>.npz
Every star gets one companion in every set (even in ln a, 0.5 to 1000 au, and in q, 0.1 to 1); no cut is made here, all that the cuts and the census's number need is kept beside it.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ["W2_MODE"] = "real"; ARG = sys.argv[1:]; sys.argv = ["x", "none"]
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "../..")); C25 = os.path.join(ROOT, "closure_2026_12_25"); O31 = os.path.join(ROOT, "_external_data", "wbm31"); os.makedirs(O31, exist_ok=True)
sys.path.insert(0, os.path.join(C25, "WBM16_the_comparison_stars", "second_program"))
import numpy as np
from w2_world import Sample
from w2_noise import make
import w2_sky as K2, w2_lib as L2
sys.path.insert(0, os.path.join(C25, "WBM20_companion_census"))
import wbm20_hide as HD
ALO, AHI = .5, 1000.; WIDEN = np.log(AHI / ALO) / np.log(HD.AHI / HD.ALO)          # HD.rate counts draws even in ln a from 0.5 to 6000 au


def companion(G, dist, g):
    """as wbm20_hide.library, but with an orbit of its own that can be followed at any time"""
    n = len(G); MG = G - 5 * np.log10(dist / 10); ml = HD.mass(MG); a = np.exp(g.uniform(np.log(ALO), np.log(AHI), n)); q = g.uniform(.1, 1, n); P = np.sqrt(a ** 3 / (ml * (1 + q))); C = dict(om=g.uniform(0, 2 * np.pi, n), Om=g.uniform(0, 2 * np.pi, n), ci=g.uniform(-1, 1, n), M0=g.uniform(0, 2 * np.pi, n), e=np.where(P < 12 / 365.25, 0, .95 * g.random(n) ** .7), Pyr=P)
    u, v = K2.orbit(C, np.zeros((n, 1))); am = a * 1e3 / dist; rho = np.hypot(u, v)[:, 0] * am / 1e3; far = rho > .4; M1 = MG.copy(); mg = HD.RC1.mg_of_mass_ext
    for _ in range(12): l = np.where(far, 0, 10 ** (-.4 * (mg(q * HD.mass(M1)) - M1))); l = np.where(np.isfinite(l), l, 0); M1 = MG + 2.5 * np.log10(1 + l)
    m1 = HD.mass(M1); m2 = mg(q * m1); C.update(a=a, q=q, m=ml, rho=rho, dG=m2 - M1, G2=m2 + 5 * np.log10(dist / 10), lP=np.log10(P * 365.25), up=m1 * (1 + q) / ml, amp=am * (l / (1 + l) - q / (1 + q))); return C


def main(where, first, last):
    Q = Sample(); S, T = Q.S, Q.T; S.set_blocks(4.); n = last - first; field = where == "field"; g = np.random.default_rng([31, field, first]); P = K2.WL.load("U"); pr = Q.w["pairs"]; P = {k: x[pr] for k, x in P.items() if isinstance(x, np.ndarray) and len(x) == 7386}; m = len(pr)
    if field: rows = Q.nol; b = Q.bF[rows]; real = Q.k["base"][0]; more = K2.load(os.path.join(L2.OUT, "more_base.npz"))["more"][b]; dist = 1000 / Q.C["parallax"][rows]; sep = np.random.default_rng(31).choice(P["sep"], len(rows))
    else: rows = np.r_[Q.i, Q.j]; b = Q.bP[rows]; more = K2.load(os.path.join(L2.OUT, "more_pairs.npz"))["more"][b]; dist = np.r_[P["d"], P["d"]]; sep = np.r_[P["sep"], P["sep"]]
    N = len(rows); CC = [companion(Q.G[rows], dist, g) for _ in range(n)]; mu = np.zeros((n, N, 2), np.float32)

    def add(q, k, ok, i):
        C = {x: y[k] for x, y in CC[i].items()}; _, t, s, c, e, use = S.pad(q, *(S.V[x] for x in "tsce"), T["base|use"]); e_, n_ = K2.orbit(C, t); W = np.where(ok, (e_ * s + n_ * c) * C["amp"][:, None], 0)
        if not field: _, X = S.design(q); iv = use / (np.where(ok, e * e, 1) + T["base|s2"][q][:, None]); Y = X[..., :5] * iv[..., None]; K = np.swapaxes(Y, 1, 2) @ X[..., :5] + 1e-12 * np.eye(5); mu[i, k] = np.linalg.solve(K, np.einsum("nvi,nv->ni", Y, W)[..., None])[:, 3:5, 0]
        return W
    seed = [312, field, first]; F1, F0 = (np.full((n, N), np.nan, np.float32) for _ in range(2)); D1, _, _, x1 = make(S, T, "base", rows, np.random.default_rng(seed), more, n, add, False, F1); D0, _, _, x0 = make(S, T, "base", rows, np.random.default_rng(seed), more, n, None, False, F0)
    O = dict(rows=rows, b=b, dist=dist, sep=sep, G=Q.G[rows], D1=D1, D0=D0, F1=F1, F0=F0, x1=x1 / Q.one[rows], x0=x0 / Q.one[rows])
    for k in ("a", "q", "m", "rho", "dG", "G2", "lP"): O[k] = np.array([C[k] for C in CC], np.float32)
    if not field:                                                # the pair's speed if this one companion is there: Newton's orbit, false motion, the pair finder's limit
        pool = np.load(os.path.join(L2.EXT, "wbm5/sky_nohidden.npz"))["U|N"][:, pr].astype(float); O["v"], O["vok"] = np.zeros((n, N), np.float32), np.zeros((n, N), bool); ax = np.tile(P["axis"], 2); two = lambda x: np.tile(x, 2); ml = CC[0]["m"]; tot = two(ml[:m] + ml[m:])
        for i, C in enumerate(CC):
            up = np.sqrt((tot + (C["up"] - 1) * ml) / tot); d = mu[i] * two(P["u"])[:, None]; w = g.random(N) * 2 * np.pi; s0 = pool[g.integers(0, len(pool), N), two(np.arange(m))] * up; X_, Y_ = s0 * np.cos(w) + d[:, 0] * np.cos(ax) + d[:, 1] * np.sin(ax), s0 * np.sin(w) - d[:, 0] * np.sin(ax) + d[:, 1] * np.cos(ax); sp = np.hypot(X_, Y_); O["v"][i] = sp; O["vok"][i] = sp < two(P["lim"]) + 2 * np.sqrt((X_ * two(P["long"])) ** 2 + (Y_ * two(P["short"])) ** 2) / np.maximum(sp, 1e-9)
    np.savez(os.path.join(O31, "sky_%s_%d.npz" % (where, first)), **O); print(where, first, last, "stars", N, "| with a companion over the line %.4f, the same noise alone %.4f (no cut, no weight)" % ((D1 / L2.middles(D0.ravel(), np.tile(b, n))[b] > 13.8).mean(), (D0 / L2.middles(D0.ravel(), np.tile(b, n))[b] > 13.8).mean()), flush=True)


if __name__ == "__main__": main(ARG[0], int(ARG[1]), int(ARG[2]))
