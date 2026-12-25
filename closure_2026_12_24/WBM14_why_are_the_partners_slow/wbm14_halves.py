#!/usr/bin/env python3
"""WBM14, afterwards, no vote: are the errors taken from made-up skies large enough for the real pairs?
The kept pairs of each wide list are cut into two random halves; in each half partners are found anew and both readings made. (half 1 minus half 2) / 2 scatters as one reading of the whole list does. The same on made-up skies; the ratio real / made-up is how much too small the skies' errors are.
Numbers per list in ln speed: T = partners minus all strong; matched; fit (as its own share scale); gap in shares, lists joined with WBM13's weights.
python3 -B wbm14_halves.py run FOOT CUT WHAT FIRST LAST     WHAT: real (FIRST..LAST: seeds of splits) or N, B (skies FIRST..LAST, 6 splits each) -> _external_data/wbm14/halves_...npz
python3 -B wbm14_halves.py show FOOT CUT"""
from wbm14_foretell import *


def one(P, K, f, V, seed):
    """V[z]: scaled speeds of the kept pairs. Returns for the two halves and each list: T, matched, fit"""
    o = np.zeros((2, 3, 3))
    for i, z in enumerate(ZA):
        p = cut(P[z], K[z]); n = len(p["gN"]); g = np.random.default_rng([31, seed, i]); h = g.permutation(n) < n // 2
        for a, m in enumerate((h, ~h)): q = cut(p, m); s = sets(q, z, f); v = values(q, s, V[z][m][None], f, True, 1); o[a, i] = v["all strong"][0] - v["matched"][0], v["matched"][0], v["fit"][0]
    return o


if __name__ == "__main__":
    what, f, cu = sys.argv[1:4]; P = props(); K = keep(cu)
    if what == "run":
        w, a, b = sys.argv[4], int(sys.argv[5]), int(sys.argv[6]); R = []
        if w == "real": V = {z: real(z)[K[z]] for z in ZA}; R = [one(P, K, f, V, 1000 + k) for k in range(a, b)]
        else:
            S = {z: sky("main", z, w if w == "N" else "B_" + f)[:, K[z]] for z in ZA}
            for i in range(a, b): R += [one(P, K, f, {z: S[z][i] for z in ZA}, 100 * i + k) for k in range(6)]
        np.savez(os.path.join(O14, "halves_%s_%s_%s_%03d.npz" % (f, cu, w, a)), R=np.array(R)); print(f, cu, w, a, b)
    else:
        M = dict(np.load(os.path.join(O13, "val_%s_main_%s.npz" % (f, cu)))); D = {}
        for w in ("real", "N", "B"): D[w] = np.concatenate([np.load(os.path.join(O14, x))["R"] for x in sorted(os.listdir(O14)) if x.startswith("halves_%s_%s_%s_" % (f, cu, w))])
        eff = {k: np.array([M["%s|B|%s" % (z, k)].mean() - M["%s|N|%s" % (z, k)].mean() for z in ZA]) for k in ("matched", "fit")}; W_ = {}
        for k in ("matched", "fit"): e = np.array([M["%s|N|%s" % (z, k)].std(ddof=1) for z in ZA]); sy = np.array([SYS[z][f] * (1 if k == "fit" else eff[k][i] / (L9.GAM[f] - 1)) for i, z in enumerate(ZA)]); u = 1 / (e ** 2 + sy ** 2); W_[k] = u / u.sum()
        sh = lambda R, k, c: (R[..., c] @ W_[k]) / (eff[k] @ W_[k]); rms = lambda x: float(np.sqrt(np.mean(((x[:, 0] - x[:, 1]) / 2) ** 2))); block = lambda x, w: [rms(x[j:j + 6]) for j in range(0, len(x), 6)] if w != "real" else [rms(x)]
        full = {k: np.array([M["%s|N|%s" % (z, k)].std(ddof=1) for z in ZA]) for k in ("matched", "fit")}
        print(f, cu, "splits: real %d, made-up Newton %d, law %d" % tuple(len(D[w]) for w in ("real", "N", "B")))
        rows = [("%s, %s" % (nm, z), lambda R, i=i, c=c: R[..., i, c]) for c, nm in enumerate(("partners - all strong", "matched", "fit")) for i, z in enumerate(ZA)] + [("matched, share", lambda R: sh(R, "matched", 1)), ("fit, share", lambda R: sh(R, "fit", 2)), ("GAP, share", lambda R: sh(R, "matched", 1) - sh(R, "fit", 2))]
        for nm, fn in rows: r, n, b = rms(fn(D["real"])), rms(fn(D["N"])), rms(fn(D["B"])); q = [np.mean([rms(fn(D[w][j:j + 6])) ** 2 for j in [i]]) ** .5 for w in ("N", "B") for i in range(0, len(D[w]), 6)]; print("   %-28s error of the whole from halves: real %.4f   made-up Newton %.4f, law %.4f (one sky: %.4f to %.4f)   real / made-up %.2f" % (nm, r, n, b, *np.percentile(q, [16, 84]), r / np.sqrt((n ** 2 + b ** 2) / 2)))
