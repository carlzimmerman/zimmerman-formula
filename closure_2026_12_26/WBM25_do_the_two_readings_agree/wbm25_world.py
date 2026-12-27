"""WBM25 step 1: made-up skies of the wide pairs of WBM13 (near U, far R, never-used N) in the world of WBM21 A1: orbits of WBM18, hidden stars of WBM20's population, their odds by RUWE, distance and brightness as A1 fitted them, and, given that, on the pairs whose colours allow them (WBM13's colour model). No real speed is read here.
argv: lib LIST | sky WORLD LIST FOOT FIRST LAST     -> _external_data/wbm25/
WORLDS: none (no hidden star) | flat (A1's number of hidden stars, the same odds for every pair of a list) | signs (A1's odds) | colours (signs, and the colours say which pairs) = main | heavy (as colours, with A1's row `hidden stars heavy` and its own fit)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; os.environ["WBM21_ANG"] = "4"
from pathlib import Path
H25 = Path(__file__).resolve().parent; R_ = H25.parents[1]; O25 = R_ / "_external_data" / "wbm25"; A1 = R_ / "closure_2026_12_25" / "WBM21_hidden_share_by_sign"; sys.path.insert(0, str(A1))
from wbm21_lib import *
import wbm20_pop as PP
import wbm8_data as B8
LISTS = ("U", "R", "N"); GRP = {"U": 0, "R": 1, "N": 3}; REP = {"U": 40, "R": 32, "N": 24}; WORLDS = ("none", "flat", "signs", "colours", "heavy")


def lists(z):
    """the list's pairs with WBM18's columns, in the order of WBM13's tables; ok: pairs of WBM13's list that WBM18 has too"""
    y = np.load(R_ / "_external_data" / ("wbm7/pairs7.npz" if z == "N" else "wbm_shared/pairs.npz")); i1, i2 = y[z + "_main|source_id1"], y[z + "_main|source_id2"]
    if z == "N": sys.path.insert(0, str(R_ / "closure_2026_12_25" / "WBM17_pairs_with_a_solved_star")); import wbm17_lib as L; D = L.dress(dict(np.load(R_ / "_external_data/wbm18/pairs_N.npz")))
    else: D = W.load(z)
    at = {tuple(sorted(p)): k for k, p in enumerate(zip(D["id1"].tolist(), D["id2"].tolist()))}; k = np.array([at.get(tuple(sorted(p)), -1) for p in zip(i1.tolist(), i2.tolist())]); ok = k >= 0; n = len(D["id1"]); cut = lambda v: tuple(x[k[ok]] for x in v) if isinstance(v, tuple) else v[k[ok]] if np.ndim(v) and len(v) == n else v; D = {a: cut(v) for a, v in D.items()}
    if np.ndim(D.get("wide", True)) == 0: D["wide"] = np.full(ok.sum(), bool(D.get("wide", True)))
    D["idx"] = np.arange(ok.sum()); D["swap"] = D["id1"] != i1[ok]; return D, ok


def ruwe(z, D):
    f = O25 / ("ruwe_%s.npy" % z)
    if not f.exists(): A = np.load(B8.SIDE / "stage_A.npz"); ids = A["source_id"]; o = np.argsort(ids); r = A["ruwe"]; np.save(f, np.maximum(*[np.nan_to_num(r[o[np.searchsorted(ids, D[k], sorter=o)]], nan=1.) for k in ("id1", "id2")]))
    return np.load(f)


def odds(z, D, foot, row):
    """log odds factor of a hidden star, pair by pair, as A1 fitted it; for RUWE 1.10 and over (left out of A1) the step seen in WBM21's first pass. And A, the mass slope, and the run with separation"""
    J = lambda f: json.load(open(A1 / f))[row]["p"]; p, q = J("wbm21_a1_read_%s.json" % foot), J("wbm21_read_%s.json" % foot); g = GRP[z]; s = np.digitize(ruwe(z, D), REDGE) - 1; ld = np.log(D["d"] / 250); s2 = np.minimum(s, 2); zz = p[11:17]; y = q[11:19]
    lo = p[7 + g] + zz[2] * ld + zz[5] * (bright(D) / 2 - 7.5) + np.where(s2 == 1, zz[0] + zz[3] * ld, 0) + np.where(s2 == 2, zz[1] + zz[4] * ld, 0) + np.where(s == 3, y[2] - y[1] + (y[6] - y[5]) * ld, 0); return lo, p[3 + g], p[1], p[2]


def colour_weights(z, D, ok, tight=.04):
    """for each pair, star and class of mass ratio: how much likelier the two colours are with such a hidden star than without. tight: share of stars with a companion too close to move them, which reddens but does not disturb"""
    sys.path.insert(0, str(R_ / "closure_2026_12_24" / "WBM13_without_the_double_looking_stars")); cwd = os.getcwd(); import wbm13_model as CM; os.chdir(cwd); tr = CM.track(); S = np.load(os.path.join(CM.EXT, "wbm11/stars.npz")); o = CM.stars(z, S, tr); q = CM.Model(os.path.join(CM.HERE, "wbm13_model_1.npz")); n = ok.sum(); nq = len(CM.QC); out = np.ones((n, 2, nq), np.float32); x, M, BP = (o[a][ok] for a in ("x", "M", "BP")); good = np.isfinite(x).all(1); pk = np.diff(CM.QE) / .9; pk = np.where(CM.QC > .9, pk * 1.5, pk); pk /= pk.sum()
    for c in range(0, n, 2000):
        k = np.arange(c, min(c + 2000, n)); k = k[good[k]]; T0, TK = [], []
        for j in (0, 1):
            H = CM.hat(M[k, j]); s = q.sig(H, BP[k, j])[:, None]; u = (x[k, j] - H @ q.m)[:, None] - (H @ q.g)[:, None] * CM.TG; r = q.red(H)[:, 1:]; e = (H @ q.eps)[:, None]; g = lambda v: (1 - e) * .39894 / s * np.exp(-.5 * np.minimum((v / s) ** 2, 60)) + e * CM.ODD; dk = np.stack([g(u - r[:, i:i + 1]) for i in range(nq)], 1); T0.append((1 - tight) * g(u) + tight * np.einsum("i,nit->nt", pk, dk)); TK.append(dk)
        L0 = (T0[0] * T0[1] * q.pt).sum(1)
        for j in (0, 1): out[k, j] = np.einsum("nit,nt,t->ni", TK[j], T0[1 - j], q.pt) / L0[:, None]
    return np.where(D["swap"][:, None, None], out[:, ::-1], out), CM.QE


def world(name, z, D, ok, foot):
    """the population of one list in one world: chance of a hidden star, and which one"""
    row = "hidden stars heavy" if name == "heavy" else "main"; lo, A, m, c = odds(z, D, foot, row); pop = Pop(D, z, "heavy" if name == "heavy" else "main"); F = np.clip(pop.F * np.exp(c * np.log(D["s"] / 2)), 0, .95); S = share(np.exp(np.clip(lo, -4, 4)), F)
    if name == "none": S = 0 * S
    if name == "flat": S = np.full(len(S), S.mean())
    if name in ("colours", "heavy"):
        W_, QE = colour_weights(z, D, ok); L = np.load(O25 / ("lib_%s_1.npz" % z)); R = L["q"].shape[1] // 2; cl = np.clip(np.digitize(L["q"], QE) - 1, 0, W_.shape[2] - 1); w = np.concatenate([np.take_along_axis(W_[:, 0], cl[:, :R], 1), np.take_along_axis(W_[:, 1], cl[:, R:], 1)], 1); h = pop.h * w; f = h.sum(1) / np.maximum(pop.h.sum(1), 1e-12); O = S / (1 - S) * f; r = np.digitize(ruwe(z, D), REDGE) - 1; k = np.ones(4)
        for i in range(4):                                                # the colours say which pairs, A1 says how many of each RUWE class
            q = r == i
            if q.sum() > 50:
                for _ in range(40): P_ = k[i] * O[q] / (1 + k[i] * O[q]); k[i] *= S[q].mean() / P_.mean()
        print("   list %s world %s: share with a hidden star %.3f, by RUWE class %s; the colours alone would ask for %s times as many" % (z, name, S.mean(), [round(float(S[r == i].mean()), 3) for i in range(4)], (1 / k).round(2).tolist()), flush=True); S = k[r] * O / (1 + k[r] * O); pop.C = np.cumsum(h, 1).astype(np.float32)
    pop.F = S; return pop, dict(scale=A, mslope=A * m)


PP.O20 = O25; PP.RS.update(REP); PP.sample = lambda z: lists(z)[0]
if __name__ == "__main__":
    a = sys.argv[1:]; t0 = time.time()
    if a[0] == "lib": PP.make_lib(a[1]); print("%.0f s" % (time.time() - t0))
    if a[0] == "sky":
        w, z, foot, i0, i1 = a[1], a[2], a[3], int(a[4]), int(a[5]); D, ok = lists(z); pop, kw = world(w, z, D, ok, foot)
        for tr in (0, 1): V = [np.hypot(*sky20(D, foot, tr, np.random.default_rng([25, i, tr, ord(z), len(foot) + (foot == "alt")]), pop, **kw)[0].T) / D["vc"] for i in range(i0, i1)]; np.save(O25 / ("sky_%s_%s_%s%d_%03d.npy" % (w, z, foot, tr, i0)), np.array(V, np.float32)); print(w, z, foot, tr, i0, i1, "middle %.4f, over 1.2 times circular %.4f, never passed %d, %.0f s" % (np.nanmedian(V), np.nanmean(np.array(V) > 1.2), np.isnan(V).sum(), time.time() - t0), flush=True)
