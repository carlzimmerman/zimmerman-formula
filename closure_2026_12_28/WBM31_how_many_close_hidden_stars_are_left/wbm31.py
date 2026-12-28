"""WBM31, step 2: which share K of the census's companions at 3 to 100 au is left in our near pairs? Rules: FROZEN_CRITERIA.md
 python3 -B wbm31.py known      checks C1 and C4 on made-up stars only
 python3 -B wbm31.py read       the one reading: the bends of our pairs' stars and of the field, all rows and checks
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import glob, json
from wbm31_sky import *
import wbm31_sky as W31
from w2_link import cores, ruwe_of, sky as oldsky
from scipy.stats import chi2
STEPS = L2.STEPS; NS = len(STEPS) - 1; MIX2 = 2 * np.log(2)
P0 = np.load(os.path.join(ROOT, "_external_data/wbm20/fit.npz"))["p"].copy(); P0[2] = .05                      # as in wbm20_pop.py
moved = lambda **k: np.array([P0[i] + k.get(n, 0) for i, n in enumerate(HD.NAMES)]); SHORT, LONG = moved(mu=-.34, sd=.2), moved(mu=.34, sd=-.2); RECORD = np.r_[.3, .4, .05, 5.03, 2.28, 0, 0, P0[7:]]
CHANCE = np.array([(72.43 + 56.90 + 75.2 + 52.2) / 4, (14.10 + 7.34 + 13.6 + 5.6) / 4, (2.15 + .99 + 1.5 + .4) / 4, .2, 0., 0.]) / 19639          # by noise alone, per star: TURNS' and MATCHED's steps, both programs of WBM16
Q = Sample(); LK = K2.load(os.path.join(L2.OUT, "link.npz")); CO = cores(Q)
hist = lambda D, w: np.histogram(D, STEPS, weights=w)[0]


def sets(where, lo, hi):
    F = [K2.load(f) for f in sorted(glob.glob(os.path.join(O31, "sky_%s_*.npz" % where)), key=lambda f: int(f[:-4].split("_")[-1])) if lo <= int(f[:-4].split("_")[-1]) < hi]; O = {k: np.concatenate([f[k] for f in F]) for k in F[0] if F[0][k].ndim == 2}; O.update({k: F[0][k] for k in F[0] if F[0][k].ndim == 1}); n = O["D0"].shape[0]; b = O["b"]; k = L2.middles(O["D0"].ravel(), np.tile(b, n))[b]
    O["D1"], O["D0"], O["F1"], O["F0"] = O["D1"] / k, O["D0"] / k, O["F1"] / k, O["F0"] / k; O["n"], O["where"] = n, where; O["g"] = np.random.default_rng([313, lo, where == "field"]).integers(1 << 30); return O


def weigh(O, p=P0, link="p", tight_law=None):
    """w: the census's number of each companion; h: what our cuts leave of it; RUWE"""
    A = dict(m=O["m"], s=O["sep"][None], lP=O["lP"], q=O["q"], a=O["a"], rho=O["rho"], dG=O["dG"], G2=O["G2"], w2=0.); w = HD.rate(A, p) * WIDEN / O["n"]; t = (O["a"] > 3) & (O["a"] < 100)
    if tight_law is not None: z = p.copy(); z[5], z[6] = tight_law; w = np.where(t, HD.rate(A, z) * WIDEN / O["n"], w)
    ru = ruwe_of(LK[link], O["x1"], O["G"], Q.bF[O["rows"]], CO, np.random.default_rng(O["g"])); ps = HD.passes(A, p, 1.01)[0] * (ru < 1.4) * (O["vok"] if O["where"] == "pairs" else 1); return w, w * ps, t, ru


def cells(O):
    """100 groups of pairs (or stars) alike in distance and separation: how many companions our cuts take out is a mean over each"""
    n = len(O["rows"]) // (2 if O["where"] == "pairs" else 1); d, s = O["dist"][:n], O["sep"][:n]; r = lambda v: np.argsort(np.argsort(v)) * 10 // n; return r(d) * 10 + r(s), n


def foretell(O, W, firm=False, use=None, line=None):
    """per group: T, U bends by step from companions of 3 to 100 au and the others (noise's own taken off); companions left (tight, others) and all"""
    w, h, t, _ = W; c, n = cells(O); cc = np.tile(c, O["D1"].shape[1] // n); st = lambda D, F: np.where((not firm) | (F > L2.FIRM), np.searchsorted(STEPS, D, side="right") - 1, -1); s1, s0 = st(O["D1"], O["F1"]), st(O["D0"], O["F0"]); u = np.ones(len(cc), bool) if use is None else use
    B = np.zeros((2, 100, NS)); C = np.zeros((3, 100))
    for j, m in enumerate((t, ~t)):
        for s, sg in ((s1, 1), (s0, -1)): q = (s >= 0) & m & u; np.add.at(B[j], (np.broadcast_to(cc, s.shape)[q], s[q]), sg * h[q])
        C[j] = np.bincount(np.broadcast_to(cc, t.shape)[m], h[m], 100)
    C[2] = np.bincount(np.broadcast_to(cc, w.shape).ravel(), w.ravel(), 100); N = np.bincount(c, minlength=100); return B, C, N


def model(F, K):
    """bends by step for a share K of the tight ones left; the companions taken out leave their pairs out of the list too"""
    B, C, N = F; K = np.atleast_1d(K)[:, None]; left = 1 - (C[2] - K * C[0] - C[1]) / N; left = np.maximum(left, .2); return np.einsum("kg,gs->ks", K / left, B[0]) + np.einsum("kg,gs->ks", 1 / left, B[1])


KG = np.arange(0, 3.0001, .01); FG, GG = np.meshgrid(np.arange(.1, 2.3, .04), np.arange(.1, 2.6, .1), indexing="ij"); PRI = ((FG - 1) / .25) ** 2 / 2 + ((GG - 1) / .4) ** 2 / 2


def fit(seen, F, chance, first=0):
    """best K, its error, chance of the misfit; f and the extra factor of the steps from 20 on taken out at their best"""
    mu = model(F, KG); fac = np.stack([FG] + [FG * GG] * (NS - 1), -1); L = np.empty(len(KG)); at = []
    for i, m in enumerate(mu): l = np.maximum(fac * chance + np.maximum(m, 0), 1e-3)[..., first:]; T = (l - seen[first:] * np.log(l)).sum(-1) + PRI; j = T.argmin(); L[i] = T.flat[j]; at.append(j)
    L -= L.min(); i = L.argmin(); p = np.exp(-L); p /= p.sum(); inn = KG[L < .5]; lo, hi = inn[0], inn[-1]; e = max((hi - lo) / 2, hi - KG[i]) if lo == 0 else (hi - lo) / 2; lam = np.maximum(fac.reshape(-1, NS)[at[i]] * chance + mu[i], 1e-3)[first:]; s = seen[first:]; gr = [s[:-2], s[-2:].sum(keepdims=True)] if first == 0 else [s[:-2], s[-2:].sum(keepdims=True)]; s, lam = np.concatenate(gr), np.concatenate([lam[:-2], lam[-2:].sum(keepdims=True)]); c = 2 * (lam - s + np.where(s > 0, s * np.log(np.maximum(s, 1e-9) / lam), 0)).sum()
    return dict(K=float(KG[i]), e=float(e), f=float(FG.flat[at[i]]), f2=float(GG.flat[at[i]]), p=float(chi2.sf(c, max(len(s) - 1, 1))), lam=lam, L=L)


def clean_share(O, W):
    """share of the companions left that also pass A1's cuts (RUWE under 1.10, 4 arcsec): 3 to 100 au over 100 to 1000 au"""
    w, h, t, ru = W; far = O["a"] >= 100; ok = (ru < 1.10) & (O["sep"] * 1000 / O["dist"] >= 4); f = lambda m: (h * m * ok).sum() / (h * m).sum(); return f(t), f(far)


def known():
    print("sets:", end=" "); O, V = sets("pairs", 0, 100), sets("pairs", 100, 200); print(O["n"], "to foretell with,", V["n"], "others to plant from"); WO, WV = weigh(O), weigh(V); F = foretell(O, WO); n = len(O["rows"]) // 2; g = np.random.default_rng(3131)
    print("the census foretells, K = 1: companions left per pair, 3 to 100 au %.3f, others %.3f; taken out %.3f; bending stars by step from 3 to 100 au %s, others %s" % (F[1][0].sum() / n, F[1][1].sum() / n, 1 - (F[1][0] + F[1][1]).sum() / n - (1 - F[1][2].sum() / n), model(F, 1)[0].round(1) - model(F, 0)[0].round(1), model(F, 0)[0].round(1))); quiet = np.stack([hist(d, None) for d in V["D0"]]).mean(0)
    # planted skies: every pair gets at most one companion, by chance F of the census and K, drawn from the other sets; noise of a set of its own
    c, _ = cells(V); w, h, t, _ = WV; two = lambda x: x.reshape(V["n"], 2, n).transpose(2, 0, 1).reshape(n, -1); hh, tt, d1 = two(h), two(t), two(V["D1"])
    for K in (0., .25, 1.):
        k = hh * np.where(tt, K, 1); C = foretell(V, WV)[1]; N = np.bincount(c, minlength=100); left = np.maximum(1 - (C[2] - K * C[0] - C[1]) / N, .2)[c]; pr = k.sum(1) / left; cu = np.cumsum(k, 1); R = []
        for s in range(40):
            D = V["D0"][s % V["n"]].copy() if s < V["n"] else V["D0"][g.integers(V["n"])].copy(); q = np.flatnonzero(g.random(n) < pr); j = np.minimum((cu[q] < (g.random(len(q)) * cu[q, -1])[:, None]).sum(1), cu.shape[1] - 1); D[q + n * (j % 2)] = d1[q, j]; r = fit(hist(D, None).astype(float), F, quiet); R.append((r["K"], r["e"], r["p"]))
        R = np.array(R); print("C1 planted K %.2f: comes back as %.3f +- %.3f, scatter of one sky %.3f, error it states %.3f; misfit chance under 0.05 in %d of 40   %s" % (K, R[:, 0].mean(), R[:, 0].std() / np.sqrt(40), R[:, 0].std(), R[:, 1].mean(), (R[:, 2] < .05).sum(), "met" if abs(R[:, 0].mean() - K) <= .05 else "NOT met"), flush=True)
    # C4: the record's mix on my companions, with WBM16's own rule for double images, against WBM16's skies
    S = oldsky(Q, "pairs", "C", LK["p"], CO); w16 = np.tile(S["w"], 2) * 1.; old = [(w16 * (S["Dn"] > x)).sum() for x in (13.8, 30)]; res = O["rho"] >= 1.2; A = dict(m=O["m"], s=O["sep"][None], lP=O["lP"], q=O["q"], a=O["a"]); w = HD.rate(A, RECORD) * WIDEN / O["n"]; ru = WO[3]; bad = ((O["rho"] >= .15) & ~res & (O["G2"] - O["G"] < 4)) | (res & (O["G2"] < 20.7)); h = w * (ru < 1.4) * ~bad * O["vok"]; F4 = foretell(O, (w, h, np.zeros(h.shape, bool), ru)); mine = model(F4, 1)[0]; new = [mine.sum() + quiet.sum(), mine[2:].sum() + quiet[2:].sum()]
    print("C4 record's mix, stars of our pairs with D over 13.8 / 30: WBM16's skies %.0f / %.0f, my star-maker %.0f / %.0f; ratio over 30: %.2f   %s" % (*old, *new, new[1] / old[1], "met" if abs(new[1] / old[1] - 1) <= .15 else "NOT met"))


def read():
    O, E = sets("pairs", 0, 100), sets("field", 0, 100); n = len(O["rows"]) // 2; Dn, Fn = Q.T["base|Dn"], Q.T["base|firmn"]; ch = CHANCE * 2 * n; seen = hist(Dn[O["rows"]], None).astype(float); br = O["G"] < 15.1; J = {}
    print("our pairs' kept stars %d: seen by step %s, by chance %s" % (2 * n, seen.astype(int), ch.round(1)))

    def row(lab, W, S=seen, O_=O, ch_=ch, star="", **k):
        first = k.pop("first", 0); F = foretell(O_, W, **k); r = fit(S, F, ch_, first); a, b = clean_share(O_, W); r.update(KA=r["K"] * a / b, eA=r["e"] * a / b, ratio=a / b, star=star); J[lab] = r; print("  %-34s%1s K %.2f +- %.2f  K_A1 %.2f +- %.2f  (clean share %.2f / %.2f; chance x %.2f, x %.2f; misfit chance %.2f)" % (lab, star, r["K"], r["e"], r["KA"], r["eA"], a, b, r["f"], r["f2"], r["p"]), flush=True); return r
    W0 = weigh(O); m = row("main", W0); print("     foretold at the best K by step (last two together) %s; K = 1 would give %s, K = 0 %s" % (m["lam"].round(1), model(foretell(O, W0), 1)[0].round(1), model(foretell(O, W0), 0)[0].round(1)))
    row("link without the factor", weigh(O, link="direct"), star="*"); row("measured weights (WBM23)", weigh(O, tight_law=(.12, .01)), star="*"); row("orbits shorter", weigh(O, SHORT), star="*"); row("orbits longer", weigh(O, LONG), star="*"); row("only steps from 20 on", W0, star="*", first=1)
    for lab, u in (("bright half", br), ("faint half", ~br)): row(lab, W0, S=hist(Dn[O["rows"]][u], None).astype(float), ch_=CHANCE * u.sum(), use=u, star="*")
    f = row("field", weigh(E), S=hist(Dn[E["rows"]], None).astype(float), O_=E, ch_=CHANCE * len(E["rows"])); row("record's population", weigh(O, RECORD)); q = Fn[O["rows"]] > L2.FIRM; k0 = O["D0"] > 13.8; row("chance as TURNS has it", W0, ch_=np.array([73.8, 13.9, 1.8, .3, 0, 0]) / 19639 * 2 * n); row("chance as MATCHED has it", W0, ch_=np.array([54.6, 6.5, .7, .1, 0, 0]) / 19639 * 2 * n); row("firm bends only", W0, S=hist(Dn[O["rows"]][q], None).astype(float), ch_=ch * (k0 & (O["F0"] > L2.FIRM)).sum() / k0.sum(), firm=True)
    st = [J[k]["KA"] for k in J if J[k]["star"]] + [m["KA"]]; half = (max(st) - min(st)) / 2; s = float(np.hypot(m["eA"], half)); sK = float(np.hypot(m["e"], (max([J[k]["K"] for k in J if J[k]["star"]] + [m["K"]]) - min([J[k]["K"] for k in J if J[k]["star"]] + [m["K"]])) / 2)); c3 = (m["K"] - f["K"]) / np.hypot(m["e"], f["e"])
    word = lambda K, s: "FEWER THAN A1 TAKES" if K + 2 * s < .25 else "MORE THAN A1 TAKES" if K - 2 * s > .25 else "AS A1 TAKES" if abs(K - .25) <= s and s <= .10 else "CANNOT TELL"
    print("K (RUWE under 1.4) %.2f +- %.2f with rows; K_A1 = %.2f +- %.2f (fit %.2f, rows %.2f)\nC2 misfit chance %.3f %s; C3 pairs less field %+.1f errors %s" % (m["K"], sK, m["KA"], s, m["eA"], half, m["p"], "met" if m["p"] >= .01 else "NOT met", c3, "met" if abs(c3) <= 2.5 else "NOT met")); w = word(m["KA"], s); fr = [k for k in J if J[k]["star"] and word(J[k]["KA"], s) != w]; print("WORD by the numbers (C1 and C4: see wbm31_known.out): %s%s  %s" % (w, ", FRAGILE" if fr else "", fr))
    for lab, y, sh in (("canonical", (.12, .26, .31), .04), ("alt", (.10, .21, .26), .03)):
        A = np.interp(np.log(np.clip([m["KA"] - s, m["KA"], m["KA"] + s], .01, 9)), np.log([.10, .25, .40]), y); print("SHOWN, no vote: A1's stored rows read at K_A1, %s: %.2f (%.2f to %.2f at one error); with WBM27's shift %.2f" % (lab, A[1], A[0], A[2], A[1] + sh))
    # shown: A1's own number of hidden stars in its near clean pairs
    R30 = os.path.join(ROOT, "_external_data/wbm30"); Z = np.load(os.path.join(R30, "sample.npz")); S30 = np.full(len(Z["d"]), np.nan)
    for x in glob.glob(os.path.join(R30, "lib_old_*.npz")): y = np.load(x); S30[y["i"]] = y["S"]
    P = Q.w["P"]; pr = Q.w["pairs"]; key = {tuple(sorted(x)): i for i, x in enumerate(zip(P["source_id1"][pr].tolist(), P["source_id2"][pr].tolist()))}; at = np.array([key.get(tuple(sorted(x)), -1) for x in zip(Z["id1"].tolist(), Z["id2"].tolist())]); j = np.flatnonzero(at >= 0); at = at[j]; h = W0[1] * np.where(W0[2], .25, 1) * (W0[3] < 1.10); c, _ = cells(O); cc = np.tile(c, 2); rat = lambda x: np.bincount(np.broadcast_to(cc, h.shape).ravel(), (h * x).ravel(), 100); den = rat(np.ones(h.shape)); D = Dn[O["rows"]]
    for lab, q in (("slow (under 1.2 times circular)", Z["x"][j] < 1.2), ("faster", Z["x"][j] >= 1.2)):
        i = at[q]; both = np.r_[i, i + n]; g = hist(D[both], None); e = [float((S30[j][q] * ((rat((O["D1"] >= a) & (O["D1"] < z)) - rat((O["D0"] >= a) & (O["D0"] < z))) / den)[c[i]]).sum()) for a, z in ((13.8, 20), (20, np.inf))]; print("SHOWN, no vote: A1's near clean pairs, %s: %d pairs, A1 hides a star in %.0f; at 13.8 to 20 and above seen %d, %d; by chance %.1f, %.1f; A1's hidden stars should add %.1f, %.1f" % (lab, len(i), S30[j][q].sum(), g[0], g[1:].sum(), CHANCE[0] * len(both), CHANCE[1:].sum() * len(both), *e))
    json.dump({k: {a: (b.tolist() if isinstance(b, np.ndarray) else b) for a, b in v.items() if a != "L"} for k, v in J.items()}, open(os.path.join(W31.HERE, "wbm31.json"), "w"), indent=0)


if __name__ == "__main__": np.set_printoptions(suppress=True, linewidth=200); dict(known=known, read=read)[ARG[0]]()
