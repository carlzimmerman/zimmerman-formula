"""WBM16 second program: known answers, on made-up stars only (visits, errors and brightness of WBM15's stars, positions made up).
 finder            planted bends come back; share over the line for smooth and rough noise
 fake NAME kind k  whole made-up set of positions for part 1 (noise smooth or rough, hidden stars planted) -> folder NAME; the usual programs then read it
 part1             table of those sets: c against the cases the same noise makes without hidden stars
 q, H              made-up lists, field, teachers, gone pairs with known truth, through the functions of w2_parts.py"""
from w2_lib import *
from w2_world import *
from w2_fit import fit
from w2_parts import *
ROUGH = dict(smooth=(0., None), rough=(.48, 5.), rougher=(.60, 5.))          # share of the variance common to a block of visits; freedoms of the t distribution


def noise(Q, kind, g):
    """made-up errors with the stated and extra size of every visit"""
    S, T = Q.S, Q.T; sd = np.sqrt(S.V["e"] ** 2 + T["base|s2"][S.row]); sh, nu = ROUGH[kind]; n = len(sd); z = g.standard_normal(n) if nu is None else g.standard_t(nu, n) * np.sqrt((nu - 2) / nu); first = np.r_[True, (np.diff(S.row) != 0) | (np.diff(S.blk) != 0)]; b = np.cumsum(first) - 1; common = g.standard_normal(b[-1] + 1)[b]; return sd * (np.sqrt(1 - sh) * z + np.sqrt(sh) * common)


def norm(D, b): return D / middles(D, b)[b]
def halves(O, b): H = np.stack([O["D0"], O["D1"]], 1); k = middles(H.ravel(), np.repeat(b, 2)); return H / k[b][:, None], np.stack([O["a0"], O["a1"]], 1)


if __name__ == "__main__":
    job = sys.argv[1]
    if job in ("finder", "fake"): Q = Sample(); S = Q.S; rows = np.arange(len(S.ids)); b = Q.bF
    if job == "finder":
        g = np.random.default_rng(1)
        for kind in ROUGH:
            r = []
            for _ in range(6): S.V["w"] = noise(Q, kind, g); D = norm(fit(S, rows)[0]["D"], b); r.append([(D > LINE).mean(), (D > 20).mean()])
            r = np.array(r); say("%-7s noise: share of stars over 13.8: %.5f +- %.5f, over 20: %.5f" % (kind, r[:, 0].mean(), r[:, 0].std() / np.sqrt(6), r[:, 1].mean()))
        w0 = noise(Q, "smooth", g); S.V["w"] = w0; O0 = fit(S, rows)[0]; a, c, e = np.sqrt(O0["cov"][:, 0]), O0["cov"][:, 1], np.sqrt(O0["cov"][:, 2]); A = np.stack([a, e], 1) * g.choice([-1, 1], (len(rows), 2)) * g.choice([2., 4., 8., 16.], (len(rows), 1)); t, s_, c_ = S.V["t"], S.V["s"], S.V["c"]; p = g.standard_normal((len(rows), 5)) * [50, 50, 10, 30, 30]; q = p[S.row]; k0 = middles(O0["D"], b)[b]; path = q[:, 0] * s_ + q[:, 1] * c_ + q[:, 2] * S.V["f"] + t * (q[:, 3] * s_ + q[:, 4] * c_); S.V["w"] = w0 + path; O1 = fit(S, rows)[0]
        S.V["w"] = w0 + t * t / 2 * (A[S.row, 0] * s_ + A[S.row, 1] * c_) + path; O = fit(S, rows)[0]; z = (O["acc"] * A).sum(1) / (A * A).sum(1); size = np.abs(A[:, 0]) / a
        for m in (2, 4, 8, 16): k = np.isclose(size, m); say("  planted bend of %2d errors each way: comes back at %.3f +- %.3f of its size, over the line %.3f" % (m, z[k].mean(), z[k].std() / np.sqrt(k.sum()), ((O["D"] / k0)[k] > LINE).mean()))
        say("  a straight path added to the noise changes D by at most %.1e" % np.abs(O1["D"] - O0["D"]).max())
    elif job == "fake":
        name, kind, k = sys.argv[2], sys.argv[3], int(sys.argv[4]); g = np.random.default_rng([55, k, list(ROUGH).index(kind)]); from w2_sky import hidden, orbit; from w2_link import ruwe_of, cores
        out = os.path.join(BIG, name); os.makedirs(out, exist_ok=True); z = noise(Q, kind, g); G = Q.G; C = hidden(G, 1000 / Q.C["parallax"], np.full(len(G), 1e12), g, "C", True); e_, n_ = orbit(C, np.zeros((len(G), 1))); W = np.zeros(len(z))
        for q in S.pieces(rows): ok, t, s, c = S.pad(q, S.V["t"], S.V["s"], S.V["c"]); x, y = orbit({a: v[q] for a, v in C.items()}, t); S.flat(q, (x * s + y * c) * C["amp"][q][:, None], W)
        S.V["w"] = z + W; O = fit(S, rows)[0]; D = norm(O["D"], b); r = ruwe_of(load(os.path.join(DRY, "link.npz"))["p"], O["fall"] / O["siv"] / Q.one, G, b, cores(Q), g); share = np.array([1, 1, .67, .4, .1, .05, .05])[step(D)]; stay = (r < 1.4) & ~C["flag"] & (g.random(len(G)) < .35 * share)       # the others lose their hidden star; .35: about as many bends as in WBM15
        W = np.where(stay[S.row], W, 0); S.V["w"] = z + W; O2 = fit(S, rows)[0]; S.V["w"] = z; O = fit(S, rows)[0]        # truth: the noise alone, over the middles of the set with its hidden stars, as the reading sees it
        k2 = middles(np.r_[O2["D0"], O2["D1"]], np.r_[b, b])[b]; d = np.r_[O["D0"] / k2, O["D1"] / k2]; D = O["D"] / middles(O2["D"], b)[b]; json.dump(dict(kind=kind, cases=int((d > LINE).sum()), per_star=float((D > LINE).mean()), hidden=float((C["has"] & stay).mean())), open(os.path.join(out, "truth.json"), "w"))
        for a in range(3): m = S.row % 3 == a; np.savez(os.path.join(out, "visits_%d.npz" % a), **{k: (z + W if k == "w" else v)[m] for k, v in S.V.items()})
    elif job == "rehearse":                                     # every star of the real lists, made-up positions on the visits of a WBM15 star of like brightness; our pairs' real visits. Errors made smaller, or G1 fails: these positions know nothing of the errors in Gaia's own motions (seen: w2_rehearse_stop.out)
        Q = Sample(); S, T = Q.S, Q.T; W = who(); P = load(os.path.join(EXT, "wbm_shared/pairs.npz")); g = np.random.default_rng(77); new = np.unique(np.r_[W["field"], W["ctrl"], P["U_main|source_id1"], P["U_main|source_id2"]]); new = new[~np.isin(new, S.ids)]; C = catalogue(new); G = np.where(np.isfinite(C["phot_g_mean_mag"]), C["phot_g_mean_mag"], 15); o = np.argsort(Q.G); like = o[np.clip(np.searchsorted(Q.G[o], G) + g.integers(-20, 21, len(G)), 0, len(o) - 1)]
        cnt = S.cnt[like]; row = np.repeat(np.arange(len(new)), cnt); j = np.arange(len(row)) - np.repeat(np.cumsum(cnt) - cnt, cnt) + S.st[like][row]; V = {k: v[j] for k, v in S.V.items()}; V["sid"] = new[row]; kind = np.zeros(len(new), int); kind[np.searchsorted(new, W["field"])] = W["fk"]; c_ = np.isin(W["ctrl"], new); kind[np.searchsorted(new, W["ctrl"][c_])] = W["ck"][c_]
        V["e"] = V["e"] * .45; V["ss"] = V["ss"] * .2; z = noise(Q, "smooth", g)[j] * .45; size = np.where(kind == 1, 12, np.where(np.isin(kind, (2, 3)), 5, np.where(kind == 4, 2.5, np.where(g.random(len(new)) < .012, 5, .3)))); a = g.standard_normal((len(new), 2)) * size[:, None] * .45 * np.sqrt(T["base|cov"][like][:, [0, 2]]); pm = np.nan_to_num(np.stack([C["pmra"], C["pmdec"]], 1)); V["w"] = z + V["t"] * (pm[row, 0] * V["s"] + pm[row, 1] * V["c"]) + V["t"] ** 2 / 2 * (a[row, 0] * V["s"] + a[row, 1] * V["c"])
        out = os.path.join(BIG, "rehearse"); os.makedirs(out, exist_ok=True); A = {k: np.concatenate([V[k], S.V[k]]) for k in S.V}; m = np.searchsorted(np.unique(A["sid"]), A["sid"]) % 3; [np.savez(os.path.join(out, "visits_%d.npz" % i), **{k: v[m == i] for k, v in A.items()}) for i in range(3)]; say("rehearsal: stars with made-up positions", len(new), "; made-up field stars on no list bend in about 0.7 per cent")
    elif job == "part1":
        import glob
        L = {}
        for f in sorted(glob.glob(os.path.join(BIG, "fake_*/part1.json"))): a, t = json.load(open(f)), json.load(open(f.replace("part1", "truth"))); L.setdefault(t["kind"], []).append((a["c"], a["err"], t["cases"], a["per star"], a["per star err"], t["per_star"], a["TURNS"], a["MATCHED"], *a["plain"][:1], a["MATCHED whole stars"])); say("  %-7s c %6.1f +- %4.1f  true %3d  TURNS %.0f MATCHED %.0f   per star %.5f +- %.5f, true %.5f   %s" % (t["kind"], *L[t["kind"]][-1][:3], a["TURNS"], a["MATCHED"], a["per star"], a["per star err"], t["per_star"], a["word"])); 
        g5 = True
        for k, x in L.items(): x = np.array(x); d = (x[:, 0] - x[:, 2]) / x[:, 1]; n = len(x); le, er = (x[:, 0] - x[:, 2]).mean(), (x[:, 0] - x[:, 2]).std(ddof=1) / np.sqrt(n); ps = (x[:, 3] - x[:, 5]) / x[:, 4]; mm = x[:, 9] * x[:, 0] / x[:, 7]; ok = abs(le) < 2 * er and (np.abs(d) < 2).mean() >= .8; g5 &= bool(ok); say("%-7s %d skies: true chance per star %.5f; c minus true %.1f +- %.1f (%.0f per cent); scatter of (c - true) / error %.2f; per star, mean of (found - true) / error %.2f, scatter %.2f  -> %s" % (k, n, x[:, 5].mean(), le, er, 100 * le / x[:, 2].mean(), d.std(ddof=1), ps.mean(), ps.std(ddof=1), "holds" if ok else "LEANS")); pl = x[:, 8] - x[:, 2]; say("          the plain sum of the rules (chance has z = 0): lean %.1f +- %.1f. Per whole star, mean of the skies: by the TURNS ladder (the rules) %.5f, by the MATCHED ladder %.5f, true %.5f" % (pl.mean(), pl.std(ddof=1) / np.sqrt(n), x[:, 3].mean(), mm.mean(), x[:, 5].mean()))
        json.dump(dict(G5=g5), open(os.path.join(HERE, "g5.json"), "w")); say("G5:", "PASS" if g5 else "FAIL, no word in part 1")
    elif job == "q":
        W = who(); C = catalogue(np.r_[W["field"], W["ctrl"], W["gid"].ravel()]); G = C["phot_g_mean_mag"]; nf, nc = len(W["field"]), len(W["ctrl"]); hf, hc, hg = G[:nf] >= GCUT, G[nf:nf + nc] >= GCUT, (G[nf + nc:] >= GCUT).reshape(-1, 2); t = W["teach"]; rate = {0: .010, 5: .010, 1: .85, 2: .5, 3: .5, 4: .2}; pr = lambda k, h: np.array([rate[a] for a in k.ravel().tolist()]).reshape(k.shape) * np.where(h, .9, 1.1); pf, pt, pg = pr(W["fk"], hf), pr(W["ck"][t], hc[t]), pr(W["gk"], hg); np_ = 7105; g = np.random.default_rng(12); field = (pf * W["fw"]).sum() / W["fw"].sum()
        for true in (1., 1.4, .8):
            keep = (true * field * (2 * np_ + GONEW * pg.size) - GONEW * pg.sum()) / (2 * np_); r = []
            for s in range(60): d = Data(g.random((np_, 2)) < keep, np.ones(np_), g.random(nf) < pf, W["fw"], W["fk"], hf, g.random(t.sum()) < pt, W["ck"][t], hc[t], W["gk"], hg, W["gv"], np.zeros((np_, 2), bool)); r.append((d.q()[0], draws(d.q, 60, s)[:, 0].std()))
            r = np.array(r); say("q true %.2f (kept pair stars bend in %.1f per thousand): found %.3f +- %.3f, scatter %.3f, stated error %.3f; words %s" % (true, 1e3 * keep, r[:, 0].mean(), r[:, 0].std() / np.sqrt(60), r[:, 0].std(), r[:, 1].mean(), dict(zip(*np.unique([word3(*x) for x in r], return_counts=True)))))
    elif job == "H":
        from w2_link import sky, cores; Q = Sample(); p = load(os.path.join(DRY, "link.npz"))["p"]; co = cores(Q); K, F = sky(Q, "pairs", "C", p, co), sky(Q, "field", "C", p, co); n = len(Q.i); ns = len(K["ok"]); take = np.array([.01, .02, .33, .6, .9, .95, .95]); g = np.random.default_rng(3); bend = K["bend"](LINE); fh = Q.G[Q.f] >= GCUT; ph = np.stack([Q.G[Q.i], Q.G[Q.j]], 1) >= GCUT
        kinds = lambda D, g: np.where(D > LINE, np.where(g.random(D.shape) < take[step(D)], g.choice([1, 3, 4], D.shape, p=[.6, .3, .1]), 0), g.choice([0, 1, 3, 4], D.shape, p=[.985, .001, .009, .005])); R = [(K["v"][s], bend[s], K["ok"][s], K["Dn"][s]) for s in range(ns)]
        for lab, add in (("all of the excess", 0), ("half of it", 1)):
            r = []; cv = []
            for s in range(ns):
                o = np.ones(ns, bool); o[s] = False; w = K["ok"][o] / np.maximum(K["ok"][o].sum(0), 1); Rs_ = R_of(K["v"][o], bend[o], w); v, b, ok, D = R[s]; pd, pe = np.stack([D[:n], D[n:]], 1)[ok], ph[ok]; v = v[ok].copy(); N = len(v); kp = kinds(pd, g)
                if add: ex = int((v > 1.2).sum() - NEWTON * N); free = g.permutation(np.flatnonzero((v > .8) & (v < 1.2) & (pd < LINE).all(1)))[:ex]; v[free] = 1.5          # as many fast pairs again that have no bend
                u = s % len(F["ok"]); fo = F["ok"][u]; fD = F["Dn"][u][fo]; fk = kinds(fD, g); tD = F["Dn"][(u + 1) % len(F["ok"])]; tk = kinds(tD, g); tm = (tk > 0) & F["ok"][(u + 1) % len(F["ok"])]; gone = (kp > 0).any(1)
                d = Data((pd > LINE)[~gone], v[~gone], fD > LINE, np.ones(len(fD)), fk, fh[fo], tD[tm] > LINE, tk[tm], fh[tm], kp[gone], pe[gone], v[gone], gw=1.); H = lambda g=None, sp=False: (lambda x: x[0] * Rs_ / (x[1] - x[2]))(d.carried(g, speed=sp)); true_b = (pd > LINE).any(1); f_ = v > 1.2; cv.append((((true_b[f_].mean() - true_b[v < .8].mean()) * f_.sum()) * Rs_ / (f_.sum() - NEWTON * N))); r.append((H(), draws(H, 60, s).std(), gone.sum(), H(None, True)))
            r = np.array(r); say("H true %.1f (%s): found %.3f +- %.3f, scatter %.3f, stated error (draws only) %.3f; teachers and the speed of the pair %.3f +- %.3f; the gone pairs' own bends %.3f; pairs taken out %.0f" % (1 / (1 + add), lab, r[:, 0].mean(), r[:, 0].std(ddof=1) / np.sqrt(ns), r[:, 0].std(ddof=1), r[:, 1].mean(), r[:, 3].mean(), r[:, 3].std(ddof=1) / np.sqrt(ns), np.mean(cv), r[:, 2].mean()))
