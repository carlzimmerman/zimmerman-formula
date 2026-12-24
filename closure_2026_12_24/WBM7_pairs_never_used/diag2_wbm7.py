#!/usr/bin/env python3
"""WBM7, K5 again: is the excess of the strong-pull pairs special to the new pairs?  WBJ6's old close pairs through the same skies, and what the excess follows.
  python3 -B diag2_wbm7.py OUT NPROC      -> wbm7_diag2.json     Strong pull only.  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm7 as Y
X, W, GL = Y.X, Y.W, Y.GL; D2 = os.path.join(Y.ROOT, "_external_data/wbm_shared/pairs.npz"); OLDMASK = X.wbj1_cut


def oldmask(o, star, dw):
    p1, p2, e1, e2 = o["p1"], o["p2"], star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2); return (o["dist"] < 500) & (p1 / e1 >= 40) & (p2 / e2 >= 40) & (np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)) & (o["sep_au"] > 500) & (o["sep_au"] < 2000) & OLDMASK.allowed(o, star)


def job(x):
    s, k = x; at, v = Y.corners("main", k); X.close_mask = Y.mask if s == "cN" else oldmask; return Y.made(s, 700 + k, X.alpha_of(GL[s]["c"]["sep_kAU"], v, at))["vt"]


def main(out, nproc):
    Z = Y.setup(out, ("cN",)); GL["J"] = json.load(open(Y.j("wbm7_shapes.json"))); P = np.load(D2); T = {}; e = W.EXT["R"]; S = np.load(os.path.join(e, "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); col = S["bp_rp"]; J = {}
    for s in ("cN", "cU", "cR"):
        src = Z if s == "cN" else P; th = src[s + "_main|sep_kAU"] * 1000 / src[s + "_main|d_pc"]; m = (src[s + "_main|sep_kAU"] > .5) & (th >= 2); T[s] = {k: src["%s_main|%s" % (s, k)][m] for k in W.COLS + ["bias1", "bias2", "q"]}
        if s != "cN":
            z = {"%s_main|%s" % (s, k): v for k, v in T[s].items()}; z[s + "_geo|b1"] = T[s]["b_gal"]; GL[s] = Y.sample(z, s)
        else:
            assert m.sum() > 0; keep = m
    jobs = [(s, k) for s in T for k in range(18)]; r = dict(zip(jobs, Y.run(job, jobs, nproc)))
    for s in T:
        c = T[s]; vt = W.arr(c)[1]; M = np.array([r[s, k] for k in range(18)]); M = M[:, keep] if s == "cN" else M; st = {k: (v[keep] if s == "cN" else v) for k, v in GL[s]["star"].items()}; Mt = c["M1_msun"] + c["M2_msun"]
        vc = np.sqrt(Y.H.G * Mt * Y.H.MSUN / (c["sep_kAU"] * Y.H.KAU)) / 1e3; sv = 4.74047 * st["pm1d"] * c["d_pc"] / 1000 / vc; cl = [col[o[np.searchsorted(sid[o], c["source_id" + n])]] for n in "12"]; mg = [st["phot_g_mean_mag" + n] - 5 * np.log10(c["d_pc"] / 10) for n in "12"]
        c.update(vt=vt, sv=sv, Mt=Mt, sky=M, G=np.maximum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]), mg=mg, col=cl); q = lambda m: [int(m.sum()), round(float(np.median(vt[m]) / np.median(M[:, m], 1).mean()), 3), round(float(1.25 * .75 / np.sqrt(max(m.sum(), 1))), 3)]
        J[s + " all"] = q(vt > -1)
        for u, v in ((0, .02), (.02, .04), (.04, .06), (.06, .08), (.08, .12), (.12, .2)):
            J["%s expected error %.2f to %.2f" % (s, u, v)] = q((sv >= u) & (sv < v))
        for u, v in ((0, 150), (150, 250), (250, 350), (350, 450), (450, 560)):
            J["%s distance %d to %d" % (s, u, v)] = q((c["d_pc"] >= u) & (c["d_pc"] < v))
        for u, v in ((8, 14), (14, 15), (15, 16), (16, 17), (17, 17.5), (17.5, 18), (18, 19.2)):
            J["%s faintest star G %.1f to %.1f" % (s, u, v)] = q((c["G"] >= u) & (c["G"] < v))
    # height over or under the middle line of colour against magnitude: a sign of metals (or of a hidden star)
    a = {k: np.concatenate([T[s]["mg"][i] if k == "mg" else T[s]["col"][i] for s in T for i in (0, 1)]) for k in ("mg", "col")}; g = np.isfinite(a["col"]); e_ = np.linspace(4, 11, 29); mid = [np.median(a["col"][g & (abs(a["mg"] - x) < .125)]) for x in e_]
    for s in T:
        c = T[s]; dc = sum(np.nan_to_num(c["col"][i] - np.interp(c["mg"][i], e_, mid)) for i in (0, 1)) / 2; p = np.percentile(dc, np.linspace(0, 100, 6)); J[s + " by colour at given brightness, blue to red"] = [round(float(np.median(c["vt"][m]) / np.median(c["sky"][:, m], 1).mean()), 3) for m in ((dc >= p[i]) & (dc <= p[i + 1]) for i in range(5))]
        y = np.log(np.maximum(c["vt"], .02)) - np.log(np.maximum(c["sky"], .02)).mean(0); B = np.stack([np.ones(len(y)), (c["sv"] / .1) ** 2, np.log(c["Mt"]), c["d_pc"] / 400, dc / .1, np.maximum(c["G"] - 16, 0)], 1); g = (np.abs(dc) < .5); w, *_ = np.linalg.lstsq(B[g], y[g], rcond=None); cv = np.linalg.inv(B[g].T @ B[g]) * np.var(y[g] - B[g] @ w)
        J[s + " line: 1, (error/0.1)^2, ln mass, distance/400, colour/0.1, G beyond 16"] = [[round(float(a_), 3), round(float(b_), 3)] for a_, b_ in zip(w, np.sqrt(np.diag(cv)))]
    for k, v in J.items():
        print(k, v)
    json.dump(J, open(Y.j("wbm7_diag2.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
