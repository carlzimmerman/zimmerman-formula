#!/usr/bin/env python3
"""WBM7, skies and checks (rules: FROZEN_CRITERIA.md, 310b8acd01).  Engine: WBM2's, with this sample's cuts.  OUT holds pairs7.npz.
  python3 -B wbm7.py sizes OUT            law of orbit sizes from the counts                                -> wbm7_sizes.json
  python3 -B wbm7.py templates OUT NPROC  directions of made-up pairs for alpha = 0 to 3                    -> OUT/templates7.json
  python3 -B wbm7.py known OUT NPROC      K2, K3 and the forecast K4; no motion of a real pair is used      -> wbm7_known.json
  python3 -B wbm7.py shapes OUT           orbit shapes from the real directions                             -> wbm7_shapes.json
  python3 -B wbm7.py strong OUT NPROC     K5: the strong-pull pairs                                         -> wbm7_strong.json
  python3 -B wbm7.py sky OUT NPROC [case ...]   64 skies per case and gravity                               -> OUT/sky7_*.json
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os, time
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in ("closure_2026_12_23/WBM2_every_repair_at_once", "closure_2026_12_23/WBM3_orbit_sizes_from_positions"):
    sys.path.insert(0, os.path.join(ROOT, p))
import wbm3 as T3  # noqa: E402
X, V, LAW = T3.install(); W, M, H, nz, GL, FOOTS = X.W, X.M, X.H, X.nz, X.GL, X.FOOTS
W3 = json.load(open(os.path.join(T3.HERE, "wbm3_fit.json"))); W2S = json.load(open(os.path.join(T3.W2, "wbm2_shapes.json")))
ERR, SVMAX = 1.08, .20; SYS = {"canonical": .0412, "alt": .0300}; X.SLOWF["N"] = .25; NTEMP, NTEST, NEXP, NSKY = 24, 24, 48, 64
CASES = {"main": {}, "wbm2shapes": dict(shape="wbm2"), "published": dict(shape="published"), "nohidden": dict(f=0.0), "hidden373": dict(f=.373), "slow": dict(slow=True), "steeper": dict(size="newsteeper"),
         "wbm3sizes": dict(size="measured"), "err100": dict(err=1.0), "err116": dict(err=1.16), "one135": dict(shape=1.35), "noplx": dict(cat="noplx")}
TAG = os.environ.get("WBM7_TAG", "")                                   # "_blue": the second reading of ADDENDUM_A, OUT/blue
j = lambda n: os.path.join(HERE, n if n.split(".")[0] in ("wbm7_sizes", "wbm7_data") else n.replace(".json", TAG + ".json"))


def mask(o, star, dw):
    """every cut of this lane that acts on measured parallaxes and motions."""
    p1, p2, e1, e2 = o["p1"], o["p2"], star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        dd = np.abs(1000 / p1 - 1000 / p2); sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2); sn = np.minimum(p1 / e1, p2 / e2); D = o["dist"]; mg = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]) - 5 * np.log10(D / 10)
        vc = np.sqrt(H.G * o["Mt"] * H.MSUN / (o["sep_au"] * H.AU)) / 1e3; sv = 4.74047 * star["pm1d"] * D / 1000 / vc; old = star["oldgeo"] & (sn >= 40) & (D < 500)
        ok = (p1 > 1.75) & (p2 > 1.75) & (sn >= 20) & (D < 550) & (dd < 4 * sd) & (np.abs(p1 - p2) < 3 * np.hypot(e1, e2)) & (mg < 11.1) & (o["Mt"] < 4.31) & (sv < SVMAX) & (~old | (dd >= 8) | (sv >= .1))
        return ok & (o["sep_au"] > dw[0]) & (o["sep_au"] < dw[1]) & X.wbj1_cut.allowed(o, star)


X.WIDE_CUT = X.close_mask = mask; X.WIDE_VT = lambda o, st, a, b, i, r: np.ones(len(i), bool)


def sample(Z, s, name="main"):
    c = {k: Z["%s_%s|%s" % (s, name, k)] for k in W.COLS if k != "v_perp_kms"}; e = W.EXT["R"]
    star = M.load_star_errors(os.path.join(e, "stage_A.npz"), os.path.join(e, "corr_extract.npz"), c["source_id1"], c["source_id2"], missing_corr_zero=True); miss = star["n_corr_missing1"] + star["n_corr_missing2"]
    for n in "12":
        star["bias" + n] = Z["%s_%s|bias%s" % (s, name, n)]
    star = {k: v for k, v in star.items() if isinstance(v, np.ndarray)}; star["pm1d"] = np.sqrt(sum(star[k + n] ** 2 for k in ("pmra_error", "pmdec_error") for n in "12") / 2)
    star["oldgeo"] = (np.abs(Z[s + "_geo|b1"]) > 15) & (star["phot_g_mean_mag1"] < 17) & (star["phot_g_mean_mag2"] < 17); print(s, "pairs", len(c["sep_kAU"]), " stars without parallax-motion correlations:", miss)
    return dict(c=c, star=star, L=(nz.chol(star, "1"), nz.chol(star, "2")), dw=(500, 2000) if s[0] == "c" else (2000, 30000), close=s[0] == "c")


def subsets(Z):
    g = {k: Z["N_geo|" + k] for k in ("sv", "G1", "G2", "b1")}; f = np.maximum(g["G1"], g["G2"]) >= 17
    return {"all": np.ones(len(f), bool), "error below 0.15": g["sv"] < .15, "G above 17": f, "G below 17": ~f, "|b| above 15": np.abs(g["b1"]) > 15}


def setup(out, which):
    Z = np.load(os.path.join(out, "pairs7.npz")); H.models(); F = json.load(open(j("wbm7_sizes.json"))); x, e = np.array(F["x"]), np.sqrt(np.diag(F["cov"])); LAW.update(new=x, newsteeper=x + e * np.array([0, 1, 1])); GL["pool"] = X.make_pools(); GL["ls"] = {}
    for s in which:
        GL[s] = sample(Z, s); sk = Z[s + "_main|sep_kAU"]; ed = X.SB["c" if s[0] == "c" else "w"]; b = np.digitize(sk, ed) - 1; GL["ls"][s] = [np.log(sk[b == k]) for k in range(len(ed) - 1)]
    GL["sub"] = subsets(Z); return Z


def made(s, k, alpha, grav="N", size="new", err=ERR, **kw):
    G = GL[s]; G["L1"], G["L2"] = G["L"][0] * err, G["L"][1] * err; return X.made(s, k, alpha, grav, size=size, **kw)


def run(f, jobs, nproc):
    with mp.get_context("fork").Pool(nproc) as P:
        return P.map(f, jobs, chunksize=1)


def sizes(out):
    C = json.load(open(j("wbm7_data.json")))["counts"]; al = W3["alpha"]; P = T3.projection(al); u = np.arange(11); x, cov, c2, dof = T3.fit([T3.pack(C, u)], P); rows = {k: W3[k]["x"] for k in ("main", "near", "far")}
    print("orbit sizes a^-x below 5, 5 to 15, above 15 kAU: new pairs", x.round(2), "+-", np.sqrt(np.diag(cov)).round(2), " chi2 %.1f for %d" % (c2, dof), "  WBM3:", np.round(rows["main"], 2)); json.dump(dict(x=x.tolist(), cov=cov.tolist(), chi2=c2, dof=dof, wbm3=rows["main"]), open(j("wbm7_sizes.json"), "w"), indent=1)


def tjob(x):
    s, a, k = x; o = made(s, 5000 + k, X.TAL[a]); return [m[0] for m in X.means(o["sk"], o["q"], s[0] == "c")], o["left"]


def templates(out, nproc):
    setup(out, ("N", "cN")); jobs = [(s, i, k) for k in range(NTEMP) for i in range(13) for s in ("N", "cN")]; t = time.time(); r = run(tjob, jobs, nproc)
    T = {s: [np.mean([q for (y, a, _), (q, _) in zip(jobs, r) if y == s and a == i], 0).tolist() for i in range(13)] for s in ("N", "cN")}; json.dump(T, open(os.path.join(out, "templates7.json"), "w"))
    print("most pairs that never passed the cuts:", max(x[1] for x in r), " %.0f s" % (time.time() - t))
    for s in T:
        print(s, "mean q per bin at alpha 0, 1, 2, 3:", [np.round(T[s][i], 3).tolist() for i in (0, 4, 8, 12)])


def kjob(x):
    s, k, grav, v, err = x; o = made(s, 9000 + k, X.alpha_of(GL[s]["c"]["sep_kAU"], np.array(v)), grav, err=err); return dict(g=None if s[0] == "c" else X.gammas(o["gN"], o["vt"], 4), q=X.means(o["sk"], o["q"], s[0] == "c"))


def known(out, nproc):
    setup(out, ("N", "cN")); T = json.load(open(os.path.join(out, "templates7.json"))); p0 = tuple(X.PLANT); sh = [tuple(X.PLANT + .4 * np.eye(4)[i]) for i in (1, 2, 3)]; al = ("N", "cN")
    jobs = [("cN", k, "N", p0, ERR) for k in range(NTEST)] + [("N", k, g, p0, ERR) for k in range(NTEST) for g in X.GRAV] + [("N", 100 + k, g, v, ERR) for v in [p0] + sh for k in range(NEXP) for g in X.GRAV] + [("N", 100 + k, "N", p0, e) for e in (1.0, 1.16) for k in range(NEXP)]
    D = dict(zip(jobs, run(kjob, jobs, nproc))); E, J = {}, {}; pick = [(g, f) for g in X.GRAV for f in (FOOTS if g == "N" else (g[2:],))]; m = lambda g, f, v, e=ERR: np.array([D["N", 100 + k, g, v, e]["g"][f][0] for k in range(NEXP)])
    for g, f in pick:
        z = m(g, f, p0); E[g, f] = (z.mean(), np.r_[0, [(m(g, f, v).mean() - z.mean()) / .4 for v in sh]], z.std(ddof=1))
    Q = [X.fit_shapes({"N": D["N", k, "N", p0, ERR]["q"], "cN": D["cN", k, "N", p0, ERR]["q"]}, T, al) for k in range(NTEST)]; S = np.array([q[0] for q in Q]); mean, sd = S.mean(0), S.std(0, ddof=1); se = sd / NTEST ** .5
    J["K2"] = dict(planted=p0, mean=mean.round(3).tolist(), error=se.round(3).tolist(), quoted=np.median([np.sqrt(np.diag(q[1])) for q in Q], 0).round(3).tolist(), chi2=round(float(np.mean([q[2] for q in Q])), 1), bins=Q[0][3], ok=bool(np.all(np.abs(mean - X.PLANT) < np.maximum(2 * se, .03)))); J["K3"] = {}; ok = True
    for g, f in pick:
        a, G, sg = E[g, f]; z = [(D["N", k, g, p0, ERR]["g"][f][0] - a - G @ (q[0] - X.PLANT)) / np.sqrt(sg ** 2 + G @ q[1] @ G) for k, q in enumerate(Q)]; J["K3"][g + " " + f] = [round(float(np.mean(z)), 2), round(float(np.std(z, ddof=1)), 2)]; ok &= abs(np.mean(z)) < .5
    J["K3"]["ok"] = bool(ok); J["K4"] = {}; C = np.mean([q[1] for q in Q], 0)
    for f in FOOTS:
        n, b = E["N", f], E["B_" + f, f]; st = np.sqrt(n[2] ** 2 + n[1] @ C @ n[1]); no = abs(m("N", f, p0, 1.16).mean() - m("N", f, p0, 1.0).mean()) / .16 * .05; e = np.sqrt(st ** 2 + SYS[f] ** 2 + no ** 2); J["K4"][f] = dict(newton=round(n[0], 4), law=round(b[0], 4), scatter=round(float(st), 4), from_error_factor=round(float(no), 4), total=round(float(e), 4), apart=round(float((b[0] - n[0]) / e), 2))
    J["K4"]["ok"] = all(J["K4"][f]["apart"] >= 2 for f in FOOTS); print(json.dumps(J, indent=1)); json.dump(J, open(j("wbm7_known.json"), "w"), indent=1)


def shapes(out):
    Z = np.load(os.path.join(out, "pairs7.npz")); T = json.load(open(os.path.join(out, "templates7.json"))); GL["ls"] = {}; J = {"q": {}}
    for s in ("N", "cN"):
        sk = Z[s + "_main|sep_kAU"]; ed = X.SB["c" if s[0] == "c" else "w"]; b = np.digitize(sk, ed) - 1; GL["ls"][s] = [np.log(sk[b == k]) if (b == k).any() else np.zeros(1) for k in range(len(ed) - 1)]; J["q"][s] = X.means(sk, Z[s + "_main|q"], s[0] == "c")
    for nm, use in (("all", ("N", "cN")), ("wide only", ("N",))):
        v, C, c2, nb = X.fit_shapes(J["q"], T, use); J[nm] = dict(corners=v.tolist(), cov=C.tolist(), chi2=c2, bins=nb); print("%-10s corners %s +- %s  chi2 %.1f for %d bins" % (nm, v.round(2), np.sqrt(np.diag(C)).round(2), c2, nb))
    d = np.array(J["all"]["corners"]) - np.array(W2S["all"]["corners"]); C = np.array(J["all"]["cov"]) + np.array(W2S["all"]["cov"]); J["against_wbm2"] = float(d @ np.linalg.inv(C) @ d); print("WBM2's corners", np.round(W2S["all"]["corners"], 2), " chi2 of the difference %.1f for 4" % J["against_wbm2"])
    chi = lambda at, v: sum(((np.interp(np.clip(np.interp(GL["ls"][s][i], at, v), 0, 3), X.TAL, np.array(T[s])[:, i]).mean() - m) / e) ** 2 for s in ("N", "cN") for i, (m, e, n) in enumerate(J["q"][s]))
    J["chi2_other"] = {"WBM2's": float(chi(X.CORNER, W2S["all"]["corners"])), "published": float(chi(X.PUB[0], X.PUB[1])), "one shape, 1.35": float(chi(X.CORNER, np.full(4, 1.35))), "thermal": float(chi(X.CORNER, np.ones(4)))}; print("chi2 of the new directions with other shapes:", {k: round(v, 1) for k, v in J["chi2_other"].items()})
    for s in J["q"]:
        print(s, " ".join("%.3f+-%.3f->%.2f" % (m, e, np.interp(m, np.array(T[s])[:, i], X.TAL)) for i, (m, e, n) in enumerate(J["q"][s])))
    json.dump(J, open(j("wbm7_shapes.json"), "w"), indent=1)


def corners(case, k):
    sh = CASES[case].get("shape", "new"); z = np.random.default_rng([31, k]).standard_normal(4)
    if isinstance(sh, float):
        return X.CORNER, np.full(4, sh)
    if sh == "published":
        return X.PUB[0], X.PUB[1] + X.PUB[2] * np.r_[z[1], z[1:]]
    F = (W2S if sh == "wbm2" else GL["J"])["all"]; return X.CORNER, np.array(F["corners"]) + np.linalg.cholesky(np.array(F["cov"])) @ z


def cjob(k):
    at, v = corners("main", k); o = made("cN", 700 + k, X.alpha_of(GL["cN"]["c"]["sep_kAU"], v, at)); return o["vt"]


def strong(out, nproc):
    """K5. Middle scaled speed of the real close pairs over the same in Newton's skies, all and by thirds."""
    Z = setup(out, ("N", "cN")); GL["J"] = json.load(open(j("wbm7_shapes.json"))); S = np.array(run(cjob, list(range(48)), nproc)); J = {}
    real = {n: W.arr({k: Z["cN_%s|%s" % (n, k)] for k in W.COLS})[1] for n in ("main", "mass2")}; vt = real["main"]; Mt = Z["cN_main|M1_msun"] + Z["cN_main|M2_msun"]; sv = Z["cN_geo|sv"]

    def ratio(m, v=vt):
        s = np.median(S[:, m], 1); return float(np.median(v[m]) / s.mean()), float(s.std(ddof=1) / s.mean())
    J["all"] = ratio(np.ones(len(vt), bool)); J["second mass relation"] = ratio(np.ones(len(vt), bool), real["mass2"])
    for nm, x in (("expected error", sv), ("mass", Mt), ("separation", Z["cN_main|sep_kAU"]), ("faintest star", np.maximum(Z["cN_geo|G1"], Z["cN_geo|G2"]))):
        q = np.percentile(x, [0, 100 / 3, 200 / 3, 100]); J[nm] = dict(edges=q.tolist(), ratio=[ratio((x >= q[i]) & (x <= q[i + 1])) for i in range(3)])
    q = np.percentile(Mt, np.linspace(0, 100, 7)); lm, lr, le = [], [], []
    for i in range(6):
        m = (Mt >= q[i]) & (Mt <= q[i + 1]); r = ratio(m); lm.append(np.mean(np.log(Mt[m]))); lr.append(np.log(r[0])); le.append(r[1])
    w = 1 / np.array(le); A = np.stack([w, w * lm], 1); (a, b), *_ = np.linalg.lstsq(A, w * lr, rcond=None); cb = np.linalg.inv(A.T @ A); J["line"] = dict(at_one=float(a), slope=float(b), slope_error=float(cb[1, 1] ** .5), by_mass=[[float(np.exp(x)), float(np.exp(y)), float(z)] for x, y, z in zip(lm, lr, le)])
    q = np.percentile(sv, np.linspace(0, 100, 7)); u = [(sv >= q[i]) & (sv <= q[i + 1]) for i in range(6)]; z = np.array([[sv[m].mean(), *ratio(m)] for m in u]); w = 1 / z[:, 2]; A = np.stack([w, w * z[:, 0]], 1); p = np.linalg.lstsq(A, w * np.log(z[:, 1]), rcond=None)[0]; cb = np.linalg.inv(A.T @ A)
    J["error line"] = dict(a=float(p[0]), b=float(p[1]), errors=np.sqrt(np.diag(cb)).tolist(), groups=z.tolist())
    d = J["expected error"]["ratio"]; dif, e = d[2][0] - d[0][0], np.hypot(d[2][1], d[0][1]); J["K5"] = dict(level=bool(abs(J["all"][0] - 1) < .05), difference=[float(dif), float(e)], thirds=bool(abs(dif) < max(.03, 2 * e))); J["K5"]["ok"] = J["K5"]["level"] and J["K5"]["thirds"]
    print(json.dumps(J, indent=1)); json.dump(J, open(j("wbm7_strong.json"), "w"), indent=1)


def sjob(x):
    case, k, grav = x; kw = {q: v for q, v in CASES[case].items() if q not in ("shape", "cat")}; at, v = corners(case, k); o = made("N", k, X.alpha_of(GL["N"]["c"]["sep_kAU"], v, at), grav, **kw); f = FOOTS if grav == "N" else (grav[2:],); y = np.log10(o["gN"] / H.FOOT["alt"]); e = H.wbp.EDGES
    return dict(k=k, left=o["left"], g={n: X.gammas(o["gN"][m], o["vt"][m], 4, f) for n, m in GL["sub"].items() if n == "all" or case == "main"}, med=[float(np.median(o["vt"][(y >= e[i]) & (y < e[i + 1])])) for i in range(len(e) - 1) if i])


def skies(out, nproc, names):
    Z = setup(out, ("N",)); GL["J"] = json.load(open(j("wbm7_shapes.json"))); base = GL["N"]
    for case in names or list(CASES):
        GL["N"] = sample(Z, "N", CASES[case]["cat"]) if "cat" in CASES[case] else base; t = time.time(); jobs = [(case, k, g) for k in range(NSKY) for g in X.GRAV]; r = run(sjob, jobs, nproc); D = {}
        for (_, k, g), x in zip(jobs, r):
            D.setdefault(g, []).append(x)
        json.dump(D, open(os.path.join(out, "sky7_%s.json" % case), "w"))
        for g, v in D.items():
            print("%-10s %-12s" % (case, g), "  ".join("%s %.4f (scatter %.4f, scale %.3f)" % (f, np.mean([x["g"]["all"][f][0] for x in v]), np.std([x["g"]["all"][f][0] for x in v], ddof=1), np.mean([x["g"]["all"][f][1] for x in v])) for f in v[0]["g"]["all"]), " left", max(x["left"] for x in v), " %.0f s" % (time.time() - t), flush=True)


def blue(out):
    """ADDENDUM_A: the same pairs without stars 0.05 mag or more redder than the middle line -> OUT/blue/pairs7.npz"""
    Z, R = np.load(os.path.join(out, "pairs7.npz")), np.load(os.path.join(out, "red7.npz")); m = {s: (R[s + "1"] < .05) & (R[s + "2"] < .05) for s in ("N", "cN")}; os.makedirs(os.path.join(out, "blue"), exist_ok=True)
    np.savez(os.path.join(out, "blue", "pairs7.npz"), **{k: Z[k][m[k.split("_")[0]]] for k in Z.files}); print({s: int(v.sum()) for s, v in m.items()})


if __name__ == "__main__":
    step, O = sys.argv[1], sys.argv[2]
    if step in ("sizes", "shapes", "blue"):
        dict(sizes=sizes, shapes=shapes, blue=blue)[step](O)
    elif step == "sky":
        skies(O, int(sys.argv[3]), sys.argv[4:])
    else:
        dict(templates=templates, known=known, strong=strong)[step](O, int(sys.argv[3]))
