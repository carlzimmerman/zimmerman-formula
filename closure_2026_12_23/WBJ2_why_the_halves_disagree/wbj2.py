#!/usr/bin/env python3
"""WBJ2 (rules: FROZEN_CRITERIA.md, 150addeaee). Why do the near and far halves of the 250 to 500 pc wide-pair sample disagree?
OUT is a folder outside the repository; WBJ1OUT holds cats.npz of `wbj1.py data`.
  python3 -B wbj2.py data WBJ1OUT OUT                 real gaps: 14 splits, random halvings, DR3 motions (C1)
  python3 -B wbj2.py sky  WBJ1OUT OUT NPROC JOB ...   mock skies (jobs in JOBS below)
  python3 -B wbj2.py same WBJ1OUT                     this file's skies equal WBJ1's, seed by seed
Skies, cuts, hidden stars, fit: WBJ1's functions, unchanged. Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, os, time
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBJ1_two_samples_ordinary_causes"))
import wbj1 as W, wbj1_cut  # noqa: E402
wbj1_cut.patch(W.M)                                                     # the builder's cut on fast pairs (WBJ1, ADDENDUM_A; departure 3)
H, M, nz, wbp, FOOTS = W.H, W.M, W.nz, W.wbp, W.FOOTS
SPLITS = ["distance", "G bright", "G faint", "colour", "total mass", "mass ratio", "|b|", "to the centre", "declination", "|ecl. latitude|", "RUWE", "motion error", "sideways speed", "position angle"]
EDGES = {"U": [0, 125, 190, 250], "R": [250, 310, 375, 440, 500]}
FRAME = np.array([[0.0, 9.0, 18.4, 33.8, -11.3], [9.0, 9.5, 14.0, 30.7, -19.4], [9.5, 10.0, 12.8, 31.4, -11.8], [10.0, 10.5, 13.6, 35.7, -10.5],   # Cantat-Gaudin & Brandt 2021,
                  [10.5, 11.0, 16.2, 50.0, 2.1], [11.0, 11.5, 19.4, 59.9, 0.2], [11.5, 11.75, 21.8, 64.2, 1.0], [11.75, 12.0, 17.7, 65.6, -1.9],     # arXiv:2103.07432, table 1,
                  [12.0, 12.25, 21.3, 74.8, 2.1], [12.25, 12.5, 25.7, 73.6, 1.0], [12.5, 12.75, 27.3, 76.6, 0.5], [12.75, 13.0, 34.9, 68.9, -2.9]])   # microarcsec/yr
JOBS = {"main": ("R", dict(f=W.F0), None, 512, "full"), "f0": ("R", {}, None, 256, "split"), "f373": ("R", dict(f=.373), None, 256, "split"), "nocor": ("R", dict(f=W.F0, raw=True), None, 256, "split"),
        "Bcan": ("R", dict(f=W.F0), "canonical", 256, "split"), "Balt": ("R", dict(f=W.F0), "alt", 256, "split"), "Uslices": ("U", dict(f=W.F0), None, 512, "slices")}
SHARES = (0.0, .179, .373, .65, 1.0)
for _s in SHARES:
    for _b, _n in ((None, "N"), ("canonical", "can"), ("alt", "alt")):
        JOBS["h%s_%g" % (_n, _s)] = ("R", dict(f=_s), _b, 128, "halves")


def star_columns(sample, c, names):
    S = np.load(os.path.join(W.EXT[sample], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); out = {}
    k = {n: o[np.searchsorted(sid[o], c["source_id" + n])] for n in "12"}
    for f in names:
        a = S[f]
        for n in "12":
            out[f + n] = a[k[n]].astype(float)
    return out


def properties(raw, st, ruwe):
    """the 14 split properties, from the uncorrected catalogue; none uses the pair's own relative speed."""
    b1 = st["phot_g_mean_mag1"] <= st["phot_g_mean_mag2"]; m = np.stack([raw["M1_msun"], raw["M2_msun"]]); l, b = np.radians(raw["l_gal"]), np.radians(raw["b_gal"])
    err = np.maximum(*[np.sqrt((st["pmra_error" + n] ** 2 + st["pmdec_error" + n] ** 2) / 2) for n in "12"]); pa = raw["pa_deg"] % 180
    ecl = lambda n: np.degrees(np.arcsin(W.features(st, n)[:, 2]))
    v = 4.74047 * np.hypot(st["pmra1"] + st["pmra2"], st["pmdec1"] + st["pmdec2"]) / 2 * raw["d_pc"] / 1000
    P = [raw["d_pc"], np.minimum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]), np.maximum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]), np.where(b1, st["bp_rp1"], st["bp_rp2"]),
         m.sum(0), m.min(0) / m.max(0), abs(raw["b_gal"]), np.cos(l) * np.cos(b), st["dec1"], abs(ecl("1")), ruwe, err, v, np.minimum(pa, 180 - pa)]
    return np.stack(P)


def masks(P):
    return np.stack([P[0] < 375] + [p < np.median(p) for p in P[1:]])


def cov(e1, e2, r):
    C = np.zeros((len(e1), 2, 2)); C[:, 0, 0], C[:, 1, 1] = e1 ** 2, e2 ** 2; C[:, 0, 1] = C[:, 1, 0] = r * e1 * e2
    return C


def unframe(G, ra, de, pr, pd):
    """DR3 motions on DR4's frame: the published spin of the bright stars taken off."""
    ra, de = np.radians(ra), np.radians(de); o = np.zeros((3, len(G)))
    for lo, hi, x, y, z in FRAME:
        o[:, (G >= lo) & (G < hi)] = np.array([[x], [y], [z]])
    return (pr - (-np.sin(de) * np.cos(ra) * o[0] - np.sin(de) * np.sin(ra) * o[1] + np.cos(de) * o[2]) / 1000,
            pd - (np.sin(ra) * o[0] - np.cos(ra) * o[1]) / 1000)


def fit(gN, vt, f, m, seed=20261203):
    return H.gamma_fit(gN, vt, f, np.random.default_rng(seed), m)[:3]


def load(w1):
    Z = np.load(os.path.join(w1, "cats.npz")); return {k: Z[k] for k in Z.files}


def data(w1, out):
    Z = load(w1); raw = {k: Z["R_raw|" + k] for k in W.COLS}; cor = {k: Z["R_cor|" + k] for k in W.COLS}
    st = star_columns("R", raw, ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp"))
    rows = {(r["source_id1"], r["source_id2"]): float(r["ruwe_max"]) for r in csv.DictReader(open(os.path.join(W.W, "dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv")))}
    ruwe = np.array([rows[(str(a), str(b))] for a, b in zip(raw["source_id1"], raw["source_id2"])])
    P = properties(raw, st, ruwe); mk = masks(P); np.savez(os.path.join(out, "masks.npz"), masks=mk)
    J = dict(splits={}, random={}, dr3={}, bins={}, slices={}, medians=[float(np.median(p)) for p in P])
    ge = {k: W.arr(c) for k, c in (("cor", cor), ("raw", raw))}
    for f in FOOTS:
        J["splits"][f] = {k: [[fit(*ge[k], f, m), fit(*ge[k], f, ~m)] for m in mk] for k in ge}
        g, v = ge["cor"]; r = np.random.default_rng(20261223); d = []
        for i in range(400):
            m = r.permutation(len(v)) < len(v) // 2; d.append(fit(g, v, f, m, 1000 + i)[0] - fit(g, v, f, ~m, 2000 + i)[0])
        J["random"][f] = d
        ly = np.log10(g / H.FOOT[f]); J["bins"][f] = [list(map(float, wbp.bin_medians(ly[m], v[m])[0])) for m in (mk[0], ~mk[0])]
        for s in "UR":
            c = {k: Z[s + "_cor|" + k] for k in W.COLS}; gg, vv = W.arr(c); dr = Z[s + "_raw|d_pc"]; E = EDGES[s]
            J["slices"].setdefault(f, {})[s] = [fit(gg, vv, f, (dr >= a) & (dr < b))[0] for a, b in zip(E[:-1], E[1:])]
    # DR3 motions of the same stars
    T = {}
    want = set(raw["source_id1"].tolist()) | set(raw["source_id2"].tolist())
    with open(os.path.join(W.SH, "ids/cs1_dr3_pm.csv")) as fh:
        for r in csv.DictReader(fh):
            if int(r["source_id"]) in want and r["pmra"] not in ("", "nan", "NaN", "null"):
                T[int(r["source_id"])] = [float(r[k]) for k in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag")]
    X = {n: np.array([T.get(i, [np.nan] * 6) for i in raw["source_id" + n].tolist()]) for n in "12"}
    ok = np.all(np.isfinite(X["1"]), 1) & np.all(np.isfinite(X["2"]), 1)
    pm3 = {n: np.stack(unframe(X[n][:, 5], st["ra" + n], st["dec" + n], X[n][:, 0], X[n][:, 1]), 1) for n in "12"}; pm3r = {n: X[n][:, :2] for n in "12"}
    pm4 = {n: np.stack([st["pmra" + n], st["pmdec" + n]], 1) for n in "12"}; C = np.zeros((len(ok), 2, 2)); clipped = 0
    for n in "12":
        D = cov(X[n][:, 2], X[n][:, 3], X[n][:, 4]) - cov(st["pmra_error" + n], st["pmdec_error" + n], st["pmra_pmdec_corr" + n]); D[~ok] = 0
        w, V = np.linalg.eigh(D); clipped += int((w[ok] < 0).any(1).sum()); C += np.einsum("nij,nj,nkj->nik", V, np.clip(w, 0, None), V)
    d4, d3, d3r = pm4["1"] - pm4["2"], pm3["1"] - pm3["2"], pm3r["1"] - pm3r["2"]; gN, v4 = ge["cor"]; k4 = v4 / np.hypot(*d4.T)      # speed per motion, same pair
    w, V = np.linalg.eigh(C); root = V * np.sqrt(np.clip(w, 0, None))[:, None, :]
    dd = (d3 - d4)[ok]; chi = np.einsum("ni,nij,nj->n", dd, np.linalg.inv(C[ok] + 1e-9 * np.eye(2)), dd); big = np.zeros(len(ok), bool); big[ok] = chi > 11.83
    brt = {n: ok & (X[n][:, 5] > 11) & (X[n][:, 5] < 13) for n in "12"}
    J["dr3"] = dict(pairs=int(ok.sum()), near=int((ok & mk[0]).sum()), clipped=clipped, changed=[float(big[ok & m].mean()) for m in (mk[0], ~mk[0])],
                    chi2_median=float(np.median(chi)), frame_check={t: [float(np.median(np.abs(np.r_[(q["1"] - pm4["1"])[brt["1"]], (q["2"] - pm4["2"])[brt["2"]]]))) for _ in (0,)][0] for t, q in (("with the frame correction", pm3), ("without", pm3r))})
    near, far = ok & mk[0], ok & ~mk[0]; rg = np.random.default_rng(77); draws = [np.einsum("nij,nj->ni", root, rg.standard_normal((len(ok), 2))) for _ in range(64)]
    for f in FOOTS:
        gap = lambda v, a=near, b=far, s=20261203: [fit(gN, v, f, a, s), fit(gN, v, f, b, s)]
        q = [gap(k4 * np.hypot(*(d4 + n).T), s=3000 + i) for i, n in enumerate(draws)]
        J["dr3"][f] = dict(dr4=gap(v4), dr3=gap(k4 * np.hypot(*d3.T)), dr3_no_frame=gap(k4 * np.hypot(*d3r.T)), expected=[[a[0], b[0]] for a, b in q],
                           unchanged=gap(v4, near & ~big, far & ~big))
    json.dump(J, open(os.path.join(HERE, "wbj2_data.json"), "w"))
    for f in FOOTS:
        a, b = J["splits"][f]["cor"][0]; print(f, "halves %.4f / %.4f, kappa_fit %.3f / %.3f; C1 %s" % (a[0], b[0], a[2], b[2], (round(a[0], 4), round(b[0], 4)) == {"canonical": (1.16, .98), "alt": (1.175, .985)}[f]))
        print("   gaps:", {s: round(x[0][0] - x[1][0], 3) for s, x in zip(SPLITS, J["splits"][f]["cor"])}); print("   random halvings: scatter %.4f" % np.std(J["random"][f]))
        e = np.array(J["dr3"][f]["expected"]); e = e[:, 0] - e[:, 1]; x = {k: round(J["dr3"][f][k][0][0] - J["dr3"][f][k][1][0], 4) for k in ("dr4", "dr3", "dr3_no_frame", "unchanged")}
        print("   DR3 pairs, gaps:", x, " expected in DR3 %.4f +- %.4f" % (e.mean(), e.std(ddof=1)))
    print({k: v for k, v in J["dr3"].items() if k not in FOOTS})


# ------------------------------------------------------------------ skies
GL = W.GL


def draw(k):
    """wbj1.sky up to the fit: one mock sky (same streams)."""
    c, star, L1, L2, pool, case, ginf, a0, dw = (GL[x] for x in ("c", "star", "L1", "L2", "pool", "case", "ginf", "a0", "dw"))
    n = len(c["sep_kAU"]); rng = np.random.default_rng(M.SEED0 + k); oi = nz.draw_orbits(pool, c["sep_kAU"], rng); z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n)); zv = rng.standard_normal((n, 3)); sr, kr = np.random.default_rng([M.SEED0 + k, 77, 0]), np.random.default_rng([M.SEED0 + k, 88])
    num = W.hidden(case, kr, n); kick = W.kicks(c, num, kr); todo = np.arange(n)
    sub = lambda d, i: {q: (v[i] if isinstance(v, np.ndarray) and v.ndim and len(v) == n else v) for q, v in d.items()}
    for _ in range(M.SEL_ITERS):
        cs, ss = sub(c, todo), sub(star, todo)
        o = W.as_seen(W.observe(cs, ss, L1[todo], L2[todo], pool, oi[todo], z1[todo], z2[todo], zv[todo], kick[todo], ginf, a0), ss)
        ok = M.cut_mask(o, ss, dw); j = np.flatnonzero(ok); okv = np.zeros(len(todo), bool)
        if len(j):
            okv[j] = M.vt_cut_pass(o, ss, L1[todo], L2[todo], j, sr)
        todo = todo[~(ok & okv)]; m = len(todo)
        if not m:
            break
        oi[todo] = nz.draw_orbits(pool, c["sep_kAU"][todo], sr)
        z1[todo], z2[todo], zv[todo] = sr.standard_normal((m, 3)), sr.standard_normal((m, 3)), sr.standard_normal((m, 3)); kick[todo] = W.kicks(sub(c, todo), num[todo], kr)
    return W.observe(c, star, L1, L2, pool, oi, z1, z2, zv, kick, ginf, a0)


def one(k):
    o = draw(k); fr = np.random.default_rng(M.FIT_SEED0 + k); kind, mk = GL["kind"], GL["masks"]; R = {}; gN, vt = o["gN"], o["vt"]
    for f in GL["foots"]:
        g = lambda m, v=vt: [round(x, 4) for x in H.gamma_fit(gN, v, f, fr, m)[::2][:2]]       # value, kappa_fit
        if kind == "slices":
            R[f] = dict(slices=[g(m)[0] for m in GL["slices"]]); continue
        R[f] = dict(splits=[[g(m), g(~m)] for m in (mk if kind != "halves" else mk[:1])])
        if kind == "full":
            m = np.random.default_rng([9, k]).permutation(len(vt)) < len(vt) // 2; R[f]["random"] = g(m)[0] - g(~m)[0]
            y = gN / H.FOOT[f]; R[f]["planted"] = [g(mk[0], vt * wbp.gamma_of_y(y, x, wbp.y_extN(H.FOOT[f])))[0] for x in (1.18, 1.36)]
            R[f]["slices"] = [g(q)[0] for q in GL["slices"]]; ly = np.log10(y); R[f]["bins"] = [[float(x) for x in wbp.bin_medians(ly[q], vt[q])[0]] for q in (mk[0], ~mk[0])]
    return R


def setup(Z, job, pool):
    s, case, boost, n, kind = JOBS[job]; raw = case.get("raw", False); cat = s + ("_raw|" if raw else "_cor|"); c = {k: Z[cat + k] for k in W.COLS if k != "v_perp_kms"}
    star = M.load_star_errors(os.path.join(W.EXT[s], "stage_A.npz"), os.path.join(W.EXT[s], "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
    for t in "12":
        star["bias" + t] = np.zeros(len(c["d_pc"])) if raw else Z["b" + s + t]
    d = Z[s + "_raw|d_pc"]; E = EDGES[s]
    GL.update(c=c, star=star, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), pool=pool, case=case, ginf=boost and W.FLOOR[boost], a0=boost and H.FOOT[boost], dw=W.DWIN[s],
              foots=(boost,) if boost else FOOTS, kind=kind, slices=[(d >= a) & (d < b) for a, b in zip(E[:-1], E[1:])])
    return n


def skies(w1, out, nproc, jobs):
    Z = load(w1); H.models(); pool = nz.orbit_pool(nz.NPOOL, np.random.default_rng(M.POOL_SEED)); mk = np.load(os.path.join(out, "masks.npz"))["masks"]
    for job in jobs:
        t0 = time.time(); GL["masks"] = mk; n = setup(Z, job, pool)
        with mp.get_context("fork").Pool(nproc) as P:
            R = P.map(one, range(5000, 5000 + n), chunksize=4)
        json.dump({f: {q: [r[f][q] for r in R] for q in R[0][f]} for f in GL["foots"]}, open(os.path.join(out, "part_%s.json" % job), "w")); print("%s done, %d skies, %.0f s" % (job, n, time.time() - t0), flush=True)


def same(w1):
    Z = load(w1); H.models(); GL["pool"] = None; pool = nz.orbit_pool(nz.NPOOL, np.random.default_rng(M.POOL_SEED)); setup(Z, "main", pool); GL["subsets"] = {"all": np.ones(len(GL["c"]["d_pc"]), bool)}
    for k in (0, 1):
        a = W.sky(k); o = draw(k); fr = np.random.default_rng(M.FIT_SEED0 + k)
        print("seed", k, all(tuple(a[f]["all"]) == tuple(H.gamma_fit(o["gN"], o["vt"], f, fr, GL["subsets"]["all"])[:3]) for f in FOOTS))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "same":
        same(a[1])
    else:
        os.makedirs(a[2], exist_ok=True)
        data(a[1], a[2]) if a[0] == "data" else skies(a[1], a[2], int(a[3]), a[4:])
