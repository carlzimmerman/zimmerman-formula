"""SUP1 addendum A2 (ADDENDUM_A2.md, 7c9240bb13): the lane's programs, unedited but for two seeds, in copies of the tree outside git with other star masses. python3 -B sup1_a2.py trees | pool | word -> _external_data/sup1_a2/, sup1_a2_<mode>.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, shutil, subprocess, json; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X = os.path.join(REPO, "_external_data"); T = os.path.join(X, "sup1_a2"); C22 = "closure_2026_12_22"; ME = os.path.basename(HERE); DG = "desi_dr1_bgs_groups_v1.0"; FN = "bgs-groups-dr1-v1.0.fits"; O = []
def P(s): print(s, flush=True); O.append(s)
lane = lambda t: os.path.join(T, t, C22, ME); dat = lambda t: os.path.join(T, t, "_external_data", "sup1"); PY = ("sup1_catalog.py", "sup1_sim.py", "sup1_shear.py", "sup1_grade.py", "sup1_second.py")
def link(a, b, skip):
    for n in os.listdir(a):
        if n not in skip: os.symlink(os.path.join(a, n), os.path.join(b, n))
def plant(t, cat, d):
    """one tree: everything a link, but for this lane's folder, its data folder and the catalogue; d = number of the draw (0 = published seeds)"""
    r = os.path.join(T, t); os.makedirs(os.path.join(r, C22)); os.makedirs(os.path.join(r, "_external_data")); link(REPO, r, (".git", C22, "_external_data")); link(os.path.join(REPO, C22), os.path.join(r, C22), (ME,)); link(X, os.path.join(r, "_external_data"), (DG, "sup1", "sup1_a2", "rbs1", "wfi2")); os.makedirs(lane(t)); os.makedirs(dat(t)); os.symlink(cat, os.path.join(r, "_external_data", DG)); shutil.copy(os.path.join(X, "sup1", "law.npz"), dat(t))
    for f in PY:
        s = open(os.path.join(HERE, f)).read()
        if d and f == "sup1_catalog.py": assert s.count("default_rng(20261222)") == 1; s = s.replace("default_rng(20261222)", f"default_rng({20261222 + d})")
        if d and f == "sup1_shear.py": assert s.count("default_rng(11)") == 1; s = s.replace("default_rng(11)", f"default_rng({11 + d})")
        open(os.path.join(lane(t), f), "w").write(s)
def trees():
    from astropy.io import fits
    b = os.path.join(T, "blindcat"); os.makedirs(b); subprocess.run(["cp", "-c", os.path.join(X, DG, FN), b], check=True); os.chmod(os.path.join(b, FN), 0o644)
    with fits.open(os.path.join(b, FN), mode="update", memmap=True) as h: h[1].data["LOGMSTAR"][:] = np.load(os.path.join(X, "mss1_blind", "lm_cor.npy")); h.flush()
    CAT = {"old": os.path.join(X, DG), "new": os.path.join(X, "mss1", "shadow", "repo", "_external_data", DG), "blind": b}; A = fits.open(os.path.join(CAT["old"], FN), memmap=True)[1].data; fl = np.array(A["Z_ASSIGNED_FLAG"])
    for m in ("new", "blind"): B = fits.open(os.path.join(CAT[m], FN), memmap=True)[1].data; e = np.abs(np.array(B["LOGMSTAR"], float) - np.array(A["LOGMSTAR"], float)) > 1e-6; same = [c for c in A.names if not np.array_equal(np.array(A[c]), np.array(B[c]), equal_nan=np.array(A[c]).dtype.kind == "f")]; P(f"{m}: LOGMSTAR differs on {e.sum():,} rows, all flag -1: {bool((fl[e] == -1).all())}; columns that differ: {same}")
    for m in ("old", "new"): [plant(f"{m}_{d}", CAT[m], d) for d in range(5)]
    plant("blind_0", CAT["blind"], 0)
def pool():
    """five draws side by side: singles of all draws for member 1, then for member 2; random points of the pairs added up; graded by sup1_grade.py unedited"""
    for m in ("old", "new"):
        Z = [dict(np.load(os.path.join(dat(f"{m}_{d}"), "cat.npz"))) for d in range(5)]; n = len(Z[0]["z"]); assert all(np.array_equal(Z[0][k], z[k]) for z in Z for k in ("ra", "dec", "l1", "l2")); r = os.path.join(T, f"{m}_pool"); shutil.rmtree(r, ignore_errors=True); os.makedirs(os.path.join(r, C22)); os.makedirs(dat(f"{m}_pool")); os.makedirs(lane(f"{m}_pool")); j = lambda v, w=(): np.concatenate([x.reshape(n, 40, *w)[:, s] for s in (slice(0, 20), slice(20, 40)) for x in v], 1)
        c = dict(Z[0]); c.update({k: j([z[k] for z in Z]) for k in ("fra", "fde", "fz", "flm", "ffresh", "sid")}); np.savez(os.path.join(dat(f"{m}_pool"), "cat.npz"), **c)
        for f in ("law.npz", "sim.npz"): shutil.copy(os.path.join(dat(f"{m}_0"), f), dat(f"{m}_pool"))
        for k in "23":
            F = [dict(np.load(os.path.join(dat(f"{m}_{d}"), f"sums{k}.npz"))) for d in range(5)]; assert all(np.array_equal(F[0]["p"], f["p"]) for f in F); w = F[0]["s"].shape[1:]; g = lambda nm, w=w: j([f[nm] for f in F], w).reshape(n * 200, *w); np.savez(os.path.join(dat(f"{m}_pool"), f"sums{k}.npz"), p=F[0]["p"], pr=sum(f["pr"] for f in F), ppatch=F[0]["ppatch"], pNR=50, s=g("s"), sr=g("sr"), spatch=g("spatch", ()), sNR=2)
        shutil.copy(os.path.join(HERE, "sup1_grade.py"), lane(f"{m}_pool"))
        for a in ("checks", "real"): subprocess.run([sys.executable, "-B", "sup1_grade.py", a], cwd=lane(f"{m}_pool"), check=True, stdout=subprocess.DEVNULL)
        for d in range(5): subprocess.run([sys.executable, "-B", "sup1_grade.py", "real"], cwd=lane(f"{m}_{d}"), check=True, stdout=subprocess.DEVNULL)
        P(f"{m} masses: {n:,} pairs pooled")
def word():
    from astropy.io import fits; from scipy.spatial import cKDTree
    a, b = (open(os.path.join(d, "sup1_real.out")).read() for d in (HERE, lane("old_0"))); P(f"control: old masses, published seeds give sup1_real.out back: {'PASS' if a == b else 'FAIL'}"); os.makedirs(os.path.join(HERE, "corrected"), exist_ok=True)
    for m in ("old", "new"):
        q = [json.load(open(os.path.join(lane(f"{m}_{d}"), "sup1_real.json")))["main"]["Q"] for d in range(5)]; P(f"{m} masses, five draws: Q {np.round(q, 3)}, scatter {np.std(q, ddof=1):.3f}")
        for a in ("checks", "real"): shutil.copy(os.path.join(lane(f"{m}_pool"), f"sup1_{a}.out"), os.path.join(HERE, "corrected", f"{m}_pooled_{a}.out"))
        shutil.copy(os.path.join(lane(f"{m}_0"), "sup1_real.out"), os.path.join(HERE, "corrected", f"{m}_one_draw_real.out"))
        os.chdir(lane(f"{m}_pool")); sys.path.insert(0, os.getcwd()); sys.modules.pop("sup1_grade", None); import sup1_grade as G; assert G.HERE == os.getcwd(); C, n, K = G.C, G.n, G.K; s = G.Sums("2"); w = s.w(range(5)); sid = C["sid"]
        def summ(ok, sel=G.ALL):
            o = 0
            for h in (0, 1): z = np.zeros((n, 2 * K), bool); z[:, K * h:K * (h + 1)] = True; o = o + s.esd("s", (z & ok & sel[:, None]).ravel())
            return o
        assert np.allclose(summ(np.ones_like(sid, bool)), s.summ(G.ALL)); half = np.random.default_rng(5).random(sid.max() + 1) < .5; x = (summ(half[sid]) @ w) / (summ(~half[sid]) @ w); e = G.je(x[1:]); P(f"{m} (b2) singles split by galaxy, one half over the other: {x[0]:.3f} +- {e:.3f} -> {'PASS' if abs(x[0] - 1) < 3 * e else 'FAIL'}; {len(np.unique(sid)):,} different singles in use")
        D = fits.open(os.path.join(T, f"{m}_0", "_external_data", DG, FN), memmap=True)[1].data; ra, de, z = (np.array(D[k], float) for k in ("RA", "DEC", "Z")); t = (np.abs(de) < 7.5) & (ra > 119) & (ra < 246) & (z > .05) & (z < .5); fl, lm, ra, de, z = np.array(D["Z_ASSIGNED_FLAG"])[t], np.array(D["LOGMSTAR"])[t].astype(float), ra[t], de[t], z[t]; U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]; nb = cKDTree(U(ra, de)).query_ball_point(U(C["ra"], C["dec"]), .0012); fm = np.zeros((n, 2))
        for i, v in enumerate(nb):
            v = np.asarray(v)
            for h, l in enumerate((C["l1"], C["l2"])): u = v[(lm[v] == l[i]) & (np.abs(z[v] - C["z"][i]) < .003)]; assert len(u) == 1; fm[i, h] = fl[u[0]]
        sel = (fm == 0).all(1); y = (s.pair(sel) @ w) / (summ(fl[sid] == 0, sel) @ w); e = G.je(y[1:]); P(f"{m} flag -1 on {np.mean(fm == -1):.4f} of the members, {np.mean(fl[sid] == -1):.4f} of the singles. DESI redshifts only (no vote): {sel.sum():,} pairs, Q = {y[0]:.3f} +- {e:.3f}")
        P(open(f"sup1_real.out").read().strip()); os.chdir(HERE); sys.path.pop(0)
if __name__ == "__main__": globals()[sys.argv[1]](); open(os.path.join(HERE, f"sup1_a2_{sys.argv[1]}.out"), "w").write("\n".join(O) + "\n")
