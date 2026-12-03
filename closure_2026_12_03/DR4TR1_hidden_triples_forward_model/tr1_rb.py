#!/usr/bin/env python3
"""DR4TR1 r_b part (criteria FROZEN_CRITERIA.md, cc97183313): samples U (d < 250 pc) and V (250-500 pc), 0.3-100 kAU, through
DR4SX1's conditioned mock machinery (sx1_run imported read-only; its mock_x copied here with three additions: per-star added proper
motion, added true mass, blended G; with no companion it equals sx1_run.mock_x bit for bit, check K1) and rb_fast.

One part file per (sample, realisation) in the scratch dir; reruns skip finished parts.
  caffeinate -i nice -n 17 python3 -I -B tr1_rb.py --sample U|V --scr DIR --pops C,F_lo,... --k0 0 --k1 16 [--nproc 5]
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled (no a0 enters r_b); adopts nothing.
No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import tr1_core as T  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau"))
import sx1_run as SR  # noqa: E402  (read-only; imports DR4CS1's cs1_mocks: socket guard and hash checks)
sys.path.pop(0)
CM, H, wbp, nz = SR.CM, SR.H, SR.wbp, SR.nz
G, MSUN, KAU = SR.G, SR.MSUN, SR.KAU
CATV = os.path.join(os.environ.get("TR1_UX1_SCR", ""), "ux1_sample_V.csv")
SEED = {"U": 20261223000, "V": 20261223500}
SUBS = ("all", "clean", "top")
GL = SR.GL


def cut_ok_V(o, star):
    """DR4UX1's cut_ok_shell (distance window 250 <= d < 500), copied."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] >= 250.0) & (o["dist"] < 500.0) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = SR.B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                            star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


def mock_c(c, star, L1, L2, oi, pool, z1, z2, persp, st):
    """sx1_run.mock_x (fpm 1, no boost, no add) copied, plus the companion terms of state st (None -> none)."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    if st is not None:
        Mt_true = Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * 1.0
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * 1.0
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
    mE, mN, rv = persp
    thr = (s * 1e3 / 206264.806) / d
    dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
    dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    if st is not None:
        dE = dE + st["pm1"][:, 0] - st["pm2"][:, 0]
        dN = dN + st["pm1"][:, 1] - st["pm2"][:, 1]
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return dict(sk=sk, vt=vt, gN=gN, p1=p1, p2=p2, dE=dE, dN=dN, dist=dist, sep_au=sep_au, Mt=Mt, th=th)


def sub_state(st, idx):
    return None if st is None else {k: v[idx] for k, v in st.items()}


def cond_sky(base, srng, pop, crng):
    """sx1_run.conditioned_sky('H0', ...) with companions: rejection on the host cuts AND the star-level companion cuts (7, 8, 13);
    failing pairs redraw orbit, noise, v_r, the host's cu / cx (same srng consumption as the host) and both companion draws."""
    c, star, L1, L2, n = GL["c"], GL["star"], GL["L1"], GL["L2"], GL["n"]
    pool = GL["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GL["has_rv"], GL["vr_meas"]
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    st = None if pop is None else T.full_state(c, G1, G2, np.arange(n), crng, pop, cut12=False)

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    n_redrawn, it = 0, 0
    for it in range(SR.SEL_ITERS):
        cs, ss = SR.sub(c, todo, n), SR.sub(star, todo, n)
        o = mock_c(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp_of(todo, zv[todo]), sub_state(st, todo))
        ok = GL["cut_ok"](o, ss)
        if st is not None:
            ok &= ~st["fail"][todo]
        todo = todo[~ok]
        if len(todo) == 0:
            break
        n_redrawn += len(todo)
        oi[todo] = SR.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
        if st is not None:
            T.put(st, todo, T.full_state(c, G1, G2, todo, crng, pop, cut12=False))
    allx = np.arange(n)
    o = mock_c(c, star, L1, L2, oi, pool, z1, z2, persp_of(allx, zv), st)
    info = dict(n_redrawn=int(n_redrawn), n_unresolved=int(len(todo)), iters=it + 1)
    if st is not None:
        info.update(frac_star=float(np.mean(np.r_[st["has1"], st["has2"]])),
                    frac_pair_any=float(np.mean(st["has1"] | st["has2"])),
                    frac_unresolved_fail=float(np.mean(st["fail"])))
    return o["sk"], o["vt"], st, info


def rb_sets(sk, vt, ruwe_mock):
    """r_b per bin for all / clean / top; subsets by the data's RUWE (ruwe_mock None, the Newton reference) or the mock's."""
    out = {}
    for sn in SUBS:
        if ruwe_mock is None:
            m = GL["subsets"][sn]
        else:
            m = {"all": np.ones(len(sk), bool), "clean": ruwe_mock <= T.RUWE_EDGES[0], "top": ruwe_mock > T.RUWE_EDGES[1]}[sn]
        out[sn] = SR.rb_fast(sk, vt, m, GL["modmed_W"], SR.EDGES_W).tolist()
    return out


def realisation(job):
    k, pops, scr, sample = job
    part = os.path.join(scr, f"rb_{sample}_k{k:03d}.json")
    done = json.load(open(part)) if os.path.exists(part) else {}
    need = [p for p in ["H0"] + pops if p not in done]
    if not need:
        return k
    base = SR.base_draws(SEED[sample] + k)
    for p in need:
        srng = np.random.default_rng([SEED[sample] + k, 77])
        if p == "H0":
            sk, vt, st, info = cond_sky(base, srng, None, None)
            res = dict(rb=rb_sets(sk, vt, None), info=info)
            if k == 0:   # K1: identity with the host's own H0 sky
                sk0, vt0, _ = SR.conditioned_sky("H0", base, np.random.default_rng([SEED[sample] + k, 77]))
                res["K1"] = bool(np.array_equal(sk0, sk) and np.array_equal(vt0, vt))
        else:
            crng = np.random.default_rng([SEED[sample] + k, 500 + T.VID[p]])
            sk, vt, st, info = cond_sky(base, srng, T.pop_of(p), crng)
            res = dict(rb=rb_sets(sk, vt, st["ruwe_max"]), rb_all_dataruwe=rb_sets(sk, vt, None), info=info,
                       n_clean=int(np.sum(st["ruwe_max"] <= T.RUWE_EDGES[0])), n_top=int(np.sum(st["ruwe_max"] > T.RUWE_EDGES[1])))
        done[p] = res
        tmp = part + ".tmp"
        json.dump(done, open(tmp, "w")); os.replace(tmp, part)
    return k


def load_sample(sample):
    path = SR.CATU if sample == "U" else CATV
    rows = list(csv.DictReader(open(path)))
    n = len(rows)
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    if sample == "U":
        assert np.all(c["d_pc"] < 250.0)
        ext = SR.EXT
    else:
        assert np.all((c["d_pc"] >= 250.0) & (c["d_pc"] < 500.0))
        ext = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    ruwe_max = fcol("ruwe_max")
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(ext, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        kk = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[kk] == x)
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec", "radial_velocity"):
            star[f + t] = np.asarray(S[f][kk], float)
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    del S
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr_meas = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    return c, star, ruwe_max, has_rv, vr_meas, n


def setup(sample):
    c, star, ruwe_max, has_rv, vr_meas, n = load_sample(sample)
    skX, vtX, _ = SR.SM.extended_model("thermal")
    GL.update(skX=skX, vtX=vtX)
    GL["modmed_W"] = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(SR.EDGES_W[:-1], SR.EDGES_W[1:])])
    GL["subsets"] = {"all": np.ones(n, bool), "clean": ruwe_max <= T.RUWE_EDGES[0], "top": ruwe_max > T.RUWE_EDGES[1]}
    GL.update(c=c, star=star, n=n, has_rv=has_rv, vr_meas=vr_meas, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"))
    GL["pool_thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    GL["pool_flat"] = SR.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    GL["cut_ok"] = SR.cut_ok if sample == "U" else cut_ok_V
    if sample == "V":
        SR.cut_ok = cut_ok_V          # in memory only, as DR4UX1 does (the host's H0 sky for K1)
    T.model()
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True); ap.add_argument("--scr", required=True); ap.add_argument("--pops", required=True)
    ap.add_argument("--k0", type=int, default=0); ap.add_argument("--k1", type=int, default=16); ap.add_argument("--nproc", type=int, default=5)
    a = ap.parse_args()
    os.makedirs(a.scr, exist_ok=True)
    t0 = time.time()
    n = setup(a.sample)
    pops = [p for p in a.pops.split(",") if p]
    print(f"[tr1_rb] sample {a.sample}: {n:,d} pairs; pops {pops}; k {a.k0}-{a.k1 - 1} ({time.time() - t0:.0f} s setup)", flush=True)
    jobs = [(k, pops, a.scr, a.sample) for k in range(a.k0, a.k1)]
    with mp.get_context("fork").Pool(a.nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, jobs)):
            print(f"  {i + 1}/{len(jobs)} k={k} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[tr1_rb] done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
