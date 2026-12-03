#!/usr/bin/env python3
"""DR4TR1 gamma-hat part (criteria FROZEN_CRITERIA.md, cc97183313): the two registered catalogues (7,416 pairs at 250 pc; 13,111
shell pairs) with DR4CS1's conditioned mock (cs1_mocks.mock_core copied with the three companion additions; K2 bit for bit with no
companion), its vtilde-error cut, and the frozen gamma-hat fit as DR4UG1 / DR4BF1 call it, on the full sample and DR4BF1's three
fainter-star apparent-G thirds, per footing. Companion cuts here: 7, 8, 12 (astrometric detection stand-in) and 13.
  caffeinate -i nice -n 17 python3 -I -B tr1_gamma.py --scr DIR --pops C,... --k0 0 --k1 32 [--nproc 5]
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import tr1_core as T  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4BF1_bright_versus_faint_pairs"))
import bf1_common as C  # noqa: E402  (read-only; imports DR4UG1's loaders and DR4CS1's harness and mocks)
sys.path.pop(0)
Mk, H, nz, wbp = C.Mk, C.H, C.Mk.nz, C.wbp
G, MSUN, KAU = Mk.G, Mk.MSUN, Mk.KAU
SEED = {"250": 20261224000, "shell": 20261224500}
FIT0 = 20261224900
GROUPS = ("full", "A_0", "A_1", "A_2")
GL = {}


def mock_core_c(c, star, L1, L2, oi, pool, z1, z2, zv, st):
    """cs1_mocks.mock_core (fpm 1, no boost, persp on) copied, plus the companion terms of state st (None -> none)."""
    s, d = c["sep_kAU"], c["d_pc"]
    M1c, M2c = c["M1_msun"], c["M2_msun"]
    Mt_true = M1c + M2c
    Mt_orb = Mt_true if st is None else Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_orb * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    k = 4.74047 * d / 1000
    D = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    mE, mN, rv = Mk.systemic_draw(c["l_gal"], c["b_gal"], d, zv)
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
    thr = (s * 1e3 / 206264.806) / d
    f1, f2 = d / d1t, d / d2t
    rE, rN = rv * thr * np.sin(th_pa) / k, rv * thr * np.cos(th_pa) / k
    q1, q2 = M2c / Mt_true, M1c / Mt_true
    pm1E = mE * f1 + q1 * (-vE / k) + n1[:, 1]
    pm1N = mN * f1 + q1 * (-vN / k) + n1[:, 2]
    pm2E = mE * f2 - q2 * (-vE / k) - rE + n2[:, 1]
    pm2N = mN * f2 - q2 * (-vN / k) - rN + n2[:, 2]
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    if st is not None:
        pm1E = pm1E + st["pm1"][:, 0]; pm1N = pm1N + st["pm1"][:, 1]
        pm2E = pm2E + st["pm2"][:, 0]; pm2N = pm2N + st["pm2"][:, 1]
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    dE = pm1E - pm2E
    dN = pm1N - pm2N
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
    return dict(sk=sk, vt=vt, gN=gN, p1=p1, p2=p2, pm1=np.stack([pm1E, pm1N], 1), pm2=np.stack([pm2E, pm2N], 1), dist=dist, sep_au=sep_au,
                Mt=Mt, th=th)


def cond_sky(s, oi, z1, z2, zv, srng, pop, crng):
    """cs1_mocks.conditioned_sky (fpm 1, H0, persp on) with companions: rejection on the host cuts, the vtilde-error cut and the
    star-level companion cuts (7, 8, 12 stand-in, 13); failing pairs redraw orbit, noise, systemic motion and both companion draws."""
    c, star, L1, L2, pool, dwin = GL["c"][s], GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], C.DWIN[s]
    oi, z1, z2, zv = oi.copy(), z1.copy(), z2.copy(), zv.copy()
    n = len(oi)
    Mk.GL_N[0] = n
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    st = None if pop is None else T.full_state(c, G1, G2, np.arange(n), crng, pop, cut12=True)
    todo = np.arange(n)
    n_redrawn, it = 0, 0
    for it in range(Mk.SEL_ITERS):
        cs, ss = Mk._sub(c, todo), Mk._sub(star, todo)
        o = mock_core_c(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], zv[todo],
                        None if st is None else {kk: v[todo] for kk, v in st.items()})
        okc = Mk.cut_mask(o, ss, dwin)
        if st is not None:
            okc &= ~st["fail"][todo]
        j = np.flatnonzero(okc)
        okv = np.zeros(len(todo), bool)
        if len(j):
            okv[j] = Mk.vt_cut_pass(o, ss, L1[todo], L2[todo], j, srng)
        todo = todo[~(okc & okv)]
        if len(todo) == 0:
            break
        n_redrawn += len(todo)
        oi[todo] = nz.draw_orbits(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3)); zv[todo] = srng.standard_normal((len(todo), 3))
        if st is not None:
            T.put(st, todo, T.full_state(c, G1, G2, todo, crng, pop, cut12=True))
    o = mock_core_c(c, star, L1, L2, oi, pool, z1, z2, zv, st)
    info = dict(n_redrawn=int(n_redrawn), n_unresolved=int(len(todo)), iters=it + 1)
    if st is not None:
        info.update(frac_star=float(np.mean(np.r_[st["has1"], st["has2"]])), frac_pair_any=float(np.mean(st["has1"] | st["has2"])))
    return o["sk"], o["vt"], o["gN"], info


def realisation(job):
    k, pops, scr = job
    part = os.path.join(scr, f"gam_k{k:03d}.json")
    done = json.load(open(part)) if os.path.exists(part) else {}
    for s in C.SAMPLES:
        done.setdefault(s, {})
        need = [p for p in ["H0"] + pops if p not in done[s]]
        if not need:
            continue
        c = GL["c"][s]; n = len(c["sep_kAU"]); M = GL["M"][s]
        seed = SEED[s] + k
        rng = np.random.default_rng(seed)
        oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
        z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
        rng.standard_normal((2, n))
        zv = rng.standard_normal((n, 3))
        for p in need:
            srng = np.random.default_rng([seed, 77])
            if p == "H0":
                sk, vt, gN, info = cond_sky(s, oi, z1, z2, zv, srng, None, None)
            else:
                sk, vt, gN, info = cond_sky(s, oi, z1, z2, zv, srng, T.pop_of(p), np.random.default_rng([seed, 500 + T.VID[p]]))
            res = {"info": info, "g": {}}
            for gi, sn in enumerate(GROUPS):
                res["g"][sn] = {f: C.gfit(gN, vt, f, np.random.default_rng([FIT0 + k, gi, C.FOOTS.index(f)]), M[sn])[0] for f in C.FOOTS}
            res["rb7"] = H.rb_stat(sk, vt, M["full"])["wmean"]
            if p == "H0" and k == 0:   # K2: identity with the host's conditioned sky
                sk0, vt0, gN0, _ = Mk.conditioned_sky(c, GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv, 1.0, "H0",
                                                      True, np.random.default_rng([seed, 77]), C.DWIN[s])
                res["K2"] = bool(np.array_equal(sk0, sk) and np.array_equal(vt0, vt) and np.array_equal(gN0, gN))
            done[s][p] = res
            tmp = part + ".tmp"
            json.dump(done, open(tmp, "w")); os.replace(tmp, part)
    return k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scr", required=True); ap.add_argument("--pops", required=True)
    ap.add_argument("--k0", type=int, default=0); ap.add_argument("--k1", type=int, default=32); ap.add_argument("--nproc", type=int, default=5)
    a = ap.parse_args()
    os.makedirs(a.scr, exist_ok=True)
    t0 = time.time()
    cs, stars, Ms = {}, {}, {}
    for s in C.SAMPLES:
        cs[s], stars[s] = C.load(s)
        Ms[s], edges, _, _ = C.groups(stars[s], cs[s])
        print(f"[tr1_gamma] {s}: {len(cs[s]['d_pc']):,d} pairs; G edges {edges['A']}", flush=True)
    H.models(); H.dp8_model(); T.model()
    GL.update(c=cs, star=stars, M=Ms, L1={s: nz.chol(stars[s], "1") for s in C.SAMPLES}, L2={s: nz.chol(stars[s], "2") for s in C.SAMPLES},
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    pops = [p for p in a.pops.split(",") if p]
    jobs = [(k, pops, a.scr) for k in range(a.k0, a.k1)]
    with mp.get_context("fork").Pool(a.nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, jobs)):
            print(f"  {i + 1}/{len(jobs)} k={k} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[tr1_gamma] done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
