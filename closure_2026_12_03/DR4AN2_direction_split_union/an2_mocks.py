#!/usr/bin/env python3
"""DR4AN2 mock skies (POST HOC, information only; FROZEN_CRITERIA.md sections 5, 6, 8 TW1/TW2). DR4CS1's conditioned Newton
mocks (read-only), one part file per realisation (checkpoint; reruns skip finished parts), common random numbers across
hypotheses.  python3 -I -B an2_mocks.py <parts_dir> [R] [nproc]
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import multiprocessing as mp
import numpy as np
import an2_common as A

H, Mk, wbp = A.H, A.Mk, A.wbp
nz = Mk.nz
SEED_SKY = {"250": 20261215000, "shell": 20261215500}
HYPS = ["H0", "COMP", "PDIR", "PISO", "BARE_canonical", "BARE_alt", "BAREAVG_canonical", "BAREAVG_alt",
        "TP6_canonical", "TP6_alt", "TP6D_canonical", "TP6D_alt"]
COMP_SD, COMP_MU = 0.100, 0.26
GL = {}
CUR = {"comp": False}


def foots_of(h):
    return (h.split("_", 1)[1],) if "_" in h else A.FOOTS


def mu3_of(c, pool, oi):
    u, zl = pool["u"][oi], pool["zl"][oi]
    return (u * c["_tpa"] + zl * c["_tlos"]) / np.sqrt(u ** 2 + zl ** 2)


def boost(hyp, c, pool, oi):
    if hyp == "H0":
        return None
    if hyp == "COMP":
        return np.where(c["_carrier"], np.sqrt(1.0 + COMP_MU), 1.0)
    Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN
    r3 = Mk.r3d_of(c, pool, oi)
    mu = mu3_of(c, pool, oi)
    if hyp in ("PDIR", "PISO"):
        deep = H.G * Mt / r3 ** 2 / H.FOOT["canonical"] < 10 ** 0.5
        return np.where(deep, 1.0 + 0.20 * mu ** 2 if hyp == "PDIR" else 1.10, 1.0)
    name, f = hyp.split("_", 1)
    a0 = H.FOOT[f]
    a5 = Mk.a5()
    if name == "TP6":
        return wbp.gamma_of_y(H.G * Mt / r3 ** 2 / a0, A.TP6[f], wbp.y_extN(a0))
    Bavg = a5["B_M1"](f, r3, Mt, None, avg=True)
    if name == "BAREAVG":
        return np.sqrt(np.maximum(Bavg, 0.0))
    Bs = 0.5 * (a5["B_M1"](f, r3, Mt, mu) + a5["B_M1"](f, r3, Mt, -mu))
    if name == "BARE":
        return np.sqrt(np.maximum(Bs, 0.0))
    if name == "TP6D":
        g = wbp.gamma_of_y(H.G * Mt / r3 ** 2 / a0, A.TP6[f], wbp.y_extN(a0))
        sb, sa = np.sqrt(np.maximum(Bs, 0.0)), np.sqrt(np.maximum(Bavg, 0.0))
        with np.errstate(all="ignore"):
            ratio = np.where(sa - 1 > 1e-6, (sb - 1) / (sa - 1), 1.0)
        return 1.0 + (g - 1.0) * ratio
    raise ValueError(hyp)


_orig_core = Mk.mock_core


def core(c, star, L1, L2, oi, pool, z1, z2, zv, fpm=1.0, boost=None, persp_on=True):
    """mock_core unchanged, plus (COMP only) DR4OF1's added random relative velocity of the carriers."""
    o = _orig_core(c, star, L1, L2, oi, pool, z1, z2, zv, fpm=fpm, boost=boost, persp_on=persp_on)
    if CUR["comp"]:
        k = 4.74047 * c["d_pc"] / 1000
        Mt = c["M1_msun"] + c["M2_msun"]; q1, q2 = c["M2_msun"] / Mt, c["M1_msun"] / Mt
        aE, aN = -c["_cE"] / k, -c["_cN"] / k
        o["pm1"] = o["pm1"] + np.stack([q1 * aE, q1 * aN], 1)
        o["pm2"] = o["pm2"] - np.stack([q2 * aE, q2 * aN], 1)
        dE = o["pm1"][:, 0] - o["pm2"][:, 0]; dN = o["pm1"][:, 1] - o["pm2"][:, 1]
        vperp = 4.74047 * np.hypot(dE, dN) * o["dist"] / 1000
        o["vt"] = vperp * 1e3 / np.sqrt(H.G * o["Mt"] * H.MSUN / (o["sk"] * H.KAU))
    return o


Mk.mock_core = core
Mk.boost_of = boost


def realisation(k):
    part = os.path.join(GL["dir"], f"k{k:03d}.json")
    if os.path.exists(part):
        return k
    draws = {}
    for s in A.SAMPLES:
        c = GL["c"][s]; n = len(c["sep_kAU"])
        rng = np.random.default_rng(SEED_SKY[s] + k)
        oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
        z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
        rng.standard_normal((2, n))
        zv = rng.standard_normal((n, 3))
        cr = np.random.default_rng([SEED_SKY[s] + k, 99])
        car = cr.random(n) < c["_pruwe"]
        cE, cN = COMP_SD * cr.standard_normal(n), COMP_SD * cr.standard_normal(n)
        draws[s] = (oi, z1, z2, zv, car, np.where(car, cE, 0.0), np.where(car, cN, 0.0))
    frng = np.random.default_rng(A.SEED_MOCK_FIT + k)
    out = {}
    for vi, hyp in enumerate(HYPS):
        res = {}; gNs, vts = [], []
        CUR["comp"] = hyp == "COMP"
        for s in A.SAMPLES:
            c = GL["c"][s]; oi, z1, z2, zv, car, cE, cN = draws[s]
            c["_carrier"], c["_cE"], c["_cN"] = car, cE, cN
            srng = np.random.default_rng([SEED_SKY[s] + k, 77, vi])
            sk, vt, gN, sel = Mk.conditioned_sky(c, GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv,
                                                 1.0, hyp, True, srng, C_DWIN[s])
            par, c2 = GL["par"][s], GL["c2"][s]
            r = {"sel": sel, "rb": A.rb_split(sk, vt, par)["split"]}
            for f in foots_of(hyp):
                r[f] = dict(split=A.split(gN, vt, par, f, frng)["split"], slope=A.slope(gN, vt, c2, f, frng)["slope"])
            res[s] = r
            gNs.append(gN); vts.append(vt)
        CUR["comp"] = False
        gN = np.concatenate(gNs); vt = np.concatenate(vts); parU = np.concatenate([GL["par"][s] for s in A.SAMPLES])
        res["union"] = {f: dict(split=A.split(gN, vt, parU, f, frng)["split"]) for f in foots_of(hyp)}
        out[hyp] = res
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


C_DWIN = {"250": (0.0, 250.0), "shell": (250.0, 500.0)}


def main():
    d = sys.argv[1]
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    nproc = min(int(sys.argv[3]) if len(sys.argv) > 3 else 3, 3)
    os.makedirs(d, exist_ok=True)
    cs, stars = {}, {}
    par, c2 = {}, {}
    for s in A.SAMPLES:
        c, star = A.C.load(s)
        ref = A.bearing(c["l_gal"], c["b_gal"], A.T_GC)
        psi = A.psi_of(c["pa_deg"], ref)
        par[s], c2[s] = psi < np.pi / 4, np.cos(psi) ** 2
        e_pa, nlos = A.sep_dir_gal(c["l_gal"], c["b_gal"], c["pa_deg"])
        c["_tpa"], c["_tlos"] = np.einsum("ij,j->i", e_pa, A.T_GC), np.einsum("ij,j->i", nlos, A.T_GC)
        n = len(c["sep_kAU"])
        c["_pruwe"] = (np.argsort(np.argsort(c["ruwe_max"])) + 0.5) / n
        c["_carrier"] = np.zeros(n, bool); c["_cE"] = np.zeros(n); c["_cN"] = np.zeros(n)
        cs[s], stars[s] = c, star
    H.models(); H.dp8_model()
    for f in A.FOOTS:
        Mk.a5()["solver_m1"](f)
    GL.update(c=cs, star=stars, par=par, c2=c2, dir=d,
              L1={s: nz.chol(stars[s], "1") for s in A.SAMPLES}, L2={s: nz.chol(stars[s], "2") for s in A.SAMPLES},
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    print(f"[an2_mocks] R = {R}, {nproc} workers, hypotheses {HYPS}", flush=True)
    t0 = time.time()
    if nproc == 1:
        for i in range(R):
            realisation(i); print(f"  {i + 1}/{R} ({time.time() - t0:.0f} s)", flush=True)
    else:
        with mp.get_context("fork").Pool(nproc) as Pp:
            for i, k in enumerate(Pp.imap_unordered(realisation, range(R))):
                print(f"  {i + 1}/{R} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[an2_mocks] done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
