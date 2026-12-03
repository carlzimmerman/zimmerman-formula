#!/usr/bin/env python3
"""DR4EST1 mock skies (FROZEN_CRITERIA.md section 4 and twins of section 6), one json part per realisation and mode (reruns skip
finished parts). POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B est1_mocks.py --scr DIR --mode main|mut|mix --k0 0 --k1 48 [--nproc 3]
mode main: H0 (with every leave-one-group-out / up-weight subset), U4, U8, TP6_canonical, TP6_alt, TAIL; COMP for k < 32.
mode mut : TW-M skies (B_1 boosted by the declared shape at 1.40, canonical a0), B-family LOO.
mode mix : the chosen mixes of est1_mix.json (per footing), R = 32 new skies (seed offset 100).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, json, time
import multiprocessing as mp
import numpy as np
import est1_common as E

H, Mk, nz, TG, T = E.H, E.Mk, E.nz, E.TG, E.T
GL = {}
MAIN_INPUTS = ["H0", "U4", "U8", "TP6_canonical", "TP6_alt", "TAIL", "COMP"]
R_COMP = 32


def full_stats(sk, vt, gN, k, vi, kc):
    out = {"g": {}, "gk": {}}
    for fi, f in enumerate(E.FOOTS):
        r = E.fit_all(gN, vt, f, np.random.default_rng([E.FIT0 + k, vi, fi]), ks=(1.0, kc[f]))
        out["g"][f] = r["g"]; out["kap"] = out.get("kap", {}); out["kap"][f] = r["kap"]
        out["gk"][f] = {"1": r["gk"][f"{1.0:.4f}"][0], "kc": r["gk"][f"{kc[f]:.4f}"][0]}
    rb, _, _ = E.rb_bins(sk, vt)
    out["rb"] = rb.tolist()
    return out


def group_stats(sk, vt, gN, k, vi, M, fam, names):
    """LOO and up-weight per group: gamma (E-free) per relevant footing and r_b per bin."""
    res = {}
    for gi, g in enumerate(names):
        m = M[g]
        fams = [F for F, L in fam.items() if g in L][0]
        foots = ["canonical"] if fams == "Ycanonical" else (["alt"] if fams == "Yalt" else list(E.FOOTS))
        do_rb = fams != "Yalt"
        r = {}
        for op in ("loo", "up"):
            if op == "loo":
                a_sk, a_vt, a_gN = sk[~m], vt[~m], gN[~m]
            else:
                a_sk, a_vt, a_gN = np.r_[sk, sk[m]], np.r_[vt, vt[m]], np.r_[gN, gN[m]]
            rr = {"g": {}}
            for f in foots:
                rr["g"][f] = E.fit_all(a_gN, a_vt, f, np.random.default_rng([E.FIT0 + k, vi, E.FOOTS.index(f), gi + 1, 1 if op == "loo" else 2]))["g"]
            if do_rb:
                rr["rb"] = E.rb_bins(a_sk, a_vt)[0].tolist()
            r[op] = rr
        res[g] = r
    return res


def draws(s, k, seed0):
    c = GL["c"][s]; n = len(c["sep_kAU"])
    seed = seed0 + k
    rng = np.random.default_rng(seed)
    oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
    z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    rng.standard_normal((2, n))
    zv = rng.standard_normal((n, 3))
    return seed, oi, z1, z2, zv


def host_sky(s, hyp, seed, oi, z1, z2, zv):
    c = GL["c"][s]
    sk, vt, gN, info = Mk.conditioned_sky(c, GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv, 1.0, hyp, True,
                                          np.random.default_rng([seed, 77]), E.DWIN[s])
    return sk, vt, gN, info


def realisation(job):
    k, mode, scr = job
    part = os.path.join(scr, f"{mode}_k{k:03d}.json")
    done = json.load(open(part)) if os.path.exists(part) else {}
    kc = GL["kc"]
    for s in E.SAMPLES:
        done.setdefault(s, {})
        c = GL["c"][s]; n = len(c["sep_kAU"])
        if mode == "main":
            seed, oi, z1, z2, zv = draws(s, k, E.SEED[s])
            c["_tail"] = np.random.default_rng([seed, 31]).random(n) < 0.05
            todo = [h for h in MAIN_INPUTS if h not in done[s] and not (h == "COMP" and k >= R_COMP)]
            for h in todo:
                vi = MAIN_INPUTS.index(h)
                if h == "COMP":
                    E.BOOST_FOR_COMP[0] = None
                    sk, vt, gN, info = TG.cond_sky(s, oi, z1, z2, zv, np.random.default_rng([seed, 77]), T.pop_of("C"),
                                                   np.random.default_rng([seed, 500]))
                else:
                    sk, vt, gN, info = host_sky(s, h, seed, oi, z1, z2, zv)
                res = full_stats(sk, vt, gN, k, vi, kc)
                res["info"] = info
                if h == "H0":
                    res["grp"] = group_stats(sk, vt, gN, k, vi, GL["M"][s], GL["fam"][s], GL["names"][s])
                done[s][h] = res
                tmp = part + ".tmp"; json.dump(done, open(tmp, "w")); os.replace(tmp, part)
        elif mode == "mut":
            if "MUT" in done[s]:
                continue
            seed, oi, z1, z2, zv = draws(s, k, E.SEED[s] + 200)
            c["_B"] = np.select([GL["M"][s]["B_0"], GL["M"][s]["B_1"], GL["M"][s]["B_2"]], [0, 1, 2])
            sk, vt, gN, info = host_sky(s, "MUT", seed, oi, z1, z2, zv)
            res = full_stats(sk, vt, gN, k, 20, kc)
            res["grp"] = group_stats(sk, vt, gN, k, 20, GL["M"][s], {"B": GL["fam"][s]["B"]}, GL["fam"][s]["B"])
            done[s]["MUT"] = res
            tmp = part + ".tmp"; json.dump(done, open(tmp, "w")); os.replace(tmp, part)
        else:  # mix
            seed, oi, z1, z2, zv = draws(s, k, E.SEED[s] + 100)
            for f in list(E.MIXP):
                h = f"MIX_{f}"
                if h in done[s]:
                    continue
                p = E.MIXP[f]
                c["_tailmix"] = np.random.default_rng([seed, 32]).random(n) < p["tail"]
                novel = p["uni"] == 0 and p["tp6"] == 0 and p["tail"] == 0
                if p["comp"] > 0:
                    E.BOOST_FOR_COMP[0] = None if novel else h
                    pop = T.pop_of("C"); pop["sf"] = p["comp"]
                    sk, vt, gN, info = TG.cond_sky(s, oi, z1, z2, zv, np.random.default_rng([seed, 77]), pop, np.random.default_rng([seed, 500]))
                    E.BOOST_FOR_COMP[0] = None
                else:
                    sk, vt, gN, info = host_sky(s, "H0" if novel else h, seed, oi, z1, z2, zv)
                res = full_stats(sk, vt, gN, k, 30 + list(E.MIXP).index(f), kc)
                # the matching Newton sky of the same draws (paired reference)
                if "H0" not in done[s]:
                    sk0, vt0, gN0, _ = host_sky(s, "H0", seed, oi, z1, z2, zv)
                    done[s]["H0"] = full_stats(sk0, vt0, gN0, k, 0, kc)
                done[s][h] = res
                tmp = part + ".tmp"; json.dump(done, open(tmp, "w")); os.replace(tmp, part)
    return k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scr", required=True); ap.add_argument("--mode", required=True, choices=("main", "mut", "mix"))
    ap.add_argument("--k0", type=int, default=0); ap.add_argument("--k1", type=int, default=48); ap.add_argument("--nproc", type=int, default=3)
    a = ap.parse_args()
    os.makedirs(a.scr, exist_ok=True)
    t0 = time.time()
    A = json.load(open(os.path.join(E.HERE, "est1_data_A.json")))
    GL["kc"] = {f: float(A["k_common"][f]) for f in E.FOOTS}
    if a.mode == "mix":
        X = json.load(open(os.path.join(E.HERE, "est1_mix.json")))
        for f in E.FOOTS:
            E.MIXP[f] = dict(X["chosen"][f]["amps"], foot=f)
        for nm, amps in X.get("extra", {}).items():      # D-EST1-03: extra planted inputs (companions alone)
            E.MIXP[nm] = dict(amps, foot="canonical")
        print(f"[est1_mocks] mixes {E.MIXP}", flush=True)
    cs, stars, Ms, fams, names = {}, {}, {}, {}, {}
    for s in E.SAMPLES:
        cs[s], stars[s], _ = E.load(s)
        Ms[s], fams[s], _ = E.groups(cs[s], stars[s])
        names[s] = [g for F in ("S", "Ycanonical", "Yalt", "M", "B") for g in fams[s][F]]
        print(f"[est1_mocks] {s}: {len(cs[s]['d_pc']):,d} pairs; {len(names[s])} groups; k_common {GL['kc']}", flush=True)
    H.models(); H.dp8_model(); T.model()
    L1 = {s: nz.chol(stars[s], "1") for s in E.SAMPLES}; L2 = {s: nz.chol(stars[s], "2") for s in E.SAMPLES}
    pool = nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED))
    GL.update(c=cs, star=stars, M=Ms, fam=fams, names=names, L1=L1, L2=L2, pool=pool)
    TG.GL.update(c=cs, star=stars, M=Ms, L1=L1, L2=L2, pool=pool)
    jobs = [(k, a.mode, a.scr) for k in range(a.k0, a.k1)]
    with mp.get_context("fork").Pool(a.nproc) as P:
        for i, k in enumerate(P.imap_unordered(realisation, jobs)):
            print(f"  {i + 1}/{len(jobs)} k={k} ({time.time() - t0:.0f} s)", flush=True)
    print(f"[est1_mocks] {a.mode} done ({time.time() - t0:.0f} s). {E.HDR}", flush=True)


if __name__ == "__main__":
    main()
