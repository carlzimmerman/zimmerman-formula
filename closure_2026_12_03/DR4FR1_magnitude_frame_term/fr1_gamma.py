#!/usr/bin/env python3
"""DR4FR1 gamma-hat by magnitude class on the registered catalogues (FROZEN_CRITERIA.md section 7) and the gamma-hat side of
the impact (section 8): the full catalogues and DR4BF1's apparent-magnitude terciles.  DR4BF1's loaders and realisation recipe
(H0 only, this lane's seeds) and DR4SC1's fixed-normalisation fit are imported read-only.  POST HOC, information only.
  FR1_WORK=<work dir> caffeinate -i nice -n 17 python3 -I -B fr1_gamma.py [R] [nproc]
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import multiprocessing as mp  # noqa: E402
import numpy as np  # noqa: E402
import fr1_common as FC  # noqa: E402
ROOT = FC.ROOT
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SC1_between_sample_scatter"))
import sc1_common as SC  # noqa: E402  (imports DR4TR1 -> DR4BF1 -> DR4UG1 -> DR4CS1, read-only)
sys.path.pop(0)
C = SC.TG.C            # bf1_common
U, H, Mk, nz = C.U, C.H, C.Mk, C.Mk.nz
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
SEED0 = {"250": 20261241000, "shell": 20261241500}
FIT0 = 20261241900
CLS = ("full", "STRADDLE", "SAME", "X13", "notX13")
GL = {}


def gn_vt(c, v):
    Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN; sm = c["sep_kAU"] * H.KAU
    return H.G * Mt / sm ** 2, v * 1e3 / np.sqrt(H.G * Mt / sm)


def fits(gN, vt, M, seed):
    out = {}
    for f in FOOTS:
        full = SC.fit_set(gN, vt, f, M["full"], seed, want=("F",))
        k0 = full["F"][2]
        out[f] = {"full": full}
        for sn in CLS[1:]:
            out[f][sn] = SC.fit_set(gN, vt, f, M[sn], seed, k0=k0, want=("F", "K"))
    return out


def realisation(k):
    part = os.path.join(GL["dir"], f"g{k:03d}.json")
    if os.path.exists(part):
        return k
    out = {}
    for s in SAMPLES:
        c = GL["c"][s]; n = len(c["sep_kAU"])
        seed = SEED0[s] + k
        rng = np.random.default_rng(seed)
        oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
        z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
        rng.standard_normal((2, n))
        zv = rng.standard_normal((n, 3))
        srng = np.random.default_rng([seed, 77, 0])
        sk, vt, gN, sel = Mk.conditioned_sky(c, GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv,
                                             1.0, "H0", True, srng, C.DWIN[s])
        out[s] = fits(gN, vt, GL["M"][s], FIT0 + k)
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


def main():
    R_ = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    t0 = time.time()
    L = []
    P = lambda s_="": (print(s_, flush=True), L.append(s_))
    P("DR4FR1 gamma-hat by magnitude class, registered catalogues (POST HOC, information only). " + FC.HDR)
    cs, stars, Ms, Ds, vs, bfM = {}, {}, {}, {}, {}, {}
    for s in SAMPLES:
        c, star = C.load(s); v = U.load_vel(s, c)
        st = FC.stars_for(U.SHELL_EXT if s == "shell" else U.EXT250, c["source_id1"], c["source_id2"])
        cc = dict(c); cc["v_perp_kms"] = v
        D = FC.signed(cc, st)
        assert D["k1"] < 1e-6, f"K1 FAIL {s}: {D['k1']}"
        M = FC.classes(D["gB"], D["gF"])
        Ms[s] = {"full": np.ones(len(v), bool), **{k: M[k] for k in CLS[1:]}}
        cs[s], stars[s], Ds[s], vs[s] = c, star, D, v
        bfM[s] = C.groups(star, c)[0]
        P(f"  {s}: {len(v):,d} pairs; K1 {D['k1']:.1e}; " + ", ".join(f"{k} {int(m.sum())}" for k, m in Ms[s].items()))
    H.models(); H.dp8_model()
    pdir = os.path.join(FC.WORK, "gparts"); os.makedirs(pdir, exist_ok=True)
    GL.update(c=cs, star=stars, M=Ms, dir=pdir,
              L1={s: nz.chol(stars[s], "1") for s in SAMPLES}, L2={s: nz.chol(stars[s], "2") for s in SAMPLES},
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    with mp.get_context("fork").Pool(nproc) as Pp:
        for i, k in enumerate(Pp.imap_unordered(realisation, range(R_))):
            if (i + 1) % 8 == 0:
                print(f"  mocks {i + 1}/{R_} ({time.time() - t0:.0f} s)", flush=True)
    parts = [json.load(open(os.path.join(pdir, f"g{k:03d}.json"))) for k in range(R_)]
    RES = {"criteria_commit": "20c996ee28", "R": R_}
    P(f"\n[gamma-hat by class] Delta = data - mean of {R_} conditioned Newton mocks; F = the fit's normalisation free, "
      "K = fixed at the full catalogue's own value")
    G = {}
    for s in SAMPLES:
        gN, vt = gn_vt(cs[s], vs[s])
        dat = fits(gN, vt, Ms[s], SC.DATA_SEED)
        for f in FOOTS:
            for sn in CLS:
                for est in (("F",) if sn == "full" else ("F", "K")):
                    x = dat[f][sn].get(est)
                    mk = np.array([p[s][f][sn][est][0] for p in parts if est in p[s][f][sn]], float)
                    ref, sd = float(np.nanmean(mk)), float(np.nanstd(mk, ddof=1))
                    d = x[0] - ref; e = math.hypot(x[1], sd / math.sqrt(len(mk)))
                    G[(s, f, sn, est)] = dict(gamma=x[0], sigma_fit=x[1], k=(x[2] if est == "F" else None), ref=ref, sd=sd, delta=d, err=e, err_sd=max(x[1], sd))
        for f in FOOTS:
            P(f"  {s:5s} {f:9s} " + " | ".join(
                f"{sn} {est} {G[(s, f, sn, est)]['gamma']:.4f} ref {G[(s, f, sn, est)]['ref']:.4f} D {G[(s, f, sn, est)]['delta']:+.3f}+-{G[(s, f, sn, est)]['err_sd']:.3f}"
                for sn in CLS for est in (("F",) if sn == "full" else ("F", "K"))))
    P("\n  STRADDLE - SAME and X13 - notX13 (Delta difference, sigma = mock SD of each in quadrature with sigma_fit)")
    RES["diffs"] = {}
    for s in SAMPLES:
        for f in FOOTS:
            for a_, b_ in (("STRADDLE", "SAME"), ("X13", "notX13")):
                for est in ("F", "K"):
                    x, y = G[(s, f, a_, est)], G[(s, f, b_, est)]
                    dd = x["delta"] - y["delta"]; ee = math.hypot(x["err_sd"], y["err_sd"])
                    RES["diffs"][f"{s}|{f}|{a_}-{b_}|{est}"] = [dd, ee, dd / ee]
                    P(f"  {s:5s} {f:9s} {a_}-{b_} {est}: {dd:+.4f} +- {ee:.4f} (z {dd / ee:+.2f})")
    RES["by_class"] = {"|".join(k): v for k, v in G.items()}
    # ---- impact (gamma side)
    fit = json.load(open(os.path.join(HERE, "fr1_fit.json")))
    om = np.array(fit["omega_X13_UV"], float)
    P(f"\n[impact, gamma side] omega_X13 (combined) ({om[0]:+.4f}, {om[1]:+.4f}, {om[2]:+.4f}) mas/yr removed from X13 pairs")
    bf = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4BF1_bright_versus_faint_pairs/bf1_result.json")))
    RES["impact"] = {}
    for s in SAMPLES:
        D = Ds[s]
        fa, fd = FC.field(D["ra"], D["dec"], om)
        on = Ms[s]["X13"]
        vnew = FC.K474 * np.hypot(D["raw_a"] - on * fa, D["raw_d"] - on * fd) * D["d"] / 1000
        gN, vt0 = gn_vt(cs[s], vs[s]); _, vt1 = gn_vt(cs[s], vnew)
        for f in FOOTS:
            row = {}
            for sn in ("full", "A_0", "A_1", "A_2"):
                g0 = C.gfit(gN, vt0, f, np.random.default_rng(20261203), bfM[s][sn])
                g1 = C.gfit(gN, vt1, f, np.random.default_rng(20261203), bfM[s][sn])
                kb = abs(g0[0] - bf["groups"][f"{s}:{sn}"][f]["gamma"]) < 1e-9
                row[sn] = dict(before=g0, after=g1, K_bf1=kb)
            mb0 = row["A_1"]["before"][0] - row["A_0"]["before"][0]
            mb1 = row["A_1"]["after"][0] - row["A_0"]["after"][0]
            row["middle_minus_bright"] = [mb0, mb1]
            RES["impact"][f"{s}|{f}"] = row
            P(f"  {s:5s} {f:9s}: full {row['full']['before'][0]:.4f} -> {row['full']['after'][0]:.4f}; terciles A_0/A_1/A_2 "
              + " / ".join(f"{row[g]['before'][0]:.4f}->{row[g]['after'][0]:.4f}" for g in ("A_0", "A_1", "A_2"))
              + f"; middle - bright {mb0:+.4f} -> {mb1:+.4f}; DR4BF1 values reproduced: {all(row[g]['K_bf1'] for g in ('full', 'A_0', 'A_1', 'A_2'))}")
    RES["wall_s"] = time.time() - t0
    P(f"done in {time.time() - t0:.0f} s. " + FC.HDR)
    json.dump(RES, open(os.path.join(HERE, "fr1_gamma.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "fr1_gamma.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
