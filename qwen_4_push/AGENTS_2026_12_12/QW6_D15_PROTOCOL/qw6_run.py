#!/usr/bin/env python3
"""QW6_D15_PROTOCOL blind runner: DR4-like matched mocks (N = 7,416 primary / 30,000 secondary),
DP2 hidden triples, 66-month epoch veto, E0 (frozen DR4) and E1 (joint level+anisotropy).

The runner prints counts and checksums only; it never prints a recovered value beside a truth.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B qw6_run.py --stage primary|calibration|secondary|twin [--variant X]
MOCK only.  No network.  kappa = 1/2 FITTED.
"""
import sys
sys.dont_write_bytecode = True
import os, time, json, hashlib, argparse, resource
import numpy as np
import qw6_common as C

OUT = []


def P(s=""):
    OUT.append(s); print(s, flush=True)


def rss():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3


def prep_pool(n_pool=800_000):
    stored = C.load_stored()
    pool, cand, cached = C.load_or_build_pool(n_pool, stored)
    print(f"  pool/candidates {'cache' if cached else 'built'}", flush=True)
    return stored, pool, cand


def one_mock(stored, pool, cand, seed_list, ncat, foot, truth, ft, model, variant="base", boot=200):
    rng = np.random.default_rng(seed_list)
    if ncat == stored["N"]:
        ti = np.arange(stored["N"])
    else:
        ti = rng.integers(0, stored["N"], ncat)
    idx = C.draw_from_lists(cand[0], cand[1], cand[2], ti, rng)
    wid = {}
    c = C.subset(pool, idx)
    trng = np.random.default_rng(list(seed_list) + [77])
    tp = C.triple_params(c, trng)
    perm = trng.permutation(len(c["pmx"]))
    is_t = np.zeros(len(c["pmx"]), bool)
    is_t[perm[:int(round(ft * len(c["pmx"])))]] = True
    pmx_t, pmy_t = C.apply_triples(c, tp, is_t)
    S, det = C.epoch_signal(c, tp, is_t)
    b = C.boost_of(c, foot, truth)
    vX, vY = C.observed(c, b, pmx_t, pmy_t)
    up, ut, u = C.uv_components(c, vX, vY)
    brng = np.random.default_rng(list(seed_list) + [99])
    e0 = C.e0_fit(c, u, foot, brng)
    keep = np.ones(len(u), bool) if variant == "no_veto" else ~det
    a0 = C.A0S[foot]
    ly = np.log10(c["g_proj"] / a0)
    stat = C.bin_stats(ly[keep], u[keep], up[keep], ut[keep], boot=boot,
                       rng=np.random.default_rng(list(seed_list) + [123]))
    Lf, Af, LEf, AEf = model[foot]
    use_A = variant != "no_aniso"
    if variant == "signflip":
        Af = -Af
    f_values = np.array(C.FMODEL)
    if variant == "unbounded":
        # extend f to 1.0 by linear extrapolation from the 0.25 -> 0.30 node (the unbounded prior)
        ext = np.array([0.50, 0.70, 1.00])
        f_values = np.concatenate([f_values, ext])
        slopeL = (Lf[7] - Lf[6]) / 0.05
        slopeA = (Af[7] - Af[6]) / 0.05
        addL = Lf[7][None] + slopeL[None] * (ext - 0.30)[:, None, None]
        addA = Af[7][None] + slopeA[None] * (ext - 0.30)[:, None, None]
        Lf = np.concatenate([Lf, addL], 0); Af = np.concatenate([Af, addA], 0)
        LEf = np.concatenate([LEf, np.repeat(LEf[7:8], 3, 0)], 0)
        AEf = np.concatenate([AEf, np.repeat(AEf[7:8], 3, 0)], 0)
    fit = C.joint_fit(stat, Lf, Af, LEf, AEf, use_A=use_A, f_values=f_values)
    return dict(gamma=fit["gamma"], f=fit["f"], f_index=fit["f_index"], sigma=fit["sigma"], chi2=fit["chi2"],
                nbin=fit["nbin"], edge_g=fit["edge_g"], edge_f=fit["edge_f"],
                e0_gamma=e0["gamma"], e0_sigma=e0["sigma_fit"], e0_kappa=e0["kappa"], e0_nb=e0["nb"],
                n=len(u), n_keep=int(keep.sum()), n_tri=int(is_t.sum()), n_veto=int(det.sum()),
                veto_tri=float(det[is_t].mean()) if is_t.any() else 0.0,
                L_bins=[None if not np.isfinite(v) else float(v) for v in stat["L"]],
                A_bins=[None if not np.isfinite(v) else float(v) for v in stat["A"]],
                widen={str(k): int(v) for k, v in wid.items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="primary", choices=("primary", "calibration", "secondary", "twin", "known"))
    ap.add_argument("--variant", default="base", choices=("base", "no_veto", "no_aniso", "unbounded", "signflip"))
    ap.add_argument("--K", type=int, default=None)
    ap.add_argument("--pool", type=int, default=800_000)
    ap.add_argument("--out", default=None)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    t0 = time.time()
    P(f"QW6 runner stage {a.stage} variant {a.variant} — MOCK only, no truth printed. kappa = 1/2 FITTED.")
    h = C.frozen_hashes()
    for f, v in h.items():
        P(f"  frozen {f} sha256 {v[:16]}")
    stored, pool, cand = prep_pool(a.pool)
    P(f"pool {len(pool['pmx'])} selected pairs; stored N {stored['N']}; candidate widenings "
      f"{dict(sorted((str(k), int(v)) for k, v in cand[3].items()))}; peak RSS {rss():.0f} MB")
    z = C.load_model_grid()
    model = {}
    for fi, foot in enumerate(C.FOOTINGS):
        model[foot] = C.interp_model_grid(z, fi)
    P(f"model grid loaded: f {list(C.FMODEL)} x gamma nodes {len(C.GAMMA_NODES)} -> fit {len(C.GAMMA_FIT)}")
    if a.stage == "primary":
        K = a.K if a.K else 40; recs = []; cells = [(ti, fi) for ti in range(2) for fi in range(3)]
        for foot in C.FOOTINGS:
            for ti, fi in cells:
                truth, ft = C.TRUTHS[ti], C.FTS[fi]
                for k in range(K):
                    seed = [2026, 1212, 7416, ti, fi, k]
                    r = one_mock(stored, pool, cand, seed, 7416, foot, truth, ft, model, a.variant)
                    r.update(seed=seed, foot=foot, cell=[ti, fi, k])
                    recs.append(r)
                P(f"  {foot:9s} truth_index {ti} f_index {fi}: {K} mocks done ({time.time()-t0:.0f} s, "
                  f"{rss():.0f} MB)")
        out = os.path.join(C.HERE, a.out or f"blind_outputs{a.tag}.json")
    elif a.stage == "calibration":
        K = a.K if a.K else 20; recs = []
        for foot in C.FOOTINGS:
            for k in range(K):
                seed = [2026, 1212, 7416, 0, 0, 9100 + k]
                r = one_mock(stored, pool, cand, seed, 7416, foot, "T_N", 0.0, model, a.variant)
                r.update(seed=seed, foot=foot); recs.append(r)
            P(f"  calibration {foot:9s}: {K} mocks done ({time.time()-t0:.0f} s, {rss():.0f} MB)")
        out = os.path.join(C.HERE, a.out or f"blind_calibration{a.tag}.json")
    elif a.stage == "secondary":
        K = a.K if a.K else 20; recs = []
        for foot in C.FOOTINGS:
            for ti in range(2):
                for fi in (0, 1):
                    truth, ft = C.TRUTHS[ti], C.FTS[fi]
                    for k in range(K):
                        seed = [2026, 1212, 30000, ti, fi, k]
                        r = one_mock(stored, pool, cand, seed, 30000, foot, truth, ft, model, a.variant)
                        r.update(seed=seed, foot=foot, cell=[ti, fi, k])
                        recs.append(r)
                    P(f"  {foot:9s} truth_index {ti} f_index {fi}: {K} mocks done ({time.time()-t0:.0f} s, "
                      f"{rss():.0f} MB)")
        out = os.path.join(C.HERE, a.out or f"blind_secondary{a.tag}.json")
    elif a.stage == "known":
        # C1 known answer: E0 on a pure-generator (not matched) T_N f=0 sky at N=30,000, as CFG943 A0
        K = a.K if a.K else 20; recs = []
        for k in range(K):
            rng = np.random.default_rng([2026, 1212, 30000, 999, k])
            c = C.gen_population(80_000, rng)
            keep = rng.permutation(len(c["pmx"]))[:30000]
            c = {key: (v[:, keep] if (v.ndim == 2 and v.shape[0] == 3) else v[keep]) for key, v in c.items()}
            b = np.ones(len(c["pmx"]))
            vX, vY = C.observed(c, b)
            up, ut, u = C.uv_components(c, vX, vY)
            e0 = C.e0_fit(c, u, "canonical", np.random.default_rng([2026, 1212, 999, k]))
            recs.append(dict(gamma=e0["gamma"], sigma=e0["sigma_fit"], kappa=e0["kappa"], seed=[2026, 1212, 999, k]))
        out = os.path.join(C.HERE, a.out or f"blind_known{a.tag}.json")
    else:
        # twin: the caller passes cell seeds; run the full primary grid at reduced K
        K = a.K if a.K else 6; recs = []
        for foot in C.FOOTINGS:
            for ti in range(2):
                for fi in range(3):
                    truth, ft = C.TRUTHS[ti], C.FTS[fi]
                    for k in range(K):
                        seed = [2026, 1212, 7416, ti, fi, k]
                        r = one_mock(stored, pool, cand, seed, 7416, foot, truth, ft, model, a.variant)
                        r.update(seed=seed, foot=foot, cell=[ti, fi, k])
                        recs.append(r)
                    P(f"  twin {a.variant} {foot:9s} truth_index {ti} f_index {fi}: {K} mocks ({time.time()-t0:.0f} s)")
        out = os.path.join(C.HERE, a.out or f"twins/twin_{a.variant}{a.tag}.json")
    doc = dict(stage=a.stage, variant=a.variant, boot=200, mock=True, footings=C.FOOTINGS,
               fts=C.FTS, truths=C.TRUTHS, n_record=len(recs), records=recs,
               frozen_hashes=h, seconds=round(time.time() - t0, 1), peak_rss_mb=round(rss()))
    json.dump(doc, open(out, "w"), indent=1, default=float)
    sha = hashlib.sha256(open(out, "rb").read()).hexdigest()
    P(f"wrote {os.path.basename(out)}: {len(recs)} records, sha256 {sha[:16]}; "
      f"peak RSS {rss():.0f} MB; {time.time()-t0:.0f} s")
    P("")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    log = os.path.join(C.HERE, f"QW6_RUN_{a.stage}_{a.variant}{a.tag}.out")
    open(log, "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
