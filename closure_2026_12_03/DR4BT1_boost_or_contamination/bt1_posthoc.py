#!/usr/bin/env python3
"""DR4BT1 departures (POST RESULT, information only; not in the frozen criteria; change no word):
 D1  twin seed sweep: T1 and T2m repeated on 20 further seeds (SEED0 + 9100 + k / 9200 + k), to see whether T2m's single-seed
     acceleration slope (+2.40 sigma) is a fluctuation of one mock or a property of the estimator.
 D2  acceleration slope inside each RUWE tercile separately (3 cells, weighted fit of Delta on a), measured, bare law, companion
     template.
Reads scratch bt1_raw.pkl; writes bt1_posthoc.out / .json here.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bt1_run as B  # noqa: E402
hc, nz, wbp, dp8 = B.hc, B.nz, B.wbp, B.dp8
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def main():
    raw = pickle.load(open(os.path.join(B.SCR, "bt1_raw.pkl"), "rb"))
    S = np.load(os.path.join(B.EXT, "stage_A.npz")); S = {k: S[k] for k in S.files}
    o = np.argsort(S["source_id"], kind="stable")
    cz = np.load(os.path.join(B.EXT, "stage_G_corr_primary.npz"))
    c, star, _ = hc.load_pairs(B.CAT, S, o, cz); del S
    s_d, vt_d = dp8.read_catalogue(B.CAT)
    _, skm, vt1 = dp8.model_population()
    hc.GL["mmed"] = [float(np.median(vt1[(skm >= lo) & (skm < hi) & (vt1 < wbp.VTCAP)])) for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:])]
    pool = hc.orbit_pool_vz(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    B.A5["solver_m1"]("canonical")
    a_idx, q_idx = raw["a_idx"], raw["q_idx"]
    B.GL.update(c=c, star=star, pool=pool, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), skm=skm, vt1=vt1, s_d=s_d, vt_d=vt_d,
                NN=[x["NN"] for x in raw["res"]])
    res = {"T1": [], "T2m": []}
    for k in range(20):
        oi, z1, z2 = B.draw(c, 9100 + k, nz.SEED0)
        d = B.mock_b(c, star, B.GL["L1"], B.GL["L2"], oi, pool, z1, z2, boost=B.law_boost(c, pool, oi, "canonical"))[:2]
        f = B.cells_fit(a_idx, q_idx, 64, data=d); res["T1"].append((f[0] / f[2], f[1] / f[3]))
        oi, z1, z2 = B.draw(c, 9200 + k, nz.SEED0)
        d = B.mock_b(c, star, B.GL["L1"], B.GL["L2"], oi, pool, z1, z2, boost=np.where(q_idx == 2, 1.10, 1.0))[:2]
        f = B.cells_fit(a_idx, q_idx, 64, data=d); res["T2m"].append((f[0] / f[2], f[1] / f[3]))
    out = {}
    for k, v in res.items():
        v = np.array(v)
        pas = np.mean((v[:, 0] >= 2) & (np.abs(v[:, 1]) < 2)) if k == "T1" else np.mean((v[:, 1] >= 3) & (np.abs(v[:, 0]) < 2))
        out[k] = dict(zA=v[:, 0].tolist(), zQ=v[:, 1].tolist(), zA_mean=float(v[:, 0].mean()), zA_sd=float(v[:, 0].std(ddof=1)),
                      zQ_mean=float(v[:, 1].mean()), zQ_sd=float(v[:, 1].std(ddof=1)), pass_frac=float(pas))
        P(f"D1 {k} over 20 seeds: z_A {v[:, 0].mean():+.2f} +- {v[:, 0].std(ddof=1):.2f} (SD); z_Q {v[:, 1].mean():+.2f} +- {v[:, 1].std(ddof=1):.2f}; "
          f"frozen pass line met in {pas * 20:.0f} of 20")
    # D2 per-row acceleration slopes
    with open(os.path.join(HERE, "bt1_results.json")) as fh:
        R = json.load(fh)
    cells = R["B1"]["cells"]
    out["D2"] = {}
    for q in range(3):
        cs = [x for x in cells if x["q"] == q]
        A = np.array([x["a"] for x in cs], float); W = 1 / np.array([x["sig"] for x in cs]) ** 2
        def fit(y):
            y = np.asarray(y); X = np.vstack([np.ones(3), A]).T
            C = np.linalg.inv(X.T @ (X * W[:, None])); b = C @ (X.T @ (W * y)); return float(b[1]), float(math.sqrt(C[1, 1]))
        bm, sm = fit([x["delta"] for x in cs])
        bl = {f: fit([x["law"][f] for x in cs])[0] for f in ("canonical", "alt")}
        bc = fit([x["companion"] for x in cs])[0]
        out["D2"][q] = dict(b=bm, s=sm, law=bl, companion=bc)
        P(f"D2 RUWE tercile q={q}: acceleration slope of Delta {bm:+.4f} +- {sm:.4f} ({bm / sm:+.2f} sigma); bare law {bl['canonical']:+.4f} / {bl['alt']:+.4f} "
          f"(measured {(bm - bl['canonical']) / sm:+.2f} / {(bm - bl['alt']) / sm:+.2f} sigma from it); companion template {bc:+.4f}")
    json.dump(out, open(os.path.join(HERE, "bt1_posthoc.json"), "w"), indent=1)
    open(os.path.join(HERE, "bt1_posthoc.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
