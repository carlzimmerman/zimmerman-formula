"""OCR1B post hoc check (information only, changes no word): is the newly measured outer anisotropy robust?

  python3 -I -B ocr1b_beta_check.py MWS_BHB.fits ocr1_xm.csv

The exact-id run measures beta on 55-80 kpc for the first time. This script re-derives beta per bin with an
estimator that shares no code with RAW1's likelihood fit (second moments with the error covariance subtracted),
checks that estimator on mocks drawn with the data bin's own geometry and error matrices, and then asks what moves
the outer bin: a tangential-speed cut, larger proper-motion errors, and single stars (leave one out).
The sample and the per-star arrays come from the lane's own code (hb_sample, RAW1 pm_arrays), unchanged.
"""
import importlib.util, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def say(s=""):
    print(s, flush=True); LOG.append(s)


def moments(w, E, q):
    """sigma_r^2 and sigma_t^2 from second moments, error covariance subtracted. No mean rotation (set to zero)."""
    xq = np.einsum("ni,ni->n", w, q)
    qEq = np.einsum("ni,nij,nj->n", q, E, q)
    tr = np.einsum("nii->n", E)
    sr2 = np.mean(xq ** 2 - qEq)
    st2 = 0.5 * np.mean(np.sum(w ** 2, axis=1) - tr - xq ** 2 + qEq)
    return sr2, st2


def beta_mom(w, E, q):
    sr2, st2 = moments(w, E, q)
    return 1.0 - st2 / sr2 if sr2 > 0 else float("nan")


def boot(w, E, q, n=2000, seed=61299):
    rng = np.random.default_rng(seed); N = len(w); b = []
    for _ in range(n):
        i = rng.integers(0, N, N); b.append(beta_mom(w[i], E[i], q[i]))
    b = np.array(b); b = b[np.isfinite(b)]
    return 0.5 * (np.percentile(b, 84) - np.percentile(b, 16))


def mock_check(E, q, beta_true, sr=95.0, n=400, seed=61298):
    """Draw velocities with the bin's own q and E; return mean and sd of the recovered beta."""
    rng = np.random.default_rng(seed); st2 = (1 - beta_true) * sr ** 2; out = []
    C = E + st2 * np.eye(3)[None] + (sr ** 2 - st2) * q[:, :, None] * q[:, None, :]
    L = np.linalg.cholesky(C)
    for _ in range(n):
        w = np.einsum("nij,nj->ni", L, rng.standard_normal((len(q), 3)))
        out.append(beta_mom(w, E, q))
    out = np.array(out)
    return float(np.mean(out)), float(np.std(out))


def main():
    fits_path, xm_path = sys.argv[1], sys.argv[2]
    sp = importlib.util.spec_from_file_location("ocr1_exactid", os.path.join(HERE, "ocr1_exactid.py"))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    S = m.hb_sample(fits_path, m.read_xm(xm_path))
    R1 = m.R1; res = {}
    say("OCR1B beta check (POST HOC, INFORMATION ONLY; changes no word). kappa = 1/2 and 5.41 FITTED. Footings never pooled.")
    for lo, hi in m.HBINS:
        sel = (S["r"] >= lo) & (S["r"] < hi) & S["pmok"]
        P = R1["pm_arrays"](S, sel, m.NOM["dfrac"])
        w, E, q = P["w"], P["E"], P["q"]
        key = f"{lo:g}-{hi:g}"
        fb = R1["fit_beta"](P)
        bm = beta_mom(w, E, q); sb = boot(w, E, q)
        sr2, st2 = moments(w, E, q)
        say(f"\n[bin {key} kpc] N {len(w)}")
        say(f"  lane likelihood fit (RAW1 fit_beta, unchanged): beta {fb['beta']:+.4f} +- {fb['sig']:.4f}")
        say(f"  independent moment estimator                  : beta {bm:+.4f} +- {sb:.4f} (bootstrap); sigma_r {np.sqrt(max(sr2, 0)):.1f}, sigma_t {np.sqrt(max(st2, 0)):.1f} km/s per component")
        mk = {}
        for bt in (0.45, 0.0, -0.25):
            mu, sd = mock_check(E, q, bt, sr=float(np.sqrt(max(sr2, 1.0))))
            mk[str(bt)] = (mu, sd)
            say(f"  mock known answer, true beta {bt:+.2f}: moment estimator returns {mu:+.3f} (scatter {sd:.3f})")
        # tangential speed of each star (two sky components) and the cut test
        vt = np.hypot(w[:, 1], w[:, 2])
        say(f"  tangential speed (2-D, km/s): median {np.median(vt):.0f}, 90 % {np.percentile(vt, 90):.0f}, max {vt.max():.0f}; stars above 400: {int((vt > 400).sum())}, above 500: {int((vt > 500).sum())}")
        row = dict(N=int(len(w)), lane=fb["beta"], lane_sig=fb["sig"], moment=bm, moment_sig=sb, mock=mk)
        for cut in (500.0, 400.0):
            k = vt <= cut
            if k.sum() >= 30:
                Pk = {a: (P[a][k] if a != "terr" else P[a][k]) for a in P}
                fk = R1["fit_beta"](Pk)
                say(f"  lane fit with tangential speed <= {cut:g}: beta {fk['beta']:+.4f} +- {fk['sig']:.4f} (N {int(k.sum())}); moment {beta_mom(w[k], E[k], q[k]):+.4f}   [a cut on speed biases beta upward by construction]")
                row[f"cut{int(cut)}"] = (fk["beta"], fk["sig"], int(k.sum()))
        for f in (1.1, 1.3):
            E2 = E.copy(); E2[:, 1:, 1:] *= f ** 2
            P2 = dict(P); P2["E"] = E2
            f2 = R1["fit_beta"](P2)
            say(f"  lane fit with proper-motion and distance error terms x {f}: beta {f2['beta']:+.4f} +- {f2['sig']:.4f}")
            row[f"err{f}"] = (f2["beta"], f2["sig"])
        # leave one out (moment estimator): the largest single-star pull
        N = len(w); loo = np.array([beta_mom(np.delete(w, i, 0), np.delete(E, i, 0), np.delete(q, i, 0)) for i in range(N)])
        j = int(np.argmax(np.abs(loo - bm)))
        say(f"  leave one out (moment): largest shift {loo[j] - bm:+.4f} (star with tangential speed {vt[j]:.0f} km/s, r {S['r'][sel][j]:.1f} kpc); removing the 3 fastest stars: moment {beta_mom(*[a[np.argsort(vt)[:-3]] for a in (w, E, q)]):+.4f}")
        row["loo_max_shift"] = float(loo[j] - bm)
        res[key] = row
    json.dump(res, open(os.path.join(HERE, "ocr1b_beta_check.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ocr1b_beta_check.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
