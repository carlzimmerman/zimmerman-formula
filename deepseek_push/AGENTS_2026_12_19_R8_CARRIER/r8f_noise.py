#!/usr/bin/env python3
"""r8f — how much of la can ANY carrier explain?  Null-based reliability and disattenuation.

The estimator is applied to synthetic rotations curves built from the a0-line on the *same*
baryonic model, with the real Vobs errors (1x eV).  Then:
  - per-galaxy noise SD of la_rec and la_med;
  - reliability lambda = 1 - <sigma_noise^2>/sigma_obs^2  (= the largest R^2 any carrier
    could reach on this estimator);
  - disattenuated slopes b/lambda;
  - the null distribution of the carrier slopes (is the observed slope beyond noise?);
  - whether the null itself reproduces the Q (quality-flag) dependence of la_med.

Footing note: the estimator is a0-free, so the data numbers are footing-independent.  The
generator uses the canonical a0; the alt-footing null is also run and reported separately
(footings never pooled).
"""
import numpy as np

import r8lib as R

NR = 300
YS = ["la_rec", "la_med"]


def null_draws(a0, nreal=NR, noise=1.0, seed=5):
    rng = np.random.default_rng(seed)
    acc = {}
    for it in range(nreal):
        rows = R.synthetic_rows(gen=lambda d: d["gbar"], noise=noise, rng=rng)
        for r in rows:
            acc.setdefault(r["name"], []).append(
                (float(np.median(r["la"])), float(r["la"][-1])))
    return acc


def main():
    rows = R.build_table(nmin=2)
    n = len(rows)
    names = [r["name"] for r in rows]
    out = dict(n=n, nreal=NR)

    acc = null_draws(R.A0)
    names_ok = [g for g in names if g in acc]
    print("null realisations: %d, galaxies matched: %d/%d" % (NR, len(names_ok), n))

    def stack(acc, keys, nreal, j):
        M = np.full((len(keys), nreal), np.nan)
        for i, g in enumerate(keys):
            v = [x[j] for x in acc[g]]
            M[i, :min(len(v), nreal)] = v[:nreal]
        return M

    med = stack(acc, names_ok, NR, 0)   # ngal x nreal, la_med
    rec = stack(acc, names_ok, NR, 1)   # ngal x nreal, la_rec
    idx = [names.index(g) for g in names_ok]

    for i, yk in enumerate(YS):
        sim = med if yk == "la_med" else rec
        obs = R.arr(rows, yk)[idx]
        sd_noise = np.nanstd(sim, axis=1, ddof=1)   # per galaxy
        var_noise = sd_noise ** 2
        sd_obs = float(obs.std(ddof=1))
        lam = 1.0 - float(var_noise.mean()) / sd_obs ** 2
        print("\n=== %s ===" % yk)
        print("  observed SD %.4f dex | <noise SD> %.4f | sqrt(<noise var>) %.4f"
              % (sd_obs, sd_noise.mean(), np.sqrt(var_noise.mean())))
        print("  reliability lambda = %.3f  -> R2_max = %.3f" % (lam, lam))
        print("  implied intrinsic SD = %.4f dex" % np.sqrt(max(0.0, sd_obs ** 2 - var_noise.mean())))
        out[yk] = dict(sd_obs=sd_obs, noise_sd_mean=float(sd_noise.mean()),
                       noise_sd_rms=float(np.sqrt(var_noise.mean())),
                       lam=float(lam), sd_intrinsic=float(
                           np.sqrt(max(0.0, sd_obs ** 2 - var_noise.mean()))))
        # disattenuated slopes
        for k in ["logSBeff", "T", "logSBdisk", "logMb"]:
            s = R.ols_full(R.arr(rows, k)[idx], obs)
            b_corr = s["slope"] / lam
            se_corr = s["se"] / lam
            print("  %-10s b %+0.4f+-%0.4f -> disattenuated %+0.4f+-%0.4f  R2 %.3f (of max %.3f)"
                  % (k, s["slope"], s["se"], b_corr, se_corr, s["r2"], lam))
            out[yk][k] = dict(b=s["slope"], se=s["se"], b_corr=float(b_corr),
                              se_corr=float(se_corr), r2=s["r2"], r2_of_max=s["r2"] / lam)

    # -------- null distribution of the carrier slopes (signal vs noise) --------
    print("\n=== null distribution of the slopes (a0-line, 1x eV) ===")
    for j, yk in enumerate(YS):
        sim = med if yk == "la_med" else rec
        for k in ["logSBeff", "T"]:
            x = R.arr(rows, k)[idx]
            bs = np.array([R.ols_full(x, sim[:, i])["slope"] for i in range(sim.shape[1])])
            obs = R.ols_full(x, R.arr(rows, yk)[idx])
            z = (obs["slope"] - bs.mean()) / bs.std(ddof=1)
            print("  %-7s %-9s null %+0.4f +- %0.4f | observed %+0.4f +- %0.4f | z %+0.1f"
                  % (yk, k, bs.mean(), bs.std(ddof=1), obs["slope"], obs["se"], z))
            out.setdefault("null_slope", {}).setdefault(yk, {})[k] = dict(
                mean=float(bs.mean()), sd=float(bs.std(ddof=1)), obs=obs["slope"],
                obs_se=obs["se"], z=float(z))

    # -------- does the null reproduce the Q dependence? --------
    print("\n=== Q dependence in the null (is the quality-flag correlation a noise artefact?) ===")
    Q = R.arr(rows, "Q")[idx]
    T = R.arr(rows, "T")[idx]
    SB = R.arr(rows, "logSBeff")[idx]
    for j, yk in enumerate(YS):
        sim = med if yk == "la_med" else rec
        bq = np.array([R.ols_full(Q, sim[:, i])["slope"] for i in range(sim.shape[1])])
        bt = np.array([R.ols_full(T, sim[:, i])["slope"] for i in range(sim.shape[1])])
        bs = np.array([R.ols_full(SB, sim[:, i])["slope"] for i in range(sim.shape[1])])
        obsy = R.arr(rows, yk)[idx]
        print("  %-7s null: Q %+0.4f+-%0.4f | T %+0.4f+-%0.4f | SBeff %+0.4f+-%0.4f"
              % (yk, bq.mean(), bq.std(ddof=1), bt.mean(), bt.std(ddof=1),
                 bs.mean(), bs.std(ddof=1)))
        print("  %-7s obs : Q %+0.4f | T %+0.4f | SBeff %+0.4f"
              % (yk, R.ols_full(Q, obsy)["slope"], R.ols_full(T, obsy)["slope"],
                 R.ols_full(SB, obsy)["slope"]))
        out.setdefault("null_Q", {})[yk] = dict(
            q_null=[float(bq.mean()), float(bq.std(ddof=1))],
            q_obs=float(R.ols_full(Q, obsy)["slope"]),
            t_null=[float(bt.mean()), float(bt.std(ddof=1))],
            sb_null=[float(bs.mean()), float(bs.std(ddof=1))])
        # noise SD by Q group
        sdq = np.nanstd(sim, axis=1, ddof=1)
        for qq in (1, 2):
            m = Q == qq
            print("        Q=%d: <noise SD> %.3f dex (n %d)" % (qq, sdq[m].mean(), m.sum()))
            out["null_Q"][yk]["noise_sd_Q%d" % qq] = [float(sdq[m].mean()), int(m.sum())]

    # -------- alt footing null (never pooled) --------
    print("\n=== alt-footing null (a0 = %.6e), reported separately ===" % R.A0_ALT)
    acc_alt = null_draws(R.A0_ALT, nreal=100, seed=9)
    names_alt = [g for g in names if g in acc_alt]
    med_alt = stack(acc_alt, names_alt, 100, 0)
    idx_alt = [names.index(g) for g in names_alt]
    bs = np.array([R.ols_full(SB[idx_alt], med_alt[:, i])["slope"]
                   for i in range(med_alt.shape[1])])
    bt = np.array([R.ols_full(T[idx_alt], med_alt[:, i])["slope"]
                   for i in range(med_alt.shape[1])])
    print("  la_med null (alt): SBeff %+0.4f +- %0.4f | T %+0.4f +- %0.4f"
          % (bs.mean(), bs.std(ddof=1), bt.mean(), bt.std(ddof=1)))
    out["alt_null"] = dict(nreal=100, sb=[float(bs.mean()), float(bs.std(ddof=1))],
                           t=[float(bt.mean()), float(bt.std(ddof=1))])

    R.save(R.clean(out), "r8f_noise.json")


if __name__ == "__main__":
    main()
