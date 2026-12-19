#!/usr/bin/env python3
"""R5d — IS THE RADIAL CORRECTION LEGITIMATE?

The R4 correction is la_corr = la_med - sR*(rmed - <rmed>): a per-galaxy regression-
calibration step in which the regressor sR is itself measured with error (4-70 points
per galaxy).  Five independent checks:

  (1) joint regression  la_med ~ log SBeff + (rmed-<rmed>)   -- replaces the noisy
      per-galaxy sR by ONE error-free coefficient.  If the collapse is real, the
      coefficient on (rmed-<rmed>) is the common radial slope and the SBeff partial
      slope is the collapse value.
  (2) bootstrap + jackknife of the R4 corrected slope.
  (3) shrinkage / errors-in-variables: attenuate sR by its reliability ratio.
  (4) weights by sR precision; subsets by quality and by number of points.
  (5) randomised correctors: sign-flipped sR and permuted sR (null correctors), plus a
      permuted *radius* control.
Information only; no gate word; footings never pooled.
"""
import json

import numpy as np
from scipy import stats

import r5lib as L

OUT = {}
rng = np.random.default_rng(20261219)


def cols(rows):
    return dict(lsb=np.log10(L.arr(rows, "SBeff")), rmed=L.arr(rows, "rmed"),
                la=L.arr(rows, "la_med"), la_out=L.arr(rows, "la_outer"),
                sR=L.arr(rows, "sR"), seR=L.arr(rows, "seR"),
                lrd=np.log10(L.arr(rows, "Rdisk")),
                lreff=np.log10(L.arr(rows, "Reff")),
                lmb=np.log10(L.arr(rows, "Mb")),
                lro=np.log10(L.arr(rows, "router")),
                T=L.arr(rows, "T"), Q=L.arr(rows, "Q"), n=L.arr(rows, "n"))


def slope(x, y):
    return L.ols(x, y)


def main():
    rows = L.build_sample(nmin=4)
    C = cols(rows)
    lsb, la, rmed, sR, seR = C["lsb"], C["la"], C["rmed"], C["sR"], C["seR"]
    n = len(rows)
    w = rmed - rmed.mean()
    OUT["n"] = n
    OUT["raw"] = dict(slope=slope(lsb, la)[0], se=slope(lsb, la)[1])
    OUT["r4_corrected"] = dict(slope=slope(lsb, la - sR * w)[0],
                               se=slope(lsb, la - sR * w)[1])

    # ---------------- (1) joint regressions, error-free radius ----------------
    joint = {}
    for tag, rv in (("rmed", rmed), ("router", C["lro"]), ("rmed-lrd", rmed - C["lrd"]),
                    ("rmed-lreff", rmed - C["lreff"])):
        x = rv - rv.mean()
        b, se, r2 = L.wls_multi([lsb, x], la)
        joint[tag] = dict(beta=float(b[1]), se_beta=float(se[1]),
                          gamma=float(b[2]), se_gamma=float(se[2]), r2=r2,
                          corr=float(np.corrcoef(x, lsb)[0, 1]))
    OUT["joint"] = joint
    # marginal lever: la_med on (rmed-<rmed>) alone, no SBeff control
    s_m, se_m = L.ols(w, la)
    OUT["marginal_lever"] = dict(slope=float(s_m), se=float(se_m))
    print("(1) joint regressions la_med ~ lsb + radius variable; marginal lever %+.4f+-%.4f"
          % (s_m, se_m))
    for k, v in joint.items():
        print("   %-12s beta %+.4f+-%.4f  gamma %+.4f+-%.4f  r(rad,lsb) %+.3f  R2 %.3f"
              % (k, v["beta"], v["se_beta"], v["gamma"], v["se_gamma"], v["corr"], v["r2"]))
    # raw slope decomposed: total = beta + gamma*corr*(sd_r/sd_l)
    lsd = lsb.std(ddof=1)
    OUT["decomposition"] = {
        "total_slope": float(slope(lsb, la)[0]),
        "beta_partial": joint["rmed"]["beta"],
        "gamma_lever_part": joint["rmed"]["gamma"] * joint["rmed"]["corr"] * rmed.std(ddof=1) / lsd,
    }
    print("   decomposition: total %+.4f = partial %+.4f + radius lever %+.4f"
          % (OUT["decomposition"]["total_slope"], OUT["decomposition"]["beta_partial"],
             OUT["decomposition"]["gamma_lever_part"]))

    # ---------------- (2) bootstrap / jackknife of the R4 corrected slope ----------------
    def corr_slope(idx):
        return slope(lsb[idx], (la - sR * w)[idx])[0]

    bs = np.array([corr_slope(rng.integers(0, n, n)) for _ in range(4000)])
    jk = np.array([corr_slope(np.delete(np.arange(n), i)) for i in range(n)])
    jk_se = np.sqrt((n - 1) / n * ((jk - jk.mean()) ** 2).sum())
    OUT["bootstrap_corrected"] = dict(mean=float(bs.mean()), sd=float(bs.std(ddof=1)),
                                      q025=float(np.quantile(bs, .025)),
                                      q975=float(np.quantile(bs, .975)))
    OUT["jackknife_corrected"] = dict(mean=float(jk.mean()), se=float(jk_se),
                                      min=float(jk.min()), max=float(jk.max()))
    bs_raw = np.array([slope(lsb[i], la[i])[0] for i in
                       (rng.integers(0, n, n) for _ in range(4000))])
    OUT["bootstrap_raw"] = dict(mean=float(bs_raw.mean()), sd=float(bs_raw.std(ddof=1)),
                                q025=float(np.quantile(bs_raw, .025)),
                                q975=float(np.quantile(bs_raw, .975)))
    print("(2) corrected slope: boot %.4f [%.4f,%.4f]  jackknife se %.4f"
          % (bs.mean(), np.quantile(bs, .025), np.quantile(bs, .975), jk_se))

    # ---------------- (3) errors-in-variables / shrinkage ----------------
    # reliability of sR: signal variance vs mean formal noise variance
    v_noise = float(np.mean(seR ** 2))
    v_tot = float(sR.var(ddof=1))
    lam = max(0.0, 1.0 - v_noise / v_tot)
    OUT["eiv"] = dict(mean_seR2=v_noise, var_sR=v_tot, reliability_lambda=lam,
                      implied_true_sd=float(np.sqrt(max(v_tot - v_noise, 0.0))))
    # also: shrink the *lever* coefficient (slope of la on w) rather than sR itself
    b_w, se_b_w = L.ols(w, la)
    # attenuation of a slope on sR*w is second order; the dominant EIV effect is that
    # sR_noise adds variance proportional to w^2.  Compute both corrected variants.
    variants = {}
    variants["lambda_shrunk"] = slope(lsb, la - lam * sR * w)
    variants["common_gamma"] = slope(lsb, la - joint["rmed"]["gamma"] * w)
    variants["common_me_sR"] = slope(lsb, la - sR.mean() * w)
    variants["no_correction"] = slope(lsb, la)
    OUT["variants"] = {k: dict(slope=v[0], se=v[1]) for k, v in variants.items()}
    print("(3) lambda %.3f (var sR %.3f, mean seR^2 %.3f)" % (lam, v_tot, v_noise))
    for k, v in variants.items():
        print("   %-14s %+.4f+-%.4f" % (k, v[0], v[1]))

    # residual dependence: after the common-gamma correction, does sR still predict?
    r_corr = la - joint["rmed"]["gamma"] * w
    rr, pp = stats.pearsonr(sR, r_corr)
    OUT["post_correction_sR_leak"] = dict(r=float(rr), p=float(pp))
    print("   residual la_corr vs sR: r %+.3f p %.3g" % (rr, pp))

    # ---------------- (4) weights and subsets ----------------
    sub = {}
    ok = np.isfinite(seR) & (seR > 0)
    wgt = 1.0 / (seR[ok] ** 2 + np.median(seR[ok] ** 2))
    s_w = L.ols(lsb[ok], la[ok] - sR[ok] * (rmed[ok] - rmed.mean()), w=wgt)
    s_w_raw = L.ols(lsb[ok], la[ok], w=wgt)
    sub["weighted_by_1_over_seR2"] = dict(n=int(ok.sum()), slope=s_w[0], se=s_w[1],
                                          raw_slope=s_w_raw[0], raw_se=s_w_raw[1])
    for tag, m in (("Q==1", C["Q"] == 1), ("Q!=1", C["Q"] != 1),
                   ("npts>=10", C["n"] >= 10), ("npts>=20", C["n"] >= 20),
                   ("npts<10", C["n"] < 10), ("T>=7", C["T"] >= 7), ("T<=3", C["T"] <= 3),
                   ("rmed>median", rmed > np.median(rmed)),
                   ("rmed<=median", rmed <= np.median(rmed)),
                   ("|sR|<1", np.abs(sR) < 1.0), ("|sR|<0.5", np.abs(sR) < 0.5)):
        if m.sum() < 25:
            continue
        ww = rmed[m] - rmed[m].mean()
        a = slope(lsb[m], la[m])
        b = slope(lsb[m], la[m] - sR[m] * ww)
        bj = L.wls_multi([lsb[m], ww], la[m])
        sub[tag] = dict(n=int(m.sum()), raw=a[0], raw_se=a[1], corr=b[0], corr_se=b[1],
                        joint_beta=float(bj[0][1]), joint_se=float(bj[1][1]),
                        joint_gamma=float(bj[0][2]), joint_gamma_se=float(bj[1][2]),
                        mean_sR=float(sR[m].mean()))
    OUT["subsets"] = sub
    print("(4) subsets")
    for k, v in sub.items():
        if "joint_beta" in v:
            print("   %-12s n %3d  raw %+.3f  corr %+.3f  joint beta %+.3f (gamma %+.3f)"
                  % (k, v["n"], v["raw"], v["corr"], v["joint_beta"], v["joint_gamma"]))
        else:
            print("   %-12s n %3d  weighted raw %+.3f  weighted corr %+.3f"
                  % (k, v["n"], v["raw_slope"], v["slope"]))

    # ---------------- (5) randomised correctors ----------------
    rand = {}
    # (a) sign flip of sR (keeps |sR| and the lever magnitudes, destroys the sign)
    signs = rng.choice([-1.0, 1.0], size=n)
    rand["sign_flip"] = dict(slope=slope(lsb, la - signs * sR * w)[0])
    # (b) permutation of sR across galaxies
    perm = np.array([slope(lsb, la - rng.permutation(sR) * w)[0] for _ in range(2000)])
    rand["permutation"] = dict(mean=float(perm.mean()), sd=float(perm.std(ddof=1)),
                               q025=float(np.quantile(perm, .025)),
                               q975=float(np.quantile(perm, .975)))
    # (c) permutation of the radius weight (keeps sR but decouples the lever)
    permw = np.array([slope(lsb, la - sR * rng.permutation(w))[0] for _ in range(2000)])
    rand["perm_weight"] = dict(mean=float(permw.mean()), sd=float(permw.std(ddof=1)),
                               q025=float(np.quantile(permw, .025)),
                               q975=float(np.quantile(permw, .975)))
    # (d) pure noise corrector with the same sR-precision: sR_rand ~ N(0, seR)
    nz = np.array([slope(lsb, la - rng.standard_normal(n) * seR * w)[0] for _ in range(2000)])
    rand["noise_corrector"] = dict(mean=float(nz.mean()), sd=float(nz.std(ddof=1)),
                                   q025=float(np.quantile(nz, .025)),
                                   q975=float(np.quantile(nz, .975)))
    OUT["randomised"] = rand
    print("(5) randomised correctors")
    for k, v in rand.items():
        if "sd" in v:
            print("   %-16s %.4f +- %.4f [%.4f,%.4f]"
                  % (k, v["mean"], v["sd"], v["q025"], v["q975"]))
        else:
            print("   %-16s %.4f" % (k, v["slope"]))

    # ---------------- extra: dispersion of sR vs its formal error ----------------
    # is there real between-galaxy variation in the radial slope?
    ok = np.isfinite(seR) & (seR > 0)
    chi2 = float((((sR[ok] - sR[ok].mean()) ** 2) / seR[ok] ** 2).sum())
    dof = int(ok.sum() - 1)
    OUT["sR_dispersion"] = dict(n=int(ok.sum()), chi2=chi2, dof=dof,
                                chi2_per_dof=chi2 / dof,
                                median_seR=float(np.median(seR[ok])),
                                sd_sR=float(sR[ok].std(ddof=1)))
    print("   sR scatter: sd %.3f, median formal se %.3f, chi2/dof %.2f"
          % (OUT["sR_dispersion"]["sd_sR"], OUT["sR_dispersion"]["median_seR"],
             OUT["sR_dispersion"]["chi2_per_dof"]))

    json.dump(OUT, open("r5d_correction.json", "w"), indent=1)


if __name__ == "__main__":
    main()
