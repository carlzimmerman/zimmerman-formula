#!/usr/bin/env python3
"""DR4TIA2 stage 1 read-out: posterior from the bank (importance weights over the defensive mixture), degeneracies, the
per-period sensitivity table, the unconstrained range W_U and f_hi (FROZEN_CRITERIA.md section 3, DEPARTURES D1).
  python3 -I -B tia2v_post.py      writes tia2v_post.out / .json and tia2v_posterior_draws.json (4,000 resampled draws)
Velocity-free. POST HOC, information only. The registered label stays UNDECIDED on both footings. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time
import numpy as np
import tia2v_audit
import tia2v_bank as Bk
import tia2v_lib as L

VOL = float(np.prod(Bk.HI - Bk.LO))


def rounds_present():
    rs = [1, 2]
    if all(os.path.exists(os.path.join(Bk.BANK, f"r3_c{i // Bk.CH:03d}.npz")) for i in range(0, Bk.N_R[3], Bk.CH)):
        rs.append(3)
    return rs


def mixture_logq(th, rs):
    from scipy.stats import multivariate_normal
    dens = Bk.N_R[1] * np.full(len(th), 1.0 / VOL)
    for r in rs[1:]:
        _, pr = Bk.proposal(r)
        dens = dens + Bk.N_R[r] * multivariate_normal(pr["mu"], pr["cov"], allow_singular=True).pdf(th) / pr["Z"]
    return np.log(dens / sum(Bk.N_R[r] for r in rs))


def weights(chi, logq):
    lw = -chi / 2 - logq
    w = np.exp(lw - lw.max())
    return w / w.sum()


def summary(th, w):
    mu = (w[:, None] * th).sum(0)
    sd = np.sqrt((w[:, None] * (th - mu) ** 2).sum(0))
    qs = []
    for j in range(th.shape[1]):
        o = np.argsort(th[:, j]); cw = np.cumsum(w[o])
        qs.append([float(th[o, j][np.searchsorted(cw, x)]) for x in (0.16, 0.5, 0.84)])
    cv = np.cov(th.T, aweights=w)
    dd = np.sqrt(np.maximum(np.diag(cv), 1e-300))
    cor = cv / np.outer(dd, dd)
    return mu, sd, np.array(qs), cor


def main():
    t0 = time.time()
    ok, bad = tia2v_audit.audit()
    if not ok:
        raise SystemExit(f"velocity-free audit FAILS: {bad}")
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA2 stage 1 posterior (velocity-free). " + L.HDR)
    rs = rounds_present()
    th, sims, chi = Bk.load_rounds(rs)
    logq = mixture_logq(th, rs)
    w = weights(chi, logq)
    ess = 1.0 / np.sum(w ** 2)
    P(f"rounds {rs}: {len(th)} mocks; chi2_min {chi.min():.1f} for 25 shares, 7 parameters (dof 18); ESS {ess:.1f}")
    i0 = int(np.argmin(chi))
    P("best mock: " + ", ".join(f"{k} {v:.3f}" for k, v in zip(L.PARAMS, th[i0])))
    mu, sd, qs, cor = summary(th, w)
    P("\nposterior (importance-weighted): mean, sd, 16 / 50 / 84 %")
    for j, k in enumerate(L.PARAMS):
        P(f"  {k:8s} {mu[j]:7.3f} +- {sd[j]:.3f}   {qs[j, 0]:.3f} / {qs[j, 1]:.3f} / {qs[j, 2]:.3f}   (prior {L.BOUNDS[k]})")
    P("correlations:")
    P("          " + " ".join(f"{k:>8s}" for k in L.PARAMS))
    for j, k in enumerate(L.PARAMS):
        P(f"  {k:8s}" + " ".join(f"{cor[j, i]:8.2f}" for i in range(len(L.PARAMS))))
    st, X, B, o, c = Bk.setup()
    ms = (w[:, None] * sims).sum(0)
    P("\nfit half: real share, posterior-mean mock share, contribution to chi2 at the best mock")
    pp = np.maximum(o, 1.0 / c)
    v = 2 * pp * (1 - pp) / c + (L.F_SYS * o) ** 2
    for k, nm in enumerate(L.OBS_NAMES):
        P(f"  {nm:10s} {o[k]:.4f}  {ms[k]:.4f}  {(o[k] - sims[i0, k]) ** 2 / v[k]:7.1f}")
    # resampled draws for stage 2 and stage 3
    rng = np.random.default_rng(20261205960)
    pick = rng.choice(len(th), size=4000, replace=True, p=w)
    draws = th[pick]
    P(f"\nresampled 4,000 draws: {len(np.unique(pick))} distinct bank points")
    # fraction of companion-holding stars and mean companion mass under the posterior (information)
    # sensitivity at the frozen detector, then at the posterior means of lgain and lDN (information)
    sens0 = L.sensitivity(X, 20261205970)
    jg, jd = L.PARAMS.index("lgain"), L.PARAMS.index("lDN")
    sens1 = L.sensitivity(X, 20261205971, lgain=float(mu[jg]), lDN=float(mu[jd]))
    P("\nwhich signal sees which companions (share of companions in the cell; frozen detector lgain 0, lDN 0; ipd not counted)")
    P("  logP(d)   q        n     RUWE  listed  S>3   ridge  selout  ipd*  any   | any at posterior lgain/lDN")
    for r0, r1 in zip(sens0, sens1):
        if r0["n"] == 0:
            P(f"  {r0['logP'][0]:.1f}-{r0['logP'][1]:.1f}  {r0['q'][0]:.1f}-{r0['q'][1]:.1f}  0 (no stable orbit)"); continue
        P(f"  {r0['logP'][0]:.1f}-{r0['logP'][1]:.1f}  {r0['q'][0]:.1f}-{r0['q'][1]:.1f} {r0['n']:6d}  {r0['ruwe']:.2f}  {r0['listed']:.2f}"
          f"   {r0['S']:.2f}  {r0['ridge']:.2f}   {r0['selected_out']:.2f}   {r0['ipd_rule']:.2f}  {r0['seen_any']:.2f}  | {r1.get('seen_any', float('nan')):.2f}"
          f"   (rho med {r0['rho_med']:.2f}\")")
    WU = [(r["logP"], r["q"]) for r in sens0 if r["n"] > 0 and r["seen_any"] < 0.20]
    P(f"\nW_U (cells seen by any counted signal < 0.20, frozen detector): {len(WU)} cells")
    for a, b in WU:
        P(f"  log10 P {a[0]:.1f}-{a[1]:.1f} d, q {b[0]:.1f}-{b[1]:.1f}")
    # f_hi: 2 x the share of fit-half stars holding a central-population companion inside W_U
    cen = dict(sf=1.0, muP=5.03, sdP=2.28, gq=0.0, lgain=0.0, lDN=0.0, eps_ipd=1.0)
    rng = np.random.default_rng(20261205972)
    C = L.draw_companions(X["M"], X["s_au"], rng, cen)
    inW = np.zeros(len(X["M"]), bool)
    for a, b in WU:
        inW |= C["has"] & (C["logP"] >= a[0]) & (C["logP"] < a[1]) & (C["q"] >= b[0]) & (C["q"] < b[1])
    f_hi = 2 * float(inW.mean())
    P(f"central population: share of stars with a companion in W_U {inW.mean():.4f}; f_hi = {f_hi:.4f}")
    P(f"\ndone ({time.time() - t0:.0f} s, max RSS {L.maxrss_gb():.2f} GB). " + L.HDR)
    L.jdump(dict(rounds=rs, n=len(th), chi2_min=float(chi.min()), ess=float(ess), best=th[i0].tolist(), mean=mu.tolist(),
                 sd=sd.tolist(), q16_50_84=qs.tolist(), corr=cor.tolist(), params=list(L.PARAMS), sens_frozen=sens0,
                 sens_posterior=sens1, W_U=[[list(a), list(b)] for a, b in WU], f_hi=f_hi, mean_mock=ms.tolist(),
                 obs_fit_half=o.tolist()), os.path.join(L.HERE, "tia2v_post.json"))
    L.jdump(dict(params=list(L.PARAMS), draws=draws.tolist(), mean=mu.tolist(), W_U=[[list(a), list(b)] for a, b in WU], f_hi=f_hi,
                 p_miss_listed_fit_half=B["p_miss_listed"], m0_fit_half=B["m0"].tolist()),
            os.path.join(L.HERE, "tia2v_posterior_draws.json"))
    open(os.path.join(L.HERE, "tia2v_post.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
