#!/usr/bin/env python3
"""DR4TIA2 stage 2: known answers KA1 / KA2 (refit through the same bank), the posterior predictive check on the held-out half,
and the doubled-fraction twin DF (FROZEN_CRITERIA.md section 4, DEPARTURES D1). Velocity-free.
  python3 -I -B tia2v_checks.py      writes tia2v_checks.out / .json
POST HOC, information only. The registered label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import numpy as np
import tia2v_audit
import tia2v_bank as Bk
import tia2v_lib as L
import tia2v_post as Po

KA = {"KA1": ([1.0, 5.03, 2.28, 0.0, 0.0, 0.0, 1.0], 20261205950), "KA2": ([0.6, 4.4, 1.6, 0.8, 0.2, 0.5, 0.3], 20261205951)}
N_PPC, N_DF = 200, 50


def ztab(o, c, pred):
    m, s = pred.mean(0), pred.std(0, ddof=1)
    pp = np.maximum(o, 1.0 / np.maximum(c, 1))
    return (o - m) / np.sqrt(pp * (1 - pp) / np.maximum(c, 1) + s ** 2 + (L.F_SYS * o) ** 2), m, s


def main():
    t0 = time.time()
    ok, bad = tia2v_audit.audit()
    if not ok:
        raise SystemExit(f"velocity-free audit FAILS: {bad}")
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA2 stage 2 checks (velocity-free). " + L.HDR)
    res = {}
    rs = Po.rounds_present()
    th, sims, chi = Bk.load_rounds(rs)
    logq = Po.mixture_logq(th, rs)
    st, X, B, o, c = Bk.setup()
    allka = True
    for name, (truth, seed) in KA.items():
        v, _, _, _ = L.simulate(X, L.theta_of(truth), seed, B)
        chk = np.array([L.chi2(v, c, s) for s in sims])
        w = Po.weights(chk, logq)
        mu, sd, qs, _ = Po.summary(th, w)
        rows, okk = [], True
        for k in ("sf", "muP", "gq"):
            j = L.PARAMS.index(k)
            zz = (mu[j] - truth[j]) / sd[j]
            okk &= abs(zz) <= 2
            rows.append(f"{k} truth {truth[j]:.3f} recovered {mu[j]:.3f} +- {sd[j]:.3f} ({zz:+.2f} sd)")
        extra = ", ".join(f"{k} {truth[L.PARAMS.index(k)]:.2f} -> {mu[L.PARAMS.index(k)]:.2f} +- {sd[L.PARAMS.index(k)]:.2f}"
                          for k in ("sdP", "lgain", "lDN", "eps_ipd"))
        P(f"{name}: {'PASS' if okk else 'FAIL'}; chi2_min {chk.min():.1f}; ESS {1 / np.sum(w ** 2):.1f}; " + "; ".join(rows))
        P(f"   (information) {extra}")
        allka &= okk
        res[name] = dict(pass_=bool(okk), mean=mu.tolist(), sd=sd.tolist(), truth=truth, chi2_min=float(chk.min()))
    # PPC on the held-out half
    (oh, ch, flh, fch), Xh, Rh = L.real_observables(st, 1)
    Bh = L.base_inputs(Xh, Rh)
    D = json.load(open(os.path.join(L.HERE, "tia2v_posterior_draws.json")))
    draws = np.array(D["draws"])
    pick = np.random.default_rng(20261205961).choice(len(draws), N_PPC, replace=False)
    pv, pf = [], []
    for k, i in enumerate(pick):
        if L.stopping():
            raise SystemExit("SIGTERM")
        v, _, fl, _ = L.simulate(Xh, L.theta_of(draws[i]), 20261205962000 + k, Bh)
        pv.append(v); pf.append(fl)
    pv, pf = np.array(pv), np.array(pf)
    z, m, s = ztab(oh, ch, pv)
    zf, mf, sf_ = ztab(flh, fch, pf)
    ppc_ok = bool(np.all(np.abs(z) <= 3) and np.all(np.abs(zf) <= 3))
    P(f"\nPPC on the held-out half ({N_PPC} posterior draws): {'PASS' if ppc_ok else 'FAIL'}")
    P("  observable     held-out   predicted (sd)      z")
    for nm, a, b, d_, zz in zip(L.OBS_NAMES + L.FLOW_NAMES, np.r_[oh, flh], np.r_[m, mf], np.r_[s, sf_], np.r_[z, zf]):
        P(f"  {nm:22s} {a:.4f}   {b:.4f} ({d_:.4f})  {zz:+6.2f}{'  <-- beyond 3' if abs(zz) > 3 else ''}")
    zall = np.r_[z, zf]
    worst = int(np.argmax(np.abs(zall)))
    P(f"  worst: {(L.OBS_NAMES + L.FLOW_NAMES)[worst]} z {zall[worst]:+.2f}")
    # DF twin
    mu_post = np.array(D["mean"])
    dfp = mu_post.copy(); dfp[0] *= 2
    dv, df_ = [], []
    for k in range(N_DF):
        v, _, fl, _ = L.simulate(Xh, L.theta_of(dfp), 20261205963000 + k, Bh)
        dv.append(v); df_.append(fl)
    zd, md, sdd = ztab(oh, ch, np.array(dv))
    zdf, _, _ = ztab(flh, fch, np.array(df_))
    bites = bool(np.any(np.abs(zd) > 3) or np.any(np.abs(zdf) > 3))
    zdall = np.r_[zd, zdf]
    P(f"\nTwin DF (posterior mean with sf x 2 = {dfp[0]:.3f}): {'BITES (fails the check)' if bites else 'DOES NOT BITE'}; "
      f"{int(np.sum(np.abs(zdall) > 3))} of 29 beyond 3; worst {(L.OBS_NAMES + L.FLOW_NAMES)[int(np.argmax(np.abs(zdall)))]} z {zdall[np.argmax(np.abs(zdall))]:+.2f}")
    if not (allka and ppc_ok):
        word = "NO WORD (THE DETECTOR MODEL DOES NOT FIT)"
    elif not bites:
        word = "NO WORD (THE CHECKS HAVE NO POWER)"
    else:
        word = "STAGE 2 PASSES: stage 3 may run"
    P(f"\nSTAGE 2: {word}")
    P(f"done ({time.time() - t0:.0f} s, max RSS {L.maxrss_gb():.2f} GB). " + L.HDR)
    res.update(ppc=dict(pass_=ppc_ok, z=zall.tolist(), held=np.r_[oh, flh].tolist(), pred=np.r_[m, mf].tolist(), sd=np.r_[s, sf_].tolist()),
               df=dict(bites=bites, z=zdall.tolist()), word=word, names=L.OBS_NAMES + L.FLOW_NAMES)
    L.jdump(res, os.path.join(L.HERE, "tia2v_checks.json"))
    open(os.path.join(L.HERE, "tia2v_checks.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
