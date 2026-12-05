#!/usr/bin/env python3
"""DR4TIA1 known answer (criteria sections 1 and 4): G0a (the copy's command line on the registered CSV; run separately, its
log is read here), G0b (the copy's frozen_cuts on the REAL star columns of the 7,416 pairs), the fit models as the copy's main()
builds them, and the P-0 skies (no companions, Newtonian) through the copy, printed in full (the known answer is seen before the
blind run, by design).
  caffeinate -i nice -n 17 python3 -I -B tia1_known.py [--k1 32]
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, csv, json, re, time
import numpy as np
import tia1_lib as L


def g0a():
    log = os.path.join(L.HERE, "g0a_copy_cli.out")
    if not os.path.exists(log):
        return dict(status="NOT RUN (log missing)")
    txt = open(log).read()
    got = {}
    for f, key in (("canonical", "canonical"), ("alt", "alt footing")):
        m = re.search(r"catalog \[a0 " + key + r"\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)", txt)
        got[f] = (float(m.group(1)), float(m.group(2))) if m else None
    ok = all(got[f] is not None and abs(got[f][0] - L.REG[f][0]) < 1e-9 and abs(got[f][1] - L.REG[f][1]) < 1e-9 for f in L.FOOTS)
    return dict(status="PASS" if ok else "FAIL", printed=got)


def g0b(S):
    """the real stars through the copy's frozen_cuts (cut 13 / A_V / vtilde error at their registered outcome: pass)."""
    n = S["n"]; st = S["st"]
    A = np.load(os.path.join(L.EXT, "stage_A.npz"))
    sid = A["source_id"]; o = np.argsort(sid)
    k = o[np.searchsorted(sid[o], st["source_id"])]
    Sx = {f: np.asarray(A[f][k]) for f in ("source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec",
                                              "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ruwe",
                                              "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error")}
    del A
    Sx["non_single_star"] = np.zeros(2 * n, int)
    a, b = np.arange(n), n + np.arange(n)
    one = np.ones(n, bool)
    keep, flow, table = L.B.frozen_cuts(Sx, a, b, S["c"]["R_chance"], {"third": ~one, "AV_ok": one, "vt_err_ok": one})
    rows = list(csv.DictReader(open(L.CSV_REG)))
    worst = {}
    for col in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc"):
        ref = np.array([float(r[col]) for r in rows])
        worst[col] = float(np.max(np.abs(table[col] / ref - 1)))
    # information: the copy's vt_error_mc on the real stars (default seed) -> share passing cut 15
    th = S["th"]
    vok = L.vt_ok_of(Sx, a, b, th, table, np.arange(n), S["corr"], L.B.SEED)
    ok = bool(keep.all()) and max(worst.values()) < 1e-9
    return dict(status="PASS" if ok else "FAIL", kept=int(keep.sum()), worst_rel=worst, flow=flow,
                info_vt_err_pass_share_default_seed=float(vok.mean()))


def summarize(vals, ref=None):
    v = np.asarray(vals, float); v = v[np.isfinite(v)]
    out = dict(n=int(len(v)), mean=float(v.mean()), sd=float(v.std(ddof=1)), sem=float(v.std(ddof=1) / np.sqrt(len(v))),
               q16=float(np.quantile(v, 0.16)), q50=float(np.quantile(v, 0.5)), q84=float(np.quantile(v, 0.84)),
               min=float(v.min()), max=float(v.max()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k1", type=int, default=L.NSKY["P0"])
    a = ap.parse_args()
    t0 = time.time()
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA1 known answer. " + L.HDR)
    P(f"pipeline copy sha256: {open(os.path.join(L.PCOPY, 'SHA256.txt')).read().strip()}")
    S = L.load_sample()
    r_a = g0a()
    P(f"G0a (copy CLI on the registered CSV): {r_a}")
    r_b = g0b(S)
    P(f"G0b (copy frozen_cuts on the real stars): {r_b['status']}, kept {r_b['kept']} of {S['n']}; worst relative |table/CSV - 1| "
      f"{r_b['worst_rel']}; info: copy vt_error_mc default seed passes {r_b['info_vt_err_pass_share_default_seed']:.4f}")
    mods = L.models()
    fit, _, _ = L.fit_csv(L.CSV_REG, mods, np.random.default_rng([L.FIT_SEED, 1]))
    P(f"info: module path (cached copy-main models, lane bootstrap seed) on the registered CSV: "
      + "; ".join(f"{f} {fit[f]['g']:.4f} +- {fit[f]['s']:.4f} kappa {fit[f]['kap']:.4f}" for f in L.FOOTS))
    pool = L.load_pool()
    res = []
    for k in range(a.k1):
        if L.stopping():
            P("SIGTERM: stopping cleanly"); break
        if L.disk_free_gb() < 154:
            P("disk below 154 GB: pausing (stopped)"); break
        res.append(L.do_sky("P0", k, S, pool, mods))
    P(f"P-0 skies: {len(res)} (seeds {L.SEED0}+k)")
    ka = {}
    for f in L.FOOTS:
        g = [r["fit"][f]["g"] for r in res]; s = [r["fit"][f]["s"] for r in res]
        sm = summarize(g)
        within = float(np.mean([abs(x - 1.0) <= y for x, y in zip(g, s)]))
        tol = max(0.02, 2 * sm["sem"])
        ka[f] = dict(summary=sm, share_within_1sigma_fit_of_1=within, tol=tol,
                     status="PASS" if abs(sm["mean"] - 1.0) <= tol else "FAIL",
                     kappa_mean=float(np.mean([r["fit"][f]["kap"] for r in res])), sigma_fit_mean=float(np.mean(s)))
        P(f"KA [{f}]: gamma-hat over P-0 skies mean {sm['mean']:.4f} sd {sm['sd']:.4f} SEM {sm['sem']:.4f}; 16/50/84 % "
          f"{sm['q16']:.4f} / {sm['q50']:.4f} / {sm['q84']:.4f}; range {sm['min']:.4f}-{sm['max']:.4f}; mean sigma_fit "
          f"{ka[f]['sigma_fit_mean']:.4f}; mean kappa {ka[f]['kappa_mean']:.4f}; share within +-1 sigma_fit of 1.000 {within:.2f}; "
          f"|mean - 1| <= {tol:.4f}: {ka[f]['status']}")
        P(f"   per sky: " + " ".join(f"{x:.4f}" for x in g))
    N = [r["N"] for r in res]
    P(f"P-0 catalogue sizes: mean {np.mean(N):.1f}, min {min(N)}, max {max(N)}; pairs left out after 25 rounds: mean "
      f"{np.mean([r['n_left_out'] for r in res]):.1f}")
    v0 = [r["veto0"] for r in res]
    P(f"P-0 first-draw companion-veto share (RUWE, ipd, RV, NSS, triple): mean {np.mean(v0):.4f} (real pipeline 0.3201)")
    fl = np.array([[c for _, c in r["flow0"]] for r in res], float)
    P("P-0 first-draw flow (mean over skies): " + "; ".join(f"{nm} {m:.1f}" for (nm, _), m in zip(res[0]["flow0"], fl.mean(0))))
    P(f"done ({time.time() - t0:.0f} s). " + L.HDR)
    L.jdump(dict(g0a=r_a, g0b=r_b, module_path_registered=fit, KA=ka, n_skies=len(res)), os.path.join(L.HERE, "tia1_known.json"))
    open(os.path.join(L.HERE, "tia1_known.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
