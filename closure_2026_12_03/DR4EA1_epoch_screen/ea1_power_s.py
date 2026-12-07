#!/usr/bin/env python3
"""DR4EA1 forecast power S of the epoch-astrometry screen on the frozen 7,416-pair sample (asked by the coordinating chat
2026-12-07, before phase A lands). Label-blind: mock skies only; no epoch-astrometry row, no pair velocity, no new fetch.

S = (mu_B - mu_N) / sd_N, the velocity veto's definition (DR4RVV1 / DR4RVV2 section 5): gamma-hat read on a list over 32
mock skies each of P-0, P-DR4 (H_N: Newton + hidden companions at the DR4 rate, sf from tia1_calib.json) and the
registered-size boost per footing (TRc 1.1375 canonical, TRa 1.1575 alt), on the same skies as DR4RVV1's forecast
(seeds 20261205900 + 1000 x hyp + k, DR4TIA1's conditioned skies through the registered pipeline's copy, run unchanged).

The screen in the mock: DR4EA1's planning detector (draft ea1_engine.py, unchanged: 66 months, 60 transits in 24
visibility periods, per-transit noise from DR4's stated proper-motion errors x 0.92 x 1.15; D1 acceleration, D2 jerk,
D3 residual) applied to each mock companion's own orbit (the elements DR4RVV1's SkyRV keeps, photocentre factor
beta - B, or -B when resolved), and to every star's noise. A star is flagged at FAR 3 % (frozen primary) when any
D_i / k_i passes the chi-square quantile at FAR / 3; k = (1.13, 1.05, 1.01), the draft's planning field calibration
(ea1_power.out, 250 pc, x 1.0). The measured injection map does not exist yet (phase A's S5); this is the planning
detector, as INFO_ROW_EA1D1's power section uses it.

Lists read on each sky (both footings, never pooled):
  R      every kept pair (the registered sample; no screen)
  E3     both stars pass the screen at FAR 3 % (the frozen E)
  E10    both stars pass at FAR 10 %
  RVX    no star RV-ACTIVE in DR4RVV1's mock RV veto (central scanning case, DR4RVV1's star test, as its forecast)
  E3RVX  E3 and RVX together (the astrometric screen combined with the RV status)
  PERF   no star holding a companion at all (an oracle: the ceiling for ANY companion screen or weight on this sample)
Also printed: the shift of each list from R on the same sky (g_list - g_R) and its scatter under H_N, which measures what
a list can add beyond the full-sample read whose value is already known (correlation about sqrt(share)).

    caffeinate -i nice -n 15 python3 -I -B ea1_power_s.py [--nsky 32]   -> ea1_power_s.out / ea1_power_s.json
Forecast only, information for the coordinating chat; it changes no frozen DR4EA1 criterion, threshold, FAR, sample or
word. Phase A's S7 is POST HOC by the frozen criteria. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
import argparse, csv, io, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RVV1 = os.path.join(REPO, "closure_2026_12_05", "DR4RVV1_epoch_rv_stability_veto_prereg")
DRAFT = os.path.join(REPO, "closure_2026_12_03", "DR4EA1_epoch_astrometry_companion_screen_DRAFT")
sys.path.insert(0, RVV1)
import rvv1_lib as R            # noqa: E402  (read only)
import rvv1_forecast as FC      # noqa: E402  (read only; installs the element-keeping Sky in this process)
sys.path.pop(0)
sys.path.insert(0, DRAFT)
import ea1_engine as E          # noqa: E402  (read only)
sys.path.pop(0)
L = R.L
WORK = os.path.join(HERE, "work_power_s")
HYPS = ("P0", "PDR4", "TRc", "TRa")
K_PLAN = (1.13, 1.05, 1.01)     # ea1_power.out, 250 pc, x 1.0, FAR 3 %
PAT_SEED = 20261203             # ea1_power.py's pattern seed
LISTS = ("R", "E3", "E10", "RVX", "E3RVX", "PERF")
NOTE = ("Forecast only (mock skies; planning detector). Changes no frozen DR4EA1 criterion or word; phase A's S7 is POST HOC. "
        "kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.")


class Det:
    def __init__(self, far):
        p = far / 3
        self.q = (E.chi2_isf(2, p), E.chi2_isf(2, p), E.chi2_isf(E.N_TR - 9, p))

    def flag(self, D1, D2, D3):
        return (D1 / K_PLAN[0] > self.q[0]) | (D2 / K_PLAN[1] > self.q[1]) | (D3 / K_PLAN[2] > self.q[2])


def ea_stats(S, cs, pat, rng):
    """D1-D3 for every star of the sky: noise for all, the companion's photocentre orbit added where one exists."""
    n2 = 2 * S["n"]
    st = S["st"]
    d = np.r_[S["c"]["d_pc"], S["c"]["d_pc"]]
    G = st["phot_g_mean_mag"] + cs["dG"]
    idx = rng.integers(0, pat["t"].shape[0], n2)
    D1 = rng.chisquare(2, n2); D2 = rng.chisquare(2, n2); D3 = rng.chisquare(E.N_TR - 9, n2)
    if "el_Pyr" not in cs:                         # no population (P-0, boost templates): no companion anywhere
        assert not np.any(cs["has"])
        return D1, D2, D3, np.zeros(n2, bool)
    has = np.asarray(cs["has"], bool) & np.isfinite(cs["el_Pyr"]) & (cs["el_Pyr"] > 0)
    w = np.flatnonzero(has)
    if len(w):
        x, y = E.kepler_offsets(cs["el_Pyr"][w], cs["el_e"][w], cs["el_a"][w], np.arccos(np.clip(cs["el_ci"][w], -1, 1)),
                                cs["el_Om"][w], cs["el_om"][w], cs["el_M0"][w], pat["t"][idx[w]])
        fac = (cs["el_fac"][w] * 1000.0 / d[w])[:, None]
        sig = L.W.sigma_pm(G[w], True) * E.FAC_REAL * E.FAC_INFL
        sh = E.star_stats(pat, idx[w], sig, fac * x, fac * y, rng)
        D1[w], D2[w], D3[w] = sh["D1"], sh["D2"], sh["D3"]
    return D1, D2, D3, has


def rv_status(S, sky, cs, seed):
    st = S["st"]
    grvs_m = R.grvs_est(st["phot_g_mean_mag"] + cs["dG"], st["bp_rp"])
    elig = st["elig"] & (grvs_m < 14.0)
    ep = R.mock_epochs(sky, np.random.default_rng([seed, 11]), "central", grvs_m, elig)   # DR4RVV1 forecast's stream
    status = np.full(2 * S["n"], "NE", dtype=object)
    for j in range(2 * S["n"]):
        if ep[j] is not None:
            status[j] = R.star_test(*ep[j])["status"]
    return status


def one_sky(h, k, S, pool, mods, sf, pat, dets):
    path = os.path.join(WORK, f"{h}_{k:03d}.json")
    if os.path.exists(path):
        return json.load(open(path))
    pop, tmpl = FC.hyp_def(h, sf)
    seed = FC.SEED0 + 1000 * FC.HYPS[h] + k
    txt, ki, _, _ = L.run_sky(S, pool, pop, seed, tmpl)
    sky = FC.LAST[0]
    rdr = list(csv.reader(io.StringIO(txt))); header, rows = rdr[0], rdr[1:]
    n = S["n"]
    cs = L.cat_star(*sky.cs)
    D1, D2, D3, has = ea_stats(S, cs, pat, np.random.default_rng([seed, 51]))
    fl3 = dets[0.03].flag(D1, D2, D3); fl10 = dets[0.10].flag(D1, D2, D3)
    rvs = rv_status(S, sky, cs, seed)
    a, b = ki, n + ki
    sel = {"R": np.ones(len(ki), bool),
           "E3": ~fl3[a] & ~fl3[b],
           "E10": ~fl10[a] & ~fl10[b],
           "RVX": (rvs[a] != "FAIL") & (rvs[b] != "FAIL"),
           "PERF": ~has[a] & ~has[b]}
    sel["E3RVX"] = sel["E3"] & sel["RVX"]
    out = dict(hyp=h, k=k, seed=seed, N=int(len(ki)), lists={},
               book=dict(comp_stars=int(has.sum()), comp_flag3=int((has & fl3).sum()), single_flag3=int((~has & fl3).sum()),
                         single=int((~has).sum()), comp_flag10=int((has & fl10).sum()),
                         comp_rvfail=int((has & (rvs == "FAIL")).sum()),
                         comp_either=int((has & (fl3 | (rvs == "FAIL"))).sum()),
                         pairs_comp=int((has[a] | has[b]).sum())))
    for li, name in enumerate(LISTS):
        f = FC.fit_rows(header, rows, sel[name], mods, np.random.default_rng([seed, 61, li]))
        out["lists"][name] = dict(n=int(sel[name].sum()), pairs_comp=int((sel[name] & (has[a] | has[b])).sum()),
                                  g={ft: f[ft]["g"] for ft in ("canonical", "alt") if ft in f})
    os.makedirs(WORK, exist_ok=True)
    L.jdump(out, path)
    return out


def summarize(sk, lines):
    res = {}
    for ft, hb in (("canonical", "TRc"), ("alt", "TRa")):
        res[ft] = {}
        lines.append(f"[{ft}]  list     N(H_N)  comp pairs  mu_N    sd_N    mu_B    sd_B    P0 mean  S      | shift vs R under H_N "
                     f"(mean, sd)  under H_B (mean)  S_new")
        for name in LISTS:
            def gs(h, nm=name):
                return np.array([x["lists"][nm]["g"][ft] for x in sk[h] if ft in x["lists"][nm]["g"]])
            gN, gB, g0 = gs("PDR4"), gs(hb), gs("P0")
            dN = gs("PDR4") - np.array([x["lists"]["R"]["g"][ft] for x in sk["PDR4"]])
            dB = gs(hb) - np.array([x["lists"]["R"]["g"][ft] for x in sk[hb]])
            Sx = (gB.mean() - gN.mean()) / gN.std(ddof=1)
            Snew = ((dB.mean() - dN.mean()) / dN.std(ddof=1)) if name != "R" and dN.std(ddof=1) > 0 else float("nan")
            nN = np.mean([x["lists"][name]["n"] for x in sk["PDR4"]])
            cN = np.mean([x["lists"][name]["pairs_comp"] for x in sk["PDR4"]])
            res[ft][name] = dict(N=float(nN), pairs_comp=float(cN), mu_N=float(gN.mean()), sd_N=float(gN.std(ddof=1)),
                                 mu_B=float(gB.mean()), sd_B=float(gB.std(ddof=1)), P0_mean=float(g0.mean()), S=float(Sx),
                                 shift_N=float(dN.mean()), shift_N_sd=float(dN.std(ddof=1)), shift_B=float(dB.mean()),
                                 S_new=float(Snew), T_list="PASS" if 0.95 <= g0.mean() <= 1.05 else "FAIL",
                                 word_if=("NO POWER" if Sx < 2 else "power"))
            r = res[ft][name]
            lines.append(f"        {name:6s} {nN:7.0f}  {cN:9.0f}  {r['mu_N']:.4f}  {r['sd_N']:.4f}  {r['mu_B']:.4f}  {r['sd_B']:.4f}  "
                         f"{r['P0_mean']:.4f}  {Sx:5.2f}  | {r['shift_N']:+.4f} {r['shift_N_sd']:.4f}   {r['shift_B']:+.4f}   "
                         f"{Snew:5.2f}" + ("  NO POWER" if Sx < 2 else ""))
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nsky", type=int, default=32)
    a = ap.parse_args()
    t0 = time.time()
    sf = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))["sf_dr4"]
    S = R.load_sample_rv(); pool = L.load_pool(); mods = L.models()
    R.range_table()
    pat = E.make_patterns(256, seed=PAT_SEED)
    dets = {0.03: Det(0.03), 0.10: Det(0.10)}
    sk = {h: [] for h in HYPS}
    for h in HYPS:
        for k in range(a.nsky):
            if L.stopping():
                print("SIGTERM: stopping cleanly", flush=True); return
            sk[h].append(one_sky(h, k, S, pool, mods, sf, pat, dets))
            print(f"  {h} {k} ({time.time() - t0:.0f} s)", flush=True)
    lines = ["DR4EA1 forecast power S of the epoch-astrometry screen (ea1_power_s.py). " + NOTE,
             f"skies per hypothesis: {a.nsky} (P-0, P-DR4 sf {sf:.4f}, TRc, TRa); seeds as DR4RVV1's forecast; planning detector, "
             f"k = {K_PLAN}; FAR 3 % primary"]
    bk = {h: {kk: float(np.mean([x["book"][kk] for x in sk[h]])) for kk in sk[h][0]["book"]} for h in HYPS}
    b = bk["PDR4"]
    lines.append(f"P-DR4 bookkeeping (mean per sky): stars with a companion {b['comp_stars']:.0f}; flagged at FAR 3 % "
                 f"{b['comp_flag3']:.0f} ({b['comp_flag3'] / b['comp_stars']:.3f}), at 10 % {b['comp_flag10'] / b['comp_stars']:.3f}; "
                 f"RV-FAIL {b['comp_rvfail'] / b['comp_stars']:.3f}; either (EA 3 % or RV) {b['comp_either'] / b['comp_stars']:.3f}; "
                 f"single stars flagged at 3 % {b['single_flag3'] / b['single']:.4f}; pairs holding a companion {b['pairs_comp']:.0f}")
    b0 = bk["P0"]
    lines.append(f"P-0 single stars flagged at 3 % {b0['single_flag3'] / b0['single']:.4f}")
    res = summarize(sk, lines)
    lines.append("S = (mu_B - mu_N) / sd_N; S < 2 is NO POWER (the velocity veto's line). S_new = (shift under H_B - shift under H_N) / "
                 "sd of the shift under H_N: what the list can add beyond the full-sample read already known.")
    lines.append(NOTE)
    lines.append(f"done ({time.time() - t0:.0f} s)")
    open(os.path.join(HERE, "ea1_power_s.out"), "w").write("\n".join(lines) + "\n")
    json.dump(dict(note=NOTE, nsky=a.nsky, sf=sf, k_plan=K_PLAN, bookkeeping=bk, power=res), open(os.path.join(HERE, "ea1_power_s.json"), "w"), indent=1)
    print("\n".join(lines), flush=True)


if __name__ == "__main__":
    main()
