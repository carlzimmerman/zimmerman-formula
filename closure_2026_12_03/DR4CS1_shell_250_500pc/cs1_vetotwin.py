#!/usr/bin/env python3
"""DR4CS1 G-veto twin (FROZEN_CRITERIA.md section 5; draft 4.4): plant the companion template's companions on 10 % of a mock
population and check that Q1-Q3 cut them at the injection-predicted rate within 2 sigma.

Mock population: real FIELD stars of the 250 pc base extract (their G, BP-RP, parallax, sky position; no velocity), each given a
wide-pair separation drawn from the 250 pc catalogue's separations (for the template's s / 3 stability limit). The unplanted 90 %
carry no companion; the planted 10 % carry one drawn from the frozen source distribution (cs1_h4.draw_companions with force).
Each star's RUWE, S and absolute magnitude come from the template's response (cs1_h4.star_response).

Observed rate: the planted stars that survive the registered cuts the template models (RUWE < 1.4, ipd, triple search, the
multiple-star detection) are written as catalogue-like star rows (G, BP-RP, parallax, RA, Dec, RUWE; M_G = the field ridge at
the star's own cell + delta_0 + Delta M_G) and passed through the SCORING path, cs1_field.query_cuts with the committed field
tables (Q1 at q_R, the ridge lookup, Q3's cell medians). Fraction failing any of Q1, Q2, Q3.
Predicted rate: an independent injection (other seed, 5 x as many planted stars) through the template's own threshold logic
(cs1_h4.Model). PASS if |observed - predicted| < 2 sqrt(sigma_obs^2 + sigma_pred^2) (binomial sigmas) for the rate of any cut AND for Q1, Q2
and Q3 separately (reading, DEPARTURES), in both rows:
  row A  the population at its own distances (< 250 pc);
  row B  the same stars moved to 250-500 pc (uniform in volume; G and parallax rescaled), 250 pc tables with the distance bin
         clipped (the shell's own tables replace them at S7).
Twin that must bite: CS1_VETOTWIN_MUTATE=1 drops the companions' RUWE response in the scoring path (the planted stars keep their
no-companion RUWE); the gate must FAIL.

  python3 -I -B cs1_vetotwin.py              -> cs1_vetotwin.out
  CS1_VETOTWIN_MUTATE=1 python3 -I -B cs1_vetotwin.py   -> cs1_vetotwin_MUTATE.out
kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_field as CF  # noqa: E402
import cs1_h4 as H4  # noqa: E402

MUT = os.environ.get("CS1_VETOTWIN_MUTATE") == "1"
SEED = 20261203700
N_POP, F_PLANT, N_PRED = 40_000, 0.10, 20_000


def population(B, fidx, rng, shell):
    pick = rng.choice(fidx, N_POP, replace=False)
    G = B["phot_g_mean_mag"][pick].astype(float); col = B["bp_rp"][pick].astype(float); plx = B["parallax"][pick].astype(float)
    ra, dec = B["ra"][pick], B["dec"][pick]
    if shell:
        dnew = (rng.uniform(250.0 ** 3, 500.0 ** 3, N_POP)) ** (1 / 3)
        G = G + 5 * np.log10(dnew * plx / 1000.0); plx = 1000.0 / dnew
    d = 1000.0 / plx
    keep = (G < 17) & np.isfinite(col)
    return dict(G=G[keep], col=col[keep], plx=plx[keep], d=d[keep], ra=ra[keep], dec=dec[keep])


def main():
    out = []
    P = lambda s: (print(s, flush=True), out.append(s))
    calib = json.load(open(H4.CALIB))
    mod = H4.Model(H4.TABLES250, calib)
    T = mod.T
    P(f"DR4CS1 cs1_vetotwin.py: G-veto twin{' [MUTATED: companions RUWE response dropped in the scoring path; must FAIL]' if MUT else ''}.")
    P(f"tables {CF.rel(H4.TABLES250)} sha256 {CF.sha256(H4.TABLES250)}; template calibration {CF.rel(H4.CALIB)} sha256 {CF.sha256(H4.CALIB)}")
    P(f"q_R {T['q_R']:.3f}; population {N_POP} field stars per row, planted {F_PLANT:.0%}; prediction from {N_PRED} independently planted stars")
    B = CF.load_base(cols=("source_id", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ra", "dec", "ruwe"))
    fidx = np.load(os.path.join(CF.SCR, "cs1_field_250pc_stars.npz"))["field_idx"]
    sep = CF.read_pair_ids(CF.CAT250, cols=("source_id1", "source_id2", "sep_kAU"))["sep_kAU"] * 1e3
    # a query table in cs1_field's own form (the scoring path): Q1 at q_R only, the ridge, Q3 cell medians
    TQ = dict(drange=T["drange"], qs=np.array([T["q_R"]]), cmap=T["cmap"], Q1T=T["Q1_thr"][:, None], ridge=T["ridge"],
              cmap3=T["cmap3"], Q3T=T["Q3T"])
    rows = {}
    ok_all = True
    for row, shell in (("A_250pc", False), ("B_shell_250_500", True)):
        rng = np.random.default_rng(SEED + (1 if shell else 0))
        pop = population(B, fidx, rng, shell)
        n = len(pop["G"])
        s_au = rng.choice(sep, n)
        Mv = H4.wbp.mass_of_MG(pop["G"] - 5 * np.log10(pop["d"] / 10))
        plant = rng.random(n) < F_PLANT
        r = H4.star_response(mod, Mv, pop["G"], pop["col"], pop["d"], s_au, np.random.default_rng(SEED + 10 + int(shell)), force=plant)
        reg = ~(r["f7"] | r["f8"] | r["f13"] | r["nss"])
        # scoring path: catalogue-like rows
        iG, iC, iD, _ = CF.raw_bins(pop["G"], pop["col"], pop["d"], T["drange"])
        ridge, lev = CF.ridge_lookup(T["ridge"], np.zeros(n), pop["col"], iD, pop["ra"], pop["dec"])
        MG_syn = ridge + r["delta0"] + r["dMG"]
        Gb = pop["G"] + r["dMG"]
        ruwe = np.sqrt(np.maximum(r["ruwe"] ** 2 - r["exc"], 0)) if MUT else r["ruwe"]
        # rows: blended G (the cells, as the template uses), the star's own parallax (the distance cell), synthetic RUWE and S.
        # Q1 and Q3 come from query_cuts; Q2 from the same ridge lookup with the synthetic M_G (a parallax carrying M_G would
        # move the star's distance cell).
        Bq = dict(phot_g_mean_mag=Gb, bp_rp=pop["col"], parallax=pop["plx"], ra=pop["ra"], dec=pop["dec"], ruwe=ruwe)
        TQ["S"] = r["S"]
        q = CF.query_cuts(TQ, Bq, np.arange(n), T["q_R"])
        # Q2 in the scoring path compares the row's M_G with the ridge; the row's M_G is the synthetic M_G_syn
        rq, _ = CF.ridge_lookup(T["ridge"], MG_syn, pop["col"], iD, pop["ra"], pop["dec"])
        q2 = np.isfinite(rq) & (MG_syn >= rq - CF.OVERLUM)
        cut = ~(q["Q1"] & q2 & q["Q3"])
        A = plant & reg; Bn = ~plant & reg
        f_obs = float(cut[A].mean()); s_obs = math.sqrt(f_obs * (1 - f_obs) / A.sum())
        f_base = float(cut[Bn].mean())
        # prediction: independent injection through the template's own logic (cs1_h4.Model thresholds and the -0.35 rule)
        prng = np.random.default_rng(SEED + 100 + int(shell))
        pp = population(B, fidx, prng, shell)
        m_ = len(pp["G"]); k_ = min(N_PRED, m_)
        sel = prng.choice(m_, k_, replace=False)
        pp = {kk: v[sel] for kk, v in pp.items()}
        rp = H4.star_response(mod, H4.wbp.mass_of_MG(pp["G"] - 5 * np.log10(pp["d"] / 10)), pp["G"], pp["col"], pp["d"],
                              prng.choice(sep, k_), np.random.default_rng(SEED + 200 + int(shell)), force=np.ones(k_, bool))
        regp = ~(rp["f7"] | rp["f8"] | rp["f13"] | rp["nss"])
        cutp = ~(rp["Q1"] & rp["Q2"] & rp["Q3"])
        f_pred = float(cutp[regp].mean()); s_pred = math.sqrt(f_pred * (1 - f_pred) / regp.sum())
        byp = {nm: float((~rp[nm][regp]).mean()) for nm in ("Q1", "Q2", "Q3")}
        rp0 = H4.star_response(mod, H4.wbp.mass_of_MG(pp["G"] - 5 * np.log10(pp["d"] / 10)), pp["G"], pp["col"], pp["d"],
                               prng.choice(sep, k_), np.random.default_rng(SEED + 300 + int(shell)), force=np.zeros(k_, bool))
        f_pred0 = float((~(rp0["Q1"] & rp0["Q2"] & rp0["Q3"])).mean())
        z = (f_obs - f_pred) / math.hypot(s_obs, s_pred)
        by = {nm: float((~q[nm][A]).mean()) for nm in ("Q1", "Q3")}
        by["Q2"] = float((~q2[A]).mean())
        zc = {}
        for nm in ("Q1", "Q2", "Q3"):
            so, sp_ = math.sqrt(by[nm] * (1 - by[nm]) / A.sum()), math.sqrt(byp[nm] * (1 - byp[nm]) / regp.sum())
            zc[nm] = (by[nm] - byp[nm]) / math.hypot(so, sp_)
        ok = abs(z) < 2 and all(abs(v) < 2 for v in zc.values())
        ok_all &= ok
        P(f"[{row}] population {n} stars, planted {int(plant.sum())}, planted and surviving the modelled registered cuts {int(A.sum())}")
        P(f"[{row}] observed (scoring path): planted stars cut by Q1-Q3 {f_obs:.4f} +- {s_obs:.4f} (Q1 {by['Q1']:.3f}, Q2 {by['Q2']:.3f}, "
          f"Q3 {by['Q3']:.3f}); unplanted stars cut {f_base:.4f}")
        P(f"[{row}] predicted (template injection, {int(regp.sum())} planted survivors): {f_pred:.4f} +- {s_pred:.4f}; no-companion stars "
          f"{f_pred0:.4f}; per cut Q1 {byp['Q1']:.3f}, Q2 {byp['Q2']:.3f}, Q3 {byp['Q3']:.3f}")
        P(f"[{row}] z (observed - predicted): any cut {z:+.2f}; Q1 {zc['Q1']:+.2f}, Q2 {zc['Q2']:+.2f}, Q3 {zc['Q3']:+.2f} -> {'PASS' if ok else 'FAIL'} "
          f"(every |z| < 2)")
        rows[row] = dict(n=n, planted=int(plant.sum()), planted_surviving=int(A.sum()), f_obs=f_obs, s_obs=s_obs, f_base_obs=f_base,
                         f_pred=f_pred, s_pred=s_pred, f_pred_no_companion=f_pred0, z=z, ok=ok, by_cut_obs=by,
                         by_cut_pred=byp, z_by_cut=zc)
    word = "PASS" if ok_all else "FAIL"
    P(f"G-VETO TWIN: {word}")
    res = dict(word=word, mutated=MUT, rows=rows, tables_sha256=CF.sha256(H4.TABLES250), calib_sha256=CF.sha256(H4.CALIB),
               code_sha256=dict(H4.dep_hashes(), **{"cs1_vetotwin.py": CF.sha256(os.path.abspath(__file__))}),
               rule="planted companions on 10 % of a mock population are cut by Q1-Q3 at the injection-predicted rate within 2 sigma "
                    "(reading: the rate of any cut and of each cut separately, every |z| < 2, in both rows)")
    nm = "cs1_vetotwin_MUTATE" if MUT else "cs1_vetotwin"
    open(os.path.join(HERE, nm + ".out"), "w").write("\n".join(out) + "\n")
    json.dump(res, open(os.path.join(HERE, nm + ".json"), "w"), indent=1)
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
