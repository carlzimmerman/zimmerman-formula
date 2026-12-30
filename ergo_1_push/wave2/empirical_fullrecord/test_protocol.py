#!/usr/bin/env python3
"""W2-C non-graded verification suite: syntax + synthetic known answers only.

Nothing here reads or fits a SPARC rotation-curve outcome.  The only SPARC
access is the row/column count of the parser check mandated by the brief
(153 galaxies / 3168 rows; 93 / 2062 for the Q == 1 comparability row).

Run:  python3 -B ergo_1_push/wave2/empirical_fullrecord/test_protocol.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import fullrecord as FR  # noqa: E402
import verify_fullrecord as VF  # noqa: E402

checks = []


def ck(name, cond, detail=""):
    checks.append((name, bool(cond), detail))
    print(("PASS  " if cond else "FAIL  ") + name + ("   " + detail if detail else ""))


def main():
    out = {}

    # ---------------------------------------------------------------- parsers
    cc = VF.cross_check()
    out["parser"] = cc
    ck("parser baseline is 153 galaxies / 3168 rows",
       cc["parser1_n_gal"] == 153 and cc["parser1_n_rows"] == 3168,
       f'{cc["parser1_n_gal"]} / {cc["parser1_n_rows"]}')
    ck("second parser agrees on the baseline",
       cc["parser2_n_gal"] == 153 and cc["parser2_n_rows"] == 3168
       and cc["names_identical"] and cc["max_abs_row_difference"] == 0.0
       and cc["max_abs_metadata_difference"] == 0.0)
    cnt = FR.counts_report()
    out["counts"] = {k: v for k, v in cnt.items() if k != "baseline_names"}
    ck("Q==1 comparability row is 93 galaxies / 2062 rows",
       cnt["q1_n_galaxies"] == 93 and cnt["q1_n_rows"] == 2062,
       f'{cnt["q1_n_galaxies"]} / {cnt["q1_n_rows"]}')
    ck("metadata rows = 175", cnt["n_meta_rows"] == 175)

    # ------------------------------------------------------------ law selftest
    st = FR.selftest()
    out["law_selftest"] = st
    t1 = st["T1_record_law"]
    ck("eps=0, D0=0 reproduces the wave-1 form-B branch exactly",
       t1["eps0_eq_formB_max_rel"] < 1e-15, f'{t1["eps0_eq_formB_max_rel"]:.2e}')
    ck("outer branch is a solution of the record relation (round trip)",
       t1["outer_roundtrip_max_rel"] < 1e-12, f'{t1["outer_roundtrip_max_rel"]:.2e}')
    ck("outer branch quadratic residual is zero",
       t1["outer_quadratic_max_rel"] < 1e-14, f'{t1["outer_quadratic_max_rel"]:.2e}')
    ck("threshold branch exists and obeys D = D0 + eps x",
       t1["threshold_branch_exists"] and t1["threshold_D_equals_D0_plus_eps_x"] < 1e-15,
       f'{t1["threshold_D_equals_D0_plus_eps_x"]:.2e}')
    ck("branches join continuously at u_min",
       t1["junction_jump"] < 1e-12, f'{t1["junction_jump"]:.2e}')
    ck("no outer-branch element below u_min; no violation in the full law",
       t1["outer_below_umin_count"] == 0 and t1["violation_count"] == 0)
    ck("the forbidden mutation does produce violations",
       t1["mutation_violations"] > 0, f'{t1["mutation_violations"]} grid points')
    ck("outer branch is monotone where it is used",
       t1["outer_derivative_min"] > 0, f'{t1["outer_derivative_min"]:.4f}')
    ck("analytic dg/dgN matches central differences",
       t1["dg_dgN_max_rel"] < 1e-6, f'{t1["dg_dgN_max_rel"]:.2e}')
    ck("record law has a floor g -> a0 D0/(1-eps) as u -> 0",
       abs(t1["full_x_floor"] - t1["full_floor_predicted"]) < 1e-12,
       f'{t1["full_x_floor"]:.6f}')
    ck("eps=0 deep-MOND limit x = sqrt(u) holds",
       t1["eps0_deep_mond_x_over_sqrtu_max_dev"] < 1e-5,
       f'{t1["eps0_deep_mond_x_over_sqrtu_max_dev"]:.2e}')
    ck("strong-field limit matches (u+1)/(1-eps)",
       abs(t1["strong_field_ratio"] - 1.0) < 1e-12)

    t2 = st["T2_kernels"]
    ck("a0-line quadratic identity", t2["a0line_quad_max"] < 1e-14)
    ck("newton exact", t2["newton_exact"] == 0.0)
    ck("McGaugh nu kernel matches nu(y) gN", t2["mond_nu_form_max_rel"] < 1e-9,
       f'{t2["mond_nu_form_max_rel"]:.2e}')
    t3 = st["T3_nfw"]
    ck("NFW V^2 equals G M(<r)/r", t3["max_rel_vs_enclosed_mass"] < 1e-12,
       f'{t3["max_rel_vs_enclosed_mass"]:.2e}')
    ck("NFW V(r200) equals V200", abs(t3["v_at_r200_over_v200"] - 1.0) < 1e-12)

    t4 = st["T4_jacobian_max_rel_err"]
    worst = max(t4[m]["max"] for m in t4)
    ck("analytic Jacobian vs central differences, all models", worst < 1e-5,
       f"worst {worst:.2e}")

    t5 = st["T5_synthetic_recovery"]
    ck("synthetic recovery converges for all baryonic kernels",
       all(t5[m]["converged"] for m in t5))
    ck("synthetic recovery chi2 per row is ~1",
       all(0.7 < t5[m]["chi2_per_row"] < 1.3 for m in t5),
       ", ".join(f'{m}={t5[m]["chi2_per_row"]:.3f}' for m in t5))

    t6b = st["T6b_rule_on_grid"]
    ck("threshold mask equals the mutation's violation mask on the grid",
       t6b["threshold_mask_matches_violation_mask"])
    ck("outer branch agrees with the full law away from the threshold",
       t6b["max_abs_x_difference_where_outer"] < 1e-12)
    ck("outer branch is materially wrong inside the threshold window",
       t6b["max_rel_x_difference_where_threshold"] > 0.5,
       f'{t6b["max_rel_x_difference_where_threshold"]:.3f}')
    ck("mutation's D falls below D0", t6b["mutation_D_below_D0_min"] < FR.D0_PRIMARY)

    t6c = st["T6c_threshold_regime_fit"]
    ck("threshold-regime end-to-end fit converges",
       t6c["converged"] and t6c["frac_threshold_rows"] > 0.2,
       f'frac_threshold={t6c["frac_threshold_rows"]:.2f}')

    t7 = st["T7_nuisance_recovery"]
    ck("distance nuisance recovery", t7["d_t_rms"] < 0.02 and t7["converged"],
       f'{t7["d_t_rms"]:.4f} dex')
    ck("inclination nuisance recovery", t7["d_inc_rms"] < 2.5,
       f'{t7["d_inc_rms"]:.3f} deg')
    ck("swap symmetry of Upsilon_d / Upsilon_b", st["T8_swap_symmetry"]["max_abs"] < 1e-12)
    ck("generic identities", all(st["T9_identities"].values()))

    # ------------------------------------------------- independent implementation
    vi = VF.selftest()
    out["independent_selftest"] = vi
    ck("independent parser agrees (153/3168)",
       vi["parser_cross_check"]["baseline_match"])
    for tag in ("full", "eps0", "eps_only", "D0_only"):
        ck(f"bisection inversion matches closed form ({tag})",
           vi[f"kernel_cross_{tag}"]["max_rel"] < 1e-9
           and vi[f"kernel_cross_{tag}"]["regimes_identical"],
           f'{vi[f"kernel_cross_{tag}"]["max_rel"]:.2e}')
    for tag in ("a0line", "mond_nu", "newton"):
        ck(f"independent kernel matches ({tag})",
           vi[f"kernel_cross_{tag}"]["max_rel"] < 1e-9)
    e2e = vi["end_to_end"]
    ck("independent profile reproduces chi2_data at the primary optimum",
       e2e["rel_diff_chi2_data"] < 1e-3, f'{e2e["rel_diff_chi2_data"]:.2e}')
    ck("independent optimizer returns the same parameters",
       e2e["max_abs_theta_difference"] < 0.02,
       f'{e2e["max_abs_theta_difference"]:.4f} dex')

    # ------------------------------------------------------- pipeline dry run
    dr = FR.dryrun()
    out["dryrun"] = dr
    ck("dry run converges for every model and mutation",
       all(dr["models"][m]["converged"] for m in dr["models"])
       and all(dr["mutations"][m]["converged"] for m in dr["mutations"]))
    ck("dry run chi2_data ~ N_rows",
       abs(dr["models"]["full"]["chi2_data"] - dr["n_rows"]) < 1e-2,
       f'{dr["models"]["full"]["chi2_data"]:.4f} vs {dr["n_rows"]}')
    ck("dry run verdict block is populated",
       set(dr["verdicts"]) >= {"full_vs_eps0", "absolute", "calm_validity",
                               "calm_rule_matters"})

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    print(f"\n{n_pass}/{n_tot} checks PASS")
    out["_summary"] = dict(passed=n_pass, total=n_tot,
                           all_pass=bool(n_pass == n_tot),
                           failed=[n for n, ok, _ in checks if not ok])
    (HERE / "selftest.json").write_text(json.dumps(out, indent=2))
    print(f"wrote {HERE / 'selftest.json'}")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
