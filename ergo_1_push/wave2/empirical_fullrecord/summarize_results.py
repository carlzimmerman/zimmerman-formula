#!/usr/bin/env python3
"""Render the W2-C machine results as a compact markdown report.

Run after results.json has been through recompute_verdicts.py, the independent
verifier, and verify_nfw.py.  The report is descriptive; the parent reads it
before writing any physics conclusion.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def f(x, n=3):
    if x is None:
        return "—"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return str(x)
    return f"{x:.{n}f}"


def main():
    res = json.loads((HERE / "results.json").read_text())
    ind_path = HERE / "verification_independent.json"
    nfw_path = HERE / "verification_nfw.json"
    ind = json.loads(ind_path.read_text()) if ind_path.exists() else None
    nfw = json.loads(nfw_path.read_text()) if nfw_path.exists() else None
    L = []
    L.append("# ERGO1 wave 2 — full-record SPARC result (W2-C)")
    L.append("")
    L.append("Generated from `results.json` after the independent parser/optimizer checks. "
             "The fit is the record's algebraic RAR prescription with the exact `D0/eps` "
             "branches, not the exact static disc equation.  Information only; adopts nothing; "
             "moves no gate word; `kappa = 1/2`, `5.41`, and `L*` FITTED; footings never pooled.")
    L.append("")
    L.append(f"Runtime: {f(res.get('runtime_seconds'), 1)} s. "
             f"Baseline: {res['sample']['baseline_n_galaxies']} galaxies / "
             f"{res['sample']['baseline_n_rows']} rows. "
             f"Q=1: {res['sample']['q1_n_galaxies']} / {res['sample']['q1_n_rows']}. "
             f"min-5: {res['sample']['min5_n_galaxies']} / {res['sample']['min5_n_rows']}.")
    L.append("")
    L.append("AIC below is the frozen `chi2_total + 2p`. `AIC_NLL` adds the "
             "log-determinant of the error covariance, which the fit itself minimises. "
             "The two are reported separately because a free error floor can otherwise "
             "lower chi-square without paying its normalisation cost.")
    for fname, block in res["footings"].items():
        L.append("")
        L.append(f"## {fname} footing (`a0 = {block['a0']:.4e}` m/s^2)")
        L.append("")
        L.append("| model | chi2_data | dof | chi2/dof | chi2_total | AIC | AIC_NLL | s (km/s) | Ud | Ub | Ug | converged |")
        L.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for m in FR_ORDER:
            e = block["models"][m]
            b = e["best_fit"]
            L.append(
                f"| {m} | {f(e['chi2_data'],1)} | {e['dof_data']} | "
                f"{f(e['chi2_data_per_dof'])} | {f(e['chi2_total'],1)} | "
                f"{f(e['aic'],1)} | {f(e.get('aic_nll'),1)} | {f(b['s_kms'])} | "
                f"{f(b['upsilon_d'])} | {f(b['upsilon_b'])} | {f(b['upsilon_g'])} | "
                f"{f(e['checks']['ok'])} |")
        v = block["verdicts"]
        L.append("")
        L.append("### Frozen decision rules (sign-corrected labels)")
        L.append("")
        L.append(f"- `full` vs `eps0`: {v['full_vs_eps0']['reading']}; "
                 f"Delta AIC = {f(v['full_vs_eps0']['delta_aic'])}; "
                 f"Delta chi2_data = {f(v['full_vs_eps0']['delta_chi2_data'])}; "
                 f"Delta AIC_NLL = {f(v['full_vs_eps0'].get('delta_aic_nll'))} "
                 f"({v['full_vs_eps0'].get('reading_nll', '—')}).")
        for other in ("a0line", "mond_nu", "newton", "nfw"):
            q = v[f"full_vs_{other}"]
            L.append(f"- `full` vs `{other}`: {q['reading']}; "
                     f"Delta AIC = {f(q['delta_aic'])}; "
                     f"Delta chi2_data = {f(q['delta_chi2_data'])}; "
                     f"Delta AIC_NLL = {f(q.get('delta_aic_nll'))} "
                     f"({q.get('reading_nll', '—')}).")
        L.append(f"- Absolute adequacy: **{v['absolute']['reading']}** "
                 f"(all primary chi2/dof <= 1.5).")
        cv = v["calm_validity"]
        L.append(f"- Calm validity: **{cv['reading']}**; counts = {cv['counts']}; "
                 f"threshold fraction = {f(cv['frac_threshold_rows'])}; "
                 f"galaxies with threshold rows = {cv['galaxies_with_threshold_rows']}.")
        L.append(f"- Mutation audit: **{v['calm_rule_matters']['reading']}**; "
                 f"chi2(full)-chi2(outer_only) = {f(v['calm_rule_matters']['delta'])}; "
                 f"VIOLATION rows = {v['calm_rule_matters']['violation_rows']}.")
        L.append(f"- Fragility: **{v['fragility']['reading']}**; "
                 f"reversed rows = {v['fragility']['reversed_rows']}.")
        L.append("")
        L.append("### Robustness and mutations")
        L.append("")
        L.append("| row | chi2_data | chi2/dof | AIC | AIC_NLL | s | converged |")
        L.append("|---|---:|---:|---:|---:|---:|---|")
        for section in ("robustness", "mutations"):
            for key, e in block.get(section, {}).items():
                L.append(
                    f"| {section}:{key} | {f(e['chi2_data'],1)} | "
                    f"{f(e['chi2_data_per_dof'])} | {f(e['aic'],1)} | "
                    f"{f(e.get('aic_nll'),1)} | {f(e['best_fit']['s_kms'])} | "
                    f"{f(e['checks']['ok'])} |")
        if ind and fname in ind.get("footings", {}):
            L.append("")
            L.append("### Independent algebraic-kernel refit")
            L.append("")
            L.append("| model | reported chi2 | independent chi2 | relative diff | max parameter diff (dex) |")
            L.append("|---|---:|---:|---:|---:|")
            for m, q in ind["footings"][fname].items():
                if "skipped" in q:
                    L.append(f"| {m} | — | — | — | {q['skipped']} |")
                    continue
                L.append(
                    f"| {m} | {f(q['reported_chi2_data'],1)} | "
                    f"{f(q['independent_chi2_data_at_reported'],1)} | "
                    f"{q['rel_diff']:.2e} | {q['max_abs_theta_difference']:.4f} |")
        if nfw and fname in nfw.get("footings", {}):
            q = nfw["footings"][fname]
            L.append("")
            L.append("### Independent NFW profile at the reported globals")
            L.append("")
            L.append(f"Reported chi2_data = {f(q['reported_chi2_data'],1)}; "
                     f"independent = {f(q['independent_chi2_data_at_reported_globals'],1)}; "
                     f"relative difference = {q['rel_diff_chi2_data']:.2e}; "
                     f"chi2_prior relative difference = {q['rel_diff_chi2_prior']:.2e}; "
                     f"all per-galaxy fits succeeded = {q['all_success']}.")
    L.append("")
    L.append("## Scope and interpretation")
    L.append("")
    L.append("This is a relative kernel/RAR comparison plus an absolute-fit report. "
             "A `PREFERRED` label is not confirmation of the record, a covariant completion, "
             "or any gate word. The exact non-spherical static equation, the HFA1-class "
             "obstruction, and the charge/mass insertion are separate results in "
             "`WAVE2_THEORY.md`. The local lensing products remain `NOT TESTABLE`.")
    L.append("")
    L.append("Termination: W2-C result; no adoption; no gate movement; footings never pooled.")
    out = HERE.parents[1] / "WAVE2_EMPIRICAL.md"
    out.write_text("\n".join(L) + "\n")
    print(out)


FR_ORDER = ["full", "eps0", "a0line", "mond_nu", "newton", "nfw"]


if __name__ == "__main__":
    main()
