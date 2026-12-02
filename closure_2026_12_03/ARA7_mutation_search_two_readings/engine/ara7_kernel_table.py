#!/usr/bin/env python3
"""ARA7 -- collect the kernel-only rows (ara7_kernel_only_*.json) into ara7_draws.csv and ara7_draws.md.
First failing gate in the frozen order (H0 applies only to clock-carried draws; these are not: clock off), G1, G3, G6, G2.
POST HOC readings are printed beside every row (the coordinator asked for both DR4 statistics for each kernel draw, also where the
draw stops earlier); they are never gates. The registered label is UNDECIDED: G15 NOT DECIDED.
Run: python3 ara7_kernel_table.py
"""
import csv
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
GH = {"canonical": (1.1375, 0.0629), "alt": (1.1575, 0.0572)}
CLEAN = {"canonical": (1.065, 0.065), "alt": (1.0775, 0.059)}
F = ("canonical", "alt")


def main():
    rows = []
    for p in sorted(glob.glob(os.path.join(HERE, "ara7_kernel_only_*.json"))):
        rows += json.load(open(p))
    order = ["mu_2", "mu_3", "mu_4", "mu_5", "mu_10", "beta_2.5", "mu_exp", "nu_RAR", "simple"]
    rows.sort(key=lambda r: (order.index(r["kernel"]), r["coupling"]))
    out = []
    for r in rows:
        g6w = "FAILS" if any(x[0] == "FAILS" for x in r["G6"]) else "PASSES"
        first, val = None, ""
        if r["G1"] == "FAILS":
            first, val = "G1", f"|Q2| {r['G1_overPark'][0]:.3g}x / {r['G1_overPark'][1]:.3g}x Park"
        elif r["G3"] == "FAILS":
            w = max(max(v) for f in F for v in r["G3_ratios"][f].values())
            first, val = "G3", f"worst planet ratio {w:.3g}"
        elif g6w == "FAILS":
            first, val = "G6", r["G6"][0][1]
        elif r["G2"] == "FAILS":
            gi = r["G2_interval"]; first, val = "G2", f"[{gi['canonical'][0]:.4f}, {gi['canonical'][1]:.4f}] / [{gi['alt'][0]:.4f}, {gi['alt'][1]:.4f}]"
        else:
            first, val = "SURVIVOR PENDING AUDIT", ""
        ga = {f: r["gamma_ara5"][f][0] for f in F}
        rd = r["read"]
        ap = all(1.10 <= ga[f] <= 1.15 and 0.01 <= rd[f]["pooled_excess"] <= 0.04 for f in F)
        b = all(ga[f] - 1 <= 0.01 for f in F)
        out.append(dict(
            draw=f"{r['kernel']} | {r['coupling']} | screen none | clock off | content none",
            first_failing_gate=first, value=val,
            H0_if_clock_carried=r["H0"][0],
            G1_over_Park=f"{r['G1_overPark'][0]:.3g} / {r['G1_overPark'][1]:.3g}", G1=r["G1"],
            G3=r["G3"], G3_worst=f"{max(max(v) for f in F for v in r['G3_ratios'][f].values()):.3g}",
            G6=f"{g6w} ({r['G6'][0][2]})", R=r["R"][:90],
            G2_estimator=f"[{r['G2_interval']['canonical'][0]:.4f}, {r['G2_interval']['canonical'][1]:.4f}] / [{r['G2_interval']['alt'][0]:.4f}, {r['G2_interval']['alt'][1]:.4f}]",
            G2=r["G2"],
            ph_gamma_ara5=f"{ga['canonical']:.4f} / {ga['alt']:.4f}",
            ph_dist_gammahat_total_sigma=f"{(ga['canonical'] - GH['canonical'][0]) / GH['canonical'][1]:+.2f} / {(ga['alt'] - GH['alt'][0]) / GH['alt'][1]:+.2f}",
            ph_dist_cleanest_third_sigma=f"{(ga['canonical'] - CLEAN['canonical'][0]) / CLEAN['canonical'][1]:+.2f} / {(ga['alt'] - CLEAN['alt'][0]) / CLEAN['alt'][1]:+.2f}",
            ph_rb_canonical=" ".join(f"{v:+.3f}" for v in rd["canonical"]["rb"]),
            ph_rb_alt=" ".join(f"{v:+.3f}" for v in rd["alt"]["rb"]),
            ph_pooled_excess=f"{rd['canonical']['pooled_excess']:+.4f} / {rd['alt']['pooled_excess']:+.4f}",
            ph_ara5_chi2_0=f"{rd['canonical']['chi2_0']:.1f} / {rd['alt']['chi2_0']:.1f}",
            ph_D1_cleanest_third=f"{rd['canonical']['ex_t1']:+.4f} / {rd['alt']['ex_t1']:+.4f} (lowest-acc {rd['canonical']['ex_cell']:+.4f} / {rd['alt']['ex_cell']:+.4f})",
            ph_mass_lo_minus_hi=f"{rd['canonical']['dmass']:+.4f} / {rd['alt']['dmass']:+.4f}",
            ph_aprime_D2="REPORTED under (a') POST HOC" if ap else "not reported",
            ph_b="REPORTED under (b) POST HOC" if b else "not reported",
            against_registered_label="not excluded (UNDECIDED: gamma-hat crosses neither exclusion line)",
            G15="NOT DECIDED"))
    keys = list(out[0].keys())
    with open(os.path.join(HERE, "ara7_draws.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); [w.writerow(o) for o in out]
    md = ["# ARA7 draws table: kernel-only draws (screen none, content none, clock off)", "",
          "POST HOC columns (ph_) are information beside the gates, never gates. The registered label is UNDECIDED; G15 NOT DECIDED.", "",
          "| draw | first failing gate | value | G1 /Park can / alt | G3 worst | G6 | G2 estimator [tm, corr] can / alt | gamma_v ARA5 can / alt | dist. gamma-hat (total sigma) | dist. cleanest third | pooled excess | chi2_0 | D1 cleanest third | (a') D2 | (b) | H0 if clock-carried |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for o in out:
        md.append(f"| {o['draw']} | {o['first_failing_gate']} | {o['value']} | {o['G1_over_Park']} | {o['G3_worst']} | {o['G6']} | {o['G2_estimator']} | {o['ph_gamma_ara5']} | {o['ph_dist_gammahat_total_sigma']} | {o['ph_dist_cleanest_third_sigma']} | {o['ph_pooled_excess']} | {o['ph_ara5_chi2_0']} | {o['ph_D1_cleanest_third']} | {o['ph_aprime_D2']} | {o['ph_b']} | {o['H0_if_clock_carried']} |")
    md += ["", "Seven binned r_b (canonical; alt in the CSV):", ""]
    for o in out:
        md.append(f"- {o['draw']}: {o['ph_rb_canonical']}")
    open(os.path.join(HERE, "ara7_draws.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
