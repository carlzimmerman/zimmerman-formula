"""SSG1 summary: reads the lane's outputs and applies the frozen verdict rule per footing (FROZEN_CRITERIA.md, b257d549f9).
kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
Usage: python3 -I -B ssg1_summary.py > ssg1_summary.out"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = lambda n: json.load(open(os.path.join(HERE, n)))
sph, ka, mt2 = J("ssg1_sph.json"), J("ssg1_patch_ka.json"), J("ssg1_patch_mt2.json")
RADII = ("1.0", "3.0", "10.0", "30.0")
out = {}
print("SSG1 summary (criteria b257d549f9); kappa = 1/2 FITTED; footings never pooled; not theory closed\n")
for foot in ("canonical", "alt"):
    g = J(f"ssg1_patch_{foot}.json")
    ka_ok = sph["KA1"][foot]["PASS"] and ka["KA2"]["PASS"] and ka["KA3a"]["PASS"] and ka["KA3b"]["PASS"] and ka["KA4"]["PASS"]
    conv, worst, lines = True, 0.0, []
    print(f"== [{foot}]  (R - 1 at real stars, 0.5 Msun primary; blend stiffness; patch 128^3, 16 lambda)")
    print("  sys  r/kpc     x0   rho*/(Msun/pc^3)  spacing/pc  lambda_par/perp pc  N/lam^3   Pi/b(min)    R-1 base     PT2 grid     PT2 cont     grid96 chg   box24 chg   raw-blend   R-1 (1 Msun)")
    for syst in ("S", "D"):
        for r in RADII:
            row = g[f"{syst}|{r}"]; ru = row["runs"]; sc = row["scales_0.5"]
            b = ru["0.5|base"]; g96 = ru["0.5|grid96"]; b24 = ru["0.5|box24"]; raw = ru["0.5|base_raw"]; m1 = ru["1.0|base"]
            for x in (b, g96, b24, raw, m1):
                conv &= x["err"] <= 1e-10
            dg, db = abs(g96["R"] - b["R"]), abs(b24["R"] - b["R"])
            conv &= dg <= 1e-4 and db <= 1e-4
            worst = max(worst, abs(b["R_minus_1"]))
            if b["R_minus_1"] < -1e-3: lines.append(f"DEFICIT at {syst} {r} kpc: R = {b['R']:.6f}")
            if b["R_minus_1"] > 1e-3: lines.append(f"EXCESS at {syst} {r} kpc: R = {b['R']:.6f}")
            print(f"  {syst}   {float(r):5.1f}  {row['x0']:7.4f}  {row['rho_star_Msun_pc3']:12.3e}  {sc['spacing_pc']:9.3g}  "
                  f"{row['lambda_par_pc']:7.3g} / {row['lambda_perp_pc']:<7.3g}  {sc['stars_per_lambda3']:8.3g}  {b['min_Pi_over_b']:9.3g}  "
                  f"{b['R_minus_1']:+.3e}  {b['PT2_discrete_R_minus_1']:+.3e}  {sc['PT2_continuum_R'] - 1:+.3e}  {dg:.1e}      {db:.1e}     "
                  f"{abs(raw['R'] - b['R']):.1e}    {m1['R_minus_1']:+.3e}")
    if not ka_ok or not conv: word = "NOT EVALUABLE"
    elif lines: word = "; ".join(lines)
    else: word = "SUMS TO THE LAW"
    out[foot] = dict(word=word, max_abs_R_minus_1=worst, known_answers_pass=bool(ka_ok), converged=bool(conv))
    print(f"  known answers pass: {ka_ok}; all solves converged and checks within 1e-4: {conv}")
    print(f"  max |R - 1| = {worst:.2e}  ->  WORD [{foot}]: {word}\n")
print("Known answers: KA1 " + ", ".join(f"{f} {sph['KA1'][f]['at1000']:.4f} (QX17C {sph['KA1'][f]['qx17c'][-1]:.4f}) {'PASS' if sph['KA1'][f]['PASS'] else 'FAIL'}" for f in ("canonical", "alt"))
      + f"; KA2 rel {ka['KA2']['rel_L2']:.1e} {'PASS' if ka['KA2']['PASS'] else 'FAIL'}; KA3a {'PASS' if ka['KA3a']['PASS'] else 'FAIL'}; "
      f"KA3b {'PASS' if ka['KA3b']['PASS'] else 'FAIL'} ({min(ka['KA3b']['ratio_screened_over_unscreened'].values()):.4f}); "
      f"KA4 {ka['KA4']['n_window']} window points, max rel {ka['KA4']['max_rel_in_window']:.3f} {'PASS' if ka['KA4']['PASS'] else 'FAIL'}")
mt1 = sph["MT1"]
print("Twins: MT1 " + ("BITES" if all(v["bites"] for v in mt1.values()) else "DOES NOT BITE everywhere")
      + f" (linear-sum / law from {min(min(v['ratio']) for v in mt1.values()):.3g} to {max(max(v['ratio']) for v in mt1.values()):.3g}); "
      f"MT2 {'BITES' if mt2['MT2']['bites'] else 'DOES NOT BITE'} (max |R-1| {mt2['MT2']['max_abs_R_minus_1']:.1e})")
json.dump(out, open(os.path.join(HERE, "ssg1_summary.json"), "w"), indent=1)
