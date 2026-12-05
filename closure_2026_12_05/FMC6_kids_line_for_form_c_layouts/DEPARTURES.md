# FMC6 departures

All were found after the criteria were committed (origin 095e11be33): by the independent review (an Opus subagent), by
the check the review asked for, or after FMC5 landed.

## D1 (POST HOC information): the cold phase, `fmc6_info_cold_phase.py`

- **Why.** FMC5 (origin 36bd03183e) found that in a two-component collapse the cold field leads the collapse: every
  galaxy ends in the cold phase. The frozen grid has no layout with the cold field everywhere.
- **The information script.** It uses the same machinery and grades three more layouts:
  - the law everywhere plus the cold reference everywhere;
  - the law to R_3 plus the cold reference everywhere;
  - no law plus the cold reference everywhere (the cold phase).
- It re-runs KA-layout, KA-ref and KA-HF, and all pass. It sets no word.

## D2 (MATERIAL, found by the review and confirmed here): thin shells project with errors up to 11 %

- **Which layouts are affected.** The "piled" cold field and the compensated ("Cp") phantom put steps in M3, that is,
  infinitely thin shells.
- **The check.** `fmc6_shell_check.py` compares KRR1's projection (`esd_at`) of a thin shell with the exact result, at
  the graded G1M / G3M radii, away from the shell's own edge. The error is 4-11 % of the shell's outside ESD.
  - The shells are large: X = 59.5 M_b at x_ta, about 11 M_b at x_set, and -8.85 M_b for Cp at x_set.
  - So the shell layouts' model values carry errors comparable to the differences between layouts.
- **The fix.** Smoothed over 0.02 in ln x, a step projects to within 6e-4 of the exact smooth result; the bound is
  5e-3 over widths 0.02-0.1.
- **The rerun.** `fmc6_d2_smooth.py` reruns the whole grid with every step smoothed over 0.02 in ln x. Nothing else
  changes. The words of RESULT.md are read from this rerun.
- **The frozen word.** It comes from `fmc6.py`. Its checks all pass, but its shell rows carry the projection error.

## D3 (review): the counted-once rule uses rule 6's r_ta for every layout

- Neighbours inside r_ta carry their baryons only, with r_ta taken from the rule-6 node, whatever the layout.
- For the no-cold and law-everywhere rows this only lowers the model, so those rows' failures get stronger, not weaker.
- The FAVOURABLE corner's two-halo exclusion also stays at rule 6's x_ta. That touches only the "full" grade.

## D4 (review): KA-ref checks the plumbing, not layout_C's algebra

- The "ref" branch calls E.M3 directly. layout_C's own algebra is checked only at its limits (KA-layout), and by the
  near-identity of "law to R_3 (U), cold removed from inside R_3" with rule 6 at t = 1.

## D5 (review): amplitude passes are degenerate where the model is near zero or changes sign

- A cold shell piled at x = 100 makes the ESD negative just inside it. On alt, "law to R_3 (Cp), cold out of 100" reads
  A <= 0 (printed as nan), which correctly gives FAILS.
- Its canonical PASS (A = 2.43 at +0.9 sigma, with sigma about 1.6) means nothing. The amplitude test breaks down there.

## D6 (review): scope notes

- **"x_ex = 100" depends on mass.** It falls between x_set and x_ta below log M_b of about 11, and at or beyond x_ta
  above.
- **The node is fixed at z about 0.3** for every lens, as in ISO1.
- **"Law everywhere" has no external field.** It is an isolated point mass whose phantom grows without bound (about
  124 M_b by x_ta). The owner's 11-12 actual-field convention is not applied. Its G3M failure holds only as "the
  isolated point-mass phantom with no cut-off".
- **"Only" is fragile.** Alt "law to r_ta (Cp), cold out of r_ta" fails at -2.3 sigma, and canonical "law to r_ta (Cp),
  no cold" at -2.0 sigma. Both are close to the line and carry shells, which D2 addresses.
