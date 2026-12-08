# RGT2 frozen criteria: all-gates re-grade for form B-G (information only)

2026-12-08. Written and committed alone, before any script or number of this lane. Not blind: the writer has read
SFA1 (447d7c8bc8), SFA1 A1 (a2a5616b43, `sfa1_a1.json`), RGT1 (e86e295837) and their numbers. **Information only:
adopts nothing, changes no gate word; form B's sheet (93242c00e9) stays; Carl is not asked to adopt form B-G.**
kappa = 1/2, 5.41 and ell are FITTED. Canonical a0 9.3603e-11 and alt 1.1312e-10 m s^-2, never pooled.

## 1. The completion graded: form B-G

Form B as adopted with the L* = 25 pc screen replaced by SFA1's Gaussian filter action:
L = rho (v^2/2 - Phi) - (1/8 pi G)[2 grad Phi . grad phi - |grad phi|^2 - a0^2 Q(|grad K phi|^2 / a0^2)],
K^ = exp(-k^2 ell^2 / 2), so Phi = phi_N + K Phi_ph[K phi_N], at ell = 10^(108/128) kAU = 6.978 kAU (SFA1 A1's one
common grid length; chosen post hoc, stated). The action has no screen function, so it has no S' term: its rows are
the action's own (SFA1's pipeline).

## 2. Rows (inventory as RGT1 section 2) and lines

Same row lines and word scale as RGT1_CRITERIA.md section 3, with these readings:
- **G1:** Q2 <= 5.2e-27 s^-2 (Park); Hees beside. From this lane's re-run of SFA1's `sun_rows` at ell.
- **G2:** DR4 seven bins chi2 <= 14.067, pooled estimator in Arm A's band on 4 and 16 populations (SFA1's `pooled`,
  sixteen-population draw as SFA1 A1). PASSES iff all. Qualifiers printed beside, not changing the word: AT THE EDGE
  (SFA1 A1's edge test), POST HOC (ell chosen after the rows were seen), ONE DRAW of sixteen populations.
- **G3:** (a) planets (Earth, Mars, Saturn) <= their lines from `sun_rows`; (b) Newtonian-limit PPN: the extra
  acceleration over Newton at each planet, |g_x / g_N| = (planet ratio x line) / g_N, <= 2.3e-5. Metric gamma and beta
  wait on the relativistic lift (beside).
- **G6:** Pal 4 on PAL1's scale. Pal 4's size (r_h 23 pc) is ~700 times the filter's total width (0.048 pc), so K -> 1
  and form B-G there is PAL1's unscreened column (Delta +15.09 / +17.08). The lane bounds the filter's change of the
  extra field inside Pal 4 by (w / r_in)^2, w = total Gaussian width, r_in = 0.1 Plummer a (generous), and reads
  Delta_BG >= Delta_AQUAL - 3 x s_chord x sigma_AQUAL x bound / 2 as RGT1. FAILS iff that bound >= +3.84. P4R1's corner
  beside (FRAGILE).
- **G10a:** SFA1's R5 bound 2 (ell/R)^2 at R = 80 pc (7.35e-6) against the record's 1e-4 line: if it holds, SPARC's
  graded rms (0.0563 / 0.0558, line 0.0660) stands and G10a PASSES.
- **G16:** field change at the disc <= (w / 100 pc)^2; if <= 5 %, NOT DECIDED (by Carl's decision 12-07n), exact-field
  FAILS beside.
- **G0a, G4, G5, G8, G9:** NOT GRADED FOR THIS COMPLETION until a relativistic lift (SFR1, criteria 459b57dfed) has a
  graded result; G0 parent FAILS (G0b). SFA1's non-relativistic health (H1-H3, under its D2) printed beside G8.
- **Carried as form B:** G7, G10 (G10c), G11, G12, G13, G14, G15, with the filter's change at kpc ((w/kpc)^2 ~ 2e-9)
  printed.
- GQS1's instability concerns a screen function's key; this action has none (SFA1 H3a: contact speed zero); stated
  beside the carrier rows instead of GQS1's line.

## 3. Controls

- **C-SFA1:** this lane's re-run (SFA1's pinned preamble exec'd, as SFA1 A1 does) reproduces `sfa1_a1.json`'s row at
  k = 108 on both footings: chi2, Q2, planets to 1e-9 relative; S4_each and EXT_each identical. Fail -> every graded
  row NOT EVALUABLE. KR: one thread, nice 15, peak RSS < 3.5 GB.
- **Planted Newton:** ell = 1e3 kAU (phantom filtered out at every scale of the bins) gives the zero template's chi2
  27.67 to 0.05, and the pooled estimator within 0.01 of CW1's Newtonian rows (1.0019 / 1.0100).
- **MUTATE:** ell = 10^(120/128) kAU (8.66 kAU): the canonical four-population estimator must leave the band (G2's
  word flips), separate outputs.
- **Lean:** `RGT2.lean` (words and both tallies by `decide`) exit 0; `RGT2_MUTATE.lean` exit 1.

## 4. By-hand expectation

G1 PASSES (0.26 / 0.31 x Park); G2 PASSES, AT THE EDGE, POST HOC; G3 PASSES (Saturn 0.68 / 0.83); G6 FAILS, FRAGILE;
G10a PASSES; G16 NOT DECIDED. Tally each footing: 6 PASSES (G1, G2, G3, G7, G12, G14) / 5 FAILS (G0, G6, G10, G11,
G13) / 2 NOT DECIDED (G15, G16) / 4 NOT GRADED (G4, G5, G8, G9). Against form B, G2 and G6 trade places.

kappa = 1/2, 5.41 and ell FITTED. Information only. Changes no gate word. Adopts nothing.
