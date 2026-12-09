# Wave 8 brief (2026-12-09): the next five — one pass, one derivation, two measurements, one certificate

State (verified): record **10/5/2**; the only reachable improvement is **G2 via the TSS1/TWR1 tidal
template → 11/4/2**; the 105 is the sole screen anomaly; G0b has no charge derivation; G11a/G13a
undershoot. The wave-7 six lanes' numbers do not close; the 14/1/2 is withdrawn. No gate word
changes; kappa = 1/2 and 5.41 remain FITTED.

## Lane 1 — TIDAL_REGRADE: the one pass on the table

Read `EFE_MATCH/REPORT.md`, `TSS1`, `TWR1`, `SEF3`, `SYNTH2` (A4/A5), `G2_FIRST`, `RGT1`.
The EFE_MATCH reading: the wide binary sits at `S_need = 0.89` of the full-law + EFE template
(`Delta = -0.013`), and the tidal template keeps Pal 4 on the law. The SYNTH2 compact-support edge
zeroes the Sun's S-prime term but has not been regraded against the seven DR4 bins. Do that regrade:

- Apply the TSS1/TWR1 tidal template + the compact-support edge; compute the seven DR4 bins, the
  Arm A band, Pal 4, Cassini, and the solar quadrupole (line 5.2e-27 s^-2).
- Acceptance: G2 in the Arm A band (1.1614-1.1814 canonical), G1 <= Park, G6's Pal-4 word, and the
  seven bins inside their CIs. If all hold, state the **11/4/2**; if one fails, name it.
- The first kill: the edge's shape parameter and the S-prime residual at 1 AU. Report the exact
  numbers, both footings. No gate word; no network.

## Lane 2 — CHARGE_TOP: the missing derivation

Read `G0B_FIRST/REPORT.md` (the scale symmetry, the caustic sweep 1-7 %, the quartic bound),
`SYNTH2`, `K1_CMB`, `FORM_B_SIX_RULES`. The one-object modulus solves the delivery but not the
value: `V = mu^2 sigma^2/2` is scale-invariant, so any charge share is a solution. Propose a
**topological or quantized** charge selection that fixes 5.41 without an amplitude-fixing quartic:
a winding number at the third caustic, a discrete symmetry, the ratio of the horizon's charge to
the baryon number, a boundary term, or a second scalar with a quantized charge. Derive the share,
check the CMB (CJ1's line; the quartic bound 1.333e-6), and Lean the topological identity if
algebraic. The kill: if the charge is not quantized/selected by the structure, G0b stays FAILS.

## Lane 3 — RHI_MEASURE: the 105's own radius

Read `G10C_FIRST/REPORT.md` (at `3 r_h` the band-pass fails; at `k = 10-18 r_h` it passes, AUC
0.998-1.000), `G10C_KEY/keydata.py`, the 105 rows. Assemble the measured `R_HI` for the 105 from
committed data (HI mass + surface density, the rh-R_HI relation, or the resolved subsample), or
state the exact measurement needed: `R_HI` to a factor 3.7 and q to 0.17 dex. Test the band-pass at
the measured k; if the measured k lands at 10-18 r_h, G10c passes; if not, the anomaly stands.
Name the AGC targets and the survey that measures them. No new fit; no gate word.

## Lane 4 — CLUSTER_AUDIT: the 17 % debt and the bin-1 budget

Read `G13A_FIRST/REPORT.md` (best +11.3/+12.1 % vs +18.3 % needed; the ZN1 17 % normalisation
debt) and `G11A_FIRST/REPORT.md` (P1+2h +0.052 at 2.49 sigma; bin 1 needs 3.4-3.8x charge, ~20
units/baryon against 5.41). Audit the ZN1 normalisation debt against RTG13's committed side
calculation; if the debt is real and the profile + debt passes, G13a moves. For G11a, test whether
the cluster charge share can exceed the cosmic 5.41 without violating G14's CMB bound; if it can,
state the profile and the CMB cost. The kill: if the debt is a bookkeeping artefact and the bin-1
charge exceeds the CMB, both rows stay FAILS.

## Lane 5 — FINAL_LEAN: one certificate for the state

Build a single `FINAL_CLOSURE.lean` in `fable_independent_2026/lean_2026` that certifies the
verified state: the 10/5/2 tally, the 11/4/2 G2-via-template conditional, the 105 anomaly's
arithmetic (0.63 dex at the same environment; AUC 0.714 < 0.95; q error 0.52 vs 0.168), the G0b
scale-symmetry no-go (the free charge), and the G11a/G13a shortfalls. Zero sorry, axioms subset
of propext, Classical.choice, Quot.sound; a mutant file with flipped expectations exits 1. It
certifies the arithmetic and the conditional words, not the physical screens.
