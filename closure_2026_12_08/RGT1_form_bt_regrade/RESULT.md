# RGT1 RESULT: form B-T re-graded (Carl's decision 2026-12-08d)

**FORM B-T TALLY, each footing (canonical and alt read the same words): 4 PASSES (G3, G7, G12, G14) / 7 FAILS (G0, G1,
G2, G6, G10, G11, G13) / 2 NOT DECIDED (G15, G16) / 4 NOT GRADED FOR THIS COMPLETION (G4, G5, G8, G9). Against form B's
10 / 5 / 2: G1 PASSES -> FAILS, G6 PASSES -> FAILS, G4, G5, G8, G9 PASSES -> NOT GRADED FOR THIS COMPLETION; G2 stays
FAILS (now on the carrier: the template alone passes).**

Criteria: `RGT1_CRITERIA.md` (local 1f844bad44, origin d450ccbabb), committed alone before any script or number. Not
blind (see the criteria's header). kappa = 1/2, 5.41, n and T* FITTED. Footings never pooled. Words graded under Carl's
decision 2026-12-08d (cb013b794d), which asked for this re-grade; form B's own tally (CLOSURE_SHEET 93242c00e9) stays
on record for form B as adopted. Adopts nothing beyond the decision.

## What decides it: the carrier's own key-variation (S') term

Form B-T's static carrier is generalised QUMOND, E = |g|^2 + S(T) W_Q(g_N). Varying it gives TSS1's template (S times
QUMOND's source) plus a double-divergence term -(1/2) d_i d_j [S'(T) W_Q dT/dH_ij], which TSS1's template leaves out.
Here W_Q is evaluated on the total Newtonian field, the Milky Way's included. So around every star the screen's
gradient acts on the energy of the Galaxy's background field. At this setting the term is large:
- **Sun's quadrupole (G1):** the S' quadrupole (0.772 / 0.857 x Park) has the **same sign** as the template's
  (T_zz -2.28e-27 and -2.68e-27 s^-2 canonical; -2.58e-27 and -2.97e-27 alt; one convention, T_zz = d_z^2 Phi_x).
  The total is **1.428 / 1.602 x Park** (0.825 / 0.926 x Hees).
- **Wide binaries (G2):** the l = 0 part is an outward push of -0.02, -0.60, -3.3 and -9.5 x g_N at 5, 12, 20 and 30
  kAU (1.5 Msun, canonical). The bins read chi2 988 / 990, and the pooled gamma falls to the estimator's floor (0.90).
- **Planets (G3) and the Sun's interior:** the term is negligible there (S' -> 0 where T >> T*).

## Rows (both footings; deciding numbers canonical / alt)

| row | form B word | form B-T word | deciding number | beside |
|---|---|---|---|---|
| G1 Cassini (line Park 5.2e-27) | PASSES | **FAILS / FAILS** | carrier Q2 1.428 / 1.602 x Park; template 0.657 / 0.745, S' 0.772 / 0.857, ALIGNED | 0.825 / 0.926 x Hees (Hees met); GQS1 |
| G2 wide binaries | FAILS | **FAILS / FAILS** | carrier: bins chi2 987.9 / 990.1 (line 14.07); gamma4 = gamma16 = 0.900 (estimator floor), out of band | template alone: chi2 8.19 / 9.12, gamma4 1.1625 / 1.2181, gamma16 1.1628 / 1.1983, all lines met (TSS1 add1 reproduced exactly); GQS1 |
| G3 PPN, planets | PASSES | **PASSES / PASSES** | worst planet 0.0097 / 0.0117 of its line (Saturn; S' part 5.7e-3 / 6.9e-3); Newtonian-limit PPN 4.4e-14 / 5.3e-14 | metric gamma, beta need an action (none built); GQS1 |
| G6 outer globulars | PASSES | **FAILS / FAILS** | Pal 4 NEWTON PREFERRED: Delta >= 13.48 / 14.98 (PAL1's unscreened column +15.09 / +17.08; inside Pal 4 T <= 7.9e-29, S >= 0.988; field-change bound 3.2 / 3.9 %) | P4R1's justified corner reads FORM B CONSISTENT (Delta -0.92 / -0.62): FRAGILE; Pal 14 NOT EVALUABLE (TIDES); NGC 2419 control; GQS1 |
| G10a SPARC | PASSES | **NOT GRADED FOR THIS COMPLETION / same** (frozen rule) | rms 0.05626 / 0.05583 (line 0.0660, T_A) holds, but the frozen worst-point S' bound 0.390 / 0.376 exceeds the margin 0.173 / 0.182 | D1: the pointwise worst case with either sign gives rms 0.05628 / 0.05584 (HOLDS). T_P, T_x3, T_x10 hold. The parent G10 FAILS anyway via G10c. GQS1 |
| G16 MW vertical field | NOT DECIDED (Carl 12-07n) | **NOT DECIDED (by Carl's decision 12-07n) / same** | field-change bound 1.9 % at the disc (line 5 %) | exact-field reading FAILS beside; GQS1 |
| G0a, G4, G5, G8, G9 | PASSES (G0a), PASSES | **NOT GRADED FOR THIS COMPLETION** | no action exists for the tidal screen (TWA1: G8c UNBOUNDED for all five candidates; C5 ghost, GMA1) | - |
| G0 parent | FAILS | **FAILS** | G0b FAILS (rule 6's charge; no screen in it) | - |
| G7, G10 (G10c), G11 (G11a), G13 (G13a), G14, G15 | as form B | **as form B** | fields at kpc-Mpc or cosmological: 1 - S <= 1.5 %; margins (G10c 0.65 dex, G11a 0.14 dex = 38 %, G13a Z 2.7-4.4) far above that | G15 is a label on the data alone |
| G12 DR4 MW curve | PASSES | **PASSES (carried)** | at R >= 4 kpc, field change <= 1.9 % of the extra field, i.e. <= ~0.3 % in v | the LEVEL margin was not re-run in this lane (stated limitation) |

GQS1's cold-sheet instability (647990e3f1; A1 b1f23d1bd3: generalised QUMOND unstable in near-thermal sheets at
sigma_NT 0.1-0.2 km/s, stabilised from 0.5) applies to the static carrier. It sits beside every row the carrier touches:
G1, G2, G3, G6, G10a, G16.

## What would change the non-pass rows

- **G1, G2:** a carrier whose energy does not couple the screen's gradient to the Galaxy's background field energy,
  for example a background-subtracted W_Q, or a key that uses the full tidal tensor and no additive T_host, then
  graded. Under the carrier as decided, the template's wins in G1 and G2 do not survive. Choosing a different carrier
  is Carl's decision; this lane grades none.
- **G6:** a screen that is active inside Pal 4 (T <= 1e-28 s^-2 there), or the justified Pal 4 inputs of P4R1's corner
  adopted as the primary reading.
- **G4, G5, G8, G9, G0a:** a relativistic action for the screen, built and graded.

## Controls (all pass; `rgt1_grade.out`)

- **C_TSS1:** TSS1's own code, cut to this point (`rgt1_tss1.py`), reproduces TSS1 add1's stored chi2, gamma4,
  gamma16, Q2 and planets to 0.0 (line 1e-9). TSS1's K1, KL, KH, K0-K2 (bins, g2) and KR pass in every run of record.
- **C_A:** the lane's direct template quadrupole matches TSS1's stored |Q2| to 1.6e-5 / 1.7e-5 (line 2 %). Range check
  1.8e-6. This is what makes the sign trustworthy.
- **C_S':** TWA1 A1's n = 1 term (0.781 x Park) is reproduced to 0.0 %. The l = 0 formula matches a Gauss-law integral
  of the double divergence to 7.9e-6 (see D2).
- **Planted Newton:** the S = 0 rows (bins chi2 27.67; pooled 0.9925 / 1.013125) pass in the template and carrier runs.
- **MUTATE** (S' sign flipped, `*_MUTATE*`): G1 total 0.115 / 0.113 x Park (OPPOSED, would pass); G2 carrier chi2
  1318 / 1429, gamma at the estimator's ceiling 1.50. It bites, so the graded sign matters, and it is the action's sign.
- **Lean:** `RGT1.lean` exit 0 (touched-row words and both tallies by `decide`); `RGT1_MUTATE.lean` (one FAILS fewer)
  exit 1.

## Files

`rgt1_tss1.py` (TSS1 exec'd at this point, +/- S' l = 0 term), `rgt1_local.py` (G1, G3, G6, G16, C_A, C_S'),
`rgt1_sparc.py` (SGS1's grader at this point, D1), `rgt1_grade.py` (words, tally, Lean). Outputs:
`rgt1_tss1_{sun,bins,g2}_add1[_sp|_sp_MUTATE].{json,out}`, `rgt1_local[_MUTATE].{json,out}`, `rgt1_sparc.{json,out}`,
`rgt1_grade.{json,out}`, `RGT1.lean`, `RGT1_MUTATE.lean` and their `_lean.out`. Run logs (`run_*.log`) are git-ignored and stay local. Departures: `DEPARTURES.md`.

kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Cold dark energy, never a particle. Adopts nothing beyond Carl's decision
2026-12-08d. The re-graded words are form B-T's; form B's sheet is unchanged.
