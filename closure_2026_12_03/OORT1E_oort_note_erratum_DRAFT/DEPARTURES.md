# OORT1E departures (append-only; DRAFT, NOT FILED)

Each entry records a place where `ERRATUM_DRAFT.md` (this folder, left as it is) and a lane file disagree, or where the
kit departs from `FROZEN_CRITERIA.md`. Where the draft and a lane file disagree, the lane file governs.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Draft against the lane files (found while writing the criteria and the kit, before the facts file was built)

- **D1. The interval's upper end.** Draft (and OORT1 `RESULT.md` prose): "[-0.079, +0.062]". `oort1_data_code_result.json`:
  V = 0.06145, which rounds to +0.061 at three decimals. The kit prints both ends to four decimals from the json:
  [-0.0792, +0.0615]. The json governs.
- **D2. OORT4's distance from the unscreened value.** Draft: "1.9 sigma above the unscreened value" (one figure). `oort4_result.json`:
  +1.91 (canonical) / +1.97 (alt). The kit prints both footings.
- **D3. OORT4's deficit.** Draft: "5.3 sigma from none". `oort4_result.json` / `RESULT.md`: -5.33 sigma from the no-deficit
  prediction E_b = -0.0043 (not from zero), and +1.17 / +1.22 sigma from the largest modelled deficit E_a. The kit prints
  both distances, per footing, and puts OORT4's frozen word first (the draft did not quote it).
- **D4. The kappa input.** Draft: only the H0-consistent value 0.58 +- 0.18. `STANDING.md` (correction of 2026-10-19) also
  gives the record's current combined value, 0.417 +- 0.095 (CFG493). The kit adds it.
- **D5. The correlated pair.** Draft (item 3): the idea "has not been re-derived and is not tested by anything here". OORT1
  (criteria section 2, `RESULT.md`) tested one reading of it, a slight boost scaled by gamma_WB = 1.08 (a reading, not the
  note's computation), which erases the pattern too (+0.009 / +0.012). The kit says so, and says that the pair as version 1
  computed it was not re-derived.
- **D6. Form B's departure.** Draft: "its departure is 6e-9 of the unscreened one". OORT1 criteria: form B's solar
  quadrupole Q2 is 6e-9 of the unscreened value (screen L* 24 pc). The kit uses the lane's wording.
- **D7. The DR4 labels.** Draft (limits): "The registered Gaia DR4 wide-binary labels are unchanged (UNDECIDED on both
  footings)". The OORT lanes say only "No registered Gaia DR4 word changes" and do not state the labels; the kit uses that
  sentence and leaves the label out.
- **D8. Powers.** Draft: "0.09 / 0.10", "0.12 / 0.12", "0.62 / 0.62". Json: 0.091 / 0.102, 0.121 / 0.120, 0.620 / 0.618. The
  kit prints the json values; the second reading's 180 comets get their powers too (0.380 / 0.361).
- **D9. The control against the new comets.** Draft: "as high as the new comets"; OORT1 `RESULT.md` plain words: "almost as
  high". Numbers: V_ctrl = +0.0726 > V = +0.0615. The kit says "higher than the new comets' V" (certified in Lean).
- **D10. Unselected-sky values (two lane files differ; no draft error).** OORT1 `FROZEN_CRITERIA.md` section 2 and `RESULT.md`
  print Newton +0.103, form B +0.100, unscreened +0.006 / +0.005, slight +0.009 / +0.012; `oort1_forecast.json`
  (`templates.*.V_nosel`) holds 0.1043, 0.1005, 0.0057 / 0.0046, 0.0091 / 0.0115, which round to +0.104, +0.101, +0.006 /
  +0.005, +0.009 / +0.011. The kit quotes `RESULT.md`'s table (the lane's stated predictions) and lists the difference in
  the README for a person to settle; it computes nothing from either.
- **D11. Figures the lanes do not split by footing.** The tangential-force fraction (0.20-0.21) and "about 30 times" the
  vertical tide are given by the lane without a footing; the 1/a shift -9.6e-5 AU^-1 is given for the canonical footing
  only. The kit prints them as the lane does and says so; no alt figure is computed.

## Departures from FROZEN_CRITERIA.md

- **K1 (build).** The archive holds the lanes' files as their bytes at the pinned commit (90e9f2b914), not their copies at
  HEAD; the kit's own files are archived from disk and the publish gate checks them against HEAD. A3 checks that the lane
  files have not changed at HEAD since the pin. Stated here because section 3 names the pin for the sources only.
- **K2 (build).** The Lean list of section 5 gained four statements that the erratum also makes: the reproduced canonical
  ratio rounds like version 1's (item 1 of section 5 already), the overlap counts (81 of 87; 261 - 81 = 180; 261 + 51 <= 369),
  OORT3D's transfer maxima below the measured values, and B_T equal on both footings. Item 8's "about +0.04" is certified as
  stated; the erratum prints the two values to four decimals (+0.0057, +0.0385).
- **K3 (build).** A15 also checks the page count (3 to 4), which the criteria state in section 1.
