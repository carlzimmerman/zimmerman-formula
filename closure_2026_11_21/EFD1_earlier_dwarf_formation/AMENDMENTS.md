# EFD1 amendments

Amendments to FROZEN_CRITERIA.md (sha256 in FROZEN_SHA256.txt). Each is dated and says whether it was written before or
after any graded number; all are disclosed in RESULT.md.

## A1 (2026-11-23 ~12:25 UTC, BEFORE any graded number; part B only)

**What was seen.** A debugging build of one forest part at a 96^3 grid (scratchpad, not kept; z 2.2, seed 0, A3) and a
tables-only check (`fs_check`, scratchpad) of the expected smooth fraction fs_exp = 1 - sum(W_M M_ta) / rho_m of the
boosted halo model: A3 gives fs_exp = -0.063 at z 2.2 and 0.019 at z 3.0 (A2: 0.156 / 0.260 / 0.412 at z 2.2 / 3.0 / 4.4;
A1: 0.411 / 0.535 / 0.703; A = 0: 0.438 at z 2.2). At A3 the boosted Tinker mass function puts more than all the matter
into haloes at z 2.2 (sigma at the model's smallest mass, 1e8 Msun/h, rises about 3.5x), and the smooth component's
lognormal, normalised by 1 / fs_exp^2, blows up (Gaussian variance 187 at 96^3). The halo-model forest build cannot
represent that spectrum. No D, flux ratio or label was computed; part A had produced only the KA-0 replay.

**Rule added.** The forest build is VALID at an amplitude if fs_exp >= 0.10 at all 12 forest redshifts on both footings
(computed from the tables before any part is built; printed by efd1b_run.py's check mode and in RESULT.md).
- If the amplitude chosen by section 3 is valid, nothing changes.
- If it is not valid (expected: A3), part B runs at the largest valid grid amplitude below it (expected: A2), and the forest
  at the chosen amplitude reads **FOREST NOT EVALUABLE IN THIS BUILD (more than all the matter in haloes)**. Then:
  - if the forest at the lower valid amplitude is BROKEN, the forest word at the chosen amplitude is **FOREST BROKEN
    (measured at <lower amplitude>; the chosen amplitude lies beyond the build)**. This assumes the forest change grows
    with A, stated as an assumption.
  - if it HOLDS, the forest word at the chosen amplitude is FOREST NOT RESOLVED, and section 4 words follow from that.
- The forest-allowed boost is reported from the amplitude actually run.

No threshold, run list or word of part A changes.

## A2 (2026-11-23 ~13:15 UTC, POST HOC: written after reading part A's graded A3 numbers; reported only, no frozen word changes)

**What was seen.** At A3 the dwarf word is DWARFS DELIVERED on both footings (D_ext 1.09-1.84) but the giants word is
GIANTS OVERSUPPLIED (10.45: 1.53 / 1.90 canonical at z 0, k 2 / 3), so A3 "does not deliver" and the frozen stop rule
(section 2: run A2 only if A3 delivers) ends part A. The stop rule assumed that failing at A3 meant failing below it; that
holds for a dwarf shortfall but not for a giants oversupply, which shrinks with A.

**Added (reported only).** A2 is run in part A with the frozen run list and grading (9.4 R2 seeds 0, 8, 19; 9.0 R2 draws
of the A2 pre-screen; 10.45 draw 7 R2; 9.4 E3 seed 0), inside the frozen 9,000 s part-A budget. Its words are reported as
"POST HOC A2 reading" beside the frozen lane word. The frozen lane word is computed exactly as section 4 and amendment A1
say, from the amplitudes the frozen stop rule ran (A3 only). If the A2 reading delivers on a footing, RESULT.md also states
the word section 4 would give with A2 as the smallest delivering amplitude (part B runs at A2 in either case, by A1).
Also noticed, disclosed: at A3 the boosted 9.0 runs end 0.7-0.8 dex below their controls' own mass (log M_b 8.27-8.38 vs
9.05-9.11); the frozen mass correction moves them back with DRQ1's beta_0, an extrapolation over 0.7 dex.
