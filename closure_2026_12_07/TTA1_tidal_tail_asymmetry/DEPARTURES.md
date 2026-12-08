# TTA1 departures (2026-12-07; each made after the independent Opus review and before the first full run)

Criteria: `FROZEN_CRITERIA.md` (origin c2a0341f16). kappa = 1/2 and 5.41 FITTED. Footings never pooled. L* = 25 pc
stays ADOPTED. Adopts nothing. The reviewer read the criteria, inputs, both scripts, P5T1 and D10, and ran small scratch
tests. It did not compute any open-cluster number. **Disclosure:** its report carried two Pal 5 numbers from a probe of
the M1 logic (canonical E_mid, P5T1's own case): Delta_U at L* = 0 is +3.0e-5 against Delta_N +6.4e-4 (the
unscreened law is LESS lopsided than Newton at Pal 5), and the half-mirrored B was not sign-flipped. The lead read these
before the first run; no rule below was chosen on them except D2, which they motivated.

- **D1 (MUST FIX 1: M1's exit 1 was trivial).** In the mutate run the K4 reruns were unmirrored against mirrored bases,
  so K4 would fail and exit 1 whatever SIGN did. Now every rerun carries `mut`, and the M1 run exits 1 only when the
  SIGN word flips against the real run's `tta1_stage1.json` on both footings (printed per footing); otherwise exit 0 and
  the lane fails.
- **D2 (MUST FIX 2: the frozen M1 could fail on correct code; P5T1 D3's trap).** Mirroring only psi leaves the even part
  (the Galaxy's third-order term over form B's deeper well), so the word need not flip. M1 now mirrors the whole U / B
  problem (Galactic centre on +z AND Galactic term gal(-z)), with the L1 / L2 labels and Newton left as they are. Then
  Delta_U' = -Delta_U exactly (K7's mirror identity), and the SIGN word (sign of A_U - A_N) flips whenever A_U + A_N has
  the sign of A_U - A_N; this tests the label and sign chain.
- **D3 (SHOULD FIX 3).** SWITCH ACROSS L* needs 0 <= s <= 0.25 below (s < 0 means form B lopsided opposite to the law);
  any s < 0 is printed beside the word. s = None (|A_U - A_N| < 1e-4) at an r_t reads as NO SWITCH.
- **D4 (SHOULD FIX 4).** A gate failure sets SIGN to NOT EVALUABLE as well.
- **D5 (SHOULD FIX 5).** Information: at r_t 100 and 150 pc (rout = DN/4 = 82 a, 55 a) the U - N and B - N changes with
  rout = DN/8 are printed. Never changes a word.
- **D6 (SHOULD FIX 6).** The sweep prints C6's Route N Cassini bound and marks Q2 below 24 pc EXTRAPOLATED.
- **D7 (SHOULD FIX 7).** The grader's fall-through (p_B < 0.05, N or U describes the data, no preference line met) now
  reads NO WORD (RULE GAP), not NEITHER DESCRIBES THE DATA.
- **D8 (SHOULD FIX 8).** FRAGILE compares words with the "(form B and Newton do not split here)" tag stripped; a tag-only
  change is printed separately.
- **D9 (SHOULD FIX 9).** M2 runs as `tta1_stage2.py --mutate`, writes `tta1_stage2_MUTATE.out / .json`, and exits 1 when
  both planted sets give the required words and flip against the real word on both footings. M2(a) cannot fail by
  construction; (b) carries the test (stated).
- **D10 (SHOULD FIX 10).** C-AGE and C-EXT print their lines from `TTA1_INPUTS.md`.
- **D11 (NOTE 11).** A stage-1 gate failure makes stage 2 print NOT EVALUABLE and exit 1 (no assert crash).
- **D12 (NOTE 12).** On the E_mid variant M is set from r_t on E_mid's own tide (stated in the script).
- **D13 (NOTE 13).** K7's solves go through the convergence register (K8). K8 still covers every solve, sweep included,
  as frozen. K1's 1e-3 tolerance is loose against U - N at r_t 10 pc (noted, not changed).
