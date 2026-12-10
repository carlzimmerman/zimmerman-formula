# NGX1 RESULT (2026-12-10): can one acceleration law nu(y) with an external field effect fit SPARC, the wide binaries and the HUDs at once?

Criteria `FROZEN_CRITERIA.md` (committed alone, origin c54be426d0); departures D1-D8 in `DEPARTURES.md` (D6, D7 post
hoc, flagged). **Information only: adopts nothing, changes no gate word (10/5/2).** kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Cold dark energy is a gravitating field component, not a particle. Not blind.

## 1. Word

**NO-GO on both footings and in every external-field variant, but NOT CERTIFIED.** K1 as frozen found no planted
member (D6), and K2 fails on alt (0.880 vs the 0.90 line). The certification rule is frozen, so the word carries
that label. Every other control passes.

| set (D7) | footing | E0 (no EFE on galaxies) | E-A (EFH1 actual fields) | E-B (EFH1 reading B) |
|---|---|---|---|---|
| **A, headline: SPARC G10a + RAW2 raw binaries + HUD rows (raw, resolved, G10c as graded); G1/G3 dropped** | canonical | NO-GO, T_min **3.98** | NO-GO, 3.79 | NO-GO, 3.19 |
| | alt | NO-GO, **3.96** | NO-GO, 3.77 | NO-GO, 3.18 |
| A' (binaries at the Arm A band) | canonical / alt | 3.98 / 3.96 | 3.79 / 3.77 | 3.58 / 3.29 |
| B (form B's own screen on every row: binaries Newtonian, G1/G3 pass) | canonical / alt | 3.98 / 3.96 | 3.79 / 3.77 | 3.19 / 3.18 |
| P, beside: Set A + Cassini G1 + planets G3 (unscreened) | canonical / alt | 4.33 / 5.20 | 4.18 / 5.09 | 3.94 / 4.05 |
| P' (P with the Arm A band) | canonical / alt | 4.33 / 5.86 | 4.18 / 5.86 | 4.33 / 5.07 |

No member passed in any cell: 1,618 members graded per cell (1,426 grid members plus 192 spline optima re-graded on
every set). **Line-free headline (sets no word):** at matched y, the HUD rows sit **-0.453 +- 0.043 dex (10.6 sigma,
canonical) / -0.471 +- 0.042 (11.3 sigma, alt)** below SPARC's own points (1,298 / 1,356 points from 139 / 143
galaxies, each galaxy at its best Upsilon). A single nu(y) moves a HUD row and a SPARC point at the same y by the
same amount: the per-pair identity holds to 1.8e-15 (K-INV). Re-fitting Upsilon under other members moves the
medians by at most +0.14 dex.

T_min sits much closer to 3 than the line-free number because T measures the excess beyond each gate's line, and
the lines already carry allowance. On the best compromise, SPARC G10a and G10c's HUD line both sit at 3.8-4.0
sigma. E-B has the lowest T_min (3.18), where the external field is cluster-like and SPARC is hit too.

## 2. Sign check (done first)

- HUDs: Delta = log10(g_obs / form B), median -0.507 / -0.545 (RAW10), resolved -0.458 / -0.491 (HRC1 plus RAW_CUBE).
  **Less acceleration than the law.**
- Wide binaries against the bare law: gamma-hat 1.068 / 1.076 vs the anchor 1.161 / 1.192. **Less boost than the law.**
  Against form B as adopted (screened, Newtonian) they read MORE (+2.0 / +2.3 sigma_b).
- So for a single unscreened law **both tensions ask for less boost, the same direction**, not opposite ones. The
  binaries are at the Milky Way field (y_e ~ 1.9); the HUDs are at y ~ 0.01-0.07, which is SPARC's own range. The
  conflict is where the HUDs sit on the y axis, not which way they pull.

## 3. What the search shows

- **The binaries never bind.** Every member that passes SPARC G10a and G10c's four SPARC words gives gamma_m
  1.01-1.13, inside RAW2's raw 2-sigma window, and the binary row's excess on every T_min member is <= 0.85 sigma.
  Without SPARC, binaries plus HUDs fit together: 16 / 12 members pass {R4, R5, R6}, gamma_m 1.00-1.14.
- **SPARC and the HUDs are the conflict.** The best compromise on every footing and variant is a spline with a
  Newtonian plateau (s ~ 1) across y ~ 0.003-0.1, then the deep regime below. It lifts the raw HUD median to -0.15,
  but SPARC's rms rises to 0.086-0.088 (line 0.066) and all four of G10c's SPARC words fail.
  - S+ lemma (Lean, `walk_nonneg`): with a deep coefficient of 1 and s >= 1/2, nu >= y^-1/2 everywhere, so a row
    lifts at most log10(nu_B sqrt y), which is 0.039 dex at y = 0.03.
  - Bigger lifts need a smaller deep-regime a0 for every galaxy, or s < 1/2 somewhere. SPARC refuses both.
- **External field:** HUDs sit in weaker fields than SPARC (EFH1), so the EFE pushes them the wrong way. E-B helps
  only because its field is cluster-sized and SPARC pays for it too.
- **Cassini and planets (Set P, and D6):**
  - No parametric member passes SPARC G10a together with the unscreened Cassini G1. Members passing G10a have
    Q2 >= 1.68e-26 against the 5.2e-27 line; members passing Q2 have rms >= 0.0765.
  - The {G10a, G1, G3} sub-set comes within 1.5 sigma (nu_n n=6, f 1.38 / 1.15), but nothing passes. This adds
    G10a to D7c's earlier result for unscreened laws.
  - Form B passes G1/G3 only through its L* screen. As a bare law its Q2 is 2.38e-26 (10.3 sigma beyond the line).
- **What would flip the word (D3, Set A):** every HUD row read **+0.50 dex (canonical) / +0.55 dex (alt) higher**,
  i.e. at about the -0.10 line. The binding row is G10c's table HUD median, which would have to go from about
  -0.61 to -0.10. Members exist that pass every non-HUD row: 93 / 44 on E0, e.g. nu_n n=1 at f 0.83, gamma_m 1.13.
  The binary value does not need to move: any gamma-hat in about 1.0-1.13 is fine. So this word turns on whether
  the HUD deficit is real, which is what FMX1 is testing.

## 4. Controls

| control | canonical | alt |
|---|---|---|
| K0: form B on every row | PASS. R1 0.054087 / 0.056047; Q2(E1) = D7c's 2.3757e-26 (rel <1e-6); gamma = anchor; R5 -0.5066; R7 -0.6466 / -0.0031 / -0.0685 / +0.0171, 4/5; Mars 6.69e4 x its bound | PASS. 0.053718 / 0.055826; 2.5399e-26; anchor; -0.5449 |
| K0: the transfer predicts the alt anchor from the canonical one | 1.1940 vs 1.1917 (line 0.005): PASS | |
| K-INV: per-pair identity | 1.8e-15: PASS | 1.8e-15: PASS |
| K2: shuffled-row null | 189/200 = 0.945: PASS | **176/200 = 0.880: FAILS** (line 0.90). Likely cause: the bimodal pool widens the permutation spread beyond the bootstrap sigma it is compared with. Not rescued. |
| K1 as frozen | **FAILS**: no M* passes {R1, R2, R3} (D6) | **FAILS**, same reason |
| K1' (post hoc, D6, information) | PASS: 52 members recover planted M* (delta 0.75, f 0.87) | PASS: 28 |
| MUTATE-U (gating, D5) on K1' | 0 pass: bites | 0 pass: bites |
| sign-flip MUTATE (information, D5) | 57 pass: no power, as D5 predicted | 37 |
| Lean | `NGX1.lean` exit 0 (word theorems, S+ lemma, differential >= 3 sigma); `NGX1_MUTATE.lean` exit 1 (`word 0 398 = 3 is false`) | |

## 5. Disclosures

- The binary boost is a plateau transfer from CW1's PQ solver, scaled to RAW2's anchor (first order). The internal
  transition shape is form B's for every member.
- G10a carries form B's exact-field correction (+0.00196 / +0.00211) unchanged to every member.
- The galaxy EFE is the 1-D QUMOND form with EFH1's class medians, not per-object fields.
- HRC1 rows recover y from Delta_N - Delta. RAW_CUBE's AGC 114905 replaces HRC1's row for that galaxy.
- The spline searches are local (Powell, 8 starts, at most 2,000 evaluations each). T_min is an upper bound on the
  family's true minimum. A global optimum lower than 3 is not excluded by this search, but the line-free
  differential (10-11 sigma) does not depend on the search.
- D6 and D7 are post hoc. D7 moved the headline to the Cassini-free set at the parent session's request on Carl's
  lane, after D6 showed a Cassini-included NO-GO would only repeat D7c. The run crashed on an overflow (D8);
  only a numerical clip was added.
- Compute: about 3 CPU-hours at nice 15, up to 7 workers, checkpointed. The work/ arrays are git-ignored.

Files: FROZEN_CRITERIA.md, DEPARTURES.md, ngx1_core.py, ngx1_search.py (run_search_part1.log, run_search.log),
ngx1_search_d7.py (run_search_d7.log), ngx1_controls.py (ngx1_controls*.json/.out), ngx1_report.py
(ngx1_result.json, ngx1_words.out, run_report.log), ngx1_flip_setA.py (ngx1_flip_setA.json), NGX1.lean,
NGX1_MUTATE.lean and their .out files, run_all.sh.

Changes no gate word. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
