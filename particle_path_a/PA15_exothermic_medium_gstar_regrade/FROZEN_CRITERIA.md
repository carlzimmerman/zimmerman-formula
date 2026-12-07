PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA15 frozen criteria: PA13's exothermic two-state dark medium re-graded with a converged grid and PA12's joint gate G*

Committed alone, before any PA15 number on a SPARC half-A galaxy, an elliptical or a cluster. Never edited after commit.
Departures go in `DEPARTURES.md`, each labelled PRE-RESULT or POST-RESULT and committed alone before use. kappa = 1/2
and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. Adopts nothing.

**Request.** Owner, 2026-12-07, relayed by the coordinating session: "Yes, open it". Re-grade PA13 as a new lane with
PA12's fixed-Upsilon joint gate. The lane id PA15 was free: no folder and no commit subject carries it.

**Not blind.** Everything below is known before this file is committed:
- PA13's words: NOT EVALUABLE in all three runs, because K5 missed (286 dex frozen, 0.115 via D1, 0.00214 via D1 + D2,
  against 0.002).
- PA13's rows on the 3200-point grid: free rms 0.172 to 0.183, U 1.20, fixed-Upsilon rms 0.277 to 0.324, MC 0 of 20
  passing.
- Under G*, PA13's K7 was caught (fixed 0.1675) and K6 passed.
- Form B under G* passes the free part (0.0507 / 0.0517) and fails the fixed part (0.1195 / 0.1056). So G*'s fixed line
  0.0660 is one the adopted law does not clear on half A. It was not set for this lane.
- The synthetic grid diagnosis `pa15_diag.out` (three exponential discs, no SPARC number). Its K5 statistic falls about
  as 1/n:
  - the dwarf disc reads 0.00204 at 3200 vs 6400 and 0.00100 at 6400 vs 12800;
  - the worst point is the innermost data radius, inside the evacuated core.

Its cause is stated in advance. The threshold v_th makes sigma = 0 where v_rel <= 10 km/s, which happens at the very
centre, where sigma_1D -> 0. So an undepleted inner nugget sits inside an evacuated shell. Its edge is a jump in rho_f,
and the trapezoid integrates a jump to first order in the spacing. This is numerics. It lives where g_halo / g_B is tiny
(PA13 D2: about 3e-5 in NGC7793).

## 1. Physics: PA13's, loaded read-only, nothing copied

- `pa13.py` is executed up to its grid line `RG = np.geomspace(1e-3, RMAX, 3200)` with PA9's prefix loader.
- That gives the benchmark B0 (sigma0/m 150 cm^2/g, w 180 km/s, v_kick 450 km/s, v_th 10 km/s, t_age 10 Gyr), `sig_m`,
  `f_esc`, `deplete`, `halo_g` (D1 ratio form), `lm_lc`, `mb_grid`, PA7's relations, and QX5's tables.
- PA13 criteria section 2's stated approximations and their direction (depletion is a lower bound on evacuation) carry
  over unchanged.

## 2. Grid: a ladder frozen in advance (the only numerical change)

- **Rungs.** n in {6400, 12800, 25600}, all geomspace(1e-3, 300 kpc, n).
- **K5(n).** max over half A's 89 galaxies, every data radius and all 91 Upsilon of |log10 g_halo(n) - log10 g_halo(2n)|.
  The rows are B0, M-DM, Z (zero scatter). This is exactly PA13's K5 statistic. Tolerance **0.002 dex, unchanged**.
- **Rule.** Take the smallest rung with K5(n) <= 0.002. That n* is used for every row, twin, control and information
  number. Rungs are tried in order. A passing rung stops the ladder, and no rung is skipped or repeated.
- **If no rung passes,** the word is GRADER FAILED / NOT EVALUABLE on SPARC. RESULT.md then states what would fix it, for
  example inserting the v_th edge and the f_esc = 1 edge into the grid.
- **Information beside K5.** K5(n*) on the other three combos (M-Du, B-DM, B-Du). The pooled free and fixed rms of
  B0 M-DM Z at n* and 2n*. Neither changes the word.

## 3. Grader: PA12's, imported, not copied

- `pa12.py` (origin b5e208a1e3) is imported read-only, as PA14 does.
- PA15 calls `P12.gstar` and `P12.gstar_formB` only. G* is T2.SPARC (free per-galaxy Upsilon, pooled weighted rms <=
  0.0660 and 0.50 <= U_median <= 0.80) AND the pooled weighted rms at fixed Upsilon 0.5 (bulge 0.7, I50) <= 0.0660.
- The half-A name list from PA12 must equal PA13's (asserted).

## 4. Trust checks (all run before any row is printed)

| id | check | tolerance |
|---|---|---|
| K0 | `P12.gstar_formB` on half A reproduces PA12's stored form-B G* rows (pa12_A.json: free 0.050746 / U 0.57 / fixed 0.119509 canonical; 0.051658 / 0.52 / 0.105613 alt), and `P12.gstar` on PA7's D rows reproduces pa7_A.json's Z rms for the 4 combos | 1e-9 (form B), 1e-6 (D) |
| K1 | sigma x 0 at n* through `P12.gstar` reproduces PA7's D Z rms for the 4 combos | 1e-6 |
| K2 | closed-form rho_f vs RK4 (PA13's test) | 1e-6 relative |
| K3 | f_esc vs 1e6 isotropic kicks at 12 triples (PA13's test) | 2e-3 absolute |
| K4 | Hernquist potential and SIS Jeans integrators on the n* grid (PA13's test) | 1e-3 relative |
| K5 | the ladder of section 2 | 0.002 dex |
| K6 | planted pass: mock curves from the B0 model itself (M-DM, Z, Upsilon 0.50, eV noise, seed 9400), graded by G* | must PASS G* |
| K7 | planted fail: the same mock with every halo mass +0.5 dex, graded by the unshifted model under G* | must FAIL G* |

- **A FAIL word** needs K0 to K6.
- **A PASS word** needs K0 to K7.
- **Any other miss** of K0 to K5 makes every SPARC word NOT EVALUABLE (grader not trusted).

## 5. Rows, words, footings

- **Rows.** B0 for the four combos (M-DM, M-Du, B-DM, B-Du):
  - Z: zero scatter.
  - MC: 20 draws, seeds 7000 + k, PA7 `draws`. The MC word uses the medians of free rms, U and fixed rms.
- **Row word.** PASSES / FAILS G*. The free-only T2.SPARC word and the fixed-Upsilon rms are printed beside it.
- **Class word on SPARC half A:**
  - A ROW PASSES ON HALF A;
  - NO REGISTERED ROW PASSES ON HALF A;
  - NOT EVALUABLE (grader not trusted).
- **Half B.** It stays blinded whatever the word (coordinator's instruction). A pass would be reported as half-A only,
  and reading B would need its own commit.
- **Footings.** Halo rows contain no a0, so they read the same on both footings. The word is stated once per footing.
  Form B under G* is printed beside them per footing, together with the subset g_B(0.5) < 0.1 a0. Never pooled.
- **Shared fail.** If a row fails G* only by the fixed part, RESULT.md says the law fails that part too (0.1195 /
  0.1056). It also prints the row's fixed rms next to form B's.

## 6. Twins and MUTATE

- **Twins** at n*, real half A, B0, M-DM, Z, graded by G*. Each bites if the free rms or the fixed rms moves >= 5 %
  relative, or the G* word flips.
  - W: w -> infinity.
  - V: v_kick 50 km/s.
  - S: sigma x 0.
- **MUTATE run** (`pa15.py MUTATE`). K6 and K7 are graded with the fixed-Upsilon part of G* removed (T2.SPARC alone).
  K7 must then miss, because PA13 showed Upsilon absorbs a +0.5 dex error under T2. The run exits 1 when K7 misses. If
  K7 is still caught, the MUTATE does not bite, and that is reported.

## 7. Early-types and clusters: INFORMATION (PA13's criteria define no gate there; none is added)

The record rows to set them against are the plain law's mean residuals, log g_obs - log g_law, canonical / alt:
- QX18 ellipticals (7 systems, 2 / 4 / 8 Re, Kroupa): +0.210 / +0.189;
- QX20 X-COP: +0.467 / +0.435.

- **Ellipticals (QX5 `EL`, read through PA13's loaded QX5).**
  - Forward prediction with PA7's relations, no fit to the system's mass:
    - M* = the Kroupa stellar mass of the table (Mbar at r -> infinity);
    - M200 from the inverted SHMR, c from c(M), 4 combos, Z;
    - the medium depleted by `halo_g` on the n* grid, with the Hernquist baryons as the potential.
  - Printed: mean over 21 points of log10 g_obs - log10 g_pred for the medium (B0) and for D (sigma x 0), beside the
    law's +0.210 / +0.189.
  - Any M* outside PA7's SHMR table range is flagged (np.interp clamps there).
  - Stated approximation: the SHMRs are calibrated on Chabrier-like masses, and Kroupa runs about 0.05 dex heavier.
- **X-COP (QX5 `XC`).**
  - The record has no stellar mass for a forward SHMR there, so there is no forward number.
  - Printed instead: the medium's departure from a collisionless halo at the data radii, from PA13's depletion on the
    observed dark mass (pa13.json, read-only), as Delta log g = log10(1 - depletion x (1 - M_b / M_obs)). The mean and
    the extreme are set beside the law's +0.467 / +0.435 (the size of what an extra component would need to give).
- **"Together".** Whether the medium clears discs, early-types and clusters together can be answered only where each is
  graded. Here only discs are. RESULT.md says so and does not combine information rows into a word.

## 8. House rules

- **Files.** One script `pa15.py`, run as `nice -n 15 python3 -I -B`, writing `pa15.out` and `pa15.json`. `pa15.py MUTATE`
  writes `pa15_MUTATE.out` and exits 1.
- **Lean.** `PA15.lean` (`decide` on integer facts read from pa15.json) must exit 0. `PA15_MUTATE.lean` (one fact
  flipped) must exit 1.
- **Banner and wording.** The banner goes on every file, and the component is called the dark medium. Words never used:
  confirms, supports, rules out, proves, favours, closes, derived (as a claim about the record's theory).

kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. A pass is not an adoption.
Adopts nothing.
