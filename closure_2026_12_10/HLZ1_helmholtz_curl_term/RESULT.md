# HLZ1 RESULT: the curl term (DRV1 gap (ii), the Helmholtz identification) as a number on what the gates grade

Written 2026-12-10. Criteria `FROZEN_CRITERIA.md`, committed alone and pushed before any script or number (origin
b6147b30c2); code committed before its first graded run; departures D1-D3 in `DEPARTURES.md`. TEST lane under Carl's
decision (2026-12-10). Information only: **adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* stay FITTED.
Footings canonical / alt, never pooled. Cold dark energy is a gravitating field component, never a particle.

## Words

| target | graded where | shift (primary; sweep ends) | needed to move the gate | word (canonical / alt) |
|---|---|---|---|---|
| SPARC, G10a | every graded point | rms +0.0019 / +0.0021 (law -> exact field; QX8, **already inside G10a's 0.0563 / 0.0558**); QX8's per-point T re-derived by new code to 0.007 dex median | rms past 0.0660 | **NEGLIGIBLE / NEGLIGIBLE** |
| HUDs (91), G10c | R = 3 a_h (RAW10) | median S_A -0.006; ends -0.026 to +0.004 | -S_A >= 0.407 / 0.445 | **BOUNDED (<= 0.026 dex) / BOUNDED (<= 0.026 dex)** |
| AGC 114905, G10c | 9.9 kpc (RAW_CUBE) | S_A +0.002; ends -0.011 to +0.007 | -S_A >= 0.737 / 0.776 | **NEGLIGIBLE / NEGLIGIBLE** |
| Milky Way K_z(R0, 1.1 kpc), G16 exact-field column | 4 halo-free census rows | AQUAL -> QUMOND band edge +0.0003 / +0.0004 dex (d 2.02 -> 2.04; 3.91 -> 3.94) | d crossing 3 | **NEGLIGIBLE / NEGLIGIBLE** |
| FRIDA (9), information | r_kpc (HLD1) | median S_A -0.004; ends -0.019 to +0.005 | (no word) | information |

**Plainly: the curl term cannot move G10c.** The HUDs sit about 0.5 dex below the law; the action's own field (AQUAL)
lowers the prediction at their graded radius by a median 0.006 dex (at most 0.026 at any frozen sweep end, 0.09 for the
single most extreme HUD). That is about 1 / 16 of what the gate needs. The same holds for AGC 114905, whose graded ring
lies where the disc correction has already died away (it even has the wrong sign there, +0.002).

## What the curl term is, numerically

S_A = log10 g_AQUAL - log10[nu(g_N/a0) g_N] (the action vs the algebraic rule), S_Q the same for QUMOND (the
Helmholtz-projected field), both in the midplane, both from the same grid as g_N.

1. **AQUAL and QUMOND nearly coincide where graded.** |S_A - S_Q|: disc grid max 0.012 (0.5 R_d, deepest discs);
   HUDs (1,092 points) max 0.003; AGC 114905 max 0.003; MW K_z 0.0003-0.0010 dex; SPARC subset (442 points)
   median 0.0005, 95th percentile 0.006, max 0.034 (one innermost point). So the difference between the action's field and the
   curl-free projection, the residual the spine names, is numerically tiny where the gates look.
2. **Both differ from the algebraic rule in the inner disc**, by the known Brada-Milgrom effect (the vertical Newtonian
   field enters |grad Phi|). Disc grid (exponential, S_A at R/R_d = 0.5, 1, 2, 3, 4, 6):
   - bright (Y = G M/(R_d^2 a0) = 30): -0.025 to -0.018 at 0.5 R_d, -0.015 at R_d, |S_A| <= 0.007 from 2 R_d out;
   - deep (Y = 0.003): -0.175 (h_z/R_d 0.05) to -0.091 (0.3) at 0.5 R_d; -0.096 to -0.054 at R_d; -0.033 to -0.023 at
     2 R_d; -0.008 at 3 R_d; +0.003 to -0.001 at 4 R_d; +0.005 to +0.008 at 6 R_d.
   Thinner and deeper means larger, and only inside ~2 R_d. QX4's record (-0.097 dex at R_d, Sigma_0 = 10 Msun/pc^2)
   is reproduced (-0.082 to -0.096 here at the comparable Y).
3. HUDs are graded at 3 a_h = 5 stellar scale lengths, and their gas discs (R_g = R_HI/3) put 3 a_h near 2-3 R_g. That
   is why the shift is small. Only the R_g x 1.5 sweep end (the grade moving inside the gas disc) reaches -0.026.
4. Beside it, not the curl term (information): replacing RAW10's point mass M_b by the thin disc model changes the
   prediction by W = +0.003 dex (primary), -0.09 to +0.04 over the sweep ends. Even that whole-model change is well
   short of 0.4 dex.

## SPARC (G10a)

G10a is **already graded on the exact AQUAL field**: PD1's P2 multiplies the law by QX8's per-point 10^T. HLZ1 re-derived
QX8's T with independent code (cylindrical (R, z) finite volume rather than QX8's (ln r, theta) grid; QX8's baryon
recipe re-coded) on QX8's 12-galaxy subset at U = 0.60: median |T_HLZ1 - T_QX8| 0.0070 / 0.0074 dex over 221 points
(line 0.01, PASS), 90th percentile 0.029 / 0.032. Per galaxy the medians differ by 0.003 to 0.020 dex; neither solver
is systematically lower (signs mixed). QX8's full T distribution at that node: median -0.010 / -0.011 dex, 5-95 %
-0.141 .. +0.007, |T| > 0.02 at 38 % of points (all inner points of low-surface-brightness discs). G10a's rms change
from it, +0.0019 / +0.0021, is QX8's and is already in the gate's number.

## Milky Way (G16)

| row | Newton | AQUAL (HLZ1) | RKZ2 / PSR1 exact field | QUMOND | algebraic on the Newtonian vector |
|---|---|---|---|---|---|
| low | 36.89 | 72.37 / 77.12 | 72.38 / 77.13 | 72.49 / 77.25 | 72.98 / 77.80 |
| middle lower | 41.34 | 70.84 / 75.00 | 70.84 / 75.00 | 70.89 / 75.07 | 71.71 / 75.98 |
| middle upper | 51.13 | 84.32 / 89.08 | 84.33 / 89.09 | 84.50 / 89.29 | 85.11 / 89.97 |
| high | 55.10 | 84.92 / 89.33 | 84.92 / 89.34 | 85.04 / 89.49 | 85.79 / 90.32 |

K_z(R0 = 8.122 kpc, 1.1 kpc)/2piG in Msun/pc^2, canonical / alt. The new solver reproduces PSR1's AQUAL tables to
<= 0.02 %. The QUMOND reading moves every row by +0.05 to +0.21 Msun/pc^2. The exact-field column of G16 stays
d = 2.02 -> 2.04 (canonical) and 3.91 -> 3.94 (alt) from the published 66.4 +- 2.2. In-plane g_R(R0) AQUAL vs QUMOND:
<= 0.001 dex. G16 stays NOT DECIDED (Carl's decision 12-07n); this lane changes nothing there. The disc-hugging excess
of the exact field over the round readings is real geometry, and AQUAL and QUMOND share it.

## Controls and MUTATE

- K0a Plummer (y 3.9 -> 0.017): max error QUMOND 0.058 %, AQUAL 0.058 % (line 0.1 %). PASS.
- K0b slab: 0.027 % at dz0 = h/80 (PASS); at h/40 it read 0.110 %, FAIL by the line, a second-order readout error
  at the point nearest the plane (D2).
- K0c cylinder 0.012 %; K0d (i) mu = 1 vs Newton 1.4e-9; K0d (ii) Miyamoto-Nagai b/a 0.1 / 0.3: 0.056 % / 0.038 %.
  PASS. K0e (information) near-Kuzmin vs the BM95 form: 0.46 % (line 2 %).
- K1 ladder: disc grid <= 0.0002 dex (fine) and <= 0.00005 (box x 2); HUDs <= 6e-6. K2 Picard change < 1e-8 in every
  graded solve (10-18 iterations).
- K3: PASS (above).
- MUTATE: M1 mu = 1 -> K0a 88 % off, BITES; M2 transverse gradient dropped -> 10 %, BITES; M3 z = 0 Dirichlet ->
  K0b off by x 3.5, BITES. **M4 (a0 x 10 on the HUDs) DOES NOT BITE** (-0.0005 dex): the HUDs are deep, and in the deep
  regime the ratio depends on shape only. The mutation was badly designed (D3); the a0 wiring bites in M1, the disc
  grid and the MW footings.

## Lean

`HLZ1.lean`: the section-4 word rule as decidable functions on integers (shifts x 1e4 dex), every target's word as a
theorem by `decide`, and the crossing arithmetic (e.g. -0.507 - s >= -0.10 iff -s >= 0.407) by `omega`.
`lake env lean` exit 0, 0 sorry (`HLZ1_lean.out`). `HLZ1_MUTATE.lean` plants the wrong word on every target: 8 errors,
exit 1 (`HLZ1_MUTATE_lean.out`).

## For the spine (DRV1 gap (ii))

The Helmholtz identification stays NOT FORMALIZED in Lean (Mathlib has no Helmholtz-Hodge decomposition of L^2(R^3)).
Numerically, the gap is closed for what the gates grade:
- AQUAL vs QUMOND: <= 0.003 dex for the HUDs and AGC 114905, <= 0.001 for the MW row, median 0.0005 (max 0.034,
  innermost points) on the SPARC subset.
- The larger algebraic-vs-field difference is already in G10a (QX8), is NEGLIGIBLE for AGC 114905 and the MW row, and
  is BOUNDED at <= 0.026 dex for the HUDs, about 16 x short of what G10c needs.
No spine row changes; this file proposes no patch.

## Files

`hlz1_core.py` (solver), `hlz1_run.py` (stages), `hlz1_words.py` (words + Lean writer); `hlz1_<stage>.out/.json` for
controls, mutate, grid, sparc, hud, frida, agc, mw, ladder, mutate4, words; `HLZ1.lean`, `HLZ1_MUTATE.lean` and their
`.out`. Per-solve checkpoints in `work/` (git-ignored). No data downloaded. Compute: about 1.2 h of one niced thread.
