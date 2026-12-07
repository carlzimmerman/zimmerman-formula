# EIM2 criteria (FROZEN; committed alone before any radius is looked up and before any script)

Lane: are the 2, 4, 8 Re grading points of the elliptical row (QX18, EIM1; seven X-ray ellipticals of Humphrey et al.
2006, arXiv:astro-ph/0601301) inside the radial range of the X-ray data, or extrapolated from the fitted halo model?
Opened on the owner's "Yes, check it" (decision 2026-12-07j). Id check: EIM2 has no directory, file or commit.

kappa = 1/2 FITTED. Canonical a0 = 9.360324825027975e-11, alt 1.1312035414413022e-10 m/s^2, never pooled. The law is
g = g_N nu(g_N / a0), nu(y) = 1/2 + sqrt(1/4 + 1/y) (STANDING.md item 1). Form B, rule 6 and P9 stay ADOPTED. Adopts
nothing. EIM1's frozen word (NOT EVALUABLE) and G10d's word (FAILS) are not changed by this lane.

**Not blind.** EIM1's numbers by radius are known (2 Re on the law, 8 Re +0.23 to +0.29 dex canonical). My expectation
before the look-up, written so it can be wrong in public: the source's abstract (from memory, not re-read) says the
mass-to-light ratio rises by about ten at about 10 Re, so I expect the data of most galaxies to reach 8 Re, and the row
word MEASURED or MIXED.

## Definitions

- **R_out (per galaxy):** the outer edge of the outermost radial bin of the X-ray temperature / density profile that
  Humphrey et al. fitted their mass model to, in kpc at their adopted distance (D_Mpc of
  `real_research/data/humphrey2006_ellipticals.tsv`). Source rank: (1) TEXT (stated in the paper's text or a table);
  (2) FIGURE-READ from its profile figures, with a read error stated (if only the bin centre can be read, the centre is
  used and marked CENTRE, which calls fewer points measured); (3) OTHER (another published analysis of the same
  galaxy's X-ray data, named, with its instrument). If two ranks disagree by more than 20 %, both are printed and the
  smaller is graded. Every value is recorded with its source sentence or figure number.
- **A grading point** (galaxy, m Re with m = 2, 4, 8 and Re from the same table) is MEASURED if m Re <= R_out and
  EXTRAPOLATED otherwise. For a FIGURE-READ R_out, a point within the read error of R_out is EDGE: counted measured in
  reading A and extrapolated in reading B, both printed.
- **Row word at each m:** MEASURED if at least 6 of 7 galaxies are measured there, EXTRAPOLATED if at most 2 of 7,
  MIXED otherwise. Reading A and reading B each give a word; if they differ, both are printed.
- **NOT EVALUABLE** if R_out is found for fewer than 5 of the 7 galaxies.

## Re-grade inside the data (INFORMATION only; compared with the 0.15 dex line, no gate word)

For EIM1's rows Kroupa, G and C (stars only; gas as read and gas / 10 printed beside), per footing, with EIM1's frozen
inputs and QX18's M_obs:

- D_meas: mean over galaxies of the mean, over that galaxy's MEASURED grading radii, of log10(M_obs / M_law). Galaxies
  with no measured radius drop out; the count is printed.
- Per-radius means over MEASURED points only, with counts.
- D_last: mean over galaxies of the offset at R_out itself (the last measured radius), with R_out / Re printed.
- Per galaxy: R_out, R_out / Re, the word at 8 Re, and row C's offset at 2, 4, 8 Re and at R_out.

## Controls (before any word)

- **K0:** with R_out = infinity the code reproduces EIM1's rows on both footings to 1e-4 (Kroupa +0.2099 / +0.1888,
  G +0.0836 / +0.0650, C +0.1422 / +0.1224).
- **K1 (planted reach):** with R_out := 3 Re for every galaxy the 8 Re and 4 Re words read EXTRAPOLATED, the 2 Re word
  MEASURED, and D_meas equals EIM1's 2 Re mean (canonical Kroupa +0.081, G -0.061, C -0.001) to 1e-3.
- **MUTATE twin:** the inequality inverted (measured iff m Re > R_out): every point not at equality must change its
  word. Writes `eim2_MUTATE.*`, exits 1 if it does not bite. (K1 and the twin bite by construction whatever the
  looked-up radii are; a control keyed to the size of the looked-up numbers is not used.)
- **Lean:** `EIM2.lean` certifies the integer comparisons m Re <= R_out as printed (units 0.01 kpc, decide);
  `EIM2_MUTATE.lean` states one planted false comparison and must fail.

## What this check cannot say (stated, not graded)

- M_obs is Humphrey et al.'s fitted NFW + stars model, not their data points. Inside the data range the model is an
  interpolation, but its outer slope is still set by the NFW form. If the look-up finds their model-independent mass
  points, they are printed beside.
- The X-ray masses assume hydrostatic equilibrium. Its sign and size are not graded here.
- Some of the seven are centres of groups. Baryons of the group outside the galaxy (other members, intragroup gas) are
  not in M_b. Not graded here.
