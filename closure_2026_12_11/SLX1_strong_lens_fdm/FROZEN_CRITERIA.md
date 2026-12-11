# SLX1 FROZEN CRITERIA: form B's dark fraction inside the Einstein radius of SLACS lenses

Committed alone, before any SLX1 script, theorem or number. Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. The cold component is cold dark energy, a gravitating
field component, never a particle. Footings canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2, graded
separately and never pooled. No network; nothing is fetched.

## 0. Why, and what the record already holds

The question: what dark fraction inside the Einstein radius does form B predict for massive ellipticals, and does it
match the lensing-plus-stellar-population value? The record already ran this test twice with OTHER kernels:
h53 (hunt_2026/h53_h54_slacs_lenses.py, kernel nu_RAR = 1/(1 - exp(-sqrt y)), a0 9.36e-11 / 1.13e-10) and CFG33
(kernel nu_mono). Neither used form B's law. Form B's law is g^2/(a0 + g) = g_N, i.e.

    nu_B(y) = 1/2 + sqrt(1/4 + 1/y),   y = g_N/a0,   g = nu_B(y) g_N.

At y ~ 10 (an Einstein radius) nu_B = 1.092 against nu_RAR = 1.044, so the answer is not already on disk. h53's
committed numbers serve here only as a code control (K0d), never as the result.

## 1. Data (on disk, committed in the record; nothing downloaded)

- `real_research/data/slacs_auger2009_lenses.tsv`, SHA-256
  d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d: Auger et al. 2009, ApJ 705, 1099 (SLACS IX),
  VizieR J/ApJ/705/1099/lenses (fetched 2026-09-03 by an earlier lane). Columns used: zlens, zsrc, RE (Einstein radius,
  kpc), Mass (log M_E, Msun), Fc / e_Fc and Fs / e_Fs (projected stellar fraction inside R_E, Chabrier / Salpeter),
  logMc / logMs (stellar masses), Re(V), Re(I) (arcsec).
- Sample (frozen as h53's): every row with finite zlens, zsrc, RE, Mass, Fc, Fs, logMc, logMs and at least one of
  Re(V), Re(I) (a missing band takes the other band's radius). Expected N = 70; a different N is reported, not tuned.
- Cosmology for converting arcsec to kpc and for the Einstein-mass check: Auger's own (Omega_m 0.3, Omega_L 0.7,
  h 0.7), the one the table's kpc and Msun are written in.

## 2. Model (form B on the baryons, the record's lensing convention)

- **Which mass sees the law.** Inside a galaxy, form B is the law on the baryons (rule 6 is the law unscaled inside
  the third caustic; SPARC and the KiDS isolated rows, LTP1 / ILC1, use the law on baryons only). No cold-dark-energy
  charge is placed inside R_E. Baryons = stars (M_b = M*); hot and cold gas inside 5 kpc are a few per cent of M* in
  these galaxies and are left out of the primary; beside (B3) M_b = M* (1 + 10^(-0.69 log M* + 6.63)) with the gas
  distributed like the stars, as an upper bracket.
- **Stars.** Spherical de Vaucouleurs (Sersic n = 4) with the tabulated M* of the IMF graded and the tabulated
  effective radius; 3-D density Prugniel-Simien (p = 1 - 0.6097/n + 0.05463/n^2), b_n Ciotti-Bertin; projected mass the
  exact Sersic incomplete-gamma law.
- **Field.** g_N(r) = G M_b(<r)/r^2 (sphere); g(r) = nu_B(g_N/a0) g_N; enclosed dynamical mass M_dyn(r) = g r^2/G =
  nu_B M_b(<r). Phantom density = d(M_dyn - M_b)/dr / (4 pi r^2).
- **Lensing.** Light sees M_dyn (the record's KiDS convention: the law's enclosed dynamical mass projected exactly,
  LTP1 section 1). The projected mass inside the cylinder R_E is the line-of-sight integral of the 3-D density:
  M_2D(<R) = int dM/dr w(r; R) dr, w = 1 for r <= R, 1 - sqrt(1 - R^2/r^2) for r > R, out to r_max = 3 Mpc (beside:
  20 Mpc; the phantom of a point mass grows as r, so the truncation dependence is reported, B4). It is NOT nu times the
  projected stellar mass.
- **External field.** None: the lenses are treated as isolated, as the KiDS isolated rows are. Any external field can
  only lower the phantom and so lower the predicted dark fraction; the direction is stated, no size is computed.
- **Prediction per lens.** Boost B = M_dyn,2D(<R_E)/M*_2D(<R_E), computed from that IMF's own M* (a lighter IMF sits at
  lower y and gets a larger boost). Predicted dark fraction f_pred = 1 - 1/B. Beside (B1) the local 3-D value
  1 - 1/nu_B(g_N(R_E)/a0) (the brief's formula), which is not the lensing quantity.
- **Observed.** f_obs = 1 - F (F = Fs or Fc), error e_F (Auger's, it carries his stellar-mass error). Predicted
  Einstein mass M_pred = F B M_E (the stellar mass inside R_E from Auger's own measured f_*, the boost from this model:
  h53's normalisation-free estimator, because a de Vaucouleurs light fraction does not reproduce Auger's to better than
  ~10%). Then f_pred - f_obs = (F B - 1)/B and the per-lens pull is

      z_i = (f_pred - f_obs)/e_F = (M_pred/M_E - 1)/(B e_F)

  (the same number read as a fraction or as a mass).
- **Band.** Primary R_e from V (h53's validation B: V has half the per-lens scatter against Auger's own light
  fraction); I graded beside with the same rules. If V and I give different words the cell's word carries the suffix
  BAND-SENSITIVE.
- Beside (B2): fully model-based M_pred,model = B M*_2D,model(<R_E), compared with M_E, error from e_logM*.

## 3. Cells

IMF in {Chabrier, Salpeter} x footing in {canonical, alt}: four cells, each graded alone, never pooled.

## 4. Statistics and words (per cell)

Per cell: median z over lenses, its 95% bootstrap interval (4000 resamples of lenses, seed fixed 20261211), the
16-84 percentile spread of z, median f_pred, median f_obs, median Delta f = f_pred - f_obs, median M_pred/M_E.

| condition | word |
|---|---|
| median z > +1 and the 2.5% bootstrap bound of median z > 0 | **OVER-PREDICTS** |
| median z < -1 and the 97.5% bootstrap bound of median z < 0 | **UNDER-PREDICTS** (by median Delta f, and M_pred/M_E) |
| abs(median z) <= 1 | **FORM B MATCHES SLACS M(<R_E)** (IMF named) |
| anything else | NOT DECIDED |
| table missing or N < 30 | NOT EVALUABLE (missing table listed) |

The quotable line is written from the canonical and alt cells separately, e.g. "form B predicts f_DM(<R_E) = a % (16-84
percentile b-c %) for SLACS with a Chabrier IMF; the lens data give d % (16-84 e-f %)".

## 5. Checks (must pass before any word is read)

- **K0a geometry.** M_E recomputed from R_E, the two redshifts and Auger's cosmology matches the Mass column: median
  offset within 0.01 dex, scatter below 0.01 dex.
- **K0b Newtonian control.** nu = 1 gives B = 1 and f_pred = 0 for every lens to 1e-9.
- **K0c projection.** Numerically projecting the Prugniel-Simien stars returns the exact Sersic projected mass at
  R/R_e = 0.3, 0.6, 1, 2 within 3%.
- **K0d code control.** With h53's kernel (nu_RAR) and h53's a0 (9.36e-11, 1.13e-10) this code reproduces h53's
  committed Salpeter kappa_bar (canonical 0.825 V / 0.794 I; alt 0.854 / 0.812) within 0.005.
- **MUTATE (numeric).** nu_B -> 2 nu_B (then B >= 2 and f_pred >= 1/2 in every lens). Bite line, one-sided: the word
  must change in every cell, and in every cell median f_pred must be >= 0.5. A cell where it does not change voids
  that cell's word.
- **Lean (small algebra only).** nu_B solves the law (nu^2 y = 1 + nu y); nu_B > 1 for y > 0; nu_B antitone on y > 0;
  f = 1 - 1/nu_B lies in (0, 1) and is antitone in y; nu = 1 gives f = 0; nu' = 2 nu_B gives f >= 1/2. Exit 0,
  standard axioms, zero sorry; a MUTATE twin with a planted false claim (f increasing in y) must fail to compile.
  Built standalone (lean -R), the lakefile is not edited.

## 6. Beside rows (no word)

- B1 the local 3-D f at r = R_E; B2 the fully model-based mass ratio; B3 gas bracket; B4 line of sight cut at 20 Mpc;
  B5 the brief's rough estimate redone: M* = 3e11 Msun, R_E = 5 kpc, R_e in {5, 7, 10} kpc, both f readings, both
  footings; B6 the same lenses under nu_RAR (h53's kernel) at the frozen footings, to show the kernel's size.

## 7. Rules

No home paths; no chat quotes; no raw data committed (the table is already in the record and is read, not copied).
Peak RSS target below 4 GB. Commit explicit lane paths only.
