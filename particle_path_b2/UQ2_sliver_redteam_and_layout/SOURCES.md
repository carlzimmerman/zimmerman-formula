B2, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-12-05). Nothing here is the framework's theory.

# UQ2 sources: what each bound measured and what stands between the data and the mass limit

Everything below is PROVISIONAL: read on 2026-12-05 from abstract pages and HTML full-text pages only (no PDF, no
download), through a summarising fetch tool, so a phrase may be paraphrased; the page and section are given for each.
Search wording was generic and named no project. Where a page did not state an item, this file says "not stated on the
page" and nothing is filled from memory unless marked "from memory".

## P1. Lyman-alpha, Rogers & Peiris 2021 (arXiv:2007.12705; HTML v3, sections Model, Emulation and inference, Results, Discussion)

- Raw data: the 1D flux power spectrum of Boera et al. at z = 4.2, 4.6, 5.0, down to k_f,max = 0.2 s/km.
- Between data and limit: all of dark matter is the axion ("We consider here the case only where ULAs form all the dark
  matter"; sub-dominant fractions "partially weakened", deferred); transfer T(k) = [1 + (alpha k)^beta]^gamma fitted to
  axionCAMB, relative to CDM; quantum pressure only through modified initial conditions at z = 99; Planck 2018 reference
  (Omega_b h^2 0.022126, Omega_c h^2 0.12068, h 0.6686), n_s and A_s varied with Planck priors, Omega_m fixed 0.3209; IGM
  thermal history (T0, gamma, u0, tau0 per redshift) marginalised, with limits on bin-to-bin jumps.
- Limit: log10(m/eV) > -19.64 (2e-20 eV), 95 %. Cutting to k_f,max 0.126 / 0.08 s/km gives -20.24 / -20.64.

## P2. Lyman-alpha, Irsic et al. 2017 (arXiv:1703.04683, abstract page)

- Raw data: XQ-100 and HIRES/MIKE flux power spectra.
- Between: hydrodynamical simulations of FDM; nuisance and thermal parameters marginalised; conservative history allows
  temperature jumps up to 5000 K; dark-matter fraction not stated on the page.
- Limit: 2.0e-21 eV (2 sigma, conservative), 3.75e-21 eV (smoother thermal history).

## P3. Dwarf heating, Dalal & Kravtsov 2022 (arXiv:2203.05750; HTML v2, sections I-II, Eqs. 1-5, Table 1)

- Raw data: projected half-light radii and line-of-sight velocities of Segue 1 (R_1/2 = 24.2 +- 2.8 pc, sigma 3.9 +- 0.8
  km/s) and Segue 2 (40.5 +- 3.0 pc, sigma < 2.6 km/s at 95 %).
- Formula (section I, Eq. 1): Delta sigma*^2 ~ 9 (sigma*/sigma_dm)^4 (hbar/m)^3 t / r_1/2^4, from granule size
  hbar/(m sigma_dm), granule mass (r/R)^3 M, dPhi ~ 3 sigma*^2 (r/r_1/2)^2, kick dPhi/sigma_dm, N ~ sigma_dm t / r. No
  Coulomb logarithm; sigma_dm = 6 km/s in the illustrative estimate.
- Between: NFW halos with v_1/2 a free parameter (Segue 1 prior 1-12.5 km/s, i.e. M(r_1/2) 1e4-1.4e6 Msun); soliton
  heating left out of the bound ("constraints ... using simulations without solitons", called conservative); stars as
  test particles, ages >~ 10 Gyr, evolved 10 Gyr, initial exponential scale r0 free (0-37.5 pc Segue 1); likelihood =
  velocity overlap x size Gaussian, marginalised, uniform prior in 1/m; tides argued away (tidal radii far larger than
  the galaxies); dark-matter fraction not stated as 100 %, the systems called dark dominated (mass-to-light >~ 300).
  "The kinematic data basically constrains the potential depth" and the size then constrains m.
- Limit: 3e-19 eV at 99 % (Table 1: 5.87 / 4.15 / 2.86 x 1e-19 at 1 / 2 / 3 sigma). Other dwarfs cited in the text:
  Carina >~ 5e-21, Bootes I > 1e-20, Leo IV > 3e-20 eV; "FDM with m < 1e-20 eV would remain excluded" without Segue
  (secondary citations, not read at their primary source, not graded).

### Criticisms of the dwarf-heating bound, and replies

- Liu & Li 2026, "Tidal Heating of Stellar Clusters in Fuzzy Dark Matter Halos" (arXiv:2604.26393, abstract page): the
  earlier simulation bound used a diffusion approximation "valid only when the de Broglie wavelength is much smaller
  than the galaxy's half-light radius"; when the wavelength is much larger than the cluster, tidal heating dominates; a
  reduced soliton mass and a tidally stripped halo can suppress heating; halo structure and environment must be modelled.
- Caputo & Teodori 2026 (arXiv:2604.01278; HTML v2, sections II, VI): for Segue 1 "the more likely excluded range" is
  about 1e-20 to 1e-19 eV, "if Segue I is indeed dark-matter dominated, which is not yet clear"; tides and stellar
  self-gravity can change heating bounds "in significant ways"; cites Keck spectroscopy finding no evidence for dark
  matter in UNIONS 1 (= Ursa Major III). (The last 26 % of the HTML page was not read.)
- Yang et al. (tidal stripping) and Capanelli et al. (self-interactions): known only through the reply below; not read.
- Reply, May, Dalal & Kravtsov 2025 (arXiv:2509.02781; HTML v1): the cited tidal simulations "exhibit no evidence of
  tidal suppression of FDM heating"; truncated halos at 160 and 320 pc change nothing significant; full nonlinear runs
  heat more than the perturbative method (soliton fluctuations), so the perturbative bound is conservative;
  self-interactions do not change the bound; by their account Segue 1 alone excludes every mass below 1e-19 eV. No direct reply to
  the quasi-particle / diffusion-validity objection was found ("not found").

## P4. Milky Way satellites, Nadler et al. 2021 (arXiv:2008.00022, abstract page)

- Raw data: the DES (and Pan-STARRS1, not named on the page) Milky Way satellite census.
- Between: a mapping between galaxies and halos marginalised; Milky Way system properties; subhalo disruption by the
  disk. Transfer function and half-mode mass not described on the page; dark-matter fraction not stated.
- Limit: 2.9e-21 eV, 95 % (lambda_dB <~ 0.5 kpc).

## P5. Lensed radio arc, Powell et al. 2023 (arXiv:2302.10941, abstract page)

- Raw data: one VLBI-resolved lensed radio jet (arc), milli-arcsecond resolution.
- Between: granules in the lens's main halo; stated robust "across a wide range of assumed dark matter fractions and
  velocity dispersions". Lens not named on the page.
- Limit: m <= 4.4e-21 eV disfavoured at 20:1 (scalar); 1.4e-21 for vector / multi-field.

## P6. Eridanus II star cluster, Marsh & Niemeyer 2019 (arXiv:1810.08543; abstract page and ar5iv HTML, Eqs. 13-16)

- Raw data: an old star cluster at the centre of Eridanus II (half-light radius 13 pc) and the galaxy's sigma 6.9
  (+1.2 / -0.9) km/s.
- Between: soliton core with r_c = r_h plus granules; central dark density 0.15 Msun/pc^3; diffusion coefficient
  D ~ 8 pi G^2 rho0^2 P_delta / v x log (Eq. 15), P_delta the granule power (scales as lambda^3); cluster growth from 2 pc
  to 13 pc must take longer than 3 Gyr (ages 3-12 Gyr); all of dark matter (F = Omega_a / Omega_d = 1), lower fractions
  via F; distance 370 kpc.
- Limit: about 0.8e-21 to 1e-19 eV disfavoured (upper end 0.6-1e-19), plus resonance bands at 1e-21 to 5e-21; the
  diffusion approximation's limits named as a source of uncertainty (abstract).

## P7. Ursa Major III, May, Dalal & Kravtsov 2025 (arXiv:2509.02781; HTML v1, section V, Eq. 6)

- Raw data: R_1/2 = 3 +- 1 pc (2D), sigma = 1.9 +- 1.4 km/s, M* about 16 Msun, pericentre 12.6 +- 0.7 kpc, apocentre 26
  (+7 / -6) kpc (from Smith et al. 2024 as cited).
- Between: dark dominated (M(<r_1/2) about 1e4 Msun from sigma), all of dark matter ultralight; growth time of r_1/2
  must exceed 10 Gyr; dispersion "quite sensitive to outlier rejection", single-epoch, binaries "could artificially
  inflate" it; the star-cluster reading argued against (disruption in about 400 Myr).
- Limit: m > 8e-18 eV at 95 % (uniform in 1/m).

## Vortices (obstacle a)

- arXiv:2004.01188 (abstract page; authors not shown by the tool, from memory Hui, Joyce, Landry and Li 2021): vortex
  rings form where interference drives the density to zero; "about one vortex ring per de Broglie volume"; density
  ~ r^2 and velocity ~ 1/r near a core.

## Record sources (read-only, path:line in RESULT.md)

The record files listed in FROZEN_CRITERIA.md. Two record results enter as numbers: the helium table
(`closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cosmology/nuclei/RESULT.md` lines 5-12) and STF2's forest sound
speed (`closure_2026_12_03/STF2_stiffness_head_to_head/RESULT.md` line 26).
