# ZUD1 FROZEN CRITERIA: does the gas-rich ultra-diffuse low (gate G10c) repeat on an independent sample, the 112 HI-detected ultra-diffuse galaxies of Zhou et al. 2026 (arXiv 2608.24225)?

2026-12-18. Written and frozen before any file of the paper was downloaded and before any ZUD1 number exists.
TEST lane, not blind. Adopts nothing, relabels no lane, moves no gate word (that is Carl's decision).
kappa = 1/2 and 5.41 FITTED; not theory closed. Footings canonical (a0 9.360324825e-11) / alt (1.131203541e-10),
never pooled. Cold dark energy is a gravitating field component, never a particle; LCDM's component is called
LCDM's halo.

## What was seen before freezing

- The record's own numbers for the 105 ALFALFA ultra-diffuse sources of Leisman et al. 2017 (dex in g, canonical /
  alt): UDP1 -0.698 / -0.735; HIW1 central -0.647 / -0.686; RAW10 rebuild -0.507 / -0.545; FMX1 resolved eleven
  -0.580 / -0.619; LCDM like for like (LCU1) -0.60 to -0.68; matched SPARC rows +0.005 / -0.03.
- Of the paper: its abstract page and a reader's summary of its Tully-Fisher section. 112 ultra-diffuse and 48
  low-surface-brightness galaxies from SMUDGes crossed with FASHI and ALFALFA alpha.100; W20; V = W20 / (2 sin i)
  with cos i = b/a (thin disc); about 30 % on the baryonic Tully-Fisher relation after the tilt correction, about
  half offset to higher baryonic mass, under 20 % the other way; intrinsic thickness 0.3 against 0.4 changes it by
  under 2 %; galaxies of earlier HI studies, Leisman et al. 2017 included, were excluded from its sample.
- No per-galaxy value, table or figure of the paper was seen. No ZUD1 residual had been computed.

## Data (Carl's GO on the download, 2026-12-18)

The arXiv e-print source of 2608.24225 and, if the full per-galaxy table is not in it, the machine-readable table
the paper itself points to. Nothing else is fetched. Files go to the git-ignored `raw/` with a sha256 manifest, are
read with `python3 -I` and never executed.
Before any residual is computed, `AVAILABILITY.md` records which published column feeds which input below and is
committed. If the full per-galaxy table cannot be obtained from those two places, the word is NOT EVALUABLE (DATA):
a rebuild from the SMUDGes, FASHI and ALFALFA catalogues is a different question and needs its own amendment,
committed before any number, and Carl's word on the extra downloads.

## Sample

The paper's final HI-detected ultra-diffuse sample as tabulated (nominally 112). A row is graded if it has a line
width, a distance, a half-light radius, an HI mass and a stellar mass (or the magnitudes for one). Floor: 60 graded
rows in the primary chain, else NOT EVALUABLE. The paper's 48 low-surface-brightness rows go through the same code
as an in-sample comparison (reported, no word).

## Inputs (fixed rules for the column map)

- Width. W-a (the record's): W50 as published; if only W20 is published, W50 := W20 - 19 km/s (RDU1's measured
  constant inside the 105). W-b (the authors'): W20 as published, nothing removed. W-c: Tully-Fouque low-width
  limit W_R^2 = W20^2 - 38^2 (MIR1 A4); rows with W20 <= 38 are not evaluable at that corner.
- Tilt. I-a (the record's, UDP1): sin i = 0.866 for every row, with 0.27 dex in g of tilt scatter in the row error.
  I-b (the authors'): cos i = b/a per galaxy, thin disc. I-c: cos^2 i = (q^2 - 0.3^2) / (1 - 0.3^2), q <= 0.3 gives
  i = 90. Where a corner uses a per-galaxy tilt with a gate, rows with i < 30 degrees are reported, not graded.
- Radius. R_out = 3 r_h, r_h the optical half-light radius as published (angular values times the distance).
- Baryons. M_b = M* + 1.33 M_HI, both as published. If M* is absent: UDP1's recipe from g and g - r
  (M/L_r 0.77, g - r default 0.35, solar M_r 4.65).
- Distance as published.

## Residual and models (UDP1's HUD recipe, copied)

V_obs = W / (2 sin i); g_obs = V_obs^2 / R_out; g_N = G M_b / R_out^2 (point mass). Delta = log10(g_obs / g_pred).
- Form B: the isolated law g = nu(g_N / a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), each footing.
- Twins: Newton (g = g_N); MOND at a0 = 1.2e-10 with the same kernel.
- LCDM: LCU1's machinery, executed read-only and unedited (`lcu1.py` up to its main block), its eight frozen
  combinations (R1 to R4 times NFW / DC14), its graded statistic and its word rule
  (FAILS LOW: p_low < 0.00135 and median < -0.10; FITS: 0.025 <= p_low <= 0.975; else NO VERDICT). The class word
  is the common word of the eight, else NO VERDICT.

Row error s (dex in g) = sqrt(s_W^2 + s_i^2 + 0.10^2); s_W = (2 / ln 10) e_W / W (e_W as published, else 0.10 W);
s_i = 0.27 for I-a; for per-galaxy tilts, half the spread of Delta over b/a +- 0.10.
Statistic: class median with UDP1's `boot_median` 95 % interval (4000 resamples, seed 11). U(c) and L(c) are the
upper and lower ends in chain c.

## Chains

- **P, primary: W-a with I-a.** The record's recipe for the 105, applied to new galaxies.
- **Z: W-b with I-b**, every row. The paper's own convention.
- Corners, one change from P: C1 W-b; C2 W-c; C3 I-b with the 30 degree gate; C4 I-c with the gate; C5 Delta + 0.05
  (HIW1's central conversion); C6 Delta + 0.228 (HIW1's most favourable conversion corner, as LCU1 used it);
  C7 M* x 2; C8 M* x 0.5; C9 and C10 distances scaled to H0 67 and 74 from the paper's own H0.
- Reported, no word: FASHI rows and ALFALFA rows separately; rows with i(b/a) >= 45 degrees; the single sin i that
  would bring the class median to zero under W-a and under W-b; CDT1's matched SPARC control (UDP1 R5 rows within
  0.3 dex in M_b and 0.15 dex in R / r_M) for form B and for LCDM.

## Words (each footing; the lane word needs both footings to agree, else NO VERDICT)

- **REPLICATES**: U(P) < -0.10 and U(Z) < -0.10. ROBUST if U(c) < -0.10 in every corner C1 to C10 as well, else
  FRAGILE with the corners named.
- **DOES NOT REPLICATE**: L(P) > -0.10 and L(Z) > -0.10.
- **NO VERDICT**: anything else, with each chain's reading stated.
- **NOT EVALUABLE**: under 60 graded rows, a control below fails, or the mutated twin does not bite.

Size, reported and not a word: the difference of class medians, Zhou minus the Leisman rows under the identical
chain P, with a 95 % bootstrap interval (4000 resamples of both samples). SAME SIZE if the interval holds zero.

## Controls (all must pass)

- K1. The lane's chain P code on the record's Leisman rows reproduces UDP1's canonical median -0.698 within 0.002.
- K2. The executed LCU1 machinery reproduces `lcu1.json`'s R1 + NFW median on the 105 to 1e-9.
- K3. One Zhou row by hand in SI, independent arithmetic, equals the module to 1e-6 dex.
- K4. Independence: no graded row matches a Leisman source by AGC number, or by position within 1 arcmin where both
  sides have coordinates. A match is dropped and reported.
- K5. Planted law: the Zhou rows' own baryons and radii with speeds placed on the law, random orientations, the
  frozen row errors, chain P: class median within 0.10 of zero. Planted Newton must read below -0.10 and get the
  word REPLICATES-type low (U < -0.10). The grader sees a low when there is one and not otherwise.
- MUTATE (separate output files): nu -> 1 must move the chain P class median by more than 0.10 dex and change the
  form B reading; LCDM with the halo mass set to zero must equal Newton to 1e-12.

## What each outcome means (stated in advance)

- Form B REPLICATES and LCDM FAILS LOW in all eight: the shared fail of G10c repeats on galaxies that are not
  Leisman's. It still does not separate the law from LCDM.
- Form B REPLICATES and LCDM FITS: on this sample the faint class separates the two, against the law.
- Form B DOES NOT REPLICATE: the low of G10c is tied to the Leisman selection or to its pipeline; the row's standing
  would need a fresh look, which is Carl's decision.
- Either way this is a width-and-optical-tilt sample. FMX1 found resolved tilts below the optical ones on eleven
  galaxies, which this lane cannot test; it shares that weakness with the paper.

## Stated limits

Independence here is of objects and, for the FASHI rows, of telescope. It is not independence of method: both
samples are HI-flux-limited single-dish widths with optical sizes and shapes. The optical selection differs
(SMUDGes against Leisman's SDSS-based selection). No forward model of the line profile, no raw spectra, no new tilt
fits. Nothing here can say the data favour the framework.
