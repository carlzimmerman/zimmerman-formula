# MSA1 RESULT: the law's a0(z) on the MSA-3D JWST/NIRSpec discs (0.57 < z < 1.69)

**Canonical (a0 = 9.3603e-11): NO VERDICT** in all four cases (rho_DE constant; D-Pan, D-DES5, D-Uni).
**Alt (a0 = 1.1312e-10): NO VERDICT** in all four cases.

As published, the law's level is low on both footings. With a baryon budget that does not come from the kinematics
(catalogue M*, Tacconi 2018 molecular gas, Chowdhury 2022 HI), the 24 golden discs rotate faster than the law predicts
at 2.2 R_s by +0.088 +- 0.019 dex in V on canonical (P_R 4.7) and +0.075 +- 0.018 dex on alt (P_R 4.1). Any one of three
frozen brackets brings this under 2: a Salpeter IMF (P_R 1.85 / 1.32), molecular gas at twice Tacconi (1.55 / 1.04), or
no pressure-support term (1.19 / 0.67). So the brackets span both words and the label is NO VERDICT.

The a0(z) shape row has no power. If the MUSE-DARK rise, a0 = (1.00 + 1.59 z) x 1e-10, is injected into noiseless law
speeds with the same per-galaxy errors, the fit recovers s = 0.59 +- 0.72 per unit z in ln a0 (P 0.82), so the mutation
does not bite. The measured slope is s = -1.42 +- 0.74 (canonical; alt -1.41 +- 0.73). The law predicts 0 (case L) or
-0.11 to -0.17 (D cases), giving P_A 1.7-1.9. The law and constant a0 are separated by only 0.15-0.23 sigma.

TEST lane. Criteria: FROZEN_CRITERIA.md, written and hashed (FROZEN_CRITERIA.sha256, 16:14 UTC) before any script or
number. No git actions by this lane. Adopts nothing, relabels nothing, and does not touch the scorecard. Footings are never
pooled. Cold dark energy is a gravitating field component; no particle is added.

## Data
Espejo Salcedo et al., arXiv:2606.27853v2: 24 golden + 6 good discs. Every graded number is parsed from the LaTeX
tables in the arXiv source (Table 1: z, log M*, SFR; Table 3 v14: R_e,disk, sigma_0, V_rot(2.2 R_s) with total errors,
f_DM(R_e), B/T; App. table: fitted log M_bar). **No pixel reads.** The supplementary curve PDF was not used.
Downloads (`_external_data/msa1/`, about 90 MB): arXiv source v2, Tacconi 2018 PDF, Chowdhury 2022 source, Wang 2016
source. After the criteria were frozen, the Wang 2016 coefficients (0.506, -3.293), which the criteria quoted, were
checked against that paper's source: src_1605.01489.tar sha256 d9ea31eda472d70c5a7469ea460e8e4e72aec1baff0848dec724798998af7a01,
MDHI.tex line 232. They match, so nothing changed.

## Table (as published; Pmin / Pmax over the 288-configuration frozen grid)

| footing | case | mean r (dex) | P_R0 | P_R min/max | R word | s (ln a0 per z) | s_law | P_A0 | A word | headline |
|---|---|---|---|---|---|---|---|---|---|---|
| canonical | L | +0.088 +- 0.019 | 4.67 | 0.00 / 16.7 | NO VERDICT | -1.42 +- 0.74 | 0 | 1.90 | NO VERDICT (no power) | NO VERDICT |
| canonical | D-Pan | +0.089 | 4.78 | 0.00 / 16.9 | NO VERDICT | -1.42 | -0.114 | 1.74 | NO VERDICT (no power) | NO VERDICT |
| canonical | D-DES5 | +0.088 | 4.75 | 0.01 / 16.9 | NO VERDICT | -1.42 | -0.141 | 1.71 | NO VERDICT (no power) | NO VERDICT |
| canonical | D-Uni | +0.087 | 4.70 | 0.00 / 16.9 | NO VERDICT | -1.41 | -0.166 | 1.68 | NO VERDICT (no power) | NO VERDICT |
| alt | L | +0.075 +- 0.018 | 4.10 | 0.02 / 16.0 | NO VERDICT | -1.41 +- 0.73 | 0 | 1.93 | NO VERDICT (no power) | NO VERDICT |
| alt | D-Pan | +0.077 | 4.22 | 0.04 / 16.3 | NO VERDICT | -1.41 | -0.114 | 1.77 | NO VERDICT (no power) | NO VERDICT |
| alt | D-DES5 | +0.076 | 4.18 | 0.00 / 16.3 | NO VERDICT | -1.41 | -0.141 | 1.73 | NO VERDICT (no power) | NO VERDICT |
| alt | D-Uni | +0.075 | 4.13 | 0.01 / 16.2 | NO VERDICT | -1.41 | -0.166 | 1.70 | NO VERDICT (no power) | NO VERDICT |

How to read the table:
- r = log10(V_c,obs / V_law) at 2.2 R_s, where V_c^2 = V_rot^2 + 1.2 sigma_0^2 R/R_s (the paper's convention).
- chi^2 for row R is 28.7 / 23 on canonical, so the inflation is small.
- To bring P_R to 2 needs a uniform +0.050 dex (canonical) or +0.039 dex (alt) more in V_law.
- The fitted amplitude is A = 3.08e-10 at z = 1.1. With s free, the level comes out about 3 times the footing.

## Power (twins)
- **Newton twin** (V = V_bar): +0.197 +- 0.028 dex, P_R 7.1; slope against z -0.26 (P 3.4). The data clearly reject
  baryons alone, so the level row has power against Newton.
- **Constant-a0 MOND twin** (a0 = 1.2e-10): +0.071 +- 0.018, P_R 3.9. This is close to the law on alt; the level cannot
  tell the law from constant-a0 MOND.
- **Shape**: the mutation (the MUSE-DARK rise) does not bite (P 0.82). The law's rho_DE tracking differs from constant a0
  by 0.15-0.23 sigma_s, and MUSE-DARK's rise differs from the law by 0.8-1.0 sigma_s. Most of sigma_s comes from the
  0.2 dex baryon-mass uncertainty and from the massive high-z discs, which sit near the Newtonian regime (for example
  9960 and 11843 at g_bar ~ 13 and 6 a0), where V barely depends on a0.
- **NULL** (law speeds fed back in each case): P_R 0.000 and P_A <= 0.007. It does not bite.

## Against the MUSE-DARK rise (CJ1 row 26)
The measured slope, -1.42 +- 0.74, has the opposite sign to MUSE-DARK's rise. Over these redshifts that rise is
s_MD = +0.58, and the data differ from it by 2.7 sigma on both footings. That is short of the frozen 3 sigma, and the
injected rise is not recoverable (MUT P 0.82). **This lane does not move row 26.** The supporting row Z points the same
way: residuals fall with z, slope -0.15 +- 0.06 (P 2.5-2.7). If anything, the MSA-3D discs do not need a rising a0. This
is not a graded statement.

## f_DM(R_e) (row F, supporting)
The law's phantom fraction, 1 - g_bar/g_law at R_e,disk with the catalogue budget, has a golden median of
**0.39 (canonical) / 0.42 (alt)**, 68 % range 0.20-0.54. The paper quotes 0.73. The rule says DIFFERS, by 0.31-0.34
against the paper's stated ~0.2 normalisation uncertainty. The paper's 0.73 uses dynamically fitted baryon masses, which sit
0.29 dex below the catalogue budget here (paper: 0.31; KA7). At the catalogue scale the paper itself gets about 0.48
(+0.5 dex prior test), close to the law's value. With the paper's fitted M_bar (route K, not independent), the law's
f_DM is 0.46 / 0.49 and its level sits 0.13-0.14 dex low (P about 6). So the law cannot reproduce 0.73 unless baryons are
at the catalogue scale or higher, and the paper's kinematics prefer lower baryon masses.

## Brackets (single edges, case L; P_R canonical / alt)
- Stellar M/L -0.15 / +0.15 dex: 6.09 / 2.98 (canonical); 5.51 / 2.43 (alt).
- IMF Salpeter (+0.24 dex): 1.85 / 1.32.
- Molecular gas: none 10.8 / 10.2; x 0.5 7.1 / 6.5; x 2 1.55 / 1.04. Leaving out H2, the MUSE-DARK situation, makes the
  gap 0.18 dex.
- HI off: 4.77 / 4.23.
- Pressure k = 0 / 2.0: 1.19 / 6.75 (canonical); 0.67 / 6.22 (alt).
- All 30 discs: 4.03 / 3.47.
- P_A stays within 0.3-2.8 across the whole grid; s stays negative everywhere (-4.7 to -0.36).

## Known answers
All seven pass:
- KA1: f(z) reproduces MDZ1.
- KA2: canonical a0 is 9.3624e-11.
- KA3: Freeman disc peak 0.3870 at 2.15 R_d.
- KA4: Tacconi 2018 M_mol/M* golden median 0.96, range 0.14-1.94 (paper: 0.9, 0.1-1.8).
- KA5: HI(<2R_e) raise 0.048 dex (paper: 0.08).
- KA6: SI check.
- KA7: fitted M_bar minus the catalogue budget, -0.29 dex (paper: -0.31).

## Red-team notes and limits
- V_rot(2.2 R_s) is a DysmalPy model quantity, not a raw curve point. Its forward model assumes a Newton + gNFW halo, but
  V_rot is fixed by the data.
- The pressure term is the biggest lever. The paper's finite-thickness k = 1.2 is primary; k = 0 to 2 spans the words.
  sigma_0 ~ 34-63 km/s against V ~ 75-300 km/s.
- Gas masses come from the same scaling relations as the paper's prior and are not measured per galaxy. Molecular gas
  doubles the stellar mass at the median.
- Four massive discs (9960, 11843, 8512, 13416) have no root for the Wang-profile HI disc and use h = R_HI/2. Their HI
  term is negligible.
- Not bracketed: disc thickness on V_bar, the algebraic law on a thin disc versus a full field solution, and the external
  field effect.
- 13416 (good sample, edge-on, f_DM 0.03) overshoots the law by 0.24 dex, and 9960 by 0.085 dex. Both are massive and
  compact.

## Run
`python3 -I -B msa1.py <lane_dir> <arXiv src dir> <mode>`. The mode order is NULL, MUT, canonical, alt: the graded runs
read msa1_MUT.json for the power flag. Each graded run takes about 16 s. The script refuses tables whose sha256 differs
from the frozen values. Outputs: `msa1_{NULL,MUT,canonical,alt}.{out,json}`.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
