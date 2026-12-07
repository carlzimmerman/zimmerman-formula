# SDC1: the dark column at the transition, a0/(2 pi G) or the law's own value? (criteria, frozen before the outcome)

Swing ("swing another one", 2026-12-07). Adopts nothing. Tests one claim of the pasted text answered before BMX1:
"Sigma_EQN1 = a0 / (2 pi G) = 106.9 Msun/pc^2 is a dark-core attractor". The number is the record's own H037
(hy4_push/H037_H033_CORRECTED.py), which derived the one half from mu_2 (not the record's law) and compared it to an
earlier SPARC median of 1.91 taken with a different recipe (r_M from the TOTAL baryon mass). Not blind: I know the law
is the McGaugh RAR function and that SPARC follows it.

## By-hand expectation (written before any script)
At the radius r_t where the enclosed baryonic field g_bar = a0, the enclosed dark column under the record's law
g = g_bar / (1 - exp(-sqrt(g_bar/a0))) is exactly
    Sigma_law = (g - g_bar)/(pi G) = (nu(1) - 1) a0/(pi G),  nu(1) = 1/(1 - 1/e),  so Sigma_law = 1.16395 a0/(2 pi G).
The one half of H037 is mu_2's, not the law's. Footings never pooled: canonical a0 = 9.3603e-11 (a0/2piG = 106.85,
law 124.4 Msun/pc^2), alt a0 = 1.1312e-10 (129.1, law 150.3). Rough RAR guess for SPARC: log Sigma ~ 2.18 / 2.20.

## Data and recipe
- SPARC rotmod files, real_research/data/sparc_data (175, tracked). g = V^2 / r.
- V_bar^2 = Vgas|Vgas| + 0.5 Vdisk^2 + 0.7 Vbul^2 (record convention, PRIMARY); Upsilon = 1 (all three at 1) as BRACKET.
- Per galaxy, per footing: r_t = the OUTERMOST radius where g_bar crosses a0 downward (g_bar >= a0 inside, < a0 outside),
  linear interpolation in log g_bar vs r between the two bracketing points; g_obs interpolated linearly in r there.
  Sigma = (g_obs - g_bar)/(pi G) at r_t (spherical enclosed approximation, the H033/H037 recipe).
- Selection: >= 5 points with Vobs > 0; a crossing must exist inside the observed range (no extrapolation); Sigma > 0 for
  the logarithm (non-positive cases counted and printed). Galaxies that never reach a0 are counted, not used.
- Statistic: median of log10 Sigma; SE from 2000 bootstrap resamples over galaxies (seed 1).

## Controls (must pass before any word is read)
- C1: a0/(2 pi G) on the canonical footing reproduces the paste's 106.9 Msun/pc^2 to 0.1.
- C2: a synthetic galaxy (exponential disk, spherical enclosed g_bar, scale 2 kpc, mass 3e10 Msun, 40 radii) whose g_obs is
  the law exactly: the recipe returns Sigma_law to 1e-3 relative on both footings.
- C3: the same synthetic galaxy with g_obs = g_bar returns Sigma = 0 (|Sigma| < 1e-12 Msun/pc^2).

## Words, per (footing, Upsilon version)
d_law = median - log Sigma_law, d_half = median - log(a0/2piG).
- LAW PREFERRED if |d_law| < |d_half| and |d_half| > 3 SE;
- a0/2piG PREFERRED if |d_half| < |d_law| and |d_law| > 3 SE;
- otherwise NOT DECIDED.
Per footing: the word stands only if PRIMARY and BRACKET agree; else NOT DECIDED (UPSILON).
Information only (no word): scatter (robust 1.4826 MAD), Spearman rho of log Sigma vs log M_bar(<r_t), and whether
|d_half| <= 0.1 dex.

## Mutation
V_obs replaced by V_bar in every file: every Sigma is 0, nothing passes selection, the words must become NO WORD.

## Lean
decide on rationals: with 1/e in (3678/10000, 3679/10000), 2 (nu(1) - 1) lies in (1.1637, 1.1641), so the law's column is
not a0/(2 pi G); MUTATE file claims 2 (nu(1) - 1) <= 1 and must fail.

## Not covered
Non-spherical geometry of the enclosed mass (disks), distance and inclination errors, the H033 recipe (r_M from total mass).

## RESULT (appended after the run; the text above is unchanged)
Controls C1-C3 PASS (after D-pre). canonical: PRIMARY LAW PREFERRED (median 2.191 +/- 0.040, law 2.095, a0/2piG 2.029),
BRACKET a0/2piG PREFERRED (1.652 +/- 0.071) -> NOT DECIDED (UPSILON). alt: PRIMARY NOT DECIDED (2.184 +/- 0.073, law 2.177,
a0/2piG 2.111), BRACKET a0/2piG PREFERRED (1.627) -> NOT DECIDED (UPSILON). Mutation: NO WORD everywhere (after D1, which
changed only the mutation path; real output byte-identical). Lean exit 0 / mutate exit 1. See README.md.
