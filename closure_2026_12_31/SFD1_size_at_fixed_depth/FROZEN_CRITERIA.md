# SFD1, frozen page: can a cut by surface density (size at fixed depth) make the gas-rich ultra-diffuse galaxies slow and leave SPARC on the law?

Written and committed on 31 December 2026 before the program was run. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. Follows OSS1, which found that a cut by depth alone cannot separate the two samples.

## The question

The proposal of 31 December names, as its first prediction, a threshold in mean surface density of ordinary matter: gas-rich ultra-diffuse galaxies below about 5 Msun/pc^2 and larger than 3 kpc should fall below the law. At fixed depth V_N, a larger galaxy has a lower surface density, Sigma_b = V_N^2 / (pi G R). This page asks whether one threshold Sigma_c does both jobs.

## What is computed

- **Sigma_b** = M_b(<R) / (pi R^2), at the same R as OSS1: SPARC's last point (M_b = R V_bar^2 / G, stars 0.5 / 0.7), RAW10's R_kpc for sample A, 3 Re for Zhou et al.'s sample B.
- **The cut:** f = 1 / (1 + (Sigma_c / Sigma_b)^n), n = 1 (the vote); g_mod = g_N + f (g_law - g_N), nu(y) = 1/2 + sqrt(1/4 + 1/y), a0 = 1.2e-10 m/s^2.
- **Scan:** log10 Sigma_c from -1.0 to +2.0 (Msun/pc^2) in steps of 0.05.
- **Samples:** the 203 ultra-diffuse galaxies of OSS1; the SPARC dwarf bin of OSS1 (quality 1 or 2, inclination 30 degrees or more, V_N in the galaxies' 10th to 90th per cent); and all SPARC discs of quality 1 or 2 and inclination 30 degrees or more.

## Lines

For each Sigma_c:
- **UDG ok:** the median model offset log10(g_mod / g_law) of the ultra-diffuse galaxies lies in [-0.53, -0.22] (HBM1's joint 95 per cent interval).
- **SPARC ok:** the median of log10(g_obs / g_mod) lies within 0.10 dex of zero BOTH in the dwarf bin AND in all SPARC discs.

Word:
- **ONE THRESHOLD DOES BOTH:** at least one Sigma_c is UDG ok and SPARC ok.
- **NO THRESHOLD DOES BOTH:** none is, and the dwarf bin holds 10 or more.
- **CANNOT TELL:** fewer than 10 in the dwarf bin.

## Known answers, checked first; if one fails the word is NOT EVALUABLE

1. With Sigma_c = 1e-12 every model offset is 0 to 1e-6.
2. DDO 154, last point (R 5.92 kpc, V_bar 16.254 km/s): Sigma_b = V_bar^2 / (pi G R) = 3.30 Msun/pc^2, to 0.01.
3. The SPARC dwarf bin holds the same 35 galaxies as OSS1.

## Mutation, written to a separate output; it moves ONLY the ultra-diffuse galaxies (OSS1's lesson)

- If the main word is ONE THRESHOLD DOES BOTH: every ultra-diffuse galaxy's Sigma_b used in its cut is multiplied by the ratio of the median Sigma_b of the dwarf bin to theirs (same size as the dwarfs). The word must turn to NO THRESHOLD DOES BOTH.
- If the main word is NO THRESHOLD DOES BOTH: their Sigma_b used in the cut is divided by 30. The word must turn to ONE THRESHOLD DOES BOTH.
If it does not turn, the word is NOT EVALUABLE.

## Rows that carry no vote

n = 1/2 and n = 2; a0 = 0.94e-10; SPARC quality 1 only.

## What this page cannot say

It is not blind: the two samples' surface densities can be read before the scan. Sigma is taken inside the outermost radius measured, which for SPARC is often far out on a long curve and for the ultra-diffuse galaxies is the gas radius from a single line width: the two radii are not measured the same way. A pass is a pass of a fitted threshold, not a derivation; it says nothing about form B or the rest of the proposal.
