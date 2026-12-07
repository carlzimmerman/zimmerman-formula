# FN3c_musedark_new_hi: NOT DECIDABLE. A perfect gas ingredient still fails K2. No new gas measurement exists anyway. What would decide it is an independent per-galaxy dispersion (pressure-support) constraint

kappa = 1/2 FITTED. Not theory closed. Nothing here says the data favour the framework. No cold component, no particle. Adopts nothing. **No real cube byte was read and no cutout is requested.**

Criteria `FROZEN_CRITERIA.md` (1ab9171acd), committed alone before any script or number. Not blind: FN3 and FN3b were read first. Law: g^2 / (a0 + g) = g_N (STANDING.md), FN3's engine. Opened 2026-12-07 after the LCDM-assumption audit of MUSE-DARK III's DC14-based a0 bins.

## Step 1a: is there a new ingredient? (Opus web lookup, 2026-12-07)
No. Nothing gives a gas mass or surface density per galaxy, or per matched bin, at M* 1e8 to 1e9.5 and z 0.6 to 1.4.
- **21-cm HI.** The closest matched number is GMRT-CATz1's low bin (Chowdhury et al. 2022, arXiv:2212.06176): M_HI (9.5 +- 2.2) x 10^9 at mean M* 3.3 x 10^9, z ~ 1. It is a stack, all galaxies are above 1e9, and it has no size, so it is no surface density. MIGHTEE / CHILES stacks reach only z < 0.6 (Bianchetti et al. 2025, arXiv:2502.00110). No survey gives an HI size at z > 0.3.
- **CO / dust (ASPECS, Inami et al. 2020, arXiv:2009.10843).** Individual CO goes down only to M* 1e10; below that there are stacks, which lean on a metallicity-dependent conversion.
- **Kinematic tracers past the HI radius.** Only stacked curves for more massive galaxies (Tiley et al. 2019).
- **Higher-S/N subset or newer survey paper.** None beyond MUSE-DARK I and III. III itself says direct gas constraints "will be required".
- **Dispersion.** Only a population prior, sigma_0 ~ 30 +- 10 km/s (Ubler et al. 2019, mostly above 1e9.5). That doesn't pin any one galaxy.
Numbers are from the abstracts or papers as the lookup read them; snippet-only items are left out.

## Step 1b: K2, synthetic only (`fn3c_k2.py`, fresh seeds, 71 templates, both scenarios)
**Arm O, the gate: Sigma_HI fixed at each galaxy's planted value**, the best any HI, CO or dust measurement could supply (`fn3c_k2_O.out`):

| line | result | frozen line | reading |
|---|---|---|---|
| (a) median bias, thirds 0 / 1 / 2 | -0.142 / +0.021 / -0.030 | 0.07 | third 0 **FAILS** |
| (b) flat slope | -0.000 per unit z | 0 +- 0.10 | PASS |
| (c) planted rise 0.60 | +0.548 | 0.60 +- 0.10 | PASS |
| (d') MUTATE a0 x 2, per third | -0.507 / -0.487 / -0.353 | -0.302 / -0.359 / -0.429, each +- 0.07 | **FAIL** (it bites, but not where predicted) |
| (e) power | rising grades NOT DECIDABLE (third 0 sigma_tot > 0.35), not BAND CONSISTENT | not BAND CONSISTENT | PASS |

Per-galaxy error, flat: -0.755 to +0.227 dex (16-84 %). Lean `FN3c.lean` exit 0; `FN3c_MUTATE.lean` (third 0 claimed to pass) exit 1, as it must.

**Arm O fails, so by the frozen rule no gas ingredient can decide this with these cubes.** Exact gas fixes the slope: it moves from FN3b's -0.20 to 0.00, and the rise comes back at 0.55 instead of 0.47. But the low-z third keeps a -0.14 dex bias with a wide spread (bootstrap 0.20 dex). With the rising truth, that third's error alone pushes the grader to NOT DECIDABLE.

**Line (d') failed a second time by design.** The per-third prediction L_band x log10 2 comes from FN3b's budget levers. The fitted shifts move further than those levers predict in thirds 0 and 1 (FN3b saw -0.46 overall). The mutation still bites hard in every third. This is disclosed, not refit. Arm O fails on (a) regardless.

**Diagnostic arms (information only, not gates):**

| arm | (a) bias by third | (b) flat slope | (c) rise | per-galaxy 16-84 % |
|---|---|---|---|---|
| OS: oracle gas + sigma_0 held at truth | -0.021 / -0.007 / -0.020 | +0.069 | +0.642 | -0.27 / +0.19 |
| O60: oracle gas at S/N 60 | **-0.072** / -0.006 / -0.031 | +0.005 | +0.580 | -0.32 / +0.12 |

Lines (d) and (e) were not run on these arms.

## Verdict, and what would decide it
**NOT DECIDABLE.** The degeneracy in these cubes is mainly stellar mass against dispersion (pressure support), not HI.
- Pinning sigma_0 clears every (a)-(c) line.
- Doubling the S/N leaves third 0 just outside the 0.07 line.

What would decide the MUSE-DARK a0(z) question under the law:
- **an independent per-galaxy velocity-dispersion / pressure-support constraint**, for example higher-resolution IFU (JWST NIRSpec or AO) at a few km/s for these galaxies; or
- **cubes about 2x deeper**, plus gas known to about 0.15 dex per galaxy;
- otherwise CFG689 P6, the z ~ 2.5 deep-MOND point.

A third redesign is not made here. It would be iterating until something passes. This doesn't say the survey's rise is wrong, or that the band holds. Separately from this lane, MUSE-DARK III's own bins remain disc + DC14 fits.

## Files
`FROZEN_CRITERIA.md`, `fn3c_k2.py`, `fn3c_k2_{O,OS,O60}.{out,json,jsonl,progress,time}`, `FN3c.lean`, `FN3c_MUTATE.lean`, `FN3c_lean.out`, `FN3c_MUTATE_lean.out`. Compute: 941 / 653 / 659 s, niced, single thread.

## Later note (2026-12-07, MDS1)
`closure_2026_12_07/MDS1_musedark_dispersion_lane/` refines "not HI" above: with realistic gas (Sigma_HI fixed at 6.0), even a per-galaxy sigma_0 known to 5 km/s fails K2. The degeneracy is joint; the cubes decide only with both gas and dispersion pinned per galaxy (as Arm OS). FN3c's numbers are unchanged.
