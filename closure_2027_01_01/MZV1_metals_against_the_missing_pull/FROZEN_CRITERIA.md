# MZV1: metals against the missing pull. Do dwarfs that turn too slowly for the law keep their metals (FXS1's side) or have theirs diluted (FCR1's side)?

Frozen before any oxygen abundance of these galaxies is gathered for this lane. Known beforehand: HOX1 (28 gas-rich ultra-diffuse galaxies, one stacked spectrum, against 45 discs) and FMZ1 (3 galaxies, 0.19 dex below SDSS dwarfs). Both are on the diffuse galaxies, not the nearby dwarfs used here. A few nearby dwarf abundances may be remembered loosely; none was looked up or used before this page.

## Why this test decides between two routes

Two readings of the amount per body disagree about the metals.

- **FCR1:** slow bodies got gas late that brought no charge. That gas had never been through stars. It dilutes the metals and adds none. Edmunds (1990) shows that inflow of unenriched gas can only lower the effective yield. So **slow bodies should have a lower effective yield** than lit dwarfs of the same mass.
- **FXS1 (with the rule of amount):** lit gas-rich discs lost most of what fell in with them and kept their charge, while the slow ones kept their ordinary matter. Gas that leaves takes its metals with it. So **slow bodies should have a higher effective yield**.

Ordinary halos give the same sign as FXS1. At a fixed ordinary mass, a galaxy that lost more sits in a heavier halo and turns faster. So FXS1's side does not beat ordinary halos; it only picks between the two readings of this theory.

## Quantities

- **Missing pull:** m = log10(V / V_law) at the body's measured radius. V_law = sqrt(g_law R), with g_N = G M_b / R^2 (as in TSD1).
- **Effective yield:** y_eff = Z_O / ln(1/f_gas).
  - Z_O = 11.8 x 10^((12 + log O/H) - 12), the oxygen mass share. The constant cancels in every test.
  - f_gas = 1.33 M_HI / (1.33 M_HI + M\*). Molecular gas is not counted.
- **Shown only (no vote):** the plain oxygen residual at a fixed star mass, dZ. This is the residual from a straight line of 12 + log O/H against log M\*, fitted to all bodies of the sample.

## Samples

Each body needs a measured V and R and a published gas-phase 12 + log(O/H):
- **S:** SPARC discs of TSD1's cut with M_b < 1e10 Msun. V, R, M\* and M_HI as in TSD1 (M/L 0.5).
- **M:** McQuinn 2022's 25 faint rotators, as in TSD1. No size is needed here, so all 25 can enter.
- **H:** HRC1's resolved ultra-diffuse galaxies that have an oxygen (FMZ1's values).

**Oxygen sources.** Direct (electron temperature) abundances where published. Otherwise strong-line values, with the method recorded. Each value is copied from the paper with its reference, and none is read from memory. The full list of values, with references and methods, is written to `mzv1_oxygen.csv` before the program runs, and committed with the program.

## Tests and words (each footing; never pooled)

**T1 (the sign):** Spearman rho between m and log y_eff, over all bodies with oxygen.
- **FCR1'S SIDE:** rho > 0 with one-sided p < 0.05.
- **FXS1'S SIDE:** rho < 0 with one-sided p < 0.05.
- **NO SIDE:** otherwise.

**T2 (the gap):** the mean log y_eff of slow bodies (V/V_law < 0.80) minus that of lit bodies, with a bootstrap error (10,000 draws, fixed seed).
- **FCR1'S SIDE:** the gap is below -2 errors.
- **FXS1'S SIDE:** the gap is above +2 errors.
- **NO SIDE:** otherwise. If fewer than 5 slow bodies have oxygen, T2 is **CANNOT TELL**.

## FRAGILE rows (a word that turns in any row is FRAGILE)

1. Direct (Te) abundances only.
2. M/L at 3.6 micron of 0.35 and 0.65 (S and M).
3. The diffuse galaxies (H) left out.
4. McQuinn's bodies (M) left out.
5. Only bodies with M_b < 1e9 Msun.

## Checks

- **K1:** the SPARC cut gives TSD1's 121 discs before the mass cut.
- **K2:** y_eff of a closed box holds yield y for any f_gas. A test with Z_O = y ln(1/f) gives y back to 1e-12.

## Sabotage (must bite)

- **X1:** replace log y_eff with m times +1, plus scatter of 0.1 dex. T1 must read FCR1'S SIDE.
- **X2:** the same with m times -1. T1 must read FXS1'S SIDE.
- Each on both footings, fixed seed.

Not blind: results on the diffuse galaxies (HOX1, FMZ1) are known; the dwarfs' oxygen is not yet gathered. At rest. One program. Strong-line and direct abundances differ in scale by up to 0.2 to 0.3 dex; row 1 stands for that.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
