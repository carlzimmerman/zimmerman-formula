# The wide-binary sector after the DR4 post hoc lanes: an information-only memo, with a PROPOSED gate wording

FBR1 section 5.
- **The registered Gaia DR4 wide-binary label is UNDECIDED on both footings, and this memo does not change it.**
  (R = 1.1033 +- 0.1590, also UNDECIDED.)
- Every number below except the registered fit is POST HOC and carries no registered weight in either direction.
- Nothing here says the data confirm, support or rule out a theory.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. P9 is the adopted stiffness (decision
  2026-12-03d), and stiffness does not enter the wide-binary limit.
- Nothing is adopted. The gate wording in section 3 is a proposal for the owner.

## 1. What the four post hoc lanes measured (read from their RESULT files)

| lane (commit) | what it measured | its word |
|---|---|---|
| DR4SX1 (afb5c84fd2) | r_b excess at 0.3-2 kAU, where accelerations are about 20-1,000 a0 and every gravity template gives only +0.004 to +0.006: **+0.0377 +- 0.0063 (6.0 sigma)**. At 2-30 kAU: +0.0545 +- 0.0090. Their difference: +0.017 +- 0.011 (1.5 sigma). At 30-100 kAU: -0.018 +- 0.058 | EXCESS ALREADY PRESENT BELOW 2 kAU, AT THE 2-30 kAU LEVEL; 30-100 kAU no word |
| DR4EC1 (acba4738dc) | the eccentricity law from the angles: alpha = 1.39 +- 0.06 (close) and 1.37 +- 0.07 (wide), more eccentric than thermal. With the measured law the excess grows, to +0.0685 +- 0.0075 in the close pool. The rise from close to wide is +0.0149 +- 0.0127 (1.2 sigma) | no word (twin TA failed); the frozen rule alone reads OFFSET REMAINS, NO RISE |
| DR4SR1 (39b9867c4f) | allowing a free flat offset: the slight shapes (TP6, the declared shape at 1.0725 / 1.0900, and G018's table) fit at about 2/3 to the full size, about 2.5 sigma above zero; no rise has calibrated p 0.07. With companions free, corr = -0.97 | slight shapes AT THE DATA, NOT SEPARABLE FROM COMPANIONS; the 1.14 shape STRAINED; the bare law FAR FROM THE DATA |
| DR4JM1 (90ff657ba7) | one per-pair model: the boost amplitude is 2.0-2.75 sigma above zero for every template (TP6 0.53 / 0.44 of its size; the bare law 0.13-0.18); a flat scale k = 1.038 +- 0.005 is needed at every separation | TP6 and G018t UNDECIDED; the 1.14 shape and the bare law PREDICTED SIZE DISFAVOURED. **Indicative only:** three twins failed, the fit is poor, the second path failed |

**In plain words.**
- Most of the 2-30 kAU excess is a flat offset of about 4-8 % in velocity that is already there in close pairs. No
  gravity law in the record acts there, so it behaves like a scale or a contamination term, not like a boost that
  switches on at low acceleration.
- On top of the offset, the rise with separation is about +0.015 to +0.017 in r_b, 1.2-1.5 sigma.
- Post hoc, this rise fits a slight boost (gamma about 1.07-1.09) at half to full size about as well as it fits hidden
  companions, and the two cannot be told apart in this sample.

## 2. What that implies, post hoc, for each prediction

| prediction | registered standing | what the post hoc evidence implies |
|---|---|---|
| **Arm A's band** (the bare law: 1.1614-1.1814 canonical, 1.1917-1.2267 alt) | not excluded: gamma-hat sits 0.38 / 0.60 sigma_tot below the floor | Its shape (near zero below 2 kAU, full beyond 5 kAU) is what DR4SR1 calls FAR FROM THE DATA and DR4JM1 calls PREDICTED SIZE DISFAVOURED. The level near 1.14 comes mostly from the flat offset, which Arm A does not predict. Post hoc, the evidence points away from Arm A's band. The registered word does not move. |
| **Form B's Newtonian prediction** (gamma = 1.000) | not excluded: +2.19 / +2.75 sigma_tot above it | If the flat offset is a scale or contamination term, the remaining rise (1.2-1.5 sigma) is consistent with Newton within 2 sigma. The offset itself is not explained: DR4JM1 (indicative) finds companions alone do not produce it. |
| **A slight boost** (TP6, 1.0725 / 1.0900; G018's table) | no registered weight here; the DR5 pre-registration carries 1.0725 / 1.0900 | Fits at 0.5-1.0 of its size, 2.0-2.75 sigma above none. Not separable from companions in this sample. DR4CS1 (250-500 pc, frozen, running) and DR5 are the registered routes that could decide it. |

**The seven dead families' own wide-binary numbers:**

| family | its wide-binary number | where it died | does the post hoc evidence change its death? |
|---|---|---|---|
| K, kernel shape | nu_RAR = Arm A's band. The sharp kernels give gamma_v 0.986-1.071; mu_exp gives 1.035 / 1.071 | G1 (12 draws), G6 (mu_10) | No: the Solar System and globular clusters, not wide binaries |
| S, a fixed screen | Newtonian (1.00) at the registered length | G2 at the registered length; G3 and G6 at 0.09 pc | Only G2 is wide-binary. At the registered length this family is form B's own screen, so it inherits form B's other FAILS (G0, G8, G10, G11, G13) |
| B, modified inertia | not reached | G5 (lensing, 21 sigma) | No |
| A, isotropic external field | 1.23-1.33 | G2 | Its number sits above Arm A's band. The post hoc evidence (steep shapes FAR or DISFAVOURED) puts it further from the data, not nearer |
| N, the khronon in motion | Newtonian | G2 and G8 | G8 stays. No revival |
| E, distance screens | built for Arm A's band at 2-30 kAU | G1, or G0 without an action | No |
| F, two fields | built for Arm A's limit | G1; G8 at f_G >= 0.96755 | No |

**No dead family is revived by the wide-binary evidence alone.** Every family that died at G2 by predicting Newton
either is form B's screen (S) or also fails G8 (N).

## 3. PROPOSED wording of G2 and G15, for the owner to decide (not adopted)

The frozen gates are Arm A's by construction:
- G2 asks for "gamma_v ... inside Arm A's registered band".
- G15 asks that the registered words be "those of survival for Arm A ("bare law survives this test")".
- (ARA3 `FROZEN_CRITERIA.md` lines 40 and 53.)

A screened form can never pass G2, whatever the data show. Changing the wording now would be a change made after the
data and must be recorded as such.

- **G2-P (proposed):**
  - The action's wide-binary prediction, through the frozen estimator, is not excluded by the registered outcome map's
    own lines on that footing (`release_2026_12_02/outcome_map_dr4.out` lines 4 and 11).
    - A screened (Newtonian) prediction is excluded only at gamma-hat >= 1.1887 / 1.1716.
    - A law-first prediction is excluded only at gamma-hat <= 0.9727 / 1.0201.
  - A prediction the map does not cover is NOT EVALUATED.
  - The r_b shape stays post hoc: printed, never gated.
  - Under the registered fit (1.1375 / 1.1575): form B **PASSES** G2-P on both footings, and so does Arm A.
- **G15-P (proposed): G15 is the registered label's words, read for the action's own registered wide-binary form.**
  - Survival words for that form -> PASSES. Exclusion -> FAILS. UNDECIDED -> NOT DECIDED.
  - Under today's label this is NOT DECIDED for every action, as now. The name stays out of reach until a decided label
    exists (DR4CS1's shell, or DR5).
- **The alternative the owner could choose instead, with its cost:** accept G15 = NOT DECIDED for the name. That makes
  the name reachable without any wide-binary decision. The cost is that the name would then carry no registered
  wide-binary test.

**What G2-P alone would do to form B's table:** G2 moves from FAILS to PASSES, recorded as reworded after the data. The
other FAILS stand, so form B still does not pass every gate.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
