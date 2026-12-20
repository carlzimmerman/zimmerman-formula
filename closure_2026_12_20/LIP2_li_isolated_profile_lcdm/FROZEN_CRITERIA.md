# LIP2 frozen criteria: LCDM's predicted lens term on Li et al.'s isolated profile, like for like with LIP1

2026-12-20. Committed alone, before the script and before any LCDM stacked profile or LCDM grade on this data exists.
Changes after this commit go in DEPARTURES.md, committed alone before the number they touch.
Status: INFORMATION ONLY. It changes no gate word. G11a stays FAILS on each footing. PRX1 addendum A3 excludes Li et
al. v1 from setting the first grade of cell D11a-S, so nothing here is a grade of that cell.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.

## 1. Question

LIP1 (`closure_2026_12_16/LIP1_li_isolated_profile_test/`) graded form B's lens term, with no free parameter, against
Li et al.'s 1-Mpc-veto excess surface density (arXiv:2612.18036, Zenodo 25262072, CC BY 4.0) and read SPLIT on both
footings, with data / model = 1.004 +- 0.089 and 0.994 +- 0.088 at 0.5-1.1 Mpc. LCDM was never run on the same lenses.
PRX1 addendum A3 names the like-for-like line. **Question: how does LCDM's predicted lens term read on the same data,
the same lens population and the same statistic, and does the answer depend on how that line is built?**

## 2. What I had seen when writing this (not blind)

- All of LIP1's output: form B's data / model in every radius group, its chi^2, and its model at Li's radii. So the
  data are known to me to within their errors.
- Li et al.'s README, and the head of `fits/halo_models.json`: their two-parameter NFW fitted to the inner bins of
  their LOW sample (log M200c 12.06, c 10.0) predicts that sample's 0.3-1 Mpc profile at p 0.13, a flat curve at 8e-6.
- A run of the harness alone (no lens data graded): the record's stellar-to-halo inversion gives log M_h = 11.60,
  12.50 and 13.92 at log M* = 10.0, 10.8 and 11.3 (z 0.2), and the harness projects a cut NFW to 2e-3 of an independent
  quadrature away from the cut (1.6e-2 within 10 % of it). These set the tolerances of section 6.
- No LCDM stacked profile on this population and no LCDM grade on Li's data.

**Expectations, written before the run.** (i) The registered line L0 inverts a steep relation at stellar masses raised
by the CENTRAL shifts, so I expect it to sit far above the data inside 0.3 Mpc. A "form B closer than L0" reading would
then say more about how L0 is built than about LCDM. (ii) What the standard line L3 does in amplitude I do not know.
(iii) Li et al. report that an NFW describes their outer profile, and LIP1 found form B's outer shape 15-20 % too
shallow, so I expect the shape form to lean to LCDM.

## 3. Data, population, statistic (all as LIP1, unchanged)

`lip1.py` (frozen at 41ab703cf1) is executed up to its lens-population block and its own functions are used: Li's
`clean1` Delta Sigma and jackknife covariance (64 realisations), the rebuilt 1-Mpc-veto population (265,669 lenses,
equal weights), the radius groups G100, G200, G300, G1M, G3M, the GLS amplitude A = data / model per group
(passes if |A - 1| <= 2 sigma), chi^2 over the 15 bins in 0.08-2.7 Mpc with the Hartlap factor (passes at p >= 0.01),
the two data forms D-ABS and D-SHAPE, and the words PASSES / FAILS / SPLIT ON LI'S ISOLATED PROFILE.

Form B is recomputed here through the same functions (node variant c, both footings) and must reproduce LIP1 (KB).

## 4. LCDM lines (none has a parameter fitted to Li's data)

Ingredients from the record's harness (KRR1 `krr1.py`, loaded as LIP1 loads it): Moster, Naab and White (2013) stellar-
to-halo relation, Duffy et al. (2008) concentration (200c, all haloes), NFW in M200c with H0 = 70, Omega_m = 0.315,
the stars as a point mass, projection by `cyl_from_M3` and `esd_from_M2`. Lens redshift: each lens's own, rounded to
0.05. Host-contamination term at c_F = 0.013 as in LIP1, built with the same halo rule as the line it belongs to, at
3 M_b and z 0.19. The cosmology functions (sigma(M), bias, correlation function) are the harness's, canonical footing
(the alt set differs by 1e-4).

| line | what it is |
|---|---|
| **L0, registered (PRX1 addendum A3)** | relation inverted at each lens's stellar mass; stellar masses carry the CENTRAL shifts (+0.095 dex, +0.15 dex more for quiescent); NFW cut at R200c; host term; no neighbour term; no two-halo term |
| L1 | L0 with the catalogue's stellar masses (no CENTRAL shifts) |
| L2 | L1 with scatter: mean profile over P(M_h given M*), from the same relation with 0.15 dex scatter in M* at fixed M_h (the value Moster et al. assume) and the Sheth-Tormen (1999) mass function |
| **L3, standard line** | L2 plus the harness's two-halo term (Tinker et al. 2010 bias averaged over P(M_h given M*); exclusion at R200c of the mean mass; z 0.19) |
| L3u | L2 with the NFW not cut (extended to the grid edge), no two-halo term: the profile form Li et al. fit |
| L3s | L3 with 0.20 dex scatter |
| L3c | L3 with the CENTRAL shifts kept |
| L0n | L0 without the host term (information) |

L0 is the line the registration names; it is reported first, whatever it says. L1 to L3 add, one at a time, the three
things a standard LCDM calculation of galaxy-galaxy lensing would not leave out or would not add (its own stellar-mass
scale, scatter, matter beyond the virial radius). Known limits, stated now: the mass function is for a different mass
definition than M200c (this enters only through its slope); the two-halo term is the linear-bias one for all haloes of
that mass and is not reduced for isolation, which favours LCDM at large radius; no baryonic contraction, no satellites
below the veto threshold (as in LIP1, for both models).

## 5. Readings and words

**(a) Each line's own word**, by LIP1's rule: PASSES / FAILS / SPLIT, with every A, chi^2 and p printed. LCDM's lines do
not depend on the footing; they get one word each.

**(b) Registered like-for-like word** (PRX1 section 6 (c), addendum A3): form B's SPLIT maps to CANNOT BE DECIDED
whatever LCDM reads. This lane cannot move it and prints it as such.

**(c) Head to head, per footing and per LCDM line** (new here; both models are predictions with nothing fitted):
Dchi2 = chi^2(LCDM line) - chi^2(form B) on D-ABS (15 bins) and, beside it, on D-SHAPE (9 bins), each with its own
Hartlap factor. On D-ABS: **FORM B CLOSER** if Dchi2 >= +9, **LCDM CLOSER** if Dchi2 <= -9, **NOT SEPARATED** otherwise.
The D-SHAPE reading is printed with the same three labels and is not the word.

**(d) Lane word, per footing**, from (c) on D-ABS:
- **LIP2-FORM-B-CLOSER-EVERY-LINE**: FORM B CLOSER against L0, L1, L2, L3, L3u, L3s and L3c.
- **LIP2-LCDM-CLOSER-STANDARD-LINE**: LCDM CLOSER against L3.
- **LIP2-REGISTERED-LINE-ONLY**: FORM B CLOSER against L0 but not against L3 (and L3 not LCDM CLOSER).
- **LIP2-NOT-SEPARATED**: anything else.
Tagged FRAGILE if form B's node variants m or p, or the D_l^2 weighting (applied to both models), change the lane
word. If a control of section 6 fails: **NOT EVALUABLE**, with the would-be words printed.

Printed whatever the word: A at G1M for every line beside form B's 1.004 / 0.994; the D-SHAPE head-to-head; the share
of the host term in L0 at each group; the mean log M_h of each line; Li et al.'s own fitted NFW masses where the file
gives them for `clean1` (information).

## 6. Controls

| control | line |
|---|---|
| K1, K2, K3 | as LIP1 (file hashes and covariances; cross shear p >= 0.01; Li's redshift effect >= 2 sigma) |
| KB form B reproduced | this lane's form B stack equals `lip1.json`'s stored model to 1e-8 on both footings, and its A at G1M equals LIP1's to 1e-9 |
| KL1 cut NFW is a point mass outside | for log M* 10.0, 10.8, 11.3 at z 0.2: beyond 1.5 R200c the projected profile equals (M* + M_h) / (pi R^2) to 2e-3 |
| KL2 independent projection | same three masses at Li's radii: the harness agrees with a direct quadrature to 5e-3 away from the cut and 3e-2 within 10 % of it |
| KL3 relation | M*(M_1, z=0) / M_1 = 0.0351 to 1e-12; inversion round trip to 1e-6 at five masses |
| KL4 concentration | c(2e12 / h, z = 0) = 5.71 to 1e-12 |
| KL5 scatter machinery | (i) with 0.001 dex scatter the mean profile equals the inverted one to 1e-3 at three masses; (ii) for a power-law relation (slope beta) and power-law mass function (dn / dlnM ~ M^-alpha) the posterior mean of log M_h is shifted by -alpha ln(10) (sigma / beta)^2 dex and its width is sigma / beta, each recovered to 1 % |

## 7. Mutations (separate outputs; a mutation run exits 0 if its registered bite occurs, 1 if not)

| run | change | registered bite |
|---|---|---|
| M1 | Li's data replaced by the L3 model itself | L3 reads PASSES with every abs(A - 1) < 1e-9; head to head against L3 reads LCDM CLOSER on both footings |
| M2 | Li's data replaced by form B's canonical model | canonical form B reads PASSES with every abs(A - 1) < 1e-9; head to head against L0 reads FORM B CLOSER on canonical |
| M3 | L0's NFW not cut at R200c | KL1 fails by more than 5e-2 and the lane reads NOT EVALUABLE |

If M1 or M2 does not bite because the two models cannot be told apart with this covariance, that is reported as a
finding, not repaired.

## 8. Certificate and order

`LIP2.lean`: the printed A, sigma, p and Dchi2 values of L0, L3 and form B and the word rules; exit 0; a false twin
that negates them fails. Order: this file alone; the script before its first run; the graded run once; the three
mutations; the certificate; the result. One graded run, no re-run.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.
