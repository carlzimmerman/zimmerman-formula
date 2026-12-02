# Closure statement after Gaia DR4, 2026-12-02

Written on the owner's words in chat, "Yes, write both" (the closure statement and the DR5 pre-registration). Every
number below is published (full results: DOI 10.5281/zenodo.24763220, concept 10.5281/zenodo.24760340; early note
with the first gamma-hat, dated before any label: 10.5281/zenodo.24760341) and reproducible from committed files.
kappa = 1/2 FITTED; footings never pooled.

## What Gaia DR4 showed

1. **A wide-binary excess at the formula's own scale.** The registered primary fit, on 7,416 pairs with every cut frozen
   months before the data, gives **gamma-hat = 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487 (alt)**: about 15 %
   above Newton, 2.9 / 3.2 sigma_fit from 1.000, and 0.5 / 0.7 sigma_fit from the bare law's in-force anchors (1.1614 /
   1.1917), values derived from a0 = (1/2) c sqrt(G rho) with no parameter fitted to wide binaries (kappa = 1/2 itself is fitted to galaxies). The July 2026 pre-registration's
   framework-as-MG target, **1.137**, lies 0.0005 from the canonical value.
2. **The excess is not measurement noise and not Gaia's flagged multiples.** Each pair's real errors, put on Newtonian
   mocks, produce about 5 % of it (DR4NZ1: NOISE NEGLIGIBLE). Switching the multiple-star screen off moves gamma-hat by
   +0.002 / +0.005 averaged over 50 seeds. Neither the scan-angle veto nor the radial-velocity-jitter veto removes it
   (VET1: "no contamination signal from this veto"). One companion detector no law of gravity can mimic, each star's
   proper-motion change between DR3 and DR4 (DR4PMA1), does track the binned excess (3.0 sigma), while the gamma fit does
   not; pairs quiet in both stars give 1.1775 +- 0.078 / 1.1275 +- 0.076.
3. **It rises toward low acceleration at fixed astrometric quality** (2.9 sigma, DR4BT1), the dependence a gravity
   effect needs; DR4BT1 also finds that a fixed added velocity from companions produces the same slope (+0.037 against
   the measured +0.030 +- 0.011), so the slope alone cannot separate a law from contamination.
4. **It also tracks astrometric quality and companion indicators**: near zero in the cleanest third by RUWE (gamma-hat
   1.065 +- 0.065 / 1.078 +- 0.059), large in the noisiest third, larger for low-mass, M-dwarf and over-luminous pairs
   (DR4HC1: MIXED; DR4BT1 4.6 sigma at fixed acceleration). Part of the excess is unseen companions; how much is open.
5. **The Milky Way:** the formula's zero-parameter rotation curve fits Gaia DR4 as well as LambdaCDM's halo predicted in
   advance, on both footings (LFL1 LEVEL; MWB1 NOT DIAGNOSTIC); the curve's best acceleration scale is a0 = 1.09e-10
   m/s^2 on both footings, and kappa = 1/2 lies inside the allowed range on both (KDR4).

## The registered verdicts

Wide binaries canonical and alt **UNDECIDED** (3-sigma lines not reached: +2.19 / +2.75 sigma from Newton with the full
error); R statistic **UNDECIDED** (1.1033 +- 0.1590); Milky Way **LEVEL / NOT DIAGNOSTIC**. Neither the screened theory
(sealed 1.000) nor the bare law is excluded by DR4. The direction split carries no reading (frame defect, recorded).

## What is closed

- **kappa = 1/2 is fitted, not derived**, within every action the record has built (zero-mode theorem, PEV1, CUB1,
  ELM1 elimination). It is measured at 0.551 +- 0.043 by galaxies and is consistent with DR4's Milky Way.
- **No relativistic theory in the record gives the wide-binary excess and passes Saturn's orbit**: the adopted theory
  (v3s / form B) screens to 1.000; the bare law that matches DR4's raw value has no working completion (L3K1, TCN1,
  JCL1 closed; tonight's theory lanes closure_2026_12_03/ARA1-ARA7 searched further families, each closed at a named
  gate). That is the one physics problem left, and it is now sharply posed: a screening that separates a 10 AU
  orbit from a 10,000 AU orbit in the same Galactic field.
- Every Gaia DR4 registration has a dated word. Nothing registered for DR4 is pending except the full archive-vs-bulk
  comparison of the neighbour cones (the 1,047-pair spot-check already reads TRANSPORT IDENTICAL).

## What only new data can decide

1. **Gaia DR5 (about 2030):** whether the excess survives in clean pairs. Registered today, before any DR5 byte:
   `prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md`, gamma = 1.0725 / 1.0900 in the lowest-RUWE third,
   SUPPORTED only if it also separates from Newton at 3 sigma.
2. **a0 at high redshift:** a lensed, rotating low-mass galaxy at z about 2.5 (frozen test, DOI 10.5281/zenodo.22563139).

Until one of these arrives, the record needs no further action.
