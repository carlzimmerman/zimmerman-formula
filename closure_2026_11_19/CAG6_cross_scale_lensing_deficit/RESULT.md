# CAG6 RESULT: H4 HETEROGENEOUS on both footings. No single pattern (constant step, hot-gas fraction, mass or g_bar) fits the law's deficit across scales; the type contrast is model-independent; one missing-baryon component is STRAINED by the FRB census and fails eROSITA parity outright

Criteria: `FROZEN_CRITERIA.md` (sha256 1732bbc5dd8b..., frozen 2026-11-20T01:46:51Z, re-checked OK at run). Amendment A1
(`AMENDMENTS.md`): a code fix (pinv for the rank-deficient within-class fit), no criterion changed. Not blind (the row values
were read from earlier lanes before the freeze; the row set, errors, observables and decision lines were frozen before any fit).
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing
here says the data favour the framework over LCDM, and nothing is adopted, committed or edited in the scorecard.

## Verdict (canonical = alt)
- **H1 (constant ~0.2 dex for pressure-supported / hot systems, ~0 for rotating cold ones): FAILS.** The step is real
  (c = +0.27 +- 0.06, R level +0.03 +- 0.05, mutate bites at p 0.027), but the pressure-supported rows are NOT homogeneous:
  constant +0.29, chi2 57 / 15, p 8e-7. Inner early types (ATLAS3D, SLACS, PNe, SLUGGS low-mass: +0.06 to +0.09) sit
  on the law; outer early-type halos, groups and clusters sit +0.2 to +0.55.
- **H2 (scales with hot-gas fraction): FAILS** at every f_hot bracket. It is the least-bad model (H2b chi2 39 / 17 at the
  high bracket, 48 / 17 central; slope +0.37 +- 0.06 per unit f_hot, mutate bites at p 0.002), but no bracket reaches p 0.05.
- **H3 (scales with mass or g_bar): FAILS.** H3m slope +0.10 +- 0.02 dex per dex of M_b (positive, as a halo-size-scaling
  missing component predicts; mutate bites), but chi2 53 / 17. H3y is worse (76 / 17). H3 is also contradicted directly:
  isolated early and late types at the same M* (7.1e10 vs 5.9e10) and the same g_bar (y 0.0026 vs 0.0022) differ by +0.23 dex.
- **Overall: H4 HETEROGENEOUS** (no model acceptable at the frozen 0.07 dex floor). Post hoc, not graded: with a 0.10 dex floor
  H2b passes at the high f_hot bracket only (p 0.13; central 0.04); H3m (0.016) and H1b (0.003) still fail. Secondary fit with the 9 dwarf / UDG
  rows: nothing acceptable either (chi2 >= 565 / 26).

## The one-axis table (currency L: the bare law on the observed baryons; D = log10 g_obs / g_pred, dex; sigma includes 0.07 floor)
| row | class | D can | D alt | sigma | f_hot (lo-hi) | log M_b | log y | r kpc | env | source |
|---|---|---|---|---|---|---|---|---|---|---|
| isolated late types, KiDS lensing | R | +0.009 | -0.032 | 0.110 | 0.15 (0.05-0.40) | 10.77 | -2.66 | 200 | iso | ILC1 / HGE1 K2 |
| DiskMass discs (FRAGILE: -0.011 at SPS M/L) | R | +0.177 | +0.147 | 0.086 | 0 | 10.25 | -0.45 | 8.6 | iso | u10 ledger |
| Milky Way K_z | R | -0.115 | -0.137 | 0.086 | 0 | 10.80 | +0.14 | 8.2 | iso | u10 |
| isolated early types, KiDS lensing | P | +0.243 | +0.204 | 0.072 | 0.30 (0.10-0.60) | 10.85 | -2.58 | 200 | iso | ILC1 / HGE1 K2 |
| ATLAS3D inside R_e (Chabrier; Salpeter -0.095) | P | +0.094 | +0.076 | 0.086 | 0.01 | 10.06 | +0.37 | 2.7 | mixed | u10 |
| PNe early types | P | +0.066 | +0.044 | 0.086 | 0.03 | 10.78 | +0.16 | 7.9 | mixed | u10 |
| SLUGGS low mass | P | +0.058 | +0.037 | 0.086 | 0.02 | 10.77 | +0.21 | 7.3 | mixed | u10 |
| SLUGGS massive | P | +0.331 | +0.305 | 0.086 | 0.15 | 11.33 | -0.14 | 20.9 | mixed | u10 |
| SLACS strong lensing inside R_e | P | +0.084 | +0.078 | 0.086 | 0.01 | 11.05 | +1.00 | 4.1 | mixed | u10 |
| X-ray ellipticals (hydrostatic, 20 kpc) | P | +0.228 | +0.202 | 0.086 | 0.15 | 11.33 | -0.10 | 20 | group | u10 |
| galaxy pairs | P | +0.553 | +0.514 | 0.086 | 0.20 | 11.20 | -1.92 | 141 | iso | u10 |
| Kourkchi-Tully groups (budget C, estimator-limited) | P | +0.196 | +0.154 | 0.122 | 0.60 | 11.40 | -2.38 | 300 | group | f22 sec. 2 |
| eRASS1 groups | P | +0.420 | +0.380 | 0.086 | 0.75 | 11.67 | -2.38 | 409 | group | u10 |
| Lovisari groups (R2500, R500 mean) | P | +0.256 | +0.218 | 0.086 | 0.75 | 12.39 | -1.51 | 375 | group | u10 |
| X-COP cores (50 kpc) | P | +0.464 | +0.435 | 0.086 | 0.60 | 11.94 | -0.28 | 50 | cluster | u10 |
| X-COP 0.2 / 0.5 / 0.9 R500 mean (+0.44 / +0.32 / +0.17) | P | +0.310 | +0.277 | 0.086 | 0.85 | 13.54 | -0.77 | 656 | cluster | u10 |
| eRASS1 clusters (clusters, rich mean) | P | +0.332 | +0.296 | 0.086 | 0.83 | 13.66 | -1.20 | 1077 | cluster | u10 (f22 kT plateau +0.34) |
| CLASH lensing | P | +0.538 | +0.508 | 0.086 | 0.70 | 12.99 | -0.44 | 200 | cluster | u10 |
| Bullet (two BCGs) | P | +0.500 | +0.470 | 0.086 | 0.70 | 13.38 | -0.40 | 300 | cluster | u10 |

Currency R (the record's predictor; galaxies = L, clusters = form B, Newtonian baryons plus the cold dark energy share), tabled, not fitted:
eRASS1 x HSC +0.239 +- 0.028 (ESH1); after CAG1's supported input corrections +0.143 +- 0.084; ACT x HSC +0.147 +- 0.038 (OCS1,
FRAGILE); X-COP +0.013 (CAG3 KA2); groups pass the grader (CAG3). On form B the cluster deficit is not a law-wide feature. It
follows the eRASS1 catalogue gas (median f_gas500 0.079, half the cosmic 0.159).

LCDM (same rules; only rows where LCDM predicts from abundance or gas, not from lensing-calibrated masses):
| row | LCDM D | note |
|---|---|---|
| isolated late types | -0.237 (variants -0.32 to -0.09) | LCDM OVER-predicts late types (single SHMR) |
| isolated early types | -0.032 (variants -0.13 to +0.12) | on the SHMR |
| eRASS1 x HSC, LCDM from gas (f_gas 0.131) | +0.237 | the same deficit as form B: a shared gas input |
| eRASS1 x HSC, LCDM-HSE x0.8 | +0.054 | |
| ACT x HSC, hydrostatic B = 1 | +0.072 | |
| eRASS1 x HSC, LCDM-cat | -0.018 | WL-calibrated, circular |

## Distinguishing the three readings
1. **Lensing vs dynamics: NO SPLIT** in the law currency. Inner early types: SLACS lensing - ATLAS3D dynamics = -0.01 +- 0.12.
   Outer early types: KiDS lensing - (SLUGGS massive, X-ray ellipticals) = -0.04 +- 0.09. Cluster inner: CLASH / Bullet
   lensing - X-COP hydrostatic = +0.07 +- 0.09. Wherever both exist at a matched class and radius, the deficit is the same
   in lensing and dynamics. Form B alone shows HSC lensing above X-COP hydrostatic by +0.23 +- 0.10 (Z 2.2), but those are
   different samples, and that gap comes from the eRASS1 gas input (LCDM-gas shows the same +0.24).
2. **A single missing-baryon component: STRAINED, and it fails parity.** The extra baryons needed, as a multiple of the
   observed ones, are: early-type halos 1.95, late types 0.04, groups and clusters 1.4-5.3 (median 3.1), and inner early
   types 0.2-0.3. The global share is 0.22 of cosmic baryons (bracket 0.14-0.33). The room left by the FRB census
   (Connor et al. 2024, f_IGM 0.76 +0.10 / -0.11, with provisional hand inputs for the rest) is 0.09 central and 0.20 at
   1 sigma, so the word is STRAINED (bracket MARGINAL to EXCLUDED). The decisive problem is parity. The component must be
   about 50 times richer around early types than late types at the same M*, while eROSITA's quiescent / star-forming
   hot-gas ratio is <= 2.62 (HGE1). So it cannot be X-ray-like gas that follows the hot phase. It would have to be
   sub-X-ray (warm, ~1e5-1e6 K) gas that only early types hold.
3. **Calibration: partial.** The early-late contrast log(A_E / A_L) is +0.234 on the law and +0.19 to +0.21 in every LCDM
   variant. It is shear-calibration-free and model-independent: at fixed M*, early types lens about 1.6-1.7 times more than
   late types. In LCDM this is the known colour dependence of halo mass. On the law, a Chabrier to Salpeter M* shift removes
   0.13 of the early types' 0.24 dex. The cluster level on form B is input calibration (gas), and LCDM built from the same
   gas shares it.

## Which hypothesis survives
None of H1-H3. The data are H4 at the frozen floor. The nearest pattern is a deficit that switches on with hot gas and
dispersion support together (H2b, slope +0.37 per unit f_hot), but with big extra scatter. That scatter comes from cluster
cores and lensing centres (+0.46 to +0.54), galaxy pairs (+0.55) and eRASS1 groups (+0.42) above the trend, and from
Kourkchi-Tully groups (+0.20) and DiskMass (+0.18, an R row) off it. The owner's observation holds in a narrower form. Cold
rotating systems and the inner parts of early types sit on the law (R level +0.03 +- 0.05; inner early types +0.06 to +0.09).
Everything measured beyond about 20 kpc around a pressure-supported system is short by 0.2-0.55 dex, and the shortfall is
not one number.

## What single observation would decide it
**The electron count around isolated early-type versus late-type galaxies at matched M* (about 7e10), out to 300 kpc - 1 Mpc,
from kSZ stacking (ACT / SPT x DESI) or from FRB dispersion measures through foreground halos.** The law needs about 2 M*
(1.4e11 Msun) of extra ionized baryons around early types and almost none around late types. Spread over 300 kpc that is
about +17 pc cm^-3 mean DM (more at smaller impact parameter). It would show as an early / late kSZ amplitude ratio of
about 3 at fixed M*.
- If that excess is there, the missing piece is baryonic (warm gas below eROSITA's band), and the census is then strained.
- If the electron counts are equal, the deficit is not baryons. It is then either a second gravitational law tied to
  pressure support / type (which this table says cannot be one constant), or the early-type M* scale.
LCDM predicts equal-or-modestly-higher gas around early types and puts the difference in the halo. So the same measurement
is a raw-data test for both sides.

## Checks
| check | result |
|---|---|
| SHA | criteria unchanged since freeze: PASS |
| KA1 | ILC1 law A 1.75 / 1.02 (HGE1 K2 1.751 / 1.019); alt 1.60 / 0.93: PASS |
| KA2 | ESH1 H-Z form B L_out +0.2392 +- 0.0278: PASS |
| KA3 | u10 ledger reproduces f22 (X-COP 0.5 R500 +0.320, eRASS1 groups +0.420, ATLAS3D +0.094): PASS |
| KA4 | injected D = 0.20 P: H1 returns 0.200000, best: PASS |
| KA5 | nu_s(0.5) = 1.972654: PASS |
| MUTATE (10,000 shuffles, seed 19) | class labels dchi2 21.8 vs 95th 17.2 (BITES); f_hot 37.0 vs 17.4 (BITES); log M_b 31.4 vs 17.7 (BITES); alt the same |

## Limits
1. Most ledger rows have no quoted error; 0.05 stat + 0.07 floor is frozen, not measured. H4 depends on that floor. At
   about 0.10 dex H2b would pass (post hoc arithmetic).
2. f_hot, the census shares and the FRB room components other than f_IGM are hand inputs (provisional), bracketed but not
   measured per row.
3. The rows mix radii, estimators and samples (hydrostatic, Jeans, strong and weak lensing). Duplicate groups are averaged,
   not chosen.
4. ILC1's law uses M* only, with no gas, so late types have room for cold gas that would lower their D further. ILC1's
   amplitude absorbs any shear calibration, which the type contrast cancels.
5. Currency R and LCDM have too few rows to fit; they are tabled.
6. Nothing was downloaded (0 MB). Only on-disk products were read: the u10 ledger, the ILC1 / HGE1 evidence copy in
   LTP1/evidence, and ESH1 results. Other numbers are quoted from CAG1, CAG3, OCS1 and f22 outputs.

## Run (from this folder; about 25 s)
```
python3 -B cag6.py | tee cag6.out     # -> cag6.out, cag6_results.json
```
