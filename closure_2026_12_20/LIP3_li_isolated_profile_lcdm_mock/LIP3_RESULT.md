# LIP3 result: LCDM with the isolation veto applied to a simulated galaxy catalogue, on Li et al.'s profile

2026-12-20. INFORMATION ONLY. It changes no gate word; G11a stays FAILS on each footing; nothing here grades cell
D11a-S. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component,
never a particle. Adopts nothing.

## Words

| | canonical | alt |
|---|---|---|
| **lane word as frozen** | **NOT EVALUABLE** (control KM1's position clause; DEPARTURES D2) | **NOT EVALUABLE** |
| lane word under D2 (periodic wrap) | LIP3-FORM-B-CLOSER-THAN-MOCK, not FRAGILE | LIP3-FORM-B-CLOSER-THAN-MOCK, not FRAGILE |
| registered like-for-like word (PRX1 section 6 (c), A3) | CANNOT BE DECIDED (form B is SPLIT), unchanged | CANNOT BE DECIDED, unchanged |
| mock lines' own words | LM0, LM, LMv1: FAILS ON LI'S ISOLATED PROFILE | (no footing dependence) |

The as-frozen reading is NOT EVALUABLE because a control I wrote ("positions inside the box") is not met by the file:
0.51 % of its records sit up to 7.8 Mpc/h outside the periodic box in x or y. The veto code wraps every coordinate
and agrees with a brute-force search (KM5), so the amended clause is the right one; both readings are reported.

## What was done

Mock: UniverseMachine DR1 on Bolshoi-Planck, snapshot z = 0.1865 (13,860,936 records; sha256 7e829249...20aaeb).
The veto of `lip1.py` (no galaxy above half the lens's stellar mass within 1 physical Mpc and 1000 km/s) was applied
in redshift space to the mock's 756,165 central candidates. The halo masses of the centrals that survive replace
LIP2's relation-plus-scatter; everything else (data, the 265,669 rebuilt lenses, NFW and two-halo machinery, grading)
is LIP2's code. Catalogue masses were mapped onto the mock's by number density (offsets -0.04 to -0.13 dex).

**The mock's veto behaves like the real one overall:** weighted to the catalogue's candidate masses it keeps 0.468;
the catalogue kept 0.463. By mass it is weaker at the top (0.72 to 0.91 kept above log M* 11.25, against the
catalogue's 0.63 to 0.72); with the completeness clause (V1) it is stronger there (0.45 to 0.48) and 0.407 overall.

## The graded run (data / model; below 1 means the model predicts more signal than is seen)

| line | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 Mpc | 1.3-2.7 Mpc | chi^2 / 15 | Dchi^2 vs form B (can / alt) | shape chi^2 / 9 | log mean M200c |
|---|---|---|---|---|---|---|---|---|---|
| form B canonical | 1.118 | 1.208 * | 0.946 | **1.004 +- 0.089** | 0.939 | 27.0 | | 19.1 | |
| form B alt | 1.022 | 1.144 * | 0.922 | **0.994 +- 0.088** | 0.938 | 19.7 | | 11.6 | |
| LIP2's L3 (relation, no veto) | 0.609 * | 0.586 * | 0.451 * | 0.447 +- 0.040 * | 0.410 * | 674.1 | +647.1 / +654.5 | 38.8 | 13.25 |
| LM0 mock, no veto | 0.680 * | 0.693 * | 0.566 * | 0.631 +- 0.056 * | 0.638 * | 222.2 | +195.2 / +202.5 | 11.1 | 13.00 |
| **LM mock with the veto** | 0.732 +- 0.060 * | 0.767 +- 0.045 * | 0.643 +- 0.045 * | **0.749 +- 0.067** * | 0.759 +- 0.090 * | 113.0 | **+86.0 / +93.3** | 7.8 | 12.90 |
| LMv1 (+ completeness clause) | 0.751 * | 0.793 * | 0.669 * | 0.790 +- 0.070 * | 0.793 * | 89.3 | +62.4 / +69.7 | 7.3 | 12.88 |
| LMn (no two-halo term) | 0.732 * | 0.765 * | 0.640 * | 0.769 +- 0.068 * | 1.037 | 121.8 | +94.8 / +102.1 | 18.5 | 12.90 |
| LMf (masses at face value) | 0.809 * | 0.876 * | 0.759 * | 0.939 +- 0.083 | 0.943 | 44.4 | +17.4 / +24.7 | 7.5 | 12.77 |
| LMt (mock's true masses) | 0.720 * | 0.750 * | 0.625 * | 0.724 +- 0.064 * | 0.736 * | 131.5 | +104.5 / +111.8 | 8.3 | 12.92 |
| LMa, LMb (box halves) | 0.734, 0.733 * | 0.770, 0.768 * | 0.646, 0.644 * | 0.757, 0.752 * | 0.772, 0.763 * | 109.3, 111.7 | +82.3 to +92.0 | 7.8 | 12.89, 12.90 |

\* outside 2 sigma of 1. Single NFW closest to each profile: data log M200c 12.52; LM 12.70; LIP2's L3 12.96.

Reading it:
- **The veto matters and the mock matters.** Going from a relation with scatter (L3) to the mock's own relation (LM0)
  to the mock with the veto (LM) moves LCDM's line at 0.5-1.1 Mpc from 0.447 to 0.631 to 0.749. The gap in mass to
  the data closes from 0.44 dex to 0.18 dex. LIP2's factor-two over-prediction was mostly the relation and the missing
  veto, as LIP2's red-team suspected.
- **It does not close.** The primary line still predicts 1.3 to 1.6 times the observed signal (1.34 times at 0.5-1.1
  Mpc, 3.8 sigma there; 7.9 sigma at 0.28-0.45 Mpc), and every variant has Dchi^2 >= +17 against form B on the
  absolute profile. The mock's sampling error is small (box halves agree to 0.01).
- **In shape, LCDM does better.** With the amplitude taken out at the inner radii, LM reads 0.99 and 1.01 at 0.5-1.1 and
  1.3-2.7 Mpc (chi^2 7.8 for 9 bins) where form B reads 0.85 and 0.80 canonical (19.1) and 0.90, 0.85 alt (11.6):
  LCDM CLOSER on the canonical footing (-11.3), NOT SEPARATED on alt (-3.8).
- **The closest variant is the least principled one.** LMf drops the abundance mapping and reads 0.939 +- 0.083 at
  0.5-1.1 Mpc (inner radii still 0.76 to 0.88; chi^2 44.4). The catalogue's masses sit 0.04 to 0.13 dex below the
  mock's at equal number density, so taking them at face value puts the lenses in lighter haloes. That mapping alone
  is worth three quarters of the remaining gap at 0.5-1.1 Mpc and about a third of it inside 0.45 Mpc.

Against what I wrote down beforehand: (i) the mock without the veto closer than L3, yes; (ii) the veto lowers it
further, yes; (iii) my guess of 0.6 to 0.9 at 0.5-1.1 Mpc, 0.749; (iv) the completeness clause pushing it to 1 or
past, no (0.790).

## Controls, mutations, certificate, independent check

- K1 PASS; K2 p 0.021 PASS; K3 +3.62 sigma PASS; LIP2's machinery controls PASS.
- KM1 as frozen **FAIL** (positions -7.80 to 251.95 Mpc/h), under D2 PASS (record length exact; density of centrals
  above log M* 11.0 is 1.22 times the catalogue's). KM2 planted cases 10 of 10. KM3 conversion 2.6e-12 and 7.1e-9
  dex. KM4 histogram path 1.3e-3. KM5 brute-force veto, 1,000 candidates, 0 disagreements.
- Mutations, all bit: M2 (veto mass test inverted) KM2 fails on 7 of 10, NOT EVALUABLE; M3 (halo masses tripled) the
  line at 0.5-1.1 Mpc falls to 0.421 of its value; M1 (data := LM) LM PASSES and form B is further by 156.6 / 126.7.
- `LIP3.lean`: 74 statements, exit 0; the false twin fails on all 74.
- `lip3_verify.py` (own byte-offset reader, hash-grid veto instead of a k-d tree, own conversion, projection and
  stack; committed before the mock was read): kept counts equal in all ten mass bins, abundance offsets equal to
  1e-4 dex, the stacked LM lens term equal to 0.07 % at every graded radius.

## What can and cannot be said

Can: with the survey's isolation cut applied to a standard LCDM mock catalogue and nothing fitted to the lensing data,
LCDM predicts about 1.3 times the signal Li et al. measure at 0.5-1.1 Mpc (data / model 0.75 +- 0.07), where form B
reads 1.00 +- 0.09. The earlier factor two (LIP2) was mostly the stellar-to-halo relation and the missing cut.

Cannot: that LCDM fails here, or that the data favour the framework.
(a) Form B is itself SPLIT on this profile, and in shape the mock line does better than form B.
(b) The lens population is rebuilt; Li et al.'s lens masses are not published. LIP2 showed that removing the most
    massive tenth of it moves an LCDM line by a factor of two and form B by 20 %.
(c) The remaining gap is the size of plausible stellar-mass systematics: the mapping between the two mass scales is
    worth 0.19 in data / model at 0.5-1.1 Mpc (LM against LMf).
(d) One mock, one snapshot, halo profiles from masses and not from particles, a two-halo term that is not measured in
    the mock, true centrals in place of group-finder centrals (satellites are 1 to 2 % of what passes the veto).
(e) One data set, version 1, not blind; the frozen control KM1 failed and the word is read under a departure.

What would tighten it: Li et al.'s lens list; a second mock built differently (a hydrodynamic simulation or a
semi-analytic model); particles instead of NFW profiles for the outer bins.

## Files

`FROZEN_CRITERIA.md` (alone, d87e3e9113); `lip3.py` (f81415c443 before its first run; a6703e0f5b under D2);
`DEPARTURES.md` (D1 47274716b8, D2 bbdccd3e7a alone before the graded run); `lip3.out`, `lip3.json`;
`lip3_nomock.out`, `.json`; `lip3_MUTATE_M1/M2/M3.out` and `.json`; `lip3_verify.py` (5ea219ff04), `.out`, `.json`;
`lip3_lean_gen.py`, `LIP3.lean`, `LIP3_lean.out`, `LIP3_MUTATE.lean`, `LIP3_MUTATE_lean.out`.
Mock: UniverseMachine DR1 (Behroozi, Wechsler, Hearin and Conroy 2019), file `sfr_catalog_0.842842.bin`,
1,774,199,808 bytes, kept outside version control with a manifest. Data: Li et al., arXiv:2612.18036, Zenodo 25262072
(CC BY 4.0); DESI DR1 BGS group catalogue v1.0.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.

## Update, 2026-12-20: a second mock (LIP4)

`../LIP4_li_isolated_profile_lcdm_second_mock/` repeated this test on the Simba hydrodynamic simulation. Its LCDM line
reads data / model 0.879 +- 0.078 at 0.5-1.1 Mpc where this lane's mock reads 0.749 (0.739 through LIP4's estimator,
which removes a small lean in this lane's mass windows). The two mocks differ by 2.8 times the sampling scatter, so
"about 1.3 times the signal" above is this mock's answer, not LCDM's: the range over the two mocks is 1.14 to 1.34.
None of this lane's words change.
