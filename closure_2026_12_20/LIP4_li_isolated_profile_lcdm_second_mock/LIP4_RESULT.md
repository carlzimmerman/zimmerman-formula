# LIP4 result: the isolated-lens LCDM test on a second mock (the Simba hydrodynamic simulation)

2026-12-20. INFORMATION ONLY. It changes no gate word; G11a stays FAILS on each footing; nothing here grades cell
D11a-S. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component,
never a particle. Adopts nothing.

## Words

| | canonical | alt |
|---|---|---|
| **lane word** (every control passes) | **LIP4-FORM-B-CLOSER-THAN-MOCK**, not FRAGILE | **LIP4-FORM-B-CLOSER-THAN-MOCK**, not FRAGILE |
| **between the mocks** (criteria 6 (d)) | **MOCKS DIFFER (second mock higher)** | (no footing dependence) |
| registered like-for-like word (PRX1 section 6 (c), A3) | CANNOT BE DECIDED (form B is SPLIT), unchanged | CANNOT BE DECIDED, unchanged |
| second-mock lines' own words | LM0 FAILS; LM SPLIT; LMv1 SPLIT | |

**In one sentence:** the second mock puts LCDM closer to Li et al.'s data than the first did (data / model 0.88 against
0.74 at 0.5-1.1 Mpc, a difference of 2.8 times the sampling scatter), close enough that at 0.5 Mpc and beyond the LCDM
line is now inside the data's 2 sigma; form B is still the closer of the two on the whole profile, by a smaller margin
that now comes from inside 0.45 Mpc, where this lane's LCDM modelling is at its weakest.

## What was done

Mock: Simba (Dave et al. 2019), run m100n1024 with full physics, CAESAR catalogue of snapshot 140 (z = 0.1920;
51,040 galaxies, 478,980 haloes; file sha256 45008564...d0a14d1d). Same veto function, data, 265,669 rebuilt lenses,
stacking and grading as LIP3 (the script executes LIP3's and LIP2's own code). Halo masses are each kept central's
host m200c. New: an estimator of P(M_h given M*) that shifts each halo to the target stellar mass along the local
slope, because the box holds one sixteenth of the first mock's volume and plain windows lean low there (KM4b).

**The veto is weaker in this mock than in the survey.** Weighted to the catalogue's candidate masses it keeps 0.592
(the catalogue kept 0.463; the first mock 0.468); with the completeness stand-in 0.533. The mock has fewer galaxies
than the catalogue between 10^10.8 and 10^11.2 solar masses and more above 10^11.4 (number-density offsets +0.14 dex
at 10.8, 0.00 at 11.3, -0.20 from 11.5 up), so companions above half a lens's mass are rarer in its own masses.
A weaker veto keeps richer haloes, which raises the predicted signal: this difference works against LCDM here.

## The graded run (data / model; below 1 means the model predicts more signal than is seen)

| line | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 Mpc | 1.3-2.7 Mpc | chi^2 / 15 | Dchi^2 vs form B (can / alt) | shape chi^2 / 9 | log mean M200c |
|---|---|---|---|---|---|---|---|---|---|
| form B canonical | 1.118 | 1.208 * | 0.946 | **1.004 +- 0.089** | 0.939 | 27.0 | | 19.1 | |
| form B alt | 1.022 | 1.144 * | 0.922 | **0.994 +- 0.088** | 0.938 | 19.7 | | 11.6 | |
| first mock, LIP3's LM | 0.732 * | 0.767 * | 0.643 * | 0.749 +- 0.067 * | 0.759 * | 113.0 | +86.0 / +93.3 | 7.8 | 12.90 |
| LM0 second mock, no veto | 0.761 * | 0.802 * | 0.676 * | 0.791 +- 0.070 * | 0.798 * | 82.8 | +55.8 / +63.1 | 7.3 | 12.88 |
| **LM second mock with the veto** | 0.803 +- 0.065 * | 0.860 +- 0.051 * | 0.736 +- 0.052 * | **0.879 +- 0.078** | 0.876 +- 0.104 | 49.0 | **+22.0 / +29.3** | 6.5 | 12.82 |
| LMv1 (+ completeness stand-in) | 0.817 * | 0.881 * | 0.759 * | 0.920 +- 0.082 | 0.913 | 41.2 | +14.2 / +21.5 | 6.6 | 12.80 |
| LMn (no two-halo term) | 0.803 * | 0.857 * | 0.734 * | 0.909 +- 0.081 | 1.261 | 64.6 | +37.6 / +44.9 | 20.0 | 12.82 |
| LMf (masses at face value) | 0.766 * | 0.833 * | 0.724 * | 0.943 +- 0.084 | 0.975 | 67.8 | +40.8 / +48.1 | 11.0 | 12.75 |
| LMs (0.10 dex mass scatter added) | 0.816 * | 0.878 * | 0.755 * | 0.909 +- 0.081 | 0.903 | 42.0 | +15.0 / +22.3 | 6.5 | 12.80 |
| LM5 (halo masses from m500c) | 0.797 * | 0.853 * | 0.731 * | 0.875 +- 0.078 | 0.870 | 51.7 | +24.7 / +32.0 | 6.6 | 12.83 |
| LMa, LMb (box halves) | 0.798, 0.806 * | 0.852, 0.864 * | 0.727, 0.740 * | 0.862, 0.887 | 0.864, 0.876 | 52.6, 47.4 | +20.4 to +32.9 | 6.6, 6.4 | 12.83, 12.82 |

\* outside 2 sigma of 1. Single NFW closest to each profile: data log M200c 12.52; second mock's LM 12.62; first
mock's LM 12.70; LIP2's relation-based line 12.96.

Reading it:
- **At 0.5 Mpc and beyond the second mock is inside the data's error.** It predicts 1.14 times the observed signal at
  0.5-1.1 Mpc (data / model 0.879 +- 0.078, 1.6 sigma) and the same at 1.3-2.7 Mpc (0.876 +- 0.104). The first mock
  predicted 1.34 times. On top of the data's error, a mock of this size carries a sampling scatter of 0.05 (KM6).
- **Inside 0.45 Mpc it still predicts too much:** 1.25, 1.16 and 1.36 times the signal in the three inner groups
  (3.0, 2.8 and 5.1 sigma). These radii set the chi^2: 49.0 for 15 bins (p 2e-5) against form B's 27.0 and 19.7.
  They are also where this lane's LCDM line is least trustworthy for a hydrodynamic simulation: the profile is an NFW
  at a dark-matter-only concentration, cut at R200c, built from the halo's mass. The simulation's own profile, with
  gas moved outward by its feedback, was not used.
- **The two mocks do not agree.** 0.879 against 0.739 (the first mock through this lane's estimator): +0.140, which is
  2.8 times the sampling scatter. At the same number-density rank the second mock's kept centrals sit in haloes
  about 0.08 dex lighter. So the size of LCDM's excess here depends on the galaxy-formation model at the 15 to 20 %
  level, which is as large as the excess itself in the second mock.
- **Form B is closer on the whole profile, on each footing, for every variant** (Dchi^2 from +14.2 to +48.1), by a
  quarter to a third of the first mock's margin. In shape the LCDM line again does better on the canonical footing (Dchi^2
  -12.6) and is not separated on alt (-5.1).
- LMf, the face-value variant that came closest in LIP3, is not the closest here: it moves the outer radii to 0.94
  and 0.98 but the inner ones away, and its chi^2 is worse than LM's.

Against what I wrote down beforehand: my guess of 0.65 to 1.0 at 0.5-1.1 Mpc holds (0.879). I expected this
simulation to have more massive centrals than the catalogue above 10^11; it has 0.69 times as many (the excess starts
near 10^11.4).

## Controls, mutations, certificate, independent check

- K1 PASS; K2 p 0.021 PASS; K3 +3.62 sigma PASS; LIP2's machinery and LIP3's KM2, KM3, KM4 PASS.
- KM1 file and units PASS on every clause: labels kpccm, km/s, Msun; h 0.68, Omega_m 0.3, z 0.1920 from the file;
  all positions inside the box; **unit closure of m200c against r200c +0.0001 dex** over 3,845 haloes; 1-d velocity
  rms 300 km/s; centrals above log M* 11.0 at 0.69 times the catalogue's density.
- KM3s conversions 2.3e-8 dex. KM4b estimator on synthetic samples: largest miss 0.005 dex (plain windows miss by up
  to 0.06). KM5 brute-force veto, 1,000 candidates, 0 disagreements.
- KM6 on the first mock: (a) 0.7386, 0.986 of LIP3's printed 0.7490; (b) thinned to this box's volume, mean 0.758
  = 1.027 of (a), scatter 0.050.
- Mutations, all bit: M2 (veto inverted) the planted-case control fails; M4 (masses read as Msun/h) unit closure
  +0.168 dex, fails; M3 (halo masses tripled) the line at 0.5-1.1 Mpc falls to 0.418 of its value; M1 (data := LM)
  LM PASSES, LCDM CLOSER on both footings.
- `LIP4.lean`: 79 statements, exit 0; the false twin fails on all 79.
- `lip4_verify.py` (own reading of the file and its unit labels, hash-grid veto, own conversion, estimator, projection
  and stack; committed before the file was on disk): kept counts equal in all ten mass bins, abundance offsets equal
  to 1e-4 dex, the stacked LM lens term equal to 0.18 % at every graded radius.
- Departures: D1 (the run without the second mock, and three notes on the script against the criteria's wording) and
  D2 (a record before the graded run). Neither changes a rule that sets the word.

## What can and cannot be said, after two mocks

Can: with the survey's isolation cut applied to LCDM mock catalogues and nothing fitted to the lensing data, LCDM
predicts 1.14 to 1.34 times the signal Li et al. measure at 0.5-1.1 Mpc, depending on the mock (a hydrodynamic
simulation gives the lower figure and is inside the data's 2 sigma there; an empirical model gives the higher).
Form B reads 1.00 +- 0.09 at that radius and is the closer of the two on the full profile against both mocks.

Cannot: that LCDM fails here, or that the data favour the framework. The earlier statement of a 30 % excess at
0.5-1 Mpc was one mock's answer; the second mock halves it.
(a) The two mocks differ by more than sampling scatter, so the galaxy model matters as much as the effect.
(b) What separation remains against the second mock sits inside 0.45 Mpc, where the LCDM line uses an assumed NFW
    shape and not the simulation's particles.
(c) The second mock's veto is weaker than the survey's; with the kept fraction matched the LCDM line would move
    further towards the data (the completeness stand-in already moves it from 0.879 to 0.920).
(d) Form B is itself SPLIT on this profile, and in shape both mock lines do at least as well as form B.
(e) The lens population is rebuilt (Li et al.'s lens masses are not published); the second box is small (147 Mpc,
    few haloes above 10^14, no long-wavelength modes); one data set, version 1, not blind.

What would settle more: the simulation's own particle profiles around its kept centrals (so the inner radii are a
prediction, not an assumed shape); a hydrodynamic box of larger volume; Li et al.'s lens list.

## Files

`FROZEN_CRITERIA.md` (alone, 0e3244375b); `lip4.py` (55305d7021, before its first run); `lip4_verify.py` and
`lip4_lean_gen.py` (de357b9cfd, before the file was on disk); `DEPARTURES.md` (D1 7c0e7ec93f, D2 9dc8510f14 alone
before the graded run); `lip4.out`, `lip4.json`; `lip4_nosimba.out`, `.json`; `lip4_MUTATE_M1/M2/M3/M4.out` and
`.json`; `lip4_verify.out`, `.json`; `LIP4.lean`, `LIP4_lean.out`, `LIP4_MUTATE.lean`, `LIP4_MUTATE_lean.out`.
Second mock: Simba m100n1024 CAESAR catalogue `m100n1024_140.hdf5`, 2,807,485,395 bytes, kept outside version control
with a manifest. First mock: UniverseMachine DR1 (as LIP3). Data: Li et al., arXiv:2612.18036, Zenodo 25262072
(CC BY 4.0); DESI DR1 BGS group catalogue v1.0.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.
