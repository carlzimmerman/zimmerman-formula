# LIP4 frozen criteria: the isolated-lens LCDM test repeated on a second mock, built a different way

2026-12-20. Committed alone, before the script, before the second mock has been downloaded or any number from it
seen. Changes after this commit go in DEPARTURES.md, committed alone before the number they touch.
Status: INFORMATION ONLY. It changes no gate word. G11a stays FAILS on each footing; nothing here grades cell D11a-S.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.

## 1. Question

LIP3 (`../LIP3_li_isolated_profile_lcdm_mock/`) applied the survey's isolation veto to one LCDM mock, the empirical
UniverseMachine model on a dark-matter-only simulation, and found LCDM predicting about 1.3 times the lensing signal
Li et al. measure at 0.5-1.1 Mpc (data / model 0.749 +- 0.067; form B 1.004 / 0.994). Its first listed limit was
"one mock". **Question: does a mock built in a different way, a hydrodynamic simulation that forms its galaxies from
gas physics, give the same LCDM line, and how does that line stand against form B?**

## 2. The second mock, and what I had seen when writing this (not blind to the data)

**Mock:** Simba (Dave et al. 2019), flagship run m100n1024, "full Simba physics": 100 Mpc/h box, 2 x 1024^3
particles, galaxies and haloes from the project's CAESAR catalogue of snapshot 140 (a = 0.838906, z = 0.1920 in the
project's own snapshot table; the lenses' median z is 0.190), file `m100n1024_140.hdf5`, 2,807,485,395 bytes by the
server's header, from the project's public repository (plain http, no login). Cosmology recalled from the simulation
paper, not printed on the repository page: h 0.68, Omega_m 0.30, flat.

Seen: all of LIP1, LIP2 and LIP3 (the data and every number, the first mock's result included); the repository's front
page, its catalogue directory listing and snapshot table; the CAESAR documentation's description of the file layout
(groups `galaxy_data`, `halo_data`, `simulation_attributes`; galaxy `pos`, `vel`, `central`, `parent_halo_index`,
stellar mass under `masses`; halo `virial_quantities` m200c, r200c, m500c computed in spheres around the potential
minimum from the halo's own friends-of-friends particles; positions "typically" comoving kpc; mass units not stated).
**Not seen: the file, or any number from this simulation's catalogue.**

**Expectations.** From memory of the Simba papers (not re-read): its stellar mass function runs high above 10^11.5
solar masses, which the number-density mapping of section 5 absorbs; its scatter in stellar mass at fixed halo mass is
not small and is tied to quenching, which lowers the mean halo mass at fixed stellar mass. I do not know where the
line lands. My guess for data / model at 0.5-1.1 Mpc is 0.65 to 1.0. The box holds one sixteenth of the first mock's
volume, so sampling error is larger; section 7's KM6 measures it.

## 3. Data, population, statistic, form B

All as LIP3, through LIP3's and LIP2's code: Li's `clean1`, the rebuilt 265,669 lenses, the five radius groups, the
amplitude and chi^2 rules, D-ABS and D-SHAPE. Form B's graded values are read from LIP2's `lip2.json`.

## 4. The veto in the mock

LIP3's veto function, unchanged (the script executes LIP3's own code for it). Mock galaxies: every galaxy in the
catalogue (the simulation resolves galaxies above about 10^8.8 solar masses). Lens candidates: centrals (`central`
flag: the most massive galaxy of its halo) with log M* >= 9.1, so that companions at half the mass are resolved. Line
of sight: the z axis, periodic; redshift-space coordinate s = z + v_z / (a H). The simulation's own stellar masses
(the catalogue's `masses.stellar`) are used for lenses and companions.
- **V0 (primary):** removed if any other galaxy above half the candidate's stellar mass lies within 1 physical Mpc
  projected and 1000 km/s.
- **V1 (variant):** V0 and LIP3's stand-in for the completeness clause (galaxies with log M* >= 10.2 measured with
  probability 0.794, seed 20261220; removed if fewer than 80 % of such neighbours are measured).
The kept fraction against stellar mass is printed beside the real catalogue's and the first mock's.

## 5. From kept mock centrals to a predicted profile

1. **Mass scale.** As LIP3: catalogue masses are mapped onto the mock's by number density of centrals at thresholds
   10.8 to 11.7. New rule for the small box: a threshold is used only if the mock holds at least 30 centrals above the
   mapped mass; above the last usable threshold the offset is held.
2. **Halo masses.** Each kept central's host halo m200c, converted from the simulation's critical density to the
   lane's (NFW at the lane's concentration; a small shift). Centrals whose host has no positive m200c are dropped and
   their share printed.
3. **P(M_h given M\*), new estimator.** LIP3 took the kept centrals within +-0.05 dex of the lens's mapped mass,
   widening the window until it held 100. With sixteen times fewer haloes the widened windows would lean towards the
   more numerous lighter galaxies. LIP4: window +-0.05 dex, widened in 0.05 steps to at most 0.25 until it holds 50
   (failing that, the 20 nearest in rank); then each halo's log mass is shifted by beta x (target minus its own log
   M*), the shift's argument clipped to +-0.25 dex, with beta the least-squares slope of log M_h on log M* among the
   sample points within +-0.25 dex of the target (the 40 nearest if fewer), clipped to 0 to 4. Histogram on LIP2's grid.
4. **Profile.** LIP2's L3 machinery, unchanged, as in LIP3.

| line | what it is |
|---|---|
| LM0 | mock centrals, no veto |
| **LM (primary)** | veto V0 |
| LMv1 | veto V0 and V1 |
| LMn | LM without the two-halo term |
| LMf | LM with the catalogue's masses at face value (no number-density mapping) |
| LMs | LM with 0.10 dex of Gaussian scatter added to every mock stellar mass (a stand-in for measurement error; seed 20261222; veto and mapping redone) |
| LM5 | LM with halo masses taken from m500c and converted to M200c (the documentation calls m200c from friends-of-friends particles "somewhat approximate") |
| LMa, LMb | LM from each half of the box (x below and above 50 Mpc/h) |

Known limits, stated now: one snapshot; a box of 147 Mpc, so few haloes above 10^14 and no long-wavelength modes;
halo profiles from masses with the lane's NFW concentration, not from the simulation's particles, so the simulation's
own baryonic changes to the profile shape are not carried; the two-halo term is not measured in the mock; centrals by
the catalogue's flag on friends-of-friends haloes; total stellar masses, where observed ones miss outer light.

## 6. Readings and words

**(a) Each line's own word** by LIP1's rule. **(b) Head to head, per footing,** as LIP3: Dchi2 = chi^2(line) -
chi^2(form B) on D-ABS; >= +9 FORM B CLOSER, <= -9 LCDM CLOSER, else NOT SEPARATED; D-SHAPE printed beside it.

**(c) Lane word, per footing:**
- **LIP4-LCDM-MOCK-CLOSER**: LCDM CLOSER for LM.
- **LIP4-FORM-B-CLOSER-THAN-MOCK**: FORM B CLOSER for LM, for LMv1 and for LMn.
- **LIP4-NOT-SEPARATED**: anything else.
Tagged FRAGILE if LMf, LMs, LM5, LMa or LMb in LM's place would give a different word, or (for LCDM-MOCK-CLOSER) if
LMv1 or LMn would. If a control fails: **NOT EVALUABLE**, would-be words printed. The registered like-for-like word
(PRX1 section 6 (c), A3) cannot move.

**(d) Between the mocks** (a label, not the word): with A the data / model of LM at 0.5-1.1 Mpc, Delta = A(Simba) -
A(first mock, re-estimated with this lane's estimator in KM6) and sigma_s the scatter of KM6's thinned samples:
**MOCKS AGREE** if abs(Delta) <= 2 sigma_s, else **MOCKS DIFFER** with the sign. sigma_s holds sampling error only,
not the missing large-scale modes of the small box.

Printed whatever the word: data / model at 0.5-1.1 Mpc for every line beside form B's and both of LIP3's and LIP2's
standard lines; each line's mean log M200c; the single NFW closest to LM beside the data's.

## 7. Controls

| control | line |
|---|---|
| K1, K2, K3; LIP2's machinery; LIP3's KM2, KM3, KM4 | as before, re-run by the executed code |
| KM1 file and units | the datasets of section 2 exist with unit labels the script recognises (kpccm, kpc, km/s, Msun, each with or without /h); converted to comoving Mpc/h, each coordinate's 0.1 to 99.9 percentile range spans more than 99 Mpc/h and no position lies more than 10 Mpc/h outside the box (positions are wrapped; the share outside is printed); **unit closure:** for haloes above 10^12, the median of log10[ m200c / (4 pi/3 x 200 rho_c(z) r200c^3) ] is within 0.05 dex of zero (a stray factor of h or of 1 + z is 0.17 dex or more); the 1-d velocity rms of galaxies lies in 150 to 700 km/s; h, Omega_m and z in the file's attributes, where present, are within 1 % of section 2's (absent: section 2's are used and that is printed); centrals' density above log M* 11.0 within a factor 4 of the catalogue's 2.57e-4 per Mpc^3; sha256 and size printed |
| KM4b estimator, synthetic | on 40 synthetic samples of 8,000 points (steep mass function, log M_h = 12.0 + 1.8 (log M* - 10.8) with 0.2 dex scatter) the estimator's mean log M_h at targets 11.0, 11.4 and 11.7 is within 0.03 dex of the truth; the unshifted window's mean is printed beside it |
| KM5 veto, brute force | for 1,000 random candidates the tree-based V0 decision equals a direct search |
| KM6 known answer on the first mock | (a) LIP3's kept first-mock centrals through this lane's estimator give data / model at 0.5-1.1 Mpc within 2 % of LIP3's printed 0.749; (b) thinned at random to the second box's volume (probability 0.0634, mapping redone from the thinned centrals, six seeds), the mean is within 4 % of (a). The scatter of the six is sigma_s |

## 8. Mutations (separate outputs; exit 0 if the registered bite occurs)

| run | change | registered bite |
|---|---|---|
| M1 | Li's data replaced by the LM model | LM PASSES with every abs(A - 1) < 1e-9; LCDM CLOSER on both footings |
| M2 | the veto's mass test inverted | LIP3's planted-case control fails; lane reads NOT EVALUABLE |
| M3 | mock halo masses multiplied by 3 | LM's data / model at 0.5-1.1 Mpc falls below 0.75 of its unmutated value |
| M4 | the file's masses read as if in Msun/h | KM1's unit closure fails; lane reads NOT EVALUABLE |

## 9. Certificate and order

`LIP4.lean` on the printed numbers and word rules, with a false twin that fails. Order: this file alone; the script;
a run without the second mock (every control that does not need it, KM6 included, and M2); the download, on Carl's
go; M4, M3, M1; one graded run; an independent re-implementation; certificate; result.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.
