# LIP3 frozen criteria: LCDM with the isolation veto applied to a simulated galaxy catalogue, on Li et al.'s profile

2026-12-20. Committed alone, before the script, before the mock catalogue has been downloaded or any number from it
seen. Changes after this commit go in DEPARTURES.md, committed alone before the number they touch.
Status: INFORMATION ONLY. It changes no gate word. G11a stays FAILS on each footing; nothing here grades cell D11a-S.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.

## 1. Question

LIP2 (`../LIP2_li_isolated_profile_lcdm/`) found every LCDM line built from a stellar-to-halo relation predicting more
lensing signal than Li et al.'s 1-Mpc-veto profile shows (standard line: data / model 0.447 +- 0.040 at 0.5-1.1 Mpc),
and said what it had not done: no line applied the veto to a simulated catalogue. The veto keeps a lens only if no
galaxy above half its stellar mass lies within 1 Mpc and 1000 km/s; in LCDM that removes rich haloes at fixed stellar
mass. **Question: with P(M_h given M*, kept by the veto) taken from an LCDM galaxy catalogue instead of from a relation
plus scatter, does LCDM's predicted profile match Li's data, and how does it stand against form B?**

## 2. The mock, and what I had seen when writing this (not blind to the data)

**Mock:** UniverseMachine DR1 (Behroozi, Wechsler, Hearin and Conroy 2019) on the Bolshoi-Planck simulation (250 Mpc/h
box; h 0.678, Omega_m 0.307, recalled from the simulation papers, not printed on the download pages), snapshot file
`sfr_catalog_0.842842.bin` (a = 0.842842, z = 0.1865; the lenses' median z is 0.190), 1.7 GB, from the authors' public
DR1 directory. Chosen because it is a static public file, it is an empirical LCDM model built to reproduce observed
stellar mass functions and clustering, and it carries observed-like stellar masses. One snapshot serves every lens
redshift.

Seen: all of LIP1 and LIP2 (the data and every LIP2 number, post hoc ones included); the mock's loader (field list
and units: halo masses BN98 virial in Msun/h, stellar masses in Msun, positions comoving Mpc/h, peculiar velocities
km/s, `upid` = -1 for centrals) and the directory listing. **Not seen: any number from the mock.**

**Expectations.** (i) From memory of the UniverseMachine paper (not re-read), its relation puts massive galaxies in
lighter haloes than Moster et al. 2013 does, so the mock line without the veto should already sit closer to the data
than LIP2's L3. (ii) The veto lowers it further. (iii) Whether it reaches data / model = 1 I do not know; my guess for
0.5-1.1 Mpc is 0.6 to 0.9. (iv) The completeness rule of section 4 removes lenses with many neighbours and could push
the line to 1 or past it.

## 3. Data, population, statistic, form B

All as LIP2 and LIP1, through their code: Li's `clean1`, the rebuilt 265,669 lenses, the five radius groups, the
amplitude and chi^2 rules, D-ABS and D-SHAPE. Form B's graded values are read from LIP2's `lip2.json` (LIP2's KB
showed they reproduce LIP1 exactly); form B is not recomputed.

## 4. The veto in the mock

Mock galaxies: every record with observed stellar mass `obs_sm` >= 10^8.2. Lens candidates: centrals (`upid` = -1)
with 8.5 <= log obs_sm < 12.0. Line of sight: the box's z axis, periodic. Redshift-space coordinate s = z + v_z / (a H)
in comoving units, so a velocity difference is a H times the difference in s (Hubble flow plus peculiar motion).
- **V0 (primary):** a candidate is removed if any other mock galaxy with obs_sm above half the candidate's lies within
  1 physical Mpc projected and 1000 km/s. This mirrors `lip1.py` lines 88 to 95 without its completeness clause.
- **V1 (variant):** V0, and the catalogue's completeness clause: each mock galaxy with log obs_sm >= 10.2 (a stand-in
  for the survey's r < 19.5) is given a measured redshift with probability 0.794 (the catalogue's share), seed 20261220;
  a candidate with at least one such neighbour in the cylinder is removed if fewer than 80 % of them are measured.
  Random flags ignore that real incompleteness is patchy and tied to fibre collisions; V1 is a rough stand-in.
The kept fraction as a function of stellar mass is printed for V0 and V1 beside the real catalogue's.

## 5. From kept mock centrals to a predicted profile

1. **Mass scale.** Catalogue masses are mapped onto the mock's by number density of centrals: the offset that equalises
   the catalogue's density above each threshold 10.8 to 11.7 (LIP2's `lip2_abundance.json`, effective area, all
   redshifts) with the mock's central density above the shifted threshold; held at its end values outside that range.
2. **Halo masses.** For a lens of (mapped) stellar mass m: the kept mock centrals within +-0.05 dex of m (window widened
   in 0.05 steps to at most 0.25 dex until at least 100 are found). Their current virial masses are converted to M200c
   in the lane's halo convention with an NFW profile at the lane's concentration, and histogrammed on LIP2's mass grid.
3. **Profile.** LIP2's L3 machinery unchanged: stars as a point mass, NFW (Duffy et al. 2008) cut at R200c, each
   lens's own redshift rounded to 0.05, the host-contamination term exactly as in L3, and the harness's two-halo term
   with the Tinker et al. (2010) bias averaged over those halo masses.

| line | what it is |
|---|---|
| LM0 | mock centrals, no veto (the mock's own stellar-to-halo relation) |
| **LM (primary)** | veto V0 |
| LMv1 | veto V0 and V1 |
| LMn | LM without the two-halo term (isolated lenses have a weaker one; the truth lies between LM and LMn) |
| LMf | LM with the catalogue's masses at face value (no abundance mapping) |
| LMt | LM with the mock's true stellar masses `sm` for lenses and companions (mapping redone) |
| LMa, LMb | LM built from each half of the box (x below and above 125 Mpc/h): the mock's sampling error |

Known limits, stated now: one snapshot; halo profiles from masses, not from simulation particles; the two-halo term is
not measured in the mock; lens candidates are true centrals where the survey's are group-finder centrals (the share
of satellites among all mock galaxies passing V0 is printed); the mock's companions are complete at every mass where
the survey's fade near its magnitude limit at high redshift (this makes the mock veto slightly stronger, which lowers
the LCDM line); the mock's stellar masses are its own model's.

## 6. Readings and words

**(a) Each line's own word** by LIP1's rule (PASSES / FAILS / SPLIT ON LI'S ISOLATED PROFILE).

**(b) Head to head, per footing:** Dchi2 = chi^2(line) - chi^2(form B) on D-ABS (15 bins); >= +9 FORM B CLOSER,
<= -9 LCDM CLOSER, else NOT SEPARATED. D-SHAPE printed beside it with the same labels; it is not the word.

**(c) Lane word, per footing:**
- **LIP3-LCDM-MOCK-CLOSER**: LCDM CLOSER for LM.
- **LIP3-FORM-B-CLOSER-THAN-MOCK**: FORM B CLOSER for LM, for LMv1 and for LMn.
- **LIP3-NOT-SEPARATED**: anything else.
Tagged FRAGILE if LMf, LMt, LMa or LMb in LM's place would give a different word, or (for LIP3-LCDM-MOCK-CLOSER) if
LMv1 or LMn would. If a control fails: **NOT EVALUABLE**, would-be words printed. The registered like-for-like word
(PRX1 section 6 (c), A3) cannot move: form B's SPLIT maps to CANNOT BE DECIDED.

Printed whatever the word: data / model at 0.5-1.1 Mpc for every line beside form B's and LIP2's L3; each line's mean
log M200c; the single NFW closest to LM beside the data's (LIP2 found 12.52 for the data, 12.96 for L3).

## 7. Controls

| control | line |
|---|---|
| K1, K2, K3 | as LIP1 / LIP2 (hashes and covariances; cross shear; Li's redshift effect) |
| KM1 file | size is a multiple of 128 bytes; positions inside the box; centrals' density above log obs_sm 11.0 within a factor 2 of the catalogue's 2.57e-4 per Mpc^3; sha256 and size printed |
| KM2 veto, planted cases | on a toy box, eight planted pairs (inside and outside in projection; inside and outside in velocity; companion above and below half the mass; across the periodic boundary in x and along the line of sight) are each kept or removed as constructed |
| KM3 mass conversion | returns its input to 1e-6 when both definitions are the same; agrees with an independent bisection to 1e-4 at three masses |
| KM4 histogram path | fed 200,000 draws from LIP2's own posterior at log M* 10.8 and 11.3, the mock path reproduces LIP2's L2 lens profile to 2 % at every graded radius |
| KM5 veto, brute force | for 1,000 random candidates the tree-based V0 decision equals a direct search over every mock galaxy |

## 8. Mutations (separate outputs; exit 0 if the registered bite occurs)

| run | change | registered bite |
|---|---|---|
| M1 | Li's data replaced by the LM model | LM PASSES with every abs(A - 1) < 1e-9; LCDM CLOSER on both footings |
| M2 | the veto's mass test inverted (companions below half the lens's mass remove it) | KM2 fails; lane reads NOT EVALUABLE |
| M3 | mock halo masses multiplied by 3 | LM's data / model at 0.5-1.1 Mpc falls below 0.75 of its unmutated value |

If M1 does not bite because LM and form B cannot be told apart with this covariance, that is a finding.

## 9. Certificate and order

`LIP3.lean` on the printed numbers and word rules, with a false twin that fails. Order: this file alone; the script
before the mock is read by it; the mutations first (as LIP2's D1, so a fault shows before the graded run), then one
graded run; certificate; result.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing.
