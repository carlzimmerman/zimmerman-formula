# One scorecard, seven theories: where a cosmic-acceleration law stands on seventeen pre-registered tests

**DRAFT. Build only; nothing is published.** Publishing is Carl's decision. Written 2026-12-09 after his "Yes, draft
it". Text only, for now. The LaTeX build, fact macros and audit (the CLN1 / HIP1 pattern) come once the content is
agreed.

Every number below is copied from a pushed lane RESULT, and each is cited by lane and commit. Nothing here is
adopted, and no gate word changes. kappa = 1/2 and the charge share 5.41 are FITTED. The two a0 footings
(canonical 9.3603e-11, alt 1.1312e-10 m/s^2) are graded separately and never pooled.

---

## Abstract (draft)

We grade a modified-gravity framework ("form B") on a fixed battery of seventeen tests. The framework uses the
interpolation nu = 1/2 + sqrt(1/4 + 1/y), with a0 = cH0/5.79 tied to the expansion rate, a preferred-frame (khronon)
carrier, and a cold dark-energy component carrying 5.41 times the baryon density. We put six rival theories through
the same tests, with the same data and the same graders: LCDM, self-interacting dark matter, superfluid dark matter,
MOG/STVG, and emergent gravity.

On the tests as written, no rival passes more than form B. The same holds on a neutral subset that drops the four
tests phrased in form B's own language:
- form B: 10 pass / 5 fail / 2 undecided;
- its best variant found so far: 11 / 4 / 2;
- LCDM: 7 / 5 / 1, with 4 not graded.

One test fails for every theory graded: the rotation of 105 gas-rich ultra-diffuse galaxies. That points to the
data or the galaxies rather than to any one law.

We also report seven mechanisms built to close form B's remaining failures. Each failed or tied for a stated reason:
- a motion-dependent screen;
- a satellite-clock criterion;
- a 5 GeV charge quantum;
- an action for emergent gravity's mass-slope term;
- joint phi + psi lensing sectors;
- a finite-response medium;
- a varying law.

---

## 1. The scorecard

Source: RVL1, origin 351d9815c5 (criteria 223766d586, committed alone first). Lensing is computed from each
theory's own phi + psi only.

The **letter** tally covers all 17 rows: pass / fail / not decided / not graded / no prediction. The **neutral**
tally covers 13 rows: it drops G0b, G2, G15 and G7, the rows written in form B's own terms.

| theory | letter | neutral |
|---|---|---|
| form B (record) | 10 / 5 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 |
| form B + field-switched body screen (MUT1; verification running) | 11 / 4 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 |
| LCDM | 7 / 5 / 1 / 4 / 0 | 7 / 3 / 0 / 3 / 0 |
| SIDM (sigma/m = 3 cm^2/g) | 7 / 4 / 1 / 5 / 0 | 7 / 2 / 0 / 4 / 0 |
| MOG / STVG | 6 / 4 / 1 / 5 / 1 | 5 / 3 / 0 / 4 / 1 |
| superfluid DM (published law) | 3 / 3 / 0 / 5 / 6 | 3 / 2 / 0 / 4 / 4 |
| emergent gravity (lensing assumed) | 2 / 3 / 0 / 2 / 10 | 1 / 2 / 0 / 2 / 8 |

**Fair caveats, stated in the note:**
- The rivals carry many not-graded and no-prediction rows. "Does not beat" is not "loses on every row".
- LCDM, SIDM, MOG and emergent gravity all pass G13a, the outer cluster shear, which form B fails. LCDM's pass is
  fragile to a 20 % hydrostatic bias.
- The battery under-weights LCDM's strongest ground: the full CMB spectrum, BAO, and cluster counts.
- The 11/4/2 variant has 8 fitted constants against form B's 3, and its planted-member control failed in the smoke
  run. Its verification has not finished.

## 2. The test every theory fails: gas-rich ultra-diffuse galaxies (G10c)

The 105 galaxies sit below the law's prediction:
- raw ALFALFA spectra: median Delta -0.507 / -0.545 (RAW10);
- FRIDA: -0.35 / -0.38;
- AGC 114905: -0.84 / -0.88 from its resolved VLA C+D cube (RAW_CUBE), and -0.70 / -0.74 under a full 3-D forward
  model (RHC1, one galaxy).

LCDM on the same rows reads -0.46 to -0.56 (LAW2). With one stellar-mass recipe, AGC 114905 rotates slower than its
baryons alone would allow under Newton.

What does not explain the deficit:
- **No law-visible variable separates these galaxies from SPARC at the measured radius** (LAW1, LAW2).
- **Orientation explains only part of it:** about 0.1-0.3 dex (ORI1).
- **A finite-response medium does not close it** (AGE1, origin c7e749ca52).
- **Neither does a mass-slope term:** it makes the deficit worse (EGA1, origin 2ebee95c6c).

*Pending, and to be added before any publication:* RHC1 is re-measuring 11 resolved HI cubes (Gault et al. 2021)
with one 3-D model.

## 3. Mechanisms tried against the remaining failures (all 2026-12-09; criteria frozen and committed first in each lane)

| lane | idea | word | why |
|---|---|---|---|
| KMS1 (0275417d9a) | the phantom relaxes along the carrier's clock, so bodies moving through a host's clock lose their boost | TIES form B under both DR4 outcomes; drops the 25 pc screen length | explains a Newtonian DR4 without breaking isolated dwarfs |
| KSD1 (6f8bc1bbfc) | do Milky Way satellites keep their own clock? | SATELLITES LOSE IT | the motion screen makes the classical dSphs about 1.2 dex too Newtonian |
| CHQ1 (4f1aae5faa) | the charge's quantum X, one per baryon, so m_X = 5.41 m_p | NO | 0 of 206 forced members land on the mass (null expects 0.05); a 5 GeV boson clumps into halos and breaks G10a |
| EGA1 (2ebee95c6c) | an action for emergent gravity's mass-slope term, with a0 = cH0/5.79 | NO | with metric coupling the response must be symmetric, and the term is not (11-12 % asymmetric). Alone it passes G13a but fails SPARC (rms 0.079 against a 0.066 line) |
| JLS1 (c34b1c8bfb) | one action, phi + psi, galaxy and cluster shear together | no candidate closes G11a; one closes G13a only by breaking CMB lensing by more than 10 sigma | G11a misses in opposite directions at 0.5-1.1 and 1.3-2.7 Mpc |
| MUT2 erratum (1e78b453d8) | a conformal fifth force for cluster lensing | withdrawn | a conformal coupling cancels from phi + psi |
| AGE1 (c7e749ca52) | one response time explains both G10c and G2 | NO | needs gas that arrived 0.13 Gyr ago, about 8x younger than the stellar colours |

## 4. What is left open

- **G11a, galaxy-galaxy lensing.** Form B's bare law on isolated lenses scores chi2 113.7 / 126.8. That is better
  than every theory graded, including the record's own form B column (199). The gap comes from the cold-share
  layout and the neighbour treatment (EGA1). GLX1 is running.
- **G13a, the outer cluster shear.** It needs about +25 % lensing at 1-3 Mpc. No healthy, metric-coupled mechanism
  has given it without breaking SPARC or the CMB.
- **G0b, the share 5.41.** Every known class for deriving it is closed: attractor, topological, forced-constant and
  quantum-mass.
- **G2, wide binaries.** Decided by per-object Gaia DR4. A motion screen covers the Newtonian outcome only if the
  satellite problem is solved.

## 5. Method (for the note's appendix)

- Criteria are frozen and committed alone before any code or number.
- Planted controls, null populations and a false-twin Lean certificate in every lane.
- Raw data never committed; no network beyond official archives on recorded GO.
- Footings never pooled.

---

### To do before a build
- Add RHC1's 11-cube result and GLX1's G11a result. Either may change sections 2 and 4.
- Add MUT1's verification. If its K1 still fails, the 11/4/2 row stays "unverified".
- Carl decides the title, the scope, and whether to publish.
