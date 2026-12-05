B2, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-12-05). Nothing here is the framework's theory.

# UQ1 frozen criteria: can one clock-quantum mass satisfy the Solar System and the published small-scale bounds?

Frozen 2026-12-05 under the owner's "Lift it for B2". Committed alone, before any UQ1 script. kappa = 1/2 and 5.41
FITTED. Footings canonical (9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Adopts nothing. No line here says the
data confirm, support or rule out a theory.

## The question

B2 (NIS1) makes form B's screening length the de Broglie length of a clock quantum of mass m, keyed on each system's
internal velocity v. The record's own bounds give a mass window from above and below:
- Solar System (L* large at the planets): an upper bound on m;
- outer globulars: also an upper bound on m;
- dwarfs (L* not above about 90 pc): a lower bound on m.

The published bounds on an ultralight boson (forest, dwarf heating, satellite counts, lensing) are lower bounds on m.
UQ1 asks whether one mass satisfies both sets.

## Inputs (fixed now)

**Record bounds** (as NIS1):
- Planets, L* >= 24 pc x sqrt(r), where r is C6's hedgehog fraction of each bound at 24 pc (Mars 0.173, Saturn 0.035,
  Earth 0.028). This gives 9.98, 4.49 and 4.02 pc, at orbital speeds of 24.1, 9.69 and 29.8 km/s.
- Pal 4 (0.88 km/s) and Pal 14 (0.71 km/s): L* >= the footing's floor, 21.68 / 22.85 pc.
- Dwarfs: L* <= 90 pc at 20 and 60 km/s.

**Three length conventions** (the published usage differs by 2 pi and 2):
- C-hbar: L* = hbar / (m v), NIS1's frozen form.
- C-h: L* = h / (m v), the full de Broglie wavelength (Hui et al. 2017, Eq. 18).
- C-gran: L* = pi hbar / (m v), the granule size, about lambda_dB / 2 (Hui et al. 2017).

**Published lower bounds on m c^2**, each read from its own paper by an Opus look-up on 2026-12-05. The superradiance
and Sgr A* bounds were not verified from their primary source and are not used.

| id | probe | bound | assumption |
|---|---|---|---|
| P1 | Lyman-alpha, Rogers & Peiris 2021 (arXiv:2007.12705) | > 2e-20 eV, 95 % | all of dark matter |
| P2 | Lyman-alpha, Irsic et al. 2017 (arXiv:1703.04683), conservative | > 2.0e-21 eV, 2 sigma | all of dark matter |
| P3 | dwarf heating, Dalal & Kravtsov 2022 (arXiv:2203.05750) | > 3e-19 eV, 99 % | heating model; dark-matter fraction not stated in the abstract |
| P4 | MW satellites, Nadler et al. 2021 (arXiv:2008.00022) | > 2.9e-21 eV, 95 % | all of dark matter |
| P5 | strong lensing, Powell et al. 2023 (arXiv:2302.10941) | rules out <= 4.4e-21 eV (scalar) | stated robust across dark-matter fractions |

## Grading

Per footing and per convention, the record window is [m_lo, m_hi] (NIS1's B2 rule).

**Reading 1, the clock quantum carries the cold component.** This is form B's own rule: the clock's charge is the cold
component (rules 2-3), so the quantum is all of the "dark matter" the probes assume. Bounds P1-P5 apply.
- EXCLUDED if m_hi is below the strongest bound (the largest of P1-P5).
- ALLOWED otherwise, printed with the surviving sub-range.

**Reading 2, the clock quantum is a small fraction.** Only bounds that hold whatever the fraction apply, which is P5
alone. P1-P4 assume all of dark matter, and Liu et al. 2026 (arXiv:2606.06969) report no Lyman-alpha limit on the
fraction for m >~ 1e-20 eV. The same EXCLUDED / ALLOWED rule is used with P5 alone. This reading is information: it
departs from form B's rule that the clock carries the cold component, and it says nothing about what would then carry
it.

**Lane word, per footing:**
- **B2 EXCLUDED AS THE COLD COMPONENT** if Reading 1 is EXCLUDED under all three conventions.
- Otherwise **B2 SURVIVES (convention list)**.

Reading 2 is printed beside the word, never instead of it.

## Predictions (information, never a word)

L* and L* / size for each system class under each convention, at the record window's two ends:
- wide binaries (v 0.3-1 km/s, s 0.01-0.15 pc);
- ultra-faint dwarfs (3 km/s, r_h 30 pc);
- classical dwarfs (10 km/s, 300 pc);
- outer globulars (0.8 km/s, 20 pc);
- LITTLE THINGS dwarfs (30 km/s, 1 kpc);
- SPARC spirals (150 km/s, 10 kpc).

## Gates

- K1: under C-hbar the window equals NIS1's printed window ([1.065e-21, 7.971e-21] eV) to 0.1 %.
- K2: C-h and C-gran windows equal the C-hbar window times 2 pi and times pi, to 1e-12.
- MUTATE (separate output): P1-P5 multiplied by 1e-3. Reading 1 must then read ALLOWED under all three conventions.
  If it does not, the comparison does not bite and the lane fails.

## Review and what this does not do

There is no pre-run review: the lane is arithmetic on frozen numbers. An independent review may be run after the run,
and it would be labelled POST HOC. UQ1 does not build a field theory of the clock quantum, does not test whether its
granules produce v3s's grad-div stiffness, and does not adopt anything.
