PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA20 criteria: a cold parent that decays into the light fermion after nucleosynthesis (PA19's open case (a))

Written 2026-12-08 at about 04:10 UTC (clock read first: 04:07) and committed alone, before any code of this lane.
Opened under Carl's decision 2026-12-08b
(`closure_2026_12_08/OWNER_DECISION_2026-12-08b_CORE_AND_NO_PARTICLE_RULE_REMOVED.md`) and Carl's words on 2026-12-08,
relayed by the other session that carries the fail lanes: "take this clue and run with it too" and "swing it". The
separation of decision 2026-11-30 is kept. kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6
and P9 stay adopted. A pass would not be an adoption. **Changes no gate word. Adopts nothing.**

## 1. Question

PA19 read NO MOMENTUM DISTRIBUTION MEETS BUDGET AND RADIATION TOGETHER for a light fermion present when the 0.3 line
is read, and left open case (a): fermions made after nucleosynthesis by the decay of a cold parent.

**If a cold parent P decays into the fermion, P -> f + f, is there a range of parent masses for which the
daughters fill the X-COP clusters and the radiation count stays at or under 0.3 at every epoch, and what do the
daughters then do to the rows the fermion already had (cold enough early, free streaming, non-detection)?**

## 2. Inputs (read-only; nothing re-run)

- `PA19_radiation_floor_any_momentum_distribution/pa19_stage2.json` (sha256 50994ed9f78fe96c...) and `pa19.py`
  (abb4552ab9ce42a4...): per footing the window top, the need, the floor Delta N_floor (median and per cluster), the
  needed number density and the top momentum today (row I5); the SI functions are imported, not copied.
- `PA18_light_fermion_regrade_measured_ellipticals/pa18_stage2.json` (916114cafe5c9543...): the window's bottom edge
  and PA18's W3 / W4 cells.
- `PA5_pauli_limited_fermion_medium/pa5.py` (aef1013573159e31...) and `pa2_lib.py` (2f4bca268adf2ed4...): PA5's P6
  rule, copied as two formula lines and checked verbatim against the pinned sources: the comoving Jeans length
  `lamJ` with its line 0.42 / h = 0.646 Mpc at z = 10 and 1089, and the free-streaming formula `lam_fs`.
- `closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md`, row H7 as printed ("dust-like to lambda_hm <=
  0.42 Mpc/h through z 2-3 (c_s <= 6-13 km/s)"); its hash is pinned by the script.
- PA5's line Delta N_eff <= 0.3. PA5 read it at nucleosynthesis. This lane reads it three ways (section 4, D1).

Known to the author before this file: every PA19 and PA18 number above, and a by-hand value of this lane's answer
(section 7). No file is fetched. No published limit is quoted.

## 3. The class and the derivation that is graded

**Particles.** The daughter is PA5's fermion: mass m, g states. The parent P is a boson with no coupling except to
the fermion, mass m_P > 2 m, cold (at rest) from before nucleosynthesis. Each decay gives two fermions with momentum
p0 = (c / 2) sqrt(m_P^2 - 4 m^2). Write **x0 = p0 / (m c)**, so m_P = 2 m sqrt(1 + x0^2). The parent's number is half
the number of fermions the clusters need (PA19's budget step): the abundance is chosen, not derived.

**The Pauli principle throttles the decay.** Daughters are born on one shell of momentum p0. A state on the shell
can be filled only up to a saturation occupancy f_s. Once the shell is full, decays proceed only as fast as the
expansion redshifts filled states off the shell. Write Q = g f_s.

- f_s = 1/2 when the parent is in a cold, high-occupancy state (production and its reverse balance at occupancy
  1/2). This is the **primary case, with g = 2: Q = 1**, PA5's frozen ceiling and PA18's window unchanged.
- f_s = 1 when the reverse process is negligible (information: Q = 2; and g = 4: Q = 2 and 4). Mass thresholds move
  as Q^(-1/4) and PA19's floor does not depend on Q, so only masses and number densities change.

**Throttled limit (decay rate much faster than the expansion).** Per comoving volume the number of daughters made
by scale factor a is Q (4 pi / 3) p0^3 a^3 / (2 pi hbar)^3: a sea of uniform occupancy f_s whose top momentum stays
at p0 while the parent lasts. The parent is exhausted at
**1 + z_f = x0 (1 + z_F)**, 1 + z_F = m c / p_F0 (PA19's row I5: 24,920 canonical / 24,675 alt),
and what is left is exactly PA19's filled sea at the needed number. With s = (1 + z_f) / (1 + z):
parent fraction left y = 1 - s^3 (s <= 1), 0 after.

**Radiation count at any epoch, in units of one thermal species.** Two measures, both in units of PA19's floor:

- pressure measure (3 P over one species' energy density): D_P / floor = s^4 R(x0) for s <= 1, R(x0 / s) after, with
  R(x) = (4 / x^4) Int_0^x u^4 / sqrt(1 + u^2) du (R -> 1 for x large, -> 4 x / 5 for x small);
- energy measure (all dark-sector energy above a cold component of the final rest mass):
  D_E / floor = (4 s / (3 x0)) [ sqrt(1 + x0^2) (1 - s^3) + s^3 e(x0) - 1 ] for s <= 1, (4 s / (3 x0)) [ e(x0 / s) - 1 ]
  after, with e(x) = (3 / x^3) Int_0^x u^2 sqrt(1 + u^2) du.

**Graded count: D_max(x0) = Delta N_floor times the largest value either measure takes at any epoch.** x_max is the
largest x0 with D_max <= 0.3. The window in parent mass is 2 m < m_P <= 2 m sqrt(1 + x_max^2); its **width** is
w = sqrt(1 + x_max^2) - 1.

**Finite decay rate.** With G = Gamma / H(z_f) and h(s) = H / H(z_f) (radiation from T_cmb 2.7255 K with 3.044
neutrino species, matter omega_d 0.1196 (1 + 1 / 5.41)): dy/ds = -3 s^2 F(G y / (3 h s^3)), F(u) = 1 - exp(-u)
(primary) or u / (1 + u) (one-way). Daughters born at s' carry occupancy f_s F and momentum p0 s' / s at epoch s; the
two measures generalise by the same integrals. G -> infinity is the throttled limit.

## 4. Words (per footing)

- **D1, radiation, strictest reading (the count at every epoch), throttled limit, median need at the window's top**
  (PA19's F1 rule): **A DECAY WINDOW EXISTS ON RADIATION (2 m < m_P <= c m, width w)** if w >= 0.01;
  **A DECAY WINDOW EXISTS ONLY BY TUNING (width w)** if w < 0.01. The count goes to zero with x0, so a window of some
  width always exists on this row; what is graded is its width against the 1 % line. That line was chosen knowing
  the by-hand widths (section 7), which sit far from it on both sides.
- **D1b, per cluster:** the width common to the seven X-COP clusters (the least of their own widths). ROBUST ACROSS
  CLUSTERS if it is >= 0.01 on both footings, else FRAGILE (k of 7).
- **D1c, information:** the count as PA5 read the line (at nucleosynthesis, 1 + z from 1e8 to 1e10) and the largest
  x0 that reading allows; the count at 1 + z = 1090, 3400, 1e4, 2.5e4, 8.4e4 for x0 = 0.1, 0.5, x_max, 3, 10, 100; the
  window at PA18's bottom edge m_low; Q = 2 and 4.
- **D2, information: how fast the parent must decay.** For G = 0.1, 0.3, 1, 3, 10, 30, 100, 1000: x_max(G), the
  fraction of daughters born at occupancy >= 0.9 f_s, and the parent fraction left at 1 + z = 1090, 21 and 1. The
  least G at which 90 % of daughters are born at occupancy >= 0.9 f_s, and the free lifetime that is at x0 = 0.5 and
  at x_max. PA5's ceiling rule reads the largest occupancy, which is f_s for every G; the 90 % figure is printed
  because a stricter reading would ask how much of the population sits near it.
- **D3, the parent.** Throttled limit: parent fraction left at 1 + z = 21 and today, and the x0 below which parent
  halos would still exist at 1 + z = 21 (PA7 / PA14 rows would then apply; not graded here). **PARENT GONE BEFORE
  GALAXIES (for x0 >= value)**. Information: birth speed of the daughters, the share of the parent's rest energy
  that ends as motion and redshifts away (1 - 2 m / m_P), and the share of the dark sector's energy that is not rest
  mass at 1 + z = 3400 and 1090.
- **D4, cold enough early** (PA18's W3 cell, PA5's P6 rule unchanged): the daughters' one-dimensional speed
  sigma = c sqrt(<beta^2> / 3) over the sea at z = 10 and 1089, PA2's `lamJ` against 0.646 Mpc. The daughters are
  need / 5.41 of the cold amount, less than the whole, so by PA18's rule the cell reads **NOT EVALUABLE (mixed early
  universe; as if whole: PASSES or FAILS BY ratio)**. Beside it, **the corner where the parent is still cold at
  recombination**: x_c is the x0 at which 90 % of the parent is undecayed at 1 + z = 1090, w_c = sqrt(1 + x_c^2) - 1;
  **COLD AT RECOMBINATION ONLY BY TUNING (width w_c)** if w_c < 0.01, else COLD AT RECOMBINATION WITHOUT TUNING.
- **D5, free streaming and the forest** (SLR1 H7 as printed). Speeds: top speed today, sigma today and at z = 2,
  2.5, 3. Lengths: PA5's `lam_fs` at the sea's mean momentum (xi_eff = sea mean momentum / thermal mean momentum) at
  z = 2.5, 3, 10, 1089, against 0.42 Mpc/h.
  - **AS THE STRUCTURE CARRIER:** PASSES if sigma(z = 3) <= 6 km/s; **FAILS BY (sigma(2) / 13 to sigma(3) / 6)** if
    sigma(z = 2) > 13 km/s; otherwise INSIDE H7'S OWN RANGE.
  - **AS A CLUSTER-ONLY SHARE: NOT EVALUABLE.** The daughters are need / 5.41 of the cold amount and smooth below
    their free-streaming length; something else has to carry the structure with the remaining share. No grader on
    the record reads the forest for a mixed cold component (PA18's W4 (d) read the same). The share, the speeds, the
    lengths and the free-streaming mass are printed for whoever grades it.
- **D6, non-detection** (PA18's W4 format): (a) radiation: D1; (b) dwarf spheroidals: PA5's row, the same fermion
  and ceiling at Q = 1, read from PA18, not re-run; (c) laboratory: the fermion as in PA18 (only through mixing with
  neutrinos; at zero mixing none applies), and the parent is gone (D3) and needs no coupling except to the fermion:
  stated reasons, not computed numbers; (d) hot share of matter in structure: D5. **REASON STATED; (a) AND (b)
  CLEAR** if D1 reads a window without tuning; else FAILS AT (a).
- **D7, information** (the other session's row on late growth, SLR1 H7 / H9): the x0 and mass width for which the
  decay is still running at 1 + z <= 3.5. No map from the decayed fraction to SLR1's edge in R_fold units is built
  here: NOT MAPPED.
- **The lane's first line.** D1 with D1b per footing. Then: **A CANDIDATE ON THE ROWS GRADED HERE** only if D1 reads a
  window without tuning, D4 reads PASSES as an evaluable cell and D6 reads REASON STATED. If D1 reads a window and D4
  is NOT EVALUABLE: **RADIATION STOP LIFTED BY A DECAYING COLD PARENT; NOT A CANDIDATE (cold enough early NOT
  EVALUABLE; as if whole ...)**. The budget cell is not a grade here: the parent's abundance is chosen to meet it,
  printed as BUDGET SET BY THE PARENT'S ABUNDANCE (CHOSEN).

## 5. Controls (stage 1; all must pass before stage 2, else NOT READY and no word)

- **K0:** the four pins match; PA19's floor, needed number, top momentum and 1 + z_F are reproduced from PA19's own
  functions to 1e-9 on both footings; PA5's and PA2's formula lines and SLR1's H7 line are found verbatim.
- **K1:** R and e by quadrature equal their closed forms to 1e-9 at x = 1e-3, 0.1, 0.5, 1, 3, 30; R(1e-4) / (4e-4 / 5)
  and R(1e4) within 1e-6 of 1; R rises with x on a grid of 2,000 points.
- **K2 (the kinetics):** the integrated equation at G = 1e6 gives y = 1 - s^3 and the largest pressure measure
  R(x0) to 1e-3 at x0 = 0.3, 1, 3; at every G in the D2 list the daughters made sum to the parents lost to 1e-6 and
  no occupancy exceeds f_s; at G = 1e-3 in a radiation-only background the late decay follows exp(-G s^2 / 2) to 1 %.
- **K3 (what is left is PA19's sea):** at the end of the throttled decay the number equals PA19's needed number and
  the top momentum equals p0 at z_f, to 1e-9, at unit and at random x0; for x0 = 1e3 the largest count is within
  1e-5 of PA19's floor (a heavy parent hands the problem back to PA19).
- **K4 (twins, unit floor 0.43):** a planted heavy parent x0 = 10 reads above 0.3; a planted light one x0 = 0.1 reads
  under 0.3 with width sqrt(1.01) - 1 inside the window.
- **MUTATE:** daughters counted as radiation whatever their speed (beta = 1 in both measures). The x0 = 0.1 twin must
  fail and the stage must read NOT READY. Outputs under separate names.
- No D1 to D7 number at the real floors is printed in stage 1. One thread, niced, under 1 GB.

## 6. Stages and certificate

Stage 1 (controls) is committed before stage 2. Stage 2 runs once and refuses to run again. `PA20.lean`: on
integers rounded against the claim, the count at x0 = 1 is under 0.3 at the median need on both footings, the count
at the common width's edge is under 0.3 for all seven clusters on both footings, w_c is under the 1 % line, and
sigma(z = 2) is over 13 km/s; a planted-false twin must fail to compile. The Lean file certifies the arithmetic on
computed values, not the integrals.

## 7. By-hand expectation (may be wrong)

R(1) = 0.615, R(1.3) = 0.708, R(0.5) = 0.369. Median need: x_max about 1.26 / 1.45, so the parent may weigh up to
about 3.2 m / 3.5 m (width about 0.6 / 0.75): **A DECAY WINDOW EXISTS ON RADIATION** on both footings, the pressure
measure binding. All seven clusters (A644's floor 0.78 binds): x about 0.5, width about 0.12: ROBUST. At
nucleosynthesis the count is zero to many places for any parent lighter than a few thousand m. The decay then ends
at 1 + z_f = x0 times 2.5e4, before recombination unless x0 < 0.044. D4: sigma about 5,900 km/s at z = 1089, as if
whole FAILS BY about 40 (colder than PA18's thermal 67 to 175, still far over); the cold-at-recombination corner
needs x0 <= 0.02, width about 2e-4: ONLY BY TUNING. D5: top speed today about 12 km/s, sigma about 16 to 22 km/s at
z = 2 to 3 against 6 to 13: AS THE STRUCTURE CARRIER FAILS BY about 1.2 to 3.6, free-streaming length about 2 Mpc at
z = 3 against 0.62; the cluster-only share (0.67 / 0.62 of the cold amount) NOT EVALUABLE. First line expected:
RADIATION STOP LIFTED BY A DECAYING COLD PARENT; NOT A CANDIDATE.

## 8. Limits stated before the result

- Not blind: the answer follows from PA19's floor and a closed-form function, worked by hand before this file. The
  lane certifies it and its reach.
- A window statement, not a particle: the parent's mass, abundance and decay rate are chosen; nothing here is
  derived, and no candidate is named. It costs a second particle beyond the fermion.
- The kinetics is homogeneous, thin-shell and two-body. A parent that is warm, a three-body decay, or a decay into
  the fermion plus another light particle are other classes. The parent's state enters only through f_s.
- "At every epoch" is the strictest reading of one number. The microwave background's response to a count that
  rises and falls below 0.3 is not computed (no Boltzmann code here).
- Clusters holding at most the cosmic share, halos filled to the ceiling, sigma = V_c / sqrt(2): PA5's class, as
  in PA19.
- G11a and G13a are not graded here. G10c and G2 are not moved by a dark component. A daughter that is hot does not
  supply a component that is cold early; D4 and D5 say by how much.
