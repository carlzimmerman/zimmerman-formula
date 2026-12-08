PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA18 criteria: the law plus a light Pauli-limited fermion, re-graded with the ellipticals' measured stellar masses

Written 2026-12-08 at about 02:51 UTC (clock read first) and committed alone, before any code or number of this
lane. Opened under owner decision 2026-12-08b
(`closure_2026_12_08/OWNER_DECISION_2026-12-08b_CORE_AND_NO_PARTICLE_RULE_REMOVED.md`): "okay remove the no particle
rule and let me know what passes all gates please thank you.. we got this! but it better have a dang good reason for
not being detected yet". The separation of decision 2026-11-30 is kept (that file's item 4). kappa = 1/2 and 5.41
FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted. A pass would not be an adoption.
**Changes no gate word. Adopts nothing.**

## 1. Question

PA5 graded the law plus a light fermion dark medium limited only by the Pauli ceiling and read GALAXIES AND CLUSTERS
PULL APART, by a factor 1.20 / 1.11 in mass. The lower edge came from one gate, the X-ray ellipticals (10.5 / 9.49 eV),
on Kroupa stellar masses. Since then EIM1 has re-read those seven galaxies with measured stellar mass functions.

1. With the ellipticals' measured stellar masses, does one fermion mass serve galaxies and hot systems?
2. If so, is there enough of the fermion in the universe to fill the clusters, at a temperature the radiation limit
   allows?
3. Does it state a reason for not being detected that the bounds allow?

**The positive word "PASSES EVERY ROW" cannot be reached in this lane, and that is stated before any number:** the
lensing shape around isolated galaxies (G11a) and the outer cluster shear (G13a) have no grader for a fermion medium
here, and a dark component only adds pull, so the gas-rich discs below the law (G10c) and the wide binaries against
the planets (G2) are not moved by it.

## 2. Inputs

- **PA5 as it stands**, imported read-only (`particle_path_a/PA5_pauli_limited_fermion_medium/pa5.py`, `pa2_lib.py`):
  the ceiling P0, the dispersion, P1 galaxies and dwarf spheroidals, P2 X-COP, the groups, the graded grid (91 masses,
  3 to 30 eV), the primary choice (profile U, reading (i)), the halves, P5, P6 and P7, every tolerance.
- **One substitution.** The elliptical hosts' baryon mass M_b(r) is EIM1's stellar mass, stars only, through EIM1's
  own `Mstar_factory` (`closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade/eim1.py`, inputs
  `eim1_inputs.csv`), in two rows never pooled: **G** (the measured central value galaxy-wide) and **C** (the measured
  gradient). Three of the seven have no measured value and keep alpha = 1 (EIM1's departure 1). **K** = PA5's own
  Kroupa masses, the control. EIM1's "gas as read" rows are not used: EIM2 found those gas masses 7 to 28 times too
  large.

Known to the author: PA5's printed thresholds (SPARC 8.79 / 8.56 eV; X-COP about 4.5; groups about 3.6 / 3.3;
ellipticals 10.5 / 9.49; abundance mass 11.25 eV, Delta N_eff 1) and EIM1's printed stars-only offsets with no
fermion (G +0.084 / +0.065, C +0.142 / +0.122; +0.18 to +0.29 at 8 R_e). Not known: any PA5 number with EIM1's masses.

## 3. Words (per footing and elliptical row)

- **W1, one mass.** PA5's P4 rule unchanged, with m_low,EL from the row's masses: **A WINDOW EXISTS [m_low, m_high]**
  / **GALAXIES AND CLUSTERS PULL APART (factor)** / PA5's other words as its rule gives them. Held-out halves by
  PA5's rule. Row K must return PA5's word.
- **W2, the budget.** Evaluated only where W1 reads A WINDOW EXISTS, at m = m_high (the most room the ceiling gives)
  and at m_low. Need: for each X-COP cluster, R = M_f / M_b at its outermost data point in the profile P2 builds.
  Supply per baryon mass for one thermal species at temperature ratio xi: S(m, xi) = 5.41 m / m_abund(xi), with
  PA5's `m_abund`. At xi = 1 and at xi_N = 0.3^(1/4) (the warmest that meets Delta N_eff <= 0.3 for g_f = 2):
  **BUDGET SUPPLIES** if the median R over the clusters is at most S; **BUDGET SHORT (factor median R / S)**
  otherwise. The range of R is printed. A cluster is taken to hold at most the cosmic share of a species that does
  not cool; that is an assumption and is stated in the result.
- **W3, early universe.** PA5's P5 and P6 words unchanged at the window's edges (abundance mass inside or outside the
  window; radiation limit met or exceeded; cold enough early PASSES or FAILS BY). If the fermion is less than the
  whole cold amount, the rest is form B's cold field; the record has no grader for a mixed early universe, and that
  cell reads **NOT EVALUABLE**.
- **W4, non-detection** (the row proposed in decision 2026-12-08b, item 2). The candidate is a fermion with no
  electromagnetic or strong interaction. Its channels, each read against a number: (a) radiation at nucleosynthesis
  and recombination: Delta N_eff of W3; (b) phase space in dwarf spheroidals: PA5's dwarf row; (c) laboratory
  searches act only through mixing with neutrinos: at zero mixing none applies, and that is the stated reason, not a
  computed number; (d) a hot share of the matter in structure: no framework-native grader, **NOT EVALUABLE**, with the
  published LCDM-processed bound printed beside it as information and not used. Word: **REASON STATED; (a) and (b)
  CLEAR** / **FAILS AT (a)** / **FAILS AT (b)**, with (c) and (d) as flagged.
- **The lane's first line:** W1 per footing and row, then W2, W3, W4 for row G and row C. A combination (m, xi) that
  reads A WINDOW EXISTS, BUDGET SUPPLIES, radiation limit met and cold enough early is named **A CANDIDATE ON THE ROWS
  GRADED HERE**, never more; if none exists the line says which row stops it.

## 4. Controls (all must pass before stage 2; else NOT READY and no word)

- **K1:** row K reproduces PA5's printed thresholds and word on both footings (same grid values).
- **K2:** with no fermion (capacity zero), the elliptical gate's mean on rows G and C reproduces EIM1's printed
  stars-only offsets within 0.002 dex on both footings, and on row K gives PA5's +0.210 / +0.189.
- **K3:** PA5's own checks C1 to C3 and its twins pass unchanged through this lane's import.
- **MUTATE:** rows G and C fed Kroupa masses while labelled measured. K2 must fail.

## 5. Order

Criteria (this file) alone. Then the script and stage 1 (controls; no threshold with measured masses is printed).
Then stage 2 once. Then a Lean certificate with a planted-false twin, RESULT.md, push.

## 6. By-hand expectation (may be wrong)

With no fermion rows G and C already sit inside the elliptical gate's 0.15 (row C by 0.008 on canonical), and PA5's
construction only ever adds needed mass, so the ellipticals set no lower edge. W1 should read A WINDOW EXISTS, about
4.5 to 8.8 eV. W2: at the window's top one thermal species at xi = 1 is 78 % of the cold amount, 4.2 per baryon; at
xi_N it is 1.7 per baryon. The clusters need roughly 2 to 3 per baryon, so BUDGET SUPPLIES at xi = 1 and BUDGET SHORT
at xi_N. W3: at xi = 1 the radiation limit is exceeded by 3.3. So no (m, xi) is expected to pass W2 and W3 together,
and the stop is the early universe, not the galaxies.

## 7. Limits stated before the result

- Only four of the seven ellipticals have a measured stellar mass function. The excess at 8 R_e remains with any of
  the rows; PA5's gate is a mean over 2, 4 and 8 R_e and does not see that.
- PA5's best-profile construction gives each hot system one free shell mass per data point up to the ceiling. It fits
  far more easily than a fixed layout, as PA5 said.
- W2 is a counting argument on one thermal species. Non-thermal production, a chemical potential or more species
  change it (PA5's P5 identity says how); none is graded here.
- Not blind in the strict sense: PA5's and EIM1's numbers were known.
