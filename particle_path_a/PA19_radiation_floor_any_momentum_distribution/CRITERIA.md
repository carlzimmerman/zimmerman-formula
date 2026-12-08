PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA19 criteria: the least radiation any light fermion can carry while filling the clusters (cold-packed case)

Written 2026-12-08 at about 03:15 UTC (clock read first: 03:13) and committed alone, before any code of this lane.
Opened under Carl's decision 2026-12-08b
(`closure_2026_12_08/OWNER_DECISION_2026-12-08b_CORE_AND_NO_PARTICLE_RULE_REMOVED.md`) and Carl's words in the
coordinating chat on 2026-12-08, "yes cold-packed fermions sounds promising". The separation of decision 2026-11-30
is kept. kappa = 1/2 and 5.41 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted. A pass
would not be an adoption. **Changes no gate word. Adopts nothing.**

## 1. Question

PA18 read A WINDOW EXISTS for the law plus PA5's light fermion on the ellipticals' measured stellar masses, and no
candidate: one thermal species fills the X-COP clusters only when it is warm enough to count as a whole extra
neutrino species. PA18's limit 3 left open "non-thermal production, a chemical potential or more species".

**Over every momentum distribution the Pauli principle allows, what is the least radiation (Delta N_eff) a fermion
must carry to fill the clusters at the top of PA18's window, and is it under PA5's line of 0.3?**

The most favourable distribution is the cold-packed one (every state filled up to a top momentum, none above): at a
fixed number of particles and a fixed largest occupancy nothing has less energy.

## 2. Inputs (read-only; nothing re-run)

- `particle_path_a/PA18_light_fermion_regrade_measured_ellipticals/pa18_stage2.json`
  (sha256 916114cafe5c9543...): per footing m_high, the seven X-COP needs R = M_f / M_b at the outermost point, the
  median R, the supply S1 = S(m_high, xi = 1), and m_abund. Rows G and C carry the same W2 inputs (asserted).
- PA5's two formulas, copied and checked against its source text (`pa5.py`, sha256 aef1013573159e31...): the ceiling
  rho_max = g m^4 sigma^3 / (2 (2 pi)^(3/2) hbar^3) and the thermal number density n0 behind `m_abund`.
- PA5's line Delta N_eff <= 0.3, read as PA5 read it (the radiation count while relativistic, at nucleosynthesis).

Known to the author before this file: PA18's numbers (need 3.63 / 3.38 per baryon, supply 4.23 / 4.12, thermal
family needs 0.82 / 0.77), and a by-hand value of this lane's answer (section 6).

## 3. The class and the derivation that is graded

A fermion with g states and an early occupancy f(p), 0 <= f <= f_m <= 1. Write Q = g f_m.

1. **Ceiling tied to the occupancy** (PA5's P5 rule, "the fine-grained maximum scales by alpha"): rho_max scales as
   Q m^4. PA5's frozen ceiling is Q = 1 (g = 2, f_m = 1/2, a thermal relic). Every mass threshold then scales as
   Q^(-1/4) (PA5's printed rule), so the window's top is m_high Q^(-1/4). The need R does not depend on the mass
   (PA18's json: the same at both edges).
2. **Budget.** Supply per baryon mass is 5.41 (m / m_abund(1)) (n / n0), n0 = PA5's thermal number density (g = 2,
   neutrino temperature). Filling the clusters at the top needs n / n0 >= nu1 Q^(1/4), nu1 = R / S1.
3. **Floor.** At fixed n and Q the energy density while relativistic is least for the filled sea:
   rho_sea = (3/4) (6 pi^2)^(1/3) n^(4/3) Q^(-1/3) (hbar = c = 1). In units of one thermal species:
   **Delta N_floor = c0 nu1^(4/3), c0 = (3/4) (6 pi^2)^(1/3) (3 zeta(3) / (2 pi^2))^(4/3) * 120 / (7 pi^2)**,
   with Q cancelled. It holds for every g, every f_m and every shape; equality only for the filled sea.

## 4. Words (per footing)

- **F1, the floor at the window's top, median need** (PA18's W2 rule): **FLOOR EXCEEDS THE LIMIT (factor
  Delta N_floor / 0.3)** / **FLOOR WITHIN THE LIMIT (margin)**.
- **F2, per cluster:** how many of the seven X-COP clusters have their own floor above 0.3 (k of 7).
- **The lane's first line.** F1 EXCEEDS on both footings: **NO MOMENTUM DISTRIBUTION MEETS BUDGET AND RADIATION
  TOGETHER** (in the class of section 3), with ROBUST ACROSS CLUSTERS if F2 is 7 of 7 on both footings and FRAGILE
  (k of 7) otherwise. F1 WITHIN on a footing: **A COLD-PACKED RELIC IS NOT STOPPED BY RADIATION** on that footing,
  with the least degeneracy (mu / T in the family of row I1) that gets under 0.3. That would not be a candidate
  word: cold enough early stays NOT EVALUABLE and no production mechanism is graded.

Information rows, no word: I1 the thermal family with a chemical potential, Delta N needed against mu / T (0, 1, 2,
3, 5, 10, 20, 50, 200), with the ceiling tied to its own largest occupancy; I2 the floor if halos reach only a
fraction eta of the ceiling, Delta N_floor eta^(1/3), and the eta that gives 0.3; I3 the floor under PA5's printed
alternatives (sigma = V_c / sqrt(3): x 0.5443^(1/3); degenerate halo shape: x 5.9471^(1/3); g_f 4 and g_f 1:
unchanged) and at PA18's other printed top edges (i_D, ii_U, ii_D) where the json holds a window; I4 the floor at
m_low; I5 the particle number per photon the filled sea needs and the redshift above which the Pauli principle
alone makes it relativistic.

## 5. Controls (stage 1; all must pass before stage 2, else NOT READY and no word)

- **K1:** from this lane's own SI constants, m_abund(1) and S1 reproduce PA18's json to 1e-9 on both footings;
  nu1^(4/3) rounds to PA18's printed 0.82 / 0.77; rows G and C agree. PA5's two formula lines are found verbatim in
  `pa5.py` at the pinned hash.
- **K2:** the thermal integrals (3/2) zeta(3) and 7 pi^4 / 120 and the sea's closed forms by numerical quadrature
  to 1e-9; c0 from the quadratures equals its closed form to 1e-9.
- **K3 (the floor is a floor):** 5,000 random admissible occupancies (piecewise constant, random f_m and g, each
  scaled to the same number density): rho / rho_sea >= 1 for every one; the least ratio is printed.
- **K4 (Q cancels):** the floor built step by step in SI (ceiling, shifted mass, needed number, sea energy) at unit
  nu1 for (g, f_m) = (2, 1/2), (2, 1), (1, 1), (4, 1/4), (6, 0.1), (12, 1): all equal c0 to 1e-12 relative. Row
  I1's family returns ratio 1 at mu = 0 and c0 within 1e-3 at mu / T = 200. No floor at the real nu1 is printed.
- **MUTATE:** the ceiling scaled by g only (not by f_m). K4 must fail. Outputs under separate names.

## 6. By-hand expectation (may be wrong)

c0 = 0.526; nu1^(4/3) = 0.82 / 0.77; so Delta N_floor about 0.43 / 0.40 against 0.3: FLOOR EXCEEDS THE LIMIT by
about 1.4 / 1.35, every cluster above 0.3 (least about 0.39 / 0.37). The cold-packed case roughly halves the
thermal family's radiation but does not reach the line. With sigma = V_c / sqrt(3) the median is about 0.35 / 0.33
and one alt cluster may fall just under 0.3. Halos at a third of the ceiling would get under it.

## 7. Limits stated before the result

- Not blind: the answer is a product of two numbers known before this file. The lane certifies it and its reach.
- The floor covers a fermion population present when the 0.3 line is read (nucleosynthesis). Fermions made later
  from the decay of a cold parent are outside it; that parent would be a further cold particle.
- The class is PA5's: halos filled to the fermion's own phase-space ceiling, Maxwellian form, sigma = V_c /
  sqrt(2), clusters holding at most the cosmic share. Halos kept below the ceiling by some other rule are a
  different model with one more free number (row I2 shows what it would need).
- The 0.3 line is PA5's frozen line; published values tighter or looser are not used.
- Cold enough early, the hot share of matter in structure, G11a and G13a are not graded here; G10c and G2 are not
  moved by a dark component. A boson has no such ceiling and is not covered.
