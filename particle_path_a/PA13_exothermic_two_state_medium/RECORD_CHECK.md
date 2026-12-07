PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA13 record check: has Path A already graded an exothermic / inelastic two-state dark medium?

Step 0 of PA13, written before any criterion or number. Owner decision 2026-12-07f
(`closure_2026_12_07/OWNER_DECISION_2026-12-07f_PA12_PA13_OPEN.md`, commit 03e42f3800): "PA13 starts with a record check
and stops if a Path A lane already graded the class. Pasted benchmark numbers (from another model) are unverified inputs,
not results." Lane id PA13 checked free (`ls particle_path_a/`; `git log --all --oneline | grep PA13` shows only the
owner decision). kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## 1. Earlier Path A lanes

Searched `particle_path_a/README.md` and every file under `particle_path_a/PA1*` to `PA11*` (PA12's folder did not exist
when this check ran) for `exotherm`, `down-scatter`, `two-state`, `inelastic`, `excited state`, `kick`, `chi2` and
`splitting`. One hit only: `PA10_self_interacting_grader_repair/pa10.py` uses "chi2" for a chi-squared statistic, not a
dark state. Lane by lane (README rows):

| lane | class graded | two-state / exothermic? |
|---|---|---|
| PA1 | phonon sector of a two-phase superfluid medium | no (two phases of one species, not two mass states) |
| PA2 | local condensation rule, ideal Bose gas | no |
| PA3 | two-phase medium, phase rules by density or acceleration | no |
| PA4 | vacuum-scale superfluid coincidence | no |
| PA5 | Pauli-limited light fermion | no |
| PA6 | 12-class action grammar (D, DS, DB, F, S, ...) | no inelastic or kick class in the grammar |
| PA7 | forward halo compiler: D (NFW), DS (elastic self-scattering, Jeans core) | no: elastic scattering only |
| PA8, PA10 | DS re-grade and grader repair | no: elastic scattering only |
| PA9 | velocity-dispersion modulation of the law | no |
| PA11 | occupation-number response | no |

**No Path A lane has graded an exothermic, inelastic, two-state or kick-depletion dark medium. The lane proceeds.** The
nearest relative is DS (PA7 / PA8 / PA10): elastic scattering that redistributes heat inside the halo. PA13's mechanism
is different: each down-scattering releases energy, and products faster than the local escape speed leave the halo.

## 2. The cited paper (checked here, not taken from the outside model)

Citation as passed in: "Wang, PRD 113, 103015", arXiv:2512.18959. Checked 2026-12-07 from three sources: the arXiv
abstract page, the arXiv HTML full text (v2), and the INSPIRE and Crossref records for its DOI.

- **It exists, and the citation is correct.** Zihan Wang, "Scalar-mediated inelastic dark matter as a solution to
  small-scale structure anomalies", Phys. Rev. D 113, 103015 (2026), issue 10, DOI 10.1103/lcbj-grg8, published 2026-05-11
  (INSPIRE publication_info and Crossref agree). arXiv v1 2025-12-22, v2 2026-03-19; hep-ph, cross-listed astro-ph.CO.
  The arXiv page itself carries no journal-ref line, only the related DOI.
- **What it claims** (abstract and full text, paraphrased):
  - The model is a pseudo-Dirac fermion (chi1, chi2) with a scalar mediator that couples to leptons. A dark Z2 forbids
    tree-level elastic scattering.
  - Benchmark: m_chi about 40 GeV, Delta m about 100 eV, m_phi about 20 MeV.
  - The endothermic channel chi1 chi1 -> chi2 chi2 has a kinematic threshold. That threshold turns scattering off in
    ultra-faint satellites.
  - Resonances give sigma/m of order 10 cm^2/g in field dwarfs. The paper aims at the core-cusp and diversity problems.
  - A dimension-5 transition magnetic dipole operator lets chi2 -> chi1 gamma for BBN. It also gives a low-threshold
    direct-detection signal.
- **What it does not claim.** The full text says the excited-state abundance is "primarily depleted by exothermic
  self-interactions (chi2 chi2 -> chi1 chi1) in the early universe", so the excited-state population is negligible for
  structure formation. Its halo mechanism is the endothermic threshold acting on a chi1 halo. It is not a cold-born chi2
  halo evacuated by recoil kicks.
- **The kick at the paper's own benchmark.** Each product of chi2 chi2 -> chi1 chi1 (pair at rest) gets kinetic energy
  Delta m, so v_kick = c sqrt(2 Delta m / m) = 299792.458 x sqrt(200 / 4e10) = 21.2 km/s. The outside model's 450 km/s
  needs Delta m / m = (450 / c)^2 / 2 = 1.13e-6, about 45 keV at 40 GeV: 450 times the paper's splitting.
- **Reading.** The paper is a real, published inelastic two-state model. It does not contain the outside model's
  benchmark (sigma0/m = 150 cm^2/g, w = 180 km/s, v_kick = 450 km/s, cold-born chi2 halos, kick evacuation), and that
  benchmark's mechanism is the opposite of the paper's. The outside model's "an audit agent confirmed it" is correct
  about the citation and wrong if it was meant to say the paper supports the benchmark. Every benchmark number stays an
  unverified input.

## 3. The owner's 12-06 condition (non-baryonic, no mirror copy)

The condition is in `closure_2026_12_06/OWNER_DECISION_2026-12-06b_PARTICLE_RULE_AND_UNLIKE_BARYONS.md`:33. It requires
no standard-model baryons, no electromagnetic or strong interaction, and no mirror copy (no dark atoms, no dark
chemistry, no radiative cooling into discs).

- **The candidate as passed in meets it, as stated properties.** It is a two-state dark fermion with a dark Z2 and
  self-scattering through a dark mediator. It has no baryon number and no EM or strong charge. It forms no atoms and
  does not cool radiatively: the energy release goes into kinetic recoil, not photons. It is graded with exactly those
  properties.
- **The cited paper's own model does not meet it as written.** Its transition magnetic dipole (chi2 -> chi1 gamma) is
  an electromagnetic interaction, and its scalar mediator couples to leptons. A PA13 candidate that needed either the
  dipole or the lepton portal would fail the owner's condition. Without the dipole, nothing removes a relic chi2
  population before BBN (the role the dipole plays in the paper). That is not graded here; it is listed as open in
  RESULT.md.

kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.
