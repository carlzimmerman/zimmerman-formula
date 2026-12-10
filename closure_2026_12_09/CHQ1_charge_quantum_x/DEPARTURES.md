# CHQ1 departures from FROZEN_CRITERIA.md (local 49975d1d0f)

All written after the numbers were seen; none changes a word. Adopts nothing.

- **D1 (recalled constant, prescription U).** alpha_D^-1(M_U) = 24.3 is the MSSM unified value from memory, not from a
  file. It enters 24 of 192 members (48 with both c_T). No member lands with or without them.
- **D2 (recalled halo relation).** Dutton & Maccio (2014) c(M) at z = 0 (log10 c = 0.905 - 0.101 log10(M / 1e12 h^-1))
  from memory, with h = 0.674 on both footings (a halo relation, not a law quantity). It decides the G10a-with-X word.
  The paper should be checked before any citation: listed for Carl's GO.
- **D3 (recalled MW mass).** M_b(MW) = 6e10 Msun from memory. Information only (G12 is NOT GRADED).
- **D4 (recalled g*_s).** 106.75, 61.75, 10.75 from memory. Information only (N_eff side numbers).
- **D5 (operators are not Lorentz scalars).** The frozen operators X <-> u d d and X <-> L H are spinors for a spin-0 X
  (three fermions; one fermion and one scalar). The lowest Lorentz-scalar operators carry two units, X^dag (udd)(udd)
  and X^dag (LH)(LH). That doubles mu_X and gives c_T = 11/7. Beside run `chq1_d5_lorentz.py`: m_X needed 3.203 GeV,
  0 of 96 members land, the nearest is off by 0.32 in ln R. The word stays NO. The frozen ratio 11/14 is kept in the
  primary run and in the Lean file.
- **D6 (K0 tolerance).** The record's exact-field G10a rms is 0.0563 / 0.0558. KLP2's exact-field correction copied here
  gives 0.0560 / 0.0558: alt matches exactly, canonical is 0.0003 low. The algebraic reading reproduces SOC1's own
  K0 (0.0541 / 0.0537) exactly. The line is 0.066, so every word has at least 0.005 of margin from this difference.
  Both readings are printed. The card's G10a word uses the exact field; the algebraic reading gives the same words.
- **D7 (uniform floor is mass-independent).** The uniform sphere out to r_200 has density 200 rho_c whatever M is,
  so MUTATE (M_X x 10) cannot move it. It is not a clumped layout: it is X kept at the mean overdensity of a halo,
  which a cold collisionless X with Q2's phase-space density does not do. It is printed as a floor only.
- **D8 (SU(2) baryon is a pseudo-Goldstone).** With light quarks, SU(2)'s spin-0 diquark is a Goldstone boson of the
  enlarged (Pauli-Gursey) flavour symmetry. Its mass follows the dark quark mass, not C_p Lambda_D, so N_D = 2 members
  do not predict m_X at all without a new mass scale. They do not land anyway. The spin-0 subset that is a genuine
  confined baryon is N_D = 4.
- **D9 (coding error fixed before any word).** The theory-error secondary window was first written additively, so
  members with R ~ 1e-24 "landed". It was moved to ln R, the same window the null uses, before RESULT was written.
  Corrected secondary: 3 landers vs a null mean of 3.9 (p = 0.75), none with error <= 10 x the Planck window.
- **D10 (AGC 114905).** The G10c line with X is printed for the 91 RAW10 HUDs only. AGC 114905 moves the same way
  (X adds mass) and is not recomputed.
- **D11 (m_X in Q2).** Q2 uses m_X = 5.0332 GeV (Planck share, c_T = 1). At 5.0732 GeV every Q2 number moves by < 1 %.

## Listed for Carl's GO (no network was used)

- The spin-independent direct-detection bound at 5 GeV, to turn the Higgs-portal side numbers (sigma_SI 2.5e-46 cm^2
  at lambda = 1e-3; 4e-49 at the two-loop size) into a line on lambda_HX.
- The collider bounds on the transfer operators X^dag (udd)(udd) and X^dag (LH)(LH) (operator scale Lambda_T).
- The self-interaction line (Bullet Cluster, halo shapes). Only its order (~1 cm^2/g) is used here. X's 9e-4 cm^2/g is
  three decades below it, so the exact line decides nothing.
- Dutton & Maccio 2014, to confirm D2's coefficients.
- Dark-glueball and dark-pion cosmology for the confinement route: a stable glueball or massless dark pions need a
  portal or add N_eff. The size is not computed here.
