# HSD2 Lean certificate

kappa = 1/2 FITTED; not theory closed. Algebra only: not physics, not any number's source, not any label.

`HSD2.lean` (35 theorems, hsd2_T1 to hsd2_T35) certifies the closed forms, identities and inequalities the HSD2 lane's
numbers rest on. Every input number is a hypothesis or a rational copied from the lane's outputs (`hsd2_brackets.out`,
`hsd2_stageO.out`, `hsd2_ka.out`). The one-zone collapse, the chemistry and cooling rates, the Sheth-Tormen abundances,
the erfc collapsed fraction and the CAMB spectra are numerical and are not certified here.

| theorem | what it certifies |
|---|---|
| T1 | settling energy per H: R (3/2) sigma^2 (m_H / X), with sigma^2 = k T / (mu m_p), equals 3 R k T m_H / (2 mu m_p X) |
| T2, T3 | that energy scales linearly with sigma^2 and is monotone in it |
| T4 | E1 per H = P_1 t_set, with P_1 = R e1 (m_H / X) / t_set |
| T5 | window: eps_min = E_need / E_avail <= eps_max iff E_need <= eps_max E_avail |
| T6 | empty window: eps_min > eps_max leaves no eps in [eps_min, eps_max] |
| T7 | K3 exclusion as a ceiling: B < eps R (3/2) kT iff B / (R (3/2) kT) < eps |
| T8 | K3 fires: a ceiling below eps_min lies below every eps of the window |
| T9 | K3a arithmetic: R >= 5.4095 and eps_min >= 0.27795 give 22 x 0.41 / (R (3/2) 4 keV) < eps_min (the "22 times") |
| T10 | deep well: V^2 = 2 sigma^2 gives e_deep = (2c / D) sigma^2 and e_deep / ((3/2) sigma^2) = 4c / (3D) |
| T11 | deep-well factor at c = 4: 6.588 < 16 / (3 (ln 5 - 4/5)) < 6.590 (ln 5 bounded from Mathlib's ln 2 bounds and the log series) |
| T12, T13 | no-radiation unbinding eps = (1+Y) mu X m_p / (R m_H), and 0.1835 < 1.0813 x 1.22 x 0.7547 x (m_p / m_H) / R < 0.1845 |
| T14 | thermal-energy ratio: E_need in [18.6, 59.8] eV per H over (3/2) k (8000 K) x 1.0813 lies in (16.6, 53.5) (the "17-53 times") |
| T15, T16 | inflow c_s^3 / G: sqrt(l a)^3 / G = sqrt(l)^3 sqrt(a)^3 / G (goes as T^(3/2)) and is monotone in T |
| T17 | law dispersion: V_flat^4 = G M_b a0 gives (1/2) sqrt(G M_b a0) = V_flat^2 / 2 |
| T18, T19 | E2 accounting: (3/2) max(sigma^2 - sigma_law^2, 0) <= E1 and is 0 when sigma_law >= sigma; eps_min / f >= eps_min for 0 < f <= 1 |
| T20, T21 | Eddington growth M0 exp(D dt / t_E): its log, and the seed needed for a target (M_t exp(-x) <= M0) |
| T22, T23 | growth is monotone in the duty cycle; duty 1/2 gives half the log gain of duty 1 |
| T24 | t_E = t_Sal eps / (1 - eps) at eps = 1/10 is t_Sal / 9 |
| T25 | K1 overproduction arithmetic: n_seed <= 5.983 and F <= 0.441 give 1e4 n_seed < 6.5e5 and F < 1/2 |
| T26 | K2a: eps <= 1 and q_max <= 2.963 eps eV per H stay under 18.8 eV |
| T27, T28 | vs LCDM: SAME at n_settle <= 1.6e-6 with r_h in [0.1, 1.12]; MORE once n_settle >= 0.015 |
| T29, T30 | FAV accounting: the 1e5 factor is 10 times the 1e6 factor when f_b M >= 1e6; FAV eps_min <= ENERGY eps_min |
| T31 | K3b arithmetic: R in [5.4095, 5.4125] and the deep factor in (6.588, 6.590) give 0.0205 < 4.4 / (6 R D) < 0.0206 |
| T32 | K4: the growth factor 1 + (3/2) / (1 + z) / a_eq does not increase with z |
| T33 | MUTATE logic: eps_min,rate >= 0.278 and P_1 x 1e-4 put eps_min above eps_max <= 1 (the window empties) |
| T34 | K5: eps lies in two windows iff max(eps_min) <= eps <= min(eps_max) |
| T35 | radiation only raises eps_unbind: e_bind / (P_1 t_set) <= (Lambda / n + e_bind / t_set) / P_1 |

`HSD2_MUTATE.lean` changes one factor, sign, bound or inequality in each statement and keeps the proof. Every twin
theorem fails: `compile_MUTATE.txt` ends `exit 1`, with exactly one error inside each of the 35 twin theorems' own line
ranges and none outside them (checked by script). `compile.txt` is `exit 0` with no error, no warning and no sorry.
Both were compiled one file at a time with `lake env lean` from `fable_independent_2026/lean_2026`.
