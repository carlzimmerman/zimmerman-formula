# QSG2 Lean note (2026-11-20)

kappa = 1/2 FITTED; not theory closed.

`QSG2.lean` certifies the ALGEBRA that `qsg2_lib.py` and FROZEN_CRITERIA.md rest on: closed forms, identities and
inequalities. It does not certify physics (not the growth ODE, Sheth-Tormen or CAMB), it holds no number of the lane
(no footing, a0, mu_K grid value, redshift, mass or temperature), and it certifies no label (no MET / TIED / line word).

| theorem | certifies |
|---|---|
| qsg2_T1 | log10(M_seed exp(D lambda dt / t_E)) = log10 M_seed + D lambda dt / (t_E ln 10) (log_M_reached) |
| qsg2_T2 | MET rule: M_target <= M_seed exp(D dt / t_E) iff t_E ln(M_target / M_seed) <= D dt |
| qsg2_T3 | the reached mass never falls with a larger duty cycle or a longer growth time |
| qsg2_T4 | POLY bracket 1 - (k / (mu a))^2: positive iff k < k_c = mu a, zero at k_c, negative iff k > k_c |
| qsg2_T5 | POLY bracket strictly decreasing in k >= 0, strictly increasing in mu |
| qsg2_T6 | TPA1 bracket 1 / (1 + (k / (mu a))^2): in (0, 1], = 1 iff k = 0, = 1/2 at k_c, strictly decreasing in k |
| qsg2_T7 | TPA1 bracket strictly increasing in mu for k > 0 |
| qsg2_T8 | 1 - q^2 <= 1 / (1 + q^2) for every real q (POLY never cuts less than TPA1) |
| qsg2_T9 | 0 <= 1 - 1 / (1 + q^2) <= q^2 and the POLY deficit is exactly q^2: both brackets go to 1 as q -> 0 (KA1's limit) |
| qsg2_T10 | T_vir-mass inversion: T = A M^(2/3) and M = (T / A)^(3/2) close both ways (KA4 inversion) |
| qsg2_T11 | T = mu m_p G M / (2 k_B r), r^3 = 3 M / (4 pi Delta rho) give 3 (2 k_B)^3 T^3 = (mu m_p G)^3 M^2 (4 pi Delta rho) (KA4, the M^(2/3) scaling) |
| qsg2_T12 | g_N(r_B) / a0 = (r_M / r_B)^2, r_B = G M / c_s^2, r_M = sqrt(G M / a0) |
| qsg2_T13 | r_B < r_M iff G M a0 < c_s^4; (r_B / r_M)^2 = G M a0 / c_s^4 |
| qsg2_T14 | sigma^2 = (1/2) sqrt(G M_b a0) gives sigma^4 = G M_b a0 / 4; M_b = M_tot / (1 + omega_c / omega_b) = M_tot omega_b / (omega_b + omega_c) |

Not covered: the two-fluid ODE and its WKB branch, the sigma(M) integrals, Sheth-Tormen, t(z), and every number.

**Mutation twin.** `QSG2_MUTATE.lean` holds qsg2_M1 to qsg2_M14, each the same-numbered theorem with one factor, sign,
exponent or inequality changed and the certificate's proof kept.

**Compile** (one file at a time, Lean 4 v4.34.0-rc2, Mathlib rev 85e3a25e, from `fable_independent_2026/lean_2026`):
`lake env lean ../../closure_2026_11_19/QSG2_form_b_seed_timing/QSG2.lean` (and the same for the twin).
- `compile.txt`: empty output, `exit 0`: 14 of 14 theorems proved; no error, no warning, no sorry.
- `compile_MUTATE.txt`: `exit 1`; each of M1-M14 has an error inside its own line range.
- Lake printed paths relative to `lean_2026`; the save step strips any absolute prefix up to and including
  `zimmerman-formula/` (none was present in these outputs).
