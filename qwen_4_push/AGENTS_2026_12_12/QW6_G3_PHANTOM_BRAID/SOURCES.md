# QW6_G3_PHANTOM_BRAID — SOURCES (pins)

Lane QW6_G3_PHANTOM_BRAID, qwen_4_push wave 2026-12-12. Every input is a committed record file,
read read-only; every commit pin is the last commit touching that path at the time of the run.
No network. No external data.

## The lane's own

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/FROZEN_CRITERIA.md` (committed alone) | `fef260a6cb` |

## The brief and the parent lanes

| file | commit | what is taken |
|---|---|---|
| `qwen_4_push/neon_suggestions/05_BEST_NEXT_LANES.md` | `3c4873a622` | lane 2 (KGB `G2 + G3(X,rho_b)Box theta`, `c_T = c`, G0b collapse + N1 wave outlet) |
| `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md` | (untracked snapshot read) | lanes 6 (`QW6_BRAID_OUTLET`) and 14 (`QW6_LEAN_HORNDESKI_CT`): the collapse current, the `Q_req`/energy bars, the Lean c_T |
| `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md` | (untracked snapshot read) | N1.3 (the `(d_t rho_c)^2/(4c_c^2 rho_c)` hyperbolic carrier and the energy outlet), N4 (the braid current and the six zeros) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_PHANTOM_HEALTH/REPORT.md` | `7295c23428` | the NO-GO on the barotropic/`K(X)` phantom (`c_s^2 < 0` for `w < -1`), the record's `DRV1.Scalar` health band, `cs2_neg_of_product_neg` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join.py` | `e2cdbab8de` | the join's `Model` (`h(z)`, `w(z)`, `rho_de`), used read-only for the construction target; arm A1 `w(0) = -0.95473`, `w(3) = -2.04792`, crossing `0.630542` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/FROZEN_CRITERIA.md` | `5f9dc38863` | the join's arms A1/A2 and its numbers |
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md` | `a889e7715b` | the six exact static zeros (G0a, G1, G3, G4, G5, G9), `Q_req = 3.558300 / 4.489800 M_b`, released energy `9.1373e51 / 1.2727e52 J`, `R_3 = 86.53 kpc` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/QW5_G11A_WITNESS_results.json` | `dcc4d55139` | `M_b = 5.6234132519e10 M_sun`, `a0` (canonical `9.3603e-11` / alt `1.1312e-10`), `Q_req` at `R_3` (K2), `C_law(R_3)/M_b = 8.9683 / 9.8998`, the C5 witness's `R_3 86.53 kpc` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/QW5_FORMATION_NORM_results.json` | `2bda0187b7` | `r_M` (benchmark C1): `2.8240059578e20 m` canonical, `2.5688621185e20 m` alt (read per footing) |

## The external theory used (literature, not fetched; convention only)

- G. W. Horndeski, *Second-order scalar-tensor field equations in a four-dimensional space*,
  Int. J. Theor. Phys. 10, 363 (1974) — the `G2, G3, G4, G5` action and the tensor coefficients
  `F_T = 2G4`, `G_T = 2(G4 − 2XG4,X − XG5,phi)`.
- C. Deffayet, O. Pujolàs, I. Sawicki, A. Vikman, *Imperfect dark energy from kinetic gravity
  braiding*, JCAP 10 (2010) 026, arXiv:1008.0048 — the KGB class `K(X) + G(X)Box phi`, the
  statement that the phantom divide can be crossed with healthy perturbations, and the existence of
  a scalar sound speed in that class. **This lane does not re-derive that reduction** (DEPARTURES
  D1) and does not take any number from the paper: only the class and the `G4 = const ⇒ c_T = c`
  structure are used.
- T. Kobayashi, *Horndeski theory and beyond: a review*, Rep. Prog. Phys. 82, 086901 (2019) —
  the `F_T/G_T` tensor notation used for the `c_T^2 = G_T/F_T` identity.

## The record's footings and constants (never pooled)

`a0` canonical `9.3603e-11 m s^-2`, alt `1.1312e-10 m s^-2`; `kappa = 1/2`, the share `5.41` and
`L*` FITTED. The two join arms A1 (`Omega_m = 0.306`) and A2 (`0.373`) are printed separately; the
two footings are printed separately in every collapse table. No quantity in this lane pools them.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
