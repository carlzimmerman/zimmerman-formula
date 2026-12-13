# QW6_EARLY_UNIVERSE — SOURCES

Every record file read for this lane, with the commit pin of its last change, and what was taken from
it. Read-only; nothing in the record was edited. No network was used. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.

## 1. Files read, with pins

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (the shared wave brief) | 393f0a9049 | house style, the lane words, the footings, commit discipline, the deliverable list, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | 3598aa54e3 | the one-number theory statement (a0 = c H_Lambda/Z, both footings), the `a0(z) = sqrt(rho_DE(z)/rho_DE(0)) -> 1.01/0.87/0.74` line (section 5), the tally context (no gate moved here) |
| `qwen_4_push/glm_suggestions/03_EARLY_UNIVERSE_FRONT.md` | **untracked working-tree file (no pin)** | lane E1's pre-registered question, the three cases, the decision rule, the arms, the z = 3 miss to be carried (section 2) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md` | e2cdbab8de | the join's equations (16)-(23), the arms A1/A2 (Omega_m 0.306/0.373), the exact z = 3 numbers (0.5974105694 / 0.6273343457, 0.7370362342 CPL, -0.0912 dex), the 68 % box corner (0.68, 0.95) -> 0.729699, c_H 0.021167/0.025580, F6 (alt not supplyable), F10 (the reading, not form B) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join.py` | e2cdbab8de | the implementation of Eqs. (16)-(19): h(z) root, beta(z), Hbar closure, R(z); reproduced independently here (C2) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join_results.json` | e2cdbab8de | the printed R(z) values used as C2's targets, the exact a0(3) columns, Hbar per arm |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md` | 321eb6f521 | checked for D(z)/f sigma8 machinery: it carries a C_l Boltzmann hierarchy and a RECFAST-type recombination; **no growth equation** — so E1's ODE is not taken from it |
| `fable_independent_2026/L180_hubble_kernel_growth_prediction.py` | 33d7cda6f7 | **the coupling mapping**: `G_eff/G = nu(cH(z)/a0)`, `nu(x) = 1/(1-exp(-sqrt x))` (lines 2-5, 14) and the growth ODE form (lines 19-24); the source of the lane's prescription (B) |
| `fable_independent_2026/L180_hubble_kernel_growth_prediction.out` | 33d7cda6f7 | its printed `G_eff/G` today (1.0765 canonical / 1.0988 alt) and its f sigma8 shifts (+2.7 % z=0.3, +1.1 % z=1 canonical), used as C6 targets and as the R5 comparison |
| `fable_independent_2026/L181_desi_dr1_fsigma8_check.py` | bce18ba18f | the record's own RSD precision statement (line 46: ~1 % at DESI final, 10-19 % DR1) — the source of sigma_bar = 1 % and sigma_leg = 10 % |
| `fable_independent_2026/L93_LINEAR_GROWTH_SIGMA8.md` | 1b9f3f7d38 | **the derived null**: cubic MOND operator, `c_s^2 = 0`, `G_eff = G`, a0 absent from every linear-cosmology equation (control C7, R4); its D(z) values (D(1)=0.60675, D(2)=0.41714 at Omega_m 0.315) as the physical bracket for the LCDM case |
| `fable_independent_2026/L93_linear_growth_sigma8.py` | 1b9f3f7d38 | the analytic growing-mode integral `D(a) = (5 Omega_m/2) E(a) int_0^a da'/(a'E')^3` and its validation pattern (reproduced independently as C1) |
| `fable_independent_2026/L97_early_structure_jwst.py` | ed07695722 | the record's statement that the MOND early-structure effect is **non-linear** (linear growth = LCDM, collapse boosted by sqrt(a0/g_N)) — quoted in the REPORT's ceiling section and in the open-step list |
| `prep_2026/mi_covariant_pt/solve_growth.py` | 5f1818e35d | the record's **other** growth coupling, `nu = 1/K(X)` with `X = (cH/a0)^2` (lines 79-93) and the same ODE (line 21); used only as robustness R1 |
| `closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/A0ZB5_CRITERIA.md` | bacc04a2c0 | section 0: the tracking template `a0(z) = a0(0) sqrt(rho_DE(z)/rho_DE(0))`, the CPL w0 = -0.752 / wa = -0.86, and the against-interest statement that form B's action does not carry it (the lane's D5 qualification) |
| `closure_2026_12_10/FDP1_field_depletion_cost/fdp1_MUTATE.out` | 5090509fd7 | checked for growth numbers: its `D` column is a Tinker halo-model depletion at `sigma D(z)`, **no growth ODE** (D8) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/SOURCES.md` | 7c6a191bd7 | checked: the second Boltzmann lane's inputs are CMB/recombination, no D(z)/f sigma8 machinery |

## 2. Files searched and found not to carry growth numbers

- `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/**` — C_l hierarchy only.
- `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/**` — C_l/recombination only.
- `closure_2026_12_11/MMR1_missing_mass_ratio/**` — no growth, no sigma8, no D(z) (searched).
- `closure_2026_12_10/FDP1_field_depletion_cost/**` — `sigma D(z)` as a halo-model scaling only.
- (searched pattern `f sigma8|fsigma8|f_sigma8|growth factor|linear growth|D(z)` over the record;
  the hits are the L180/L181/L93/L97 family used above, plus unrelated text.)

## 3. Numbers quoted from the record (not recomputed here)

- The join's R(3): 0.5974105694256834 (canonical), 0.6273343457192005 (CMB), 0.729699 (box corner);
  the CPL 0.7370362342315437; the -0.0912 dex miss; `c_H = 0.021167/0.025580`. All from
  QW5_QCD_DE_JOIN (e2cdbab8de) and re-derived in C2 wherever the lane needs them as inputs.
- L180's `G_eff/G` today 1.0765 / 1.0988 (33d7cda6f7), reproduced by C6 with L180's own constants.
- L181's precision statement 1 % / 10-19 % (bce18ba18f) — the source of the frozen sigma bars.
- L93's D(1) = 0.60675, D(2) = 0.41714 (1b9f3f7d38) — quoted only as the physical bracket for the
  LCDM case, never as a target this lane fits to.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
