# QW4_LENSING_HALF — SOURCES

Every record file read, with the commit pin of the version read (`git log -1 --format=%h -- <path>` at
run time) and what it supplied. Read-only: no file outside this lane folder was edited. No network.

## The lane's question and the record's own statement of it

| file | pin | supplied |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, words, commit discipline, footings, doors closed |
| `astra_63_push/RADIAL.md` | `24b957ae51` | §4 `E1 = 2r(Psi'-Phi') - Lambda r^2 = 2c/r`; §5 "The derivative of the half-sum is Phi' + Lambda r/4 at this order. Derive the background subtraction and ray geometry with the same Lambda before assessing the excess surface density. A shared Lambda background can cancel in a contrast. Never interpret this term alone as lens mass."; the weak counting (Phi, Psi, rPhi', rPsi', Lambda r^2 as O(eps), mu r bounded); the named open steps |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | S12d: "Compute background-subtracted lensing with Phi' + Lambda r/4" |
| `astra_63_push/LENSING.md` | `f700a12b4a` | the record's lensing context (G11a infall target; X approx 59.5 the region charge, not 5.41) |
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | K = 4 pi G; the local Newtonian spherical scope (no expansion term); mu = 198/Mpc as a conditional benchmark |

## The two potentials, the slip and the radial fixing

| file | pin | supplied |
|---|---|---|
| `closure_2026_12_11/TPS1_two_potential_static/VERDICT.md` | `1165c5e576` | the two-potential density and its first-order equations; `slip_value`: `r^2(Psi'-Phi') = Lambda r^3/2 + c`, i.e. `Psi'-Phi' = Lambda r/2 + c/r^2`; `two_iff_one`; "with c = 0 and Lam = 0 the potentials are equal, which is what lensing in the record assumes"; the `c`-free family; the density-order limit ("the remainder is not bounded as a term in the equations") |
| `closure_2026_12_11/TPS1_two_potential_static/TPS1_Defs.lean` | `9bd403df99` | the frozen statement list of TPS1 (cited, not re-proved) |
| `closure_2026_12_11/TPS1_two_potential_static/tps1_slip_check.py` | `9bd403df99` | the record's own lead check, including its `a0 -> eps a` scaling and its de Sitter "known answer" `Phi = -Lam r^2/6`, `Psi = +Lam r^2/12` (which K1c confirms is the `eps`-expansion of the exact isotropic de Sitter of this chart) |
| `closure_2026_12_11/SLP1_radial_slip/VERDICT.md` | `5e1eaeef71` | `radial_fixes_c`: the radial equation fixes `c = 0` at first order (scope); its four named open steps; the explicit statement that the lensing check (half-sum derivative, background subtraction) is NOT done |
| `closure_2026_12_11/SLP1_radial_slip/FROZEN_CRITERIA.md` | `569c877501` | the frozen scope of SLP1 (cited through its VERDICT) |
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean` | `f61d6e910c` | the isotropic chart, `lgrav`/`lstar`, the Legendre value `legH`, the weak remainder `Rem` (lines 40–100) |
| `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` | `1897c6f44e` | SRA1's exact static density and its scope (cited) |

## The ESD consumers and the record's lensing numbers

| file | pin | supplied |
|---|---|---|
| `closure_2026_11_10/SRH1R_blind_lensing_regrade/srh1r_model.py` | `d74922437a` | the record's ESD definition `DeltaSigma = (M_b + M_2D,cold)/(pi R^2) - Sigma_cold`; the law-halo profile `C_B = M_b(sqrt(1/4+x^2)-1/2)`; `DCONV = 4 G Msun/kpc^2`; record constants `G=6.674e-11, MSUN=1.989e30, MPC=3.0857e22, KPC=3.0857e19, h=0.6736, Omega_b h^2=0.02237, Omega_c h^2=0.1200`; the KA1/KA2/KA3 code including its `as_frozen_pass` and the `(2/pi)/u` next term |
| `closure_2026_11_10/SRH1R_blind_lensing_regrade/FROZEN_CRITERIA.md` | `641865e0b3` | KA1 `DeltaSigma = M/(pi R^2)` to 1e-6; KA2 `4 G DeltaSigma = sqrt(G M_b a0)/R` to 1e-3 on `30 <= R/r_M <= 1000`; KA3 far field to 1e-6; the model-side statement "the model for D is 4 G DeltaSigma itself" |
| `closure_2026_11_10/SRH1R_blind_lensing_regrade/RESULT.md` | `3b4298b2a0` | the record's `4 G DeltaSigma` convention in the graded rows (read in part) |
| `closure_2026_11_10/SRH1R_blind_lensing_regrade/AMENDMENT_A1.md` | (same lane) | the amended KA2 `1 + (2/pi)/u` — read through the RESULT/VERDICT text and the code |
| `closure_2026_12_11/SLX1_strong_lens_fdm/RESULT.md` | `5ae71b2c0d` | the SLACS `f_DM` numbers (25.2/28.0% Chabrier, 17.7/20.0% Salpeter; `M_pred/M_E` 0.537/0.559/0.857/0.884) quoted only to state that this lane adds no correction to them |
| `closure_2026_11_07/WL1_web_law_switch/RESULT.md`, `FROZEN_CRITERIA.md` | `f469e6f625`, `77f9fb39e5` | the record's `4 G DeltaSigma` convention in the web-law switch (grep hits only; no number used) |
| `closure_2026_11_09/KO2_kids_own_field_by_type/RESULT.md` | `6f6cafe3d4` | located by the brief's ESD grep; no number used |

The brief's `grep -rl 'excess surface density|ESD|DeltaSigma' closure_2026_11_*/` also listed QX30,
QX5, QX12, GB1, QX21, QX25, FA2, KX1, SRH1, DPR1, CAG4, NFS1, PIK2, EUC1 and EUC1's data files. Those
were located, not read for any number; the two ESD definitions actually used are SRH1R's (its frozen
KA1/KA2/KA3) and the standard `DeltaSigma = Sigma_bar - Sigma`.

## What this lane did NOT read

Nothing in `closure_2026_11_06/**` beyond the grep listing; no shear catalog, no SLACS table, no
CAML/FLAMINGO data; no `fable52_push/` run file. No network. The numbers in `REPORT.md` depend only on
the pins above and the committed scripts.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
