# STF1 frozen criteria: can form B's adopted stiffness point be repaired inside the pure-dust window?

2026-12-03. Committed alone, before any STF1 script or STF1 number exists. TEST lane, not blind: every threshold below
is on the record and was read before this file. Adopts nothing: a changed adopted point is the owner's decision.
Footings canonical (a0 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2), side by side, never pooled. kappa = 1/2 and the
share 5.41 FITTED. Rule 6 stays ADOPTED. Cold dark energy is a gravitating field component (v3s's K(Q) dust), never a
particle. Compute: seconds, one thread, no downloads (a heavy shell build is running elsewhere).

## 0. Question

RPS1 (`closure_2026_12_02/RPS1_relativistic_parameter_search/RESULT.md`, 7191ee3714) found the adopted point
(v3s mu_K < 0.1 per Mpc, read there as 0.05) killed by BBN (mu_K >= 8.89e6) and the forest (mu_K >= 17) on both
footings, and the space open only for mu_K >= 1e7, where rule 6 alone keeps the cold part out of galaxies.

STF1 asks: at the candidate points mu_K = 1e7, 1e8, 1e9 per Mpc (physical), everything else as adopted (kappa 1/2, k 3,
XJ1 exact junction, L* 25 pc, eta 1, f_hot 5.41, n 6, b rho_DE), does form B pass every gate and scorecard row the
adopted point passed, and also BBN and the forest? The adopted point (mu_K 0.05, and 0.1 at the v3s edge) is graded
beside them by the same code.

## 1. Physics used (from the record; nothing refitted)

- The K(Q) dust is an n = 1 polytrope with physical Jeans wavenumber k_J = mu_K at any density (KQ1 FROZEN_CRITERIA
  section 1; QX3 D1-D3, Lean QX3_dust_eos). FRW: w(a) = w0 a^-3 with w0 = I0 / (4 mu_K^2), I0 = 3 (H0/c)^2 Omega_d
  (KD1 `kd1.py:134-142`); sound speed c_s^2 = 2 w c^2.
- Background per footing from KD1 `kd1.json` (QX15 main theta): canonical omega_b 0.022358, omega_d 0.120940,
  h 0.674078, I0 4.03692e-8 Mpc^-2; alt omega_b 0.022350, omega_d 0.120929, h 0.673998, I0 4.03654e-8 Mpc^-2.
  Omega_r = 2.47e-5 (1 + 0.2271 x 3.046) / h^2; a_BBN = 1 / (1 + 1e5 eV / (k_B 2.7255 K)) (KD1's own lines).

## 2. Rows recomputed at every point (both footings)

| id | row | line (PASSES iff) | source of the line |
|---|---|---|---|
| S1 | BBN stiff phase | Omega_d w0 / (Omega_r a_BBN^2) <= 0.067 (Delta N_eff <= 0.5 at 0.1 MeV) | KD1 B1b; RPS1 gate BBN_muK |
| S2 | cold at matter-radiation equality | w(z 3400) / (1 + w) <= 0.01 (KD1's wa) | KD1 B1a (mu_K >= 198.25) |
| S3 | Lyman-alpha forest | c_s at z 2, mean cold density, <= 13 km/s | FLH1 RESULT.md:110 (mu >= 17.0); RPS1 Forest_muK |
| S4 | primary CMB treats the share as dust | (i) stiff energy / radiation at z 1090 <= 0.01 and (ii) (k_max / k_J,com)^2 <= 1e-3 at z 1090 with k_max 0.30 Mpc^-1 comoving (ell about 3000) and k_J,com = a mu_K | the share 5.41 was fitted with w = 0, c_s = 0 (F1A, QX15); line stated here |
| S5 | CMB lensing Jeans line | mu_K >= 631 per Mpc | GL1 RESULT.md L6 (corrected kernel); at mu 0.1 GL1 reads dchi^2 667.5 / 667.3 |
| S6 | linear growth treats the share as dust | (k_max / k_J,com)^2 <= 1e-3 for z in [0, 3] with k_max 10 Mpc^-1 comoving (forest and DESI scales) | line stated here; the growth row (CO2, RPS1 Growth_CMBlens) was graded with the share as dust |
| S7 | caustics still form (rule 6's R_3 exists) | X14's halt condition is NOT met: K(Q) halts a fold only if q_K = sqrt(M_theta) mu_K l >= 1 AND c_s^2(rho_fold) >= w_fold^2; PASSES iff at least one fails at every fold location (rho 1.4e-24 to 2.9e-22 kg/m^3, w 68.75 / 74.8 km/s, l 11 and 156 kpc, M_theta = 4) | X14 README.md:95-103 |

Action-only rows (the stiffness alone keeping the cold part out), recomputed and printed, graded only in the ACTION_ONLY
reading because rule 6 overrides them (RPS1 convention, `rule6_superseded`):

| id | row | line | source |
|---|---|---|---|
| A1 | KiDS hosts | mu_K <= 0.063 | FLH1 C56; RPS1 KiDS_host_muK |
| A2 | galaxy capture at turnaround | mu_K <= 79.43 | QX3 g3; KQ1 |
| A3 | S4 isolated-galaxy guard | mu_K <= 0.1 | AX1 v3s FROZEN_CRITERIA.md:8 |
| A4 | iter_5 host-held galaxy gates | mu_K <= 0.63 | KQ1 FROZEN_CRITERIA section 1 |
| A5 | Solar System, standing clock alone | reported, not graded: rho_K = mu_K^2 G M_sun / (4 pi G r) = mu_K^2 M_sun / (4 pi r) at 1 AU (FLH1 L5 / KD1 P1, Phi_ref - Phi = G M / r) | stated here |

## 3. Rows carried, not recomputed

Every ARA3 gate G0-G15 (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`) and every PAPER72
v1.8 / rule-6 scorecard row (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` section 4, RSC1)
whose number does not depend on mu_K is carried with its word and source. A row depends on mu_K iff its grader takes
mu_K as an input or its reading assumed the cold part's equation of state. RESULT.md lists each gate and says which.
G14 (CMB) and the growth row are read through S4-S6, not carried blind.

## 4. Words

- Row words: PASSES / FAILS, per point, per footing.
- **Per footing, PRIMARY (rule 6 as adopted, A1-A4 superseded):** **REPAIRED** iff at least one candidate point passes
  S1-S7 and every carried row keeps its word; **NOT REPAIRED** otherwise. Which candidate points pass is listed.
- **ACTION_ONLY reading (printed beside, never the verdict):** the same with A1-A4 graded.
- A row whose word changes between the adopted point and a candidate is named.

## 5. Checks

- **C1 known answers:** the primary script must reproduce KD1's mu_B1a 198.254 / 198.245, mu_B1b 8.8901e6 / 8.8893e6,
  and FLH1's forest line 17.0 (to 1 %), and read S1, S3 FAIL at the adopted point.
- **C2 independent second path:** a separate script, written without importing the first, in SI units from G, c,
  k_B, Mpc and the footing's omega_d, h, recomputes every S-row and A5 number; agreement within 1 % on every number and
  identical words, else the lane reads NO VERDICT.
- **Twins that bite:** T1 the checker run on a primary output with I0 planted x10 must report a mismatch; T2 the
  primary run at mu_K = 1e6 (below BBN) must read S1 FAILS; T3 the stiff scaling planted as a^-4 (radiation-like)
  in the second path must move S1's number by more than 1e3.

## 6. Out of scope

No Boltzmann run, no N-body, no new data. No Lean certificate (nothing deposited; a deposit needs the owner's go and a
Lean file first). Rules 5 and 6 are not re-derived. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays
ADOPTED. Adopts nothing.
