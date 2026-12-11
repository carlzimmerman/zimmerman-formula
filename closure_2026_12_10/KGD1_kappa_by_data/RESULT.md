# KGD1 RESULT: what the data say kappa is, and whether they prefer 1/2 or kappa_GHY = sqrt(2/(3 pi))

2026-12-10. Criteria `FROZEN_CRITERIA.md` (d2455c9680, committed alone); code 8a3fc63b7d; departures D1-D5
(`DEPARTURES.md`). Script `kgd1.py` -> `kgd1.out` / `kgd1.json`; twin `kgd1.py --mutate` -> `kgd1_MUTATE.*`; dwarf grid
`run_dwarfs.sh` -> `dwarf_runs/`; Lean `KGD1.lean` via `build_kgd1.sh` -> `kgd1_axioms.out`, `kgd1_lean_twins.out`.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled. A fit after the data, not a prediction, and not blind (criteria preamble).

## The word: **NOT DECIDED** (both footings, every summed row). No summed row excludes 1/2 or kappa_GHY.

kG = sqrt(2/(3 pi)) = 0.4606589, so a0(kG) = c H/(2 pi) = 8.6238e-11 (canonical, H0 67.4, Omega_L 0.6847) and
1.04219e-10 (alt, Omega 1). D = chi2(kG) - chi2(1/2); positive means 1/2 fits better. Words at |D| >= 4.

| row | gate / data | canonical: kappa_hat, 68 % | D | alt: kappa_hat, 68 % | D | word (can / alt) |
|---|---|---|---|---|---|---|
| S1 | G10a SPARC, QX8 grader, U free per galaxy (bootstrap 0.041 (+) distance 0.040 dex) | 0.562 [0.492, 0.640] | +1.48 | 0.464 [0.408, 0.530] | -0.31 | NOT DECIDED / NOT DECIDED |
| L1 | KiDS-1000 lensing RAR, isolated, full covariance (+-0.17 dex M*) | 1.009 [0.669, 1.525] | +0.72 | 0.836 [0.553, 1.262] | +0.53 | NOT DECIDED / NOT DECIDED |
| M1 | G12 Gaia DR4 MW curve (KDR4), stellar mass profiled | 0.580 [0.495, 0.685] | +1.13 | 0.4825 [0.410, 0.565] | +0.03 | NOT DECIDED / NOT DECIDED |
| D1 | MW classical dSphs (RGD1 rule 6) | 1.94 [0.95, 2.0 open] | +0.43 | 1.60 [0.78, 2.0 open] | +0.37 | NOT DECIDED / NOT DECIDED |
| W1 | REL-WB 250 pc gamma-hat vs the bare law | 0.431 [0.291, 0.638] | -0.12 | 0.404 [0.283, 0.577] | -0.22 | NOT DECIDED / NOT DECIDED |
| **sum** | S1 + L1 + M1 + D1 + W1 | combined kappa 0.562 +- 0.055 | **+3.64** | combined kappa 0.471 +- 0.045 | **+0.40** | **NOT DECIDED / NOT DECIDED** |

Overall across footings: **NOT DECIDED**. Canonical leans to 1/2 (sum +3.64, short of 4); alt sits on kG's side of the
midpoint in S1 and W1 and on 1/2's side elsewhere (sum +0.40). The combined kappa is information only (inverse variance
over the closed-interval Gaussian-read rows S1, L1, M1, W1).

Reported rows (not summed: failing classes, information rows, the same data twice):

| row | what | canonical | alt |
|---|---|---|---|
| S1w | G10a algebraic line's pass window (rms and median U in [0.50, 0.80]) | kappa in [0.318, 0.532]: 1/2 PASSES (0.0541 @ U 0.52), kG PASSES (0.0552 @ 0.55) | [0.264, 0.440]: 1/2 FAILS (U 0.44), kG FAILS (U 0.48). The record's G10a word is on the exact field, which passes alt at 1/2 (D2); no word changes |
| S2 | XKP1 RAR, fixed U_d 0.5 (same galaxies as S1) | 0.574 [0.429, 0.769], D +0.34 | 0.475 [0.355, 0.637], D -0.02 |
| L1r | CFG493's KiDS late z 0.20 | 0.835 [0.655, 1.063], D +1.54 | 0.691 [0.542, 0.880], D +1.01 |
| D2 | Coma UDGs | NOT EVALUABLE (E tabulated at the record a0; D4) | same |
| D3 | MW ultra-faints (class FAILS HIGH at 1/2) | best at the grid edge 2.0; EXCLUDES both (dchi2 23.8 / 25.7); D +1.90 | same, 21.9 / 23.7; D +1.78 |
| D4 | bright M31 (class FAILS HIGH at 1/2) | 1.80 [1.13, 2.0 open]; D +1.01 | 1.50 [0.95, 2.0 open]; D +0.88 |
| D5 | LG field | 0.656 [0.441, 0.969]; D +0.33 | 0.545 [0.368, 0.804]; D +0.13 |
| W2 | DR4CS1 shell (3.4 / 4.5 sigma below both footings' law) | 0.311 [0.270, 0.357]; EXCLUDES 1/2; D -3.62 | 0.250 [0.214, 0.292]; EXCLUDES both; D -4.42 (DATA PREFER KAPPA_GHY as a row word) |

Read honestly: the only exclusions come from rows that sit off the law at every kappa near either value (the ultra-faint
class above it, the DR4CS1 shell below it) or from the algebraic line where the record's own gate uses the exact field.
W2's alt preference for kG is the shell asking for kappa 0.25 and excluding kG too; it is not support for kG.

NO HANDLE (a0 does not enter, or only through something this lane may not use): G1 Cassini (screened; margin about
1e7), G2 (screened, gamma_v - 1 = 8.1e-6), G3 (G M/L*^2), G14 CMB and growth (a0 enters only through the X-kappa tie,
forbidden here; with X fixed the CMB sees H0 and Omega, not kappa), GL1 CMB lensing. NOT RUN: G16, G11a's rule-6 grader,
G10c, G13a (per-footing precomputed fields or layouts; gates NOT DECIDED or FAILS anyway).

## Why nothing decides (Lean L6, `KGD1.lean`)

The two values are 8.5 % apart. For a Gaussian kappa likelihood with best value between them, |D| <= (1/2 - kG)^2/s^2,
so a row can reach |D| = 4 only with s < (1/2 - kG)/2, which lies in (0.01965, 0.01970) (theorem `width_bounds`,
`word_not_decided`): about 4 % on kappa, i.e. 4 % on a0 at a known H0 and Omega. The best single rows here have
s about 0.07 (S1, M1); the combination is 0.045-0.055. The planted control makes the point: an exact kG world built on
SPARC's own points with 0.10 dex scatter is recovered (0.459, z -0.06) yet gives only D -1.93. The data need about
3x tighter a0 (and the footing's H0, Omega_L to match) before this question has an answer; ELM1 (2.8 % needed) and
STANDING's k03 (kG at SH0ES H0 equals 1/2 at Planck H0 to 0.2 %) said the same from the other side.

## Lean (`KGD1.lean`; `kgd1_axioms.out`, `kgd1_lean_twins.out`)

21 theorems, every one on propext / Classical.choice / Quot.sound only, zero sorry, no native_decide, build exit 0.
L1 `a0_closed`: a0 = k c H sqrt(3/(8 pi)). L2 `kG_share`, `a0_GHY`: kG sqrt(3/(8 pi)) = 1/(2 pi), a0(kG) = c H/(2 pi).
L3 `kG_gt`, `kG_lt`, `kG_lt_half`: 0.4606 < kG < 0.4607 < 1/2. L4 `ratio`, `ratio_bounds`: a0(kG)/a0(1/2) = 2 kG in
(0.9212, 0.9214). L5 `dchi_closed`, `below_mid_prefers_kG`, `above_mid_prefers_half`: D's closed form and its sign about
the midpoint (1/2 + kG)/2 = 0.4803. L6 `dchi_bound`, `cannot_decide`, `width_bounds`. L7 `word`, `word_half_sound`,
`word_ghy_sound`, `word_not_decided`. L8 `kappa_from_a0`: one a0 read on two footings gives the smaller kappa on the
larger H (why alt's kappa_hat sits about 17 % below canonical's on every row). Twins: M1 (product at 1/pi) and M2
(width above 0.03) both exit 1 as required.

## Controls and twin

- K0 pass: QX8 law 0.0541 @ 0.52 / 0.0537 @ 0.44; KDR4 chi2 7.899 / 7.072; the kappa 1/2 dwarf run reproduces RGD1's
  committed class statistics exactly; W1 passes through both footing predictions by construction.
- K1 pass (planted kG, canonical): 0.459, z -0.06.
- MUTATE (a0 ~ kappa^2): kappa_hat moves S1 0.032 / 0.018, M1 0.040 / **0.0075**: the frozen line (> 0.01 in all four
  cells) is **not met** in M1 alt (D5: its best value lies 3.5 % from 1/2, where the twin's map moves it by about 0.009).
  The twin changes the canonical S1 D from +1.48 to +3.74 and the across-footing word to NOT DECIDED (FOOTING-DEPENDENT).
- Peak RSS 0.22 GB (main), 1.7 GB (each dwarf run); about 12 s plus 8 x 1 min.

## Departures (full text in DEPARTURES.md)

D1, D4: RGD1's known answers KA1, KA3, KA4 compare with tables made at the record a0, so they are dropped from its stop
for kappa != 1/2 only; Coma (D2) is NOT EVALUABLE by a0 scaling and leaves the sum (decided before any dwarf number was
read). D2: S1w is the algebraic line, not the G10a word. D3: one debug run printed S1-M1 before the code commit.
D5: the twin line fails in one cell.

## Census (step 1) of the record's kappa routes (nothing here is redone)

Derivation routes. None derives 1/2; each leaves it FITTED or reduces it to premise A (Newton's constant at
L = c/sqrt(G rho), equivalent to D = 64 pi).

| lane | folder | first / last commit | route | word | key numbers |
|---|---|---|---|---|---|
| ELM1 | closure_2026_12_01/ELM1_elimination_to_kappa | cee9175afe / c48e2846e9 | elimination over KPE1's grammar (2562 premises) | 1/2 ELIMINATED ON PROVEN PREMISES | proven stack + 2 sigma window leaves {0.326, 0.418, 0.461, 0.564}; premise A + window leaves {1/2}; separating 1/2 from 0.461 needs about 2.8 % on a0 |
| PID1 | closure_2026_12_01/PID1_premise_A_pi_degree | 376102514e / dd8320cc14 | can premise A come from GR + rho (84 constructions) | PREMISE A NOT REACHABLE FROM GR + RHO | every route pi-odd |
| PAS paper | closure_2026_12_02/paper_premise_a_steradian | 8b68ee72d7 / 786b09716b | PEV1, CUB1, ISO1, STR1, ANU1, LSR1 | "Premise A Is a Unit" (DOI 10.5281/zenodo.24752747) | premise A holds only per steradian |
| KPE1, KAP32, HZN1/2, KME1, KDL1, HOLD1, KLN1, FINAL6, VR1, SGL1 | closure_2026_11_08 to 12_06 | (see each RESULT) | grammar closure, horizon rules, published mechanisms, Lean one-postulate chain | 1/2 only as premise A or D-tuned; KAPPA STAYS FITTED | horizon values met: 0.461 (Gibbons-Hawking), 0.482/0.583 (Verlinde), 0.507 |
| BST1 | closure_2026_12_10/BST1_self_consistency_bootstrap | edaba5679c / 8061192b70 | self-consistency closures | kappa NUMEROLOGY-LEVEL | sqrt(2 pi/3) Omega_m = 0.551 can / 0.456 alt; null 16-18 % |
| LEAN2 | fable_independent_2026/lean_2026/LEAN2; deepseek_push/AGENTS_2026_12_10/LEAN2 | 25ccc5a59f / 6d70b7e0cb | uniform sphere at R_H = c H/2 | certified, conditional | kappa = 1/2 iff D = 64 pi; coefficient-free GHY reading 0.460659 |
| FPC1 | closure_2026_12_10/FPC1_first_principles_chain | 5e3e3e7991 / 8affb7e4f8 | Lean chain from labelled principles | T4 PROVED: 1/2 iff vacuum postulate | kappa, 5.41, L* stay FITTED |
| ENTROPY1 | deepseek_push/AGENTS_2026_12_10/ENTROPY1 | f9403899ad / ca42be3008 | pi-even horizon count for D = 64 pi | NOT DERIVED | de Sitter D = 6/c_s^2; every SdS horizon D < 24 |
| HORIZON_JOIN | deepseek_push/AGENTS_2026_12_10/HORIZON_JOIN | ee9c9380c7 / 5907e951d5 | is P2's L the horizon's R* | NO JOIN | horizon's own kappa_H = 0.460659 |
| XKP1 | closure_2026_12_10/XKP1_share_kappa_tie | b51ce37cc8 / 153a6fd7da | tie X = (4/3)/kappa^2 | INCONSISTENT; DERIVED no | CMB tie Delta chi2 +21.1 / +25.2 |
| V4K2 | closure_2026_12_10/V4K2_kdbi_tidal_gate_a0 | 28e24c23e0 / ea8ff338ed | a0 = c H_L/(2 pi) on G10a | A0_GHY SURVIVES | 8.6257e-11 (Omega_L 0.685), -0.82 sigma |
| DRV1 | closure_2026_12_10/DRV1_derivation_spine | 2e09884964 / f5712fda67 | spine | P6 kappa = 1/2 POSTULATE-FITTED; A12 ENTROPY1 note | the law holds for any kappa |

Prior data fits of a0 / kappa (re-used, not redone, where the row says so):

| source | data | result |
|---|---|---|
| CFG493 (campaign_fresh_gravity/CFG493_kappa_combined) | SPARC gas-rich, MIGHTEE-HI, WALLABY | log a0 -10.1073 +- 0.0985; kappa 0.417 +- 0.095 can / 0.345 +- 0.078 alt |
| KDR4 (closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve) | Gaia DR4 MW curve | kappa 0.580 can / 0.4825 alt at central stellar mass; 1/2 inside both envelopes |
| FTG1 (closure_2026_12_03/FTG1_footing_comparison_across_record) | CFG493 + KDR4 | log a0 -10.0159 +- 0.0592; kappa 0.515 +- 0.070 can / 0.428 +- 0.058 alt |
| XKP1 RAR (xkp1_rar.py) | SPARC, fixed U_d 0.5 | log a0 -9.9686 +- 0.0305 stat +- 0.1235 sys |
| STANDING k03 | - | kappa 0.461 is exactly degenerate with the H0 tension (1/2 at Planck H0 equals 0.461 at SH0ES H0 to 0.2 %) |

No prior lane fitted kappa on dwarfs, KiDS lensing with the form-B law and covariance, or wide-binary rows; none on the
CMB (CSA1 / XKP1 score X at kappa = 1/2 only).
