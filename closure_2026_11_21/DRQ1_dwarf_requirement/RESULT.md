# DRQ1 RESULT: what the missing dwarf ingredient must be (2026-11-22)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing
file edited; other lanes' folders read only (CLA4 / CLA3 runs, RRG1 / ESW1 rows, CLA3 / CLA2 grade json). Criteria
`FROZEN_CRITERIA.md`, sha256 d686f731a5ceb3ef58f94ef37321e5455d2f806c97df904cf5d018a03762ef23, frozen
2026-11-23T02:10:24Z, before any number of this lane. Not blind (disclosed in the criteria). Three post hoc amendments,
none changing a rule or word (`AMENDMENTS.md`). Paper / light compute only: each script runs in about 1 s of CPU
(< 0.5 GB), the Lean check 33 s; no GPU, nothing touched while ESW1 part B runs. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

| | canonical | alt |
|---|---|---|
| known answers KA1-KA3 | PASS | PASS |
| **spec word** | **DWARF DEFICIT CONFIRMED** (8 / 8 dwarf cells SHORT) | **DWARF DEFICIT CONFIRMED** (8 / 8) |
| scaling reading | CARRIED BY THE LAW'S X(x_k) | CARRIED BY THE LAW'S X(x_k) |
| **screen** | **NO CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES** | same |
| MUTATE MU1 (demand x 0.6) | spec -> NO DWARF DEFICIT; screen -> A CANDIDATE MEETS...: **bites** | same |
| Lean (DRQ1.lean, 5 theorems) | compiles (exit 0); DRQ1_MUTATE.lean fails (exit 1): **bites** | |

Said plainly:
- **The deficit is large and resolution makes it larger.** At the exact masses, at the finest complete rung, dwarfs miss
  4-13 M_b of charge inside R_k (D 0.53-0.78). That is 0.10-0.26 dex too little g at R_k (up to 0.31 at D_ext), 2-5 times the law's 0.054 dex
  tightness.
- **It is the law's own scaling.** The dust phase delivers a nearly mass-independent fraction of its 59.49 M_b inside R_k
  (rung-0 slope of that fraction -0.02 to -0.04). The law's demand X(x_k) grows toward low mass as about M_b^(-0.17),
  because x_k = R_k / r_M ~ M_b^(1/3 - 1/2). So D ~ M_b^(+0.13 to +0.16) at rung 0 and M_b^(+0.24 to +0.26) resolved.
  This is the old mismatch between the baryonic Tully-Fisher scaling (M_b ~ v^4) and a dust halo (M ~ v^3), here at a
  fixed charge per retained baryon.
- **The charge is there; it sits too far out.** At 9.4 the missing charge is 16-43 % of what already lies between R_k and
  R_zv, and 34-58 % of the k-crossed part of it. Nothing new has to be supplied. Charge has to move inward, and
  the inner profile is shorter still: D 0.36-0.71 at R_k / 2.
- **Only one route meets the spec, and only outside the record's ranges.** A mass-dependent retention with F_b 0.02-0.06
  in dwarfs, below the record's floor 0.0909, meets it. That amends rule 5 ("59.5 M_b at every mass"). It is ΛCDM's own
  answer to the Tully-Fisher relation carried into form B.
- **Three routes stay open on paper:** an energy sink at the k-th crossing, post-switch inward transport from the shell, and
  earlier dwarf formation. Every other route reads CANNOT or ALREADY CLOSED.

## 2. The spec: deficit at the exact masses (`drq1_spec.out`, part 1)

dN = X(x_k)(1 - D) in units of the galaxy's own M_b. D_gen is rung 0 at the exact mass. D_best = D_gen x R_res, the
finest complete rung (CLA4 N2b / R0, six seeds). D_ext = x r_E3, CLA4's one finer step (E3 / R2, seeds 0 and 8).
D_ext2 = x r_E3^2, one more equal step; the trend has not stopped, so this is the carried bound. The resolution factors:
- R_res 0.847 / 0.810 / 0.805 / 0.775 for (z 0, k 2) / (z 0, k 3) / (z 0.3, k 2) / (z 0.3, k 3);
- r_E3 0.924 / 0.926 / 0.878 / 0.881 in the same order;
- the same on both footings.
Sources and flags:
- 9.4 = CLA4 exact kernel, moved from the seeds' own mass (9.36-9.49) with the rung-0 slope beta_0.
- 9.0 = CLA3 rung-0 fit, flagged: old kernel, and 9.4's resolution factors are applied.
- 10.45 = CLA2 P1 fit, flagged: old kernel, no ladder.

| footing | log M_b | z | k | R_k kpc | X(x_k) | D_gen / D_best / D_ext / D_ext2 | dN [M_b] at best (gen .. ext2); **spec = ext** | dlog g(R_k) best / ext |
|---|---|---|---|---|---|---|---|---|
| canonical | 9.0 | 0 | 2 | 31.1 | 25.02 | 0.703 / 0.596 / 0.550 / 0.509 | 10.1 (7.4 .. 12.3); **11.2** | -0.214 / -0.246 |
| canonical | 9.0 | 0 | 3 | 24.4 | 19.50 | 0.719 / 0.582 / 0.539 / 0.499 | 8.2 (5.5 .. 9.8); **9.0** | -0.220 / -0.251 |
| canonical | 9.0 | 0.3 | 2 | 25.3 | 20.23 | 0.736 / 0.592 / 0.520 / 0.457 | 8.3 (5.4 .. 11.0); **9.7** | |
| canonical | 9.0 | 0.3 | 3 | 19.8 | 15.71 | 0.762 / 0.591 / 0.520 / 0.459 | 6.4 (3.7 .. 8.5); **7.5** | |
| canonical | 9.4 | 0 | 2 | 42.4 | 21.41 | 0.920 / 0.780 / 0.721 / 0.666 | 4.7 (1.7 .. 7.2); **6.0** | -0.103 / -0.135 |
| canonical | 9.4 | 0 | 3 | 33.2 | 16.69 | 0.930 / 0.753 / 0.698 / 0.646 | 4.1 (1.2 .. 5.9); **5.1** | -0.115 / -0.146 |
| canonical | 9.4 | 0.3 | 2 | 34.4 | 17.30 | 0.850 / 0.684 / 0.601 / 0.528 | 5.5 (2.6 .. 8.2); **6.9** | |
| canonical | 9.4 | 0.3 | 3 | 26.9 | 13.43 | 0.833 / 0.646 / 0.569 / 0.501 | 4.8 (2.2 .. 6.7); **5.8** | |
| alt | 9.0 | 0 | 2 | 31.1 | 27.55 | 0.638 / 0.541 / 0.500 / 0.462 | 12.7 (10.0 .. 14.8); **13.8** | -0.254 / -0.286 |
| alt | 9.0 | 0 | 3 | 24.4 | 21.48 | 0.652 / 0.528 / 0.489 / 0.453 | 10.1 (7.5 .. 11.8); **11.0** | -0.260 / -0.291 |
| alt | 9.0 | 0.3 | 2 | 25.3 | 22.28 | 0.668 / 0.538 / 0.472 / 0.415 | 10.3 (7.4 .. 13.0); **11.8** | |
| alt | 9.0 | 0.3 | 3 | 19.8 | 17.31 | 0.692 / 0.536 / 0.472 / 0.416 | 8.0 (5.3 .. 10.1); **9.1** | |
| alt | 9.4 | 0 | 2 | 42.4 | 23.58 | 0.836 / 0.708 / 0.654 / 0.605 | 6.9 (3.9 .. 9.3); **8.2** | -0.143 / -0.175 |
| alt | 9.4 | 0 | 3 | 33.2 | 18.39 | 0.844 / 0.683 / 0.633 / 0.586 | 5.8 (2.9 .. 7.6); **6.8** | -0.155 / -0.186 |
| alt | 9.4 | 0.3 | 2 | 34.4 | 19.07 | 0.771 / 0.621 / 0.545 / 0.479 | 7.2 (4.4 .. 9.9); **8.7** | |
| alt | 9.4 | 0.3 | 3 | 26.9 | 14.81 | 0.756 / 0.585 / 0.516 / 0.454 | 6.1 (3.6 .. 8.1); **7.2** | |

Notes on the table:
- At 10.45 (z 0, k 2 / 3), D is 1.163 / 1.179 canonical (dN -2.3 / -2.0, a surplus) and 1.054 / 1.068 alt.
- Bracket B assumes the resolution fall is universal. Then 10.45 also drops: D_ext 0.88-0.91 canonical, 0.80-0.83 alt;
  D_ext2 0.82-0.84 / 0.74-0.76. No ladder exists at 10.45 to decide between the brackets.
- At 9.4, CLA4's six seeds at rung 0 sit above CLA3's and CLA2's rung-0 fits (0.920 vs 0.786 / 0.726 canonical, z 0
  k 2). So D_best at 9.4 is, if anything, generous.

**Radius range** (`drq1_spec.out`, part 1b; medians over runs; dN at each run's own D x r_E3):

| set | dN / charge in [R_k, R_zv] (phi_zv) | dN / its k-crossed part (chi_zv) | dN / charge in [R_k, r_ta] | word |
|---|---|---|---|---|
| CLA4 N2b 9.4, canonical | 0.16-0.35 | 0.34-0.45 | 0.08-0.16 | IN THE SHELL, CROSSED (4 / 4) |
| CLA4 N2b 9.4, alt | 0.24-0.43 | 0.43-0.58 | 0.12-0.19 | IN THE SHELL, CROSSED (4 / 4) |
| CLA3 rung 0 9.0 (flagged), canonical | 0.34-0.51 | 0.67-0.79 | 0.14-0.23 | IN THE SHELL, CROSSED |
| CLA3 rung 0 9.0 (flagged), alt | 0.42-0.65 | 0.88-1.02 | 0.18-0.29 | z 0: NOT CROSSED (1.02); z 0.3: CROSSED |

The shape of the shortfall, D(r) = delivered / law:

| set | R_k / 4 | R_k / 2 | R_k | R_zv |
|---|---|---|---|---|
| 9.4 N2b | 0.19-0.42 (4-6 of 6 runs inside 2 r_conv) | 0.36-0.71 | 0.55-0.83 | 0.56-0.63 |
| 9.0 rung 0 (flagged) | 0.55-0.70 (all inside 2 r_conv) | 0.58-0.67 | 0.57-0.69 | 0.45-0.51 |

So the shortfall is not confined to R_k. It is as large at R_k / 2 (Delta log g -0.14 to -0.36 at 9.4, -0.16 to -0.20 at 9.0),
and at 9.4 it grows inward (cusp-like dust against the law's isothermal X(x) ~ x). The inner shape is
resolution-dependent and not resolved. The law's charge inside R_zv (52-78 M_b) is at or above the whole supply
X_s = 59.49 at the dwarf cells, so the law cannot hold out to R_zv in dwarfs whatever happens. The spec is posed inside
R_k.

## 3. Scaling: the law the missing piece must follow (`drq1_spec.out`, part 2)

- Rung-0 slope of log D on log M_b (five points: CLA3 9.0 and 9.4, CLA4 R0, CLA2 9.4 and 10.45):
  - beta_0 = +0.153 / +0.155 (z 0, k 3 / k 2), +0.134 / +0.141 (z 0.3), on both footings;
  - jackknife +0.096 to +0.185.
- Resolved, with bracket A (dwarfs x R_res r_E3): beta_A = +0.24 to +0.26 (jackknife +0.10 to +0.30).
- The law's own slope: beta_law = -d log X(x_k) / d log M_b = +0.170 to +0.172 (rows; R_k ~ M_b^0.334, i.e. tied to the
  halo, and r_M ~ M_b^0.5).
- The delivered dust fraction F_k = C(<R_k) / C(<r_ta):
  - slope -0.015 to -0.039 at rung 0 (essentially mass-independent);
  - +0.067 to +0.091 at the D_ext level, which is the dwarf-only resolution fall.
  - Word: **CARRIED BY THE LAW'S X(x_k)** (|beta_F| <= 0.5 |beta_0|, every cell).

**The missing piece's law** (D_ext level, bracket A):

    dN(M_b) / M_b = X(x_k(M_b)) - X_s F(M_b),   F(M_b) = 10^(a_F) (M_b / 1e10)^(beta_F)

| cell | a_F | beta_F | dN = 0 at log M_b* | dN/M_b at 8.0 / 9.0 / 9.4 / 10.0 / 10.45 (resolution band at 9.0, 9.4) |
|---|---|---|---|---|
| canonical z 0 k 2 | -0.594 (F 0.255) | +0.067 | 10.21 | +25.6 / +12.0 (8.5..13.0) / +7.6 (3.8..8.7) / +1.8 / -2.1 |
| canonical z 0 k 3 | -0.705 (F 0.197) | +0.079 | 10.21 | +20.4 / +9.7 / +6.2 / +1.4 / -1.7 |
| canonical z 0.3 k 2 / k 3 | -0.695 / -0.815 | +0.088 / +0.091 | 10.22 / 10.25 | 9.0: +10.4 / +8.3; 9.4: +6.7 / +5.4 |
| alt z 0 k 2 | -0.594 | +0.067 | 10.38 | +29.3 / +14.6 (11.0..15.6) / +9.8 (6.0..10.8) / +3.5 / -0.6 |
| alt z 0 k 3, z 0.3 k 2 / k 3 | as canonical | as canonical | 10.38-10.41 | 9.0: +11.7 / +12.5 / +9.9; 9.4: +7.9 / +8.4 / +6.8 |

Equivalently, the needed supply multiplier m_D = 1/D ~ M_b^(-0.24 to -0.26): 1.12-1.16 at log M_b 10 canonical, 1.23-1.28
alt. The missing piece has to:
- grow toward low mass like X(R_k / r_M), i.e. like M_b^(-1/6) in the deep regime, minus a constant;
- vanish at log M_b 10.2 (canonical) / 10.4 (alt);
- turn negative above that. RRG1 already found that sign change: giants hold a surplus inside R_k.

## 4. Candidate screen (`drq1_words.out`)

| candidate | word (both footings) | one-line reason |
|---|---|---|
| (a1) DEX1's exchange scaled up in small halos | **CANNOT** | conserves N: it pays energy at fixed charge (DEX1 RESULT.md:43; ACT2 RESULT.md:21, 24). Concentrating dN needs a sink of 2.7-5.9 M_b v_f^2 on top of ACT2's positive switch work 3.3-10.2, which is the opposite sign |
| (a2) reversed exchange: energy sink at the k-th crossing (dark energy absorbs) | **NOT EVALUABLE ON PAPER** | the k-crossed charge outside R_k covers dN (chi_ta <= 0.45 at 9.4; <= 0.92 at 9.0 flagged); whether a sink pulls it inside R_k needs a run (section 5) |
| (b1) extra supply from beyond r_ta / the environment | **ALREADY CLOSED** (and not needed) | counted once, 59.5 M_b from the galaxy's own Lagrangian sphere (closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md:19-20); supply routes for the amount closed (closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:60-61); dN is at most 0.29 of the charge already in [R_k, r_ta] |
| (b2) local draw from [R_k, R_zv] (HYF1's hybrid, which holds the forest) | **NOT EVALUABLE ON PAPER** | IN THE SHELL, CROSSED at 9.4 (chi_zv <= 0.58); 9.0 flagged marginal (alt z 0 chi_zv 1.02). The action does not pick the junction (JNC1 RESULT.md:20-25), so post-switch transport needs a run |
| (c) earlier formation for dwarfs | **NOT EVALUABLE ON PAPER** | the NFW concentration (and sigma(M) at k ~ 1 / Mpc, via (1 + z_f) ~ c) must rise by q = 1.09-2.12 for D 0.794 at 9.4 and 1.70-3.53 for D 1; at 9.0 (flagged) q is 2.15-3.55, with 2 of 8 cells > 3. That is a new primordial ingredient beyond the CMB-fixed spectrum (sigma_8 0.835), scale-dependent so that 10.45 is not pushed over 1.26. The forest decides |
| (d) mass-dependent retention (charge per retained baryon) | **CAN MEET THE SPEC (BELOW THE RECORD'S F_b FLOOR)** | F_b,req is 0.030-0.060 (D 1) and 0.043-0.084 (D 0.794) at the N2b runs' own mass (about 9.48), and 0.021-0.036 (D 1) at 9.0 (flagged). The record's floor is 0.0909 (RTN1 FROZEN_CRITERIA.md:34-35). It amends rule 5 (THEORY_ASSEMBLED:19-20), and the 0.054 dex tightness needs sigma(log F_b) <= 0.085-0.087 dex at fixed M_b. The halo is rescaled self-similarly, so the inward-growing shortfall at R_k / 2 is not fixed |
| (e1) mass-dependent switch count k | **CANNOT** | D_best is flat in k: the best over k = 1-3 is 0.780 at 9.4 z 0 (canonical; thin against 0.794) and 0.603 at 9.0 z 0 (flagged); alt is lower. ESW1 part A agrees |
| (e2) mass-dependent stiffness mu_in | **CANNOT** | stiffness at fixed N changes the state of the charge (dust part to div P), not where it is (ACT2 RESULT.md:21-24) |
| (f1) the switched core's own gravity pulling more in | **CANNOT** | Gauss: rearranging inside R_k leaves C(<R_k) and the pull at R_k unchanged; held charge gravitates as the same mass |
| (f2) baryonic contraction | **CANNOT** | the runs already carry the baryons as a central point, the most concentrated case |
| (f3) the resolution fall being an artefact | **CANNOT** | even rung 0 at 9.0 gives 0.638-0.719 < 0.794 |
| (f4) later epoch / more time | **CANNOT** | z 0 is the observed epoch; at 9.0, D_best is flat from z 0.3 to z 0 (0.592 to 0.596 canonical) |
| (f5) tides / environment | **CANNOT** | tides strip the outer charge first; they cannot add charge inside R_k |

Arithmetic on the printed medians (canonical z 0 k 2): the retention (d) needs is F_b about 0.036 at 9.0, 0.060 at 9.4,
and >= 0.0909 by 10.45. That is F_b rising roughly as M_b^0.5 at the dwarf end.

## 5. Recommended next simulation (when the GPU is free; about 1.5 h)

Test (a2) and (b2) together with a crossing-triggered energy sink in CLA4's code. In cla4_nbody.py, copied:
- when a particle's pericentre count reaches k = 2, scale its velocity relative to the halo centre by sqrt(1 - eps);
- eps in {0.25, 0.5}.
Runs:
- 9.4 seeds 0, 8, 19 at R2 (~280 s each);
- 9.0 draws 1, 3, 6 at R2, plus R2 controls there (~200 s each);
- one 10.45 draw at R2 per eps, so the giants are not pushed above 1.26;
- one N2b check at 9.4 seed 0 (~1,230 s).
That is about 5,300 s.
Report:
- D_2 and D_3 at 9.0 and 9.4, z 0 and 0.3;
- D(r) at R_k / 2;
- the energy removed in M_b v_f^2, against DEX1's K-DESI / xi-band check with the sign reversed.

Frozen success line for that lane (suggested):
- dwarf cells at D_ext >= 0.794;
- 10.45 <= 1.26;
- removed energy inside the xi band.
Route (c) needs a boosted-P(k) build of the forest at HYF1's scale (about 2.4 h, 9.4 GB peak), which does not fit beside
it. Run it second.

## 6. Falsification reading

Inside the record's ranges no candidate meets the spec. Under form B with C*, the record's ΛCDM-like dust phase and one
charge share per retained baryon (59.5 M_b at every mass), the dwarfs (log M_b 9.0-9.4) cannot stand on the law. The
predicted shortfall in g is:
- 0.10-0.26 dex at R_k at the finest complete rung (up to 0.31 at D_ext);
- 0.14-0.36 dex at R_k / 2.
Both are 2-7 times the law's 0.054 dex tightness, and both grow with resolution. SPARC radii lie inside R_2 and R_3 (CPF1
RESULT.md:91), and observed dwarfs sit on the law. So the dwarf shortfall says this:
1. **The empirical law is not refuted.** It is the data. What fails is form B's delivery picture at dwarf masses: the halo
   as the dust its own region gathered, standing on the law after the switch.
2. **The failure is structural, not numerical.** It is the law's X(x_k) ~ M_b^(-1/6) demand against a mass-independent
   dust fraction. Any second law has to supply a charge that scales like the baryonic Tully-Fisher relation, not like a dust
   halo.
3. **The only route that meets it on paper** is a retention of baryons that rises with mass (F_b 0.02-0.06 in dwarfs). That
   is ΛCDM's own explanation of the Tully-Fisher relation reimported. It makes the law's tightness a fine-tuning of baryon loss
   (sigma <= 0.085 dex), and it does not fix the inward-growing shortfall.
4. **What would keep form B whole:** the sink or post-switch transport route (section 5), or earlier dwarf formation that the
   forest allows. If those fail too, form B's dust-delivered halo is refuted at log M_b <= 9.4 on both footings, and the law
   would need its charge from a mechanism not in the record.

Caveats, carried:
- CLA4's word was NO VERDICT (KA-S: the smooth control also falls with softening).
- No rung is converged, and the bound D_ext2 is a rule, not a limit.
- 9.0 rests on CLA3's old kernel with 9.4's resolution factors.
- 10.45 has no ladder; bracket B would make giants short too.
- The inner D(r) lies inside 2 r_conv.
- The retention screen assumes self-similar rescaling. It ignores the halo concentration's own mass dependence.

## 7. Known answers and MUTATE

| check | result |
|---|---|
| KA1: CLA4 geometric means (D_2, D_3) | canonical R0 0.949 / 0.959, R2 0.800 / 0.771, N2b 0.804 / 0.776, E3 0.627 / 0.573; alt R0 0.861 / 0.870, R2 0.726 / 0.699, N2b 0.730 / 0.704; per-seed N2b canonical D_2 0.601, 0.660, 1.055, 0.777, 0.967, 0.859: **PASS** (printed decimals) |
| KA2: RRG1 row canonical z 0 k 2 9.4 | X(x_k) 21.408 = demand 21.408; demand - C_R_k 4.716: **PASS** |
| KA3: CLA3 9.0 fits / CLA2 P1 10.45 fits (canonical z 0) | 0.703 / 0.719 and 1.163 / 1.179: **PASS** |
| MUTATE MU1 (demand x 0.6) | spec DWARF DEFICIT CONFIRMED -> NO DWARF DEFICIT; screen -> A CANDIDATE MEETS THE SPEC (f3); (d) -> PARTLY BELOW THE FLOOR; (e1) -> NOT EVALUABLE: **BITES** (`drq1_spec_MUTATE.out`, `drq1_words_MUTATE.out`) |
| Lean | DRQ1.lean (Q1 X^2 + X = x^2; Q2 dN > 0 iff D < 1; Q3 g short iff D < 1; Q4 the resolution chain lowers D; Q5 the 9.0 spec value 25.02 (1 - 0.5504) in [11.24, 11.26]) compiles with `lake env lean` from fable_independent_2026/lean_2026 (exit 0; warnings only, `compile.txt`). DRQ1_MUTATE.lean (Q5 claims >= 12.00) fails: unsolved goals, exit 1 (`compile_MUTATE.txt`). Algebra only; no word is certified |

## 8. Files (all in this folder)

- Criteria and amendments: FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md.
- drq1_spec.py -> drq1_spec.out / .json, run_main.txt; MUTATE: drq1_spec_MUTATE.out / .json, run_MUTATE.txt.
- drq1_words.py -> drq1_words.out / .json, run_words.txt; MUTATE: drq1_words_MUTATE.out / .json, run_words_MUTATE.txt.
- Lean: DRQ1.lean, DRQ1_MUTATE.lean, compile.txt, compile_MUTATE.txt.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
