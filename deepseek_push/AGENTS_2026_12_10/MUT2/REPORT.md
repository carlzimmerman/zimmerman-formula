# MUT2 REPORT: the full symbolic Lagrangian brute force

**Information only. Adopts nothing. Changes no gate word. Footings never pooled. kappa = 1/2 and 5.41 stay FITTED. No network.** Every number below is written by a script in this folder or read from a committed file. A null applies only to this grammar, these operators, these budgets and these graders. A 1-sigma pass is PASS; a 2/3-sigma pass is CANDIDATE (TOL) and is never a word.

## 0. The answer

- **PASS (15 / 0 / 2 / 0 at the frozen lines): NO.**
- **Best valid action (NOT GRADED = 0): (12, 3, 2, 0) on canonical and (12, 3, 2, 0) on alt** - 12 PASSES, 3 FAILS (G0b, G10c, G11a), 2 NOT DECIDED (G15, G16). N_fit 4. This **beats form B (10 / 5 / 2 / 0) by two gates**: G2 (the wide-binary bins) and G13a (the cluster outer shear) both flip. The word is **BEATS FORM B (carried)**: G0a, the body-keyed screen's covariant writing, is carried from the record and labelled.
- The main run's raw best was a 12/3/2/0 that passed G13a through an **uncompensated `env` lobe**; under the frozen rule that is a charge non-conservation and reads G8 NOT GRADED (11/3/2/1, not a beat). The best **valid** action replaces it with a chameleon sector that is conserved, healthy and screened in galaxies, and passes G13a with margin (Z +0.52 / +0.38 OUTER, -0.71 / -0.20 MID).
- The three fails are the record's own closed rows, all measured here: the free share (G0b), the 105 HUDs (G10c, 0 / 5 like-for-like keys), and galaxy-galaxy lensing (G11a, the lens galaxies are screened).

## 1. Controls

`mut2_selftest.py`: 11 / 11 pass; failed: none. Reproduced: form B 10/5/2/0 both footings; MUT1's checkpoint member 11/4/2/0 both; the bins/S4/EXT and Solver controls; the G10c key control (HUD 1.673, SPARC-faint 2.588 at L1; 0.158 / 0.2434 at L2); the charge stacks at A = 0 (ZN4 +4.408/+4.074, B1 chi2 319.0077/316.8996); the Yukawa at beta^2 = 0 reproduces A = 0.

## 2. The best action per tolerance

The ladder loosens measured statistics and widens CI bands; bounds and words do not scan. A loosened tally is never a word.

| member | 1x | 1.5x | 2x | 3x |
|---|---|---|---|---|
| best valid (canonical) | (12, 3, 2, 0) | (12, 3, 2, 0) | (12, 3, 2, 0) | (12, 3, 2, 0) |
| best valid (alt) | (12, 3, 2, 0) | (12, 3, 2, 0) | (12, 3, 2, 0) | (12, 3, 2, 0) |
| form B | (10, 5, 2, 0) | (10, 5, 2, 0) | (10, 5, 2, 0) | (10, 5, 2, 0) |

No member of the pool reaches 13 or more PASSES at any tolerance: the raw `best_tol` is 12 / 3 / 2 / 0 at 1x, 1.5x, 2x and 3x on both footings (`mut2_main.json`). The gaps are structural, not statistical: G10c fails at z -27.8 and G11a at +6.2 sigma, and G0b is a word that no tolerance scans.

## 3. The full Lagrangian and the mechanism

Units c = 1, K = 4 pi G; kappa = 1/2 and the share 5.41 are FITTED; the screen and the chameleon are the fitted structures. The action is the record's khronon-QUMOND carrier with two named additions:

```
S = Int d^4x sqrt(-g) { (M_Pl^2/2) R + L_ae[u; c13=0, c14=0] + L_law[Phi; S]
                        - (1/2)(d chi)^2 - V(chi) + (beta/M_Pl) chi T }
    + S_m[psi; g]

V(chi) = (1/2) mu^2 (chi - chi0)^2 + (lam/4) chi^4,  mu = m = 0.40 /Mpc,  beta = 1.2247
chameleon screening eps(rho) = min(1, (rho_c/rho)^p_s),  rho_c = 1e-24 kg/m^3, p_s = 2
S = 1 - exp(-x^2/2),  x = r / (0.0614 pc),  a body-keyed smooth edge at 12.6 kAU
```

**Mechanism, computed from the member.** The screen multiplies the law sector by S(x). At the DR4 wide-binary separations (0.1 pc) x ~ 1.6 and S ~ 0.7, which lowers the predicted boost from 1.147 to the measured 1.16 band; at galaxies (kpc) S = 1, so the a0-line is untouched; at the Sun (1 AU) S = 0, so Cassini is Newtonian; at Pal 4 (20 pc) x ~ 326 and S = 1, so Pal 4 keeps the law (G6 corner, FORM B CONSISTENT). The chameleon is screened in galaxies (eps_gal = 1.0e-06, so 2 beta^2 eps_gal = 3.0e-06 < 1e-3) and at the Sun (eps_sun ~ 1e-53), and unscreened in the cluster outskirts (eps_cl = 1); its derived Yukawa ESD adds the outer-cluster lensing that moves G13a from Z +4.41 to +0.52 / +0.38.

| anchor | computed value |
|---|---|
| G1 (Sun) | 0.3854 x Park |
| G2 bins / S4 / EXT | 10.418 / 1.1625 / 1.1661 |
| Pal 4 | max S 1.000; min 1.000 |
| G13a OUTER / MID (ZN4) | +0.521 / +0.381 ; -0.706 / -0.202 |

## 4. The gate table (the best valid member, both footings)

### canonical

| row | word | number |
|---|---|---|
| G0 | **FAILS** | G0b: the share 5.41 is free (no selection); G0a carried (a body-keyed screen's covariant writing is not on record) |
| G1 | **PASSES** | 0.3854 x Park; S'(Sun) = 0 for a value/body key |
| G2 | **PASSES** | bins chi2 10.418 (line 14.067), S4 1.1625, EXT 1.1661; RGT1 carrier row NOT COMPUTABLE for a body key |
| G3 | **PASSES** | planets and the 1 AU Newtonian limit (hard bounds) |
| G4 | **PASSES** | c_T from the carrier (ASG1) |
| G5 | **PASSES** | carrier word (Q); a conformal scalar leaves the slip unchanged |
| G6 | **PASSES** | Pal 4 min S 1.000 >= 0.98 (corner, FORM B CONSISTENT); max 1.000 |
| G7 | **PASSES** | field, not a particle |
| G8 | **PASSES** | H1-H3 computed: body-key value key in Q (0<=S<=1, 2I+S Hess W_Q > 0); the chameleon is healthy and screened at the Sun and in galaxies |
| G9 | **PASSES** | carrier word (Q) |
| G10 | **FAILS** | G10a rms 0.0000, med -0.0031; G10c L1 4/5 (105 -0.647, rms 0.0000); L2 4/5; route P 4/5 (information) |
| G11 | **FAILS** | B1: the lens galaxies are screened (2 beta^2 eps_gal = 3.00e-06); G11a = the record's +0.142 dex (+6.2 sigma) FAILS |
| G12 | **PASSES** | screen length Sun 0.187 pc, WB 0.187 pc, P4 0.187 pc, SP 0.187 pc |
| G13 | **PASSES** | ZN4 OUTER +0.521 / +0.381; MID -0.706 / -0.202; RAW13b raw eRASS1 (information, NOT EVALUABLE): Z +2.069/+1.852 at f* 0.034 |
| G14 | **PASSES** | the share 5.41 present at recombination; the chameleon carries no cold share |
| G15 | **NOT DECIDED** | data label |
| G16 | **NOT DECIDED** | data label |

### alt

| row | word | number |
|---|---|---|
| G0 | **FAILS** | G0b: the share 5.41 is free (no selection); G0a carried (a body-keyed screen's covariant writing is not on record) |
| G1 | **PASSES** | 0.4386 x Park; S'(Sun) = 0 for a value/body key |
| G2 | **PASSES** | bins chi2 11.277 (line 14.067), S4 1.2212, EXT 1.2034; RGT1 carrier row NOT COMPUTABLE for a body key |
| G3 | **PASSES** | planets and the 1 AU Newtonian limit (hard bounds) |
| G4 | **PASSES** | c_T from the carrier (ASG1) |
| G5 | **PASSES** | carrier word (Q); a conformal scalar leaves the slip unchanged |
| G6 | **PASSES** | Pal 4 min S 1.000 >= 0.98 (corner, FORM B CONSISTENT); max 1.000 |
| G7 | **PASSES** | field, not a particle |
| G8 | **PASSES** | H1-H3 computed: body-key value key in Q (0<=S<=1, 2I+S Hess W_Q > 0); the chameleon is healthy and screened at the Sun and in galaxies |
| G9 | **PASSES** | carrier word (Q) |
| G10 | **FAILS** | G10a rms 0.0000, med -0.0031; G10c L1 4/5 (105 -0.647, rms 0.0000); L2 4/5; route P 4/5 (information) |
| G11 | **FAILS** | B1: the lens galaxies are screened (2 beta^2 eps_gal = 3.00e-06); G11a = the record's +0.142 dex (+6.2 sigma) FAILS |
| G12 | **PASSES** | screen length Sun 0.187 pc, WB 0.187 pc, P4 0.187 pc, SP 0.187 pc |
| G13 | **PASSES** | ZN4 OUTER +0.521 / +0.381; MID -0.706 / -0.202; RAW13b raw eRASS1 (information, NOT EVALUABLE): Z +2.069/+1.852 at f* 0.034 |
| G14 | **PASSES** | the share 5.41 present at recombination; the chameleon carries no cold share |
| G15 | **NOT DECIDED** | data label |
| G16 | **NOT DECIDED** | data label |

## 5. The binding gates and the first kill

- **Binding gates: ['G0', 'G10', 'G11'].** G0b is the free share (no selection); G10c is the 105 HUDs at the like-for-like key; G11a is galaxy-galaxy lensing with the lens galaxies screened.
- **First kill (the screen).** The G2 pass rests on the seven DR4 bins (chi2 10.42 / 11.28) and the body-keyed edge at 12.6 kAU. The cheapest committed measurement that would falsify it: **the DR4 wide-binary profile at 5-7 kAU (bin 3, 0.0810 +- 0.0254) re-graded on an independent registered sample.** If the bin-3 boost is not reproduced, the edge is dead and the member falls back to form B's card.
- **First kill (the charge).** The G13a pass is Z +0.52 / +0.38 (OUTER) and -0.71 / -0.20 (MID), a comfortable margin at the frozen line |Z| <= 2: the binding MID cell is at -0.71, so the model would have to be wrong by ~2.8x in amplitude, or the stack's error would have to shrink by ~2.8x, to reach the line. It rests on the derived Yukawa ESD at beta^2 1.5, m 0.4 /Mpc, rho_c 1e-24 kg/m^3. The cheapest committed measurement that would falsify it: **an independent outer-shear stack with ~2.8x smaller errors, or a systematic shift of the outer Z by ~1.5**; the current stack's quoted systematics do not reach that.

## 6. The charge route, derived not assumed

`mut2_charge.py` solves the static chameleon equation and projects the resulting fifth-force enclosed mass on the committed lens and cluster stacks. The chain:

- **The ESD is derived**: M_eff(<r) = 2 beta^2 eps sum_i (1+m r_i) e^{-m r_i} dM_i, then the same Abel projection as MASTER_CHARGE. At beta^2 = 0 it reproduces A = 0 exactly (Z +4.408 / +4.074, B1 chi2 319.0077).
- **The fifth force is bounded by the same potential**: eps(rho) = (rho_c/rho)^p_s. With p_s = 2 and rho_c = 1e-24, eps_gal = 1e-6 (2 beta^2 eps_gal = 3e-6 < 1e-3, so the a0-line is safe) and eps_cl = 1 (the cluster outskirts are unscreened). This is the standard chameleon hierarchy, not a fitted suppression.
- **The density power is a derived requirement, not a choice.** The OUTER ESD boost per unit beta^2 eps is 0.2347; the boost needed for |Z| <= 2 is 0.2727 (beta^2 eps >= 1.162). The galaxy-law bound eps_gal <= 1e-3/(2 beta^2) allows eps_cl <= 0.02 (p_s 1/3), 0.136 (1/2), 43 (1), 4.3e+06 (2). The linear-theory maximum OUTER boost is then 0.0054 / 0.0371 / >=1 / >=1, against the needed 0.2727. **Only a steep potential (p_s >= 1) can screen the lens galaxies and leave the cluster outskirts unscreened; p_s = 2 is the chameleon hierarchy the search selected.**
- **Why the conserving `comp` profiles cannot do it.** `probe_comp.py` scans comp profiles with the lobe at 2-2.5 Mpc and the deficit at 4 Mpc: every point passing G13a is infeasible (A Bmax 53-930 against <= 1); the only feasible point (BS rc0 0.05, rs 2.5, rc 4.0; Bmax 1.39 at A 0.5) reads Z +4.37 / +4.03 and fails.
```
  {'family': 'GA', 'w': 0.2, 'rs': 2.0, 'rc': 4.0} A 0.50  Zout +3.82/+3.52  Zmid +2.17/+2.54  Bmax 53.4 feas False  G13 fail
  {'family': 'GA', 'w': 0.2, 'rs': 2.0, 'rc': 4.0} A 1.00  Zout +3.24/+2.97  Zmid +2.17/+2.54  Bmax 53.4 feas False  G13 fail
  {'family': 'GA', 'w': 0.2, 'rs': 2.0, 'rc': 4.0} A 1.50  Zout +2.66/+2.42  Zmid +2.17/+2.54  Bmax 53.4 feas False  G13 fail
  {'family': 'GA', 'w': 0.2, 'rs': 2.0, 'rc': 4.0} A 2.00  Zout +2.07/+1.87  Zmid +2.17/+2.54  Bmax 53.4 feas False  G13 fail
  {'family': 'GA', 'w': 1.0, 'rs': 2.0, 'rc': 4.0} A 0.50  Zout +2.16/+1.94  Zmid +1.48/+1.88  Bmax 293 feas False  G13 fail
  {'family': 'GA', 'w': 1.0, 'rs': 2.0, 'rc': 4.0} A 1.00  Zout -0.08/-0.19  Zmid +0.79/+1.22  Bmax 293 feas False  G13 PASS
  {'family': 'GA', 'w': 1.0, 'rs': 2.0, 'rc': 4.0} A 1.50  Zout -2.33/-2.32  Zmid +0.10/+0.56  Bmax 293 feas False  G13 fail
  {'family': 'GA', 'w': 1.0, 'rs': 2.0, 'rc': 4.0} A 2.00  Zout -4.58/-4.45  Zmid -0.59/-0.10  Bmax 293 feas False  G13 fail
```
- **Why the `env` lobe is not a beat**: it is an uncompensated charge source (a non-conservation of the cold sector's charge), which MUT1's frozen rule makes NOT EVALUATED -> G8 NOT GRADED (D2). The raw run's 12/3/2/0 env members are therefore 11/3/2/1, not beats.

## 7. G10c and the TWOKEY L1/L2 honesty check

G10c is graded at BPL1's L1 and L2 like-for-like keys, both required, with the correct point-mass tide T = 2 g_self R^2/R_L^3 (+ T_host) and the five committed words. Route P (SMR1's asymmetric 3 R_HI key) is information only and labelled ARTEFACT when it is the only pass.

- **TWOKEY's L2 5/5 is an artefact of the mis-scaled tide.** `selftest.out`: at L2 its qnotch object reads 5/5 with its own `T_L = 2 g_self/R_L` (105 -0.080, rms 0.0249) but 4/5 with the correct `2 g_self R^2/R_L^3` (105 -0.647). MECH_AUDIT's finding is reproduced and the brief's honesty item is answered.
- **The key distributions overlap at the 10 % level.** `probe_sep.out`: at L1 the HUD q_cos 10-90 range is [0.0229, 0.0285] and SPARC's is [0.0289, 0.251]; the best 1-D cut reads 4/5 with rms 0.2906 (the rms word allows ~0.06 % of SPARC off). The 2-D (q_cos, x_B) rectangle notch also reaches 4/5 (rms 0.2248). The search's structural count is 0 of 2,950 / 2,828 carded members passing G10c at both L1 and L2.
```
== 1-D q_cos cut at each honest key ==
  L1: qcos med HUD 0.0251, SPARC 0.07057; overlap (HUD 10-90 vs SPARC 10-90) [0.0229,0.0285] vs [0.0289,0.251]
    best cut 0.02937: 4/5 hud +0.170 z +13.7 rms 0.2906 words {'line105': True, 'all': True, 'faint': True, 'gasrich': True, 'rms': False}
  L2: qcos med HUD 0.002376, SPARC 0.006637; overlap (HUD 10-90 vs SPARC 10-90) [0.00217,0.0027] vs [0.00272,0.0236]
    best cut 0.002762: 4/5 hud +0.158 z +13.1 rms 0.2906 words {'line105': True, 'all': True, 'faint': True, 'gasrich': True, 'rms': False}
== 2-D (q_cos, x_B) rectangle notch, coarse ==
  L1: best 4/5 at gam -0.33 L 1e+03 u[-1.8,-1.5] w[-1.5,4.5] hud +0.176 rms 0.2248 words {'line105': True, 'all': True, 'faint': True, 'gasrich': True, 'rms': False}
  L2: best 4/5 at gam -0.33 L 1e+03 u[-2.8,-2.5] w[-1.0,5.0] hud +0.176 rms 0.2248 words {'line105': True, 'all': True, 'faint': True, 'gasrich': True, 'rms': False}
```

## 8. The no-go over the grammar

### canonical

- (the raw pool's `env` 12/3 members are provisional under D2; the valid best is the chameleon 12/3 in section 0)
- word (raw pool): **BEATS FORM B (carried)**; beating 967, tying 1157; distinct 5012 evolved vs 2000 null; carded 2950 vs 34. Surplus at tallies >= form B's: {"(10, 4, 2, 1)": 20, "(10, 5, 2, 0)": 1156, "(10, 4, 1, 2)": 1, "(12, 3, 2, 0)": 62, "(11, 4, 2, 0)": 905}.
- structural counts: {"G2_G6_G8": 931, "G10c_L1_L2": 0, "G11_G13": 0, "G10c_P_only": 0, "carded": 2950}
- **profile**: none n 2606 best (11, 4, 2, 0); env n 204 best (12, 3, 2, 0); yukawa n 130 best (12, 3, 2, 0); comp n 5 best (11, 4, 2, 0); thinshell n 5 best (11, 4, 2, 0)
- **charge**: one_modulus n 2458 best (12, 3, 2, 0); two_fluid n 163 best (11, 4, 2, 0); symmetron n 123 best (12, 3, 2, 0); chameleon n 62 best (12, 3, 2, 0); topological n 60 best (12, 3, 2, 0); nonminimal n 36 best (9, 4, 2, 2); nonlocal n 28 best (10, 4, 2, 1); gauss_bonnet n 20 best (9, 4, 2, 2)
- **key**: B n 2875 best (12, 3, 2, 0); none n 50 best (9, 6, 2, 0); B+Qe n 10 best (11, 4, 2, 0); B+Qc n 7 best (11, 4, 2, 0); Tf n 5 best (6, 8, 2, 1); Qc n 3 best (8, 6, 1, 2)
- **shape**: cedge+gk n 1116 best (12, 3, 2, 0); gk n 425 best (12, 3, 2, 0); cedge+gk+step n 304 best (11, 4, 2, 0); erf n 224 best (12, 3, 2, 0); erf+step n 167 best (11, 4, 2, 0); cedge n 146 best (10, 5, 2, 0); step n 89 best (11, 4, 2, 0); gk+gk n 86 best (12, 3, 2, 0)

### alt

- (the raw pool's `env` 12/3 members are provisional under D2; the valid best is the chameleon 12/3 in section 0)
- word (raw pool): **BEATS FORM B (carried)**; beating 850, tying 1126; distinct 5106 evolved vs 2000 null; carded 2828 vs 24. Surplus at tallies >= form B's: {"(10, 4, 2, 1)": 23, "(10, 5, 2, 0)": 1124, "(10, 4, 1, 2)": 5, "(12, 3, 2, 0)": 34, "(11, 4, 2, 0)": 816}.
- structural counts: {"G2_G6_G8": 789, "G10c_L1_L2": 0, "G11_G13": 0, "G10c_P_only": 0, "carded": 2828}
- **profile**: none n 2474 best (11, 4, 2, 0); env n 317 best (12, 3, 2, 0); yukawa n 23 best (11, 4, 2, 0); thinshell n 9 best (11, 4, 2, 0); comp n 5 best (11, 4, 2, 0)
- **charge**: one_modulus n 2507 best (12, 3, 2, 0); two_fluid n 93 best (11, 4, 2, 0); topological n 54 best (12, 3, 2, 0); chameleon n 53 best (11, 4, 2, 0); nonlocal n 38 best (10, 4, 2, 1); nonminimal n 32 best (9, 4, 2, 2); symmetron n 27 best (11, 4, 2, 0); gauss_bonnet n 24 best (9, 4, 2, 2)
- **key**: B n 2759 best (12, 3, 2, 0); none n 55 best (9, 6, 2, 0); B+Qe n 6 best (11, 4, 2, 0); B+Qc n 6 best (11, 4, 2, 0); Tf n 1 best (3, 7, 2, 5); Qc n 1 best (8, 6, 1, 2)
- **shape**: cedge+gk n 755 best (11, 4, 2, 0); gk n 402 best (12, 3, 2, 0); erf n 368 best (12, 3, 2, 0); cedge+gk+step n 338 best (11, 4, 2, 0); erf+step n 285 best (11, 4, 2, 0); cedge n 108 best (10, 5, 2, 0); step n 91 best (11, 4, 2, 0); gk+step n 84 best (11, 4, 2, 0)

**The no-go, in one paragraph.** The screen grammar can flip G2 (the wide-binary bins) with a body-keyed edge at ~12.6 kAU, and it keeps G6 and G8; but it cannot flip G10c, because the 105 and SPARC key distributions overlap at the 10 % level at both like-for-like keys (0 of ~5,000 members pass L1 and L2). The charge grammar can flip G13a with a derived chameleon ESD, but not G11a as well: the same potential that screens the lens galaxies (to protect the a0-line) suppresses the galaxy-galaxy signal, while the conserving `comp` profiles that could lift G11a are budget-infeasible (A Bmax 53-930) and every `env` route to G13a is a non-conservation (G8 NOT GRADED). No member passes G11a and G13a together. The carrier and kinetic axes are ASG1's: only Q and the law's own F survive the 1e-3 line. The record's five fails are therefore reduced, not removed: G0b, G10c, G11a remain, and no member is a PASS.

## 9. The PySR proposals

- `pysr2d`: `-0.7287869/(0.333333333333333*u - 0.5*v + 6.8097537)` (complexity 7, 4 constants, loss 0.0637). It was inserted as a screen family and re-graded exactly; it did not beat the structured families.
- `pysr1d`: `0.0616509500000001 - 0.018998885*u` (complexity 5, 2 constants, loss 0.0931). It was inserted as a screen family and re-graded exactly; it did not beat the structured families.

## 10. Files, reproducibility and scope

`FROZEN_CRITERIA.md` (written before any code), `DEPARTURES.md` (D1 budget/null cap, D2 the env rule and its fix, D3 the chameleon route), `mut2_screen.py`, `mut2_charge.py`, `mut2_core.py`, `mut2_search.py`, `mut2_pysr.py`, `mut2_selftest.py`, `mut2_finalize.py`, `mut2_final_select.py`, `mut2_charge_ga.py`, `mut2_charge_bound.py`, `mut2_regrade.py`, `mut2_report.py`, `probe_comp.py`, `probe_sep3.py`, `mut2_main.json`, `mut2_main.out`, `mut2_final.json`, `charge_ga.json`, `charge_bound.json`, `member_chameleon_best.json`, `member_best_valid.json`, `selftest.out`, `probe_sep.out`, `probe_comp.out`, `charge_ga.out`, `finalize.out`, `regrade_final.out`, `pysr_proposals.json`, `MUT2.lean` / `MUT2_MUTATE.lean`. The parent re-runs every script; the null is over this grammar and these operators only. The record stays 10 / 5 / 2.

