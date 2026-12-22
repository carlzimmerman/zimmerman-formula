# NWT2 INVENTORY: what the record already solves for a moving source, and what is missing

Written before any NWT2 number. Paths are from the repo root; line numbers where a single line carries the statement.

## 1. The statement to check

HSX `SYNTHESIS.md`, "What exactly is missing" 1(a) and side finding 1: "The record has no solution for a body moving through
form B's clock." It rests on SFR1 `RESULT_A5.md` ("No khronon solution co-moving with a galaxy is on record").

**Correction, plainly: that statement is wrong as worded.** The record holds moving-body solutions, linear and nonlinear, for
the Sun, for hosted dwarfs, for isolated dwarfs and for a Milky Way mass. Two of them (XFI1, X10) are exactly this question.
What is true is narrower; it is in section 3.

## 2. What is on record

| lane | body | clock | stiffness | result |
|---|---|---|---|---|
| X15 `rebuild_2026_10_22/X15_c1_preferred_frame/README.md` S0-5 | point, any w | uncharged, linear | mu_K = 0 | moving source is GR with bare G; w -> 0 and beta -> 0 do not commute |
| KFR1 L2, L3, L4 | point, any w | uncharged, linear | any mu_K | charge exists only where it is static in the clock's far frame; flow delta V/w = (R_A/2r)(cot(theta/2), 1) |
| KFR1 F1, KA3 | none | falling clock in perturbed FRW | any with P = 0 | the clock obeys dust's geodesic equation; velocity differences decay as 1/a |
| MVS1 Part A | point, any Mach | uniform charge, linear | mu_K = 0 and 1e9 | below Mach 1 the hedgehog is carried, above it only a focusing wake |
| PNX1 S-fall / S-hold | point | free / held by hand | any | free clock: GR. Held clock and moving source: INCONSISTENT without a holder |
| AC11, AC12 | the Sun | Galactic charge, linear and kinematic | mu_K = 0 | no verdict; kinematic halo not self-consistent |
| AC15, MS1 to MS3 | the Sun | Galactic charge, nonlinear axisymmetric | mu_K = 0 | the wind sweeps the static hedgehog away |
| XF1 `closure_2026_11_08/XF1_moving_host_field` | hosted dwarfs, group / cluster members | host's standing clock, nonlinear | mu_K = 0 | 99.86 to 100 % of the phantom swept; Newtonian |
| **XFI1** `closure_2026_11_30/XFI1_moving_isolated_dwarf` | **isolated galaxies, log M_b 8.5 to 10.8, 150 to 600 km/s** | **cosmic clock blowing through the halo from t = 0**, nonlinear | mu_K = 0 | swept Newtonian (as frozen NOT EVALUABLE, post hoc SWEPT); Milky Way mass only at 600 km/s, the rest stalled. Stage A: **the action's wind is not the peculiar velocity**, the falling clock shares the bulk flow |
| **X10** `rebuild_2026_10_22/X10_caustics_comoving/README.md` | **Milky Way and M31 masses, 75 and 45 km/s** | **halo boosted with the galaxy, clock at rest outside**, nonlinear Lagrangian | mu_K = 0 | the halo follows its galaxy (D-FOLLOW 0.99 to 1.02); a wake line folds behind it after about 4 Gyr; the front folds after about 11 Gyr |
| KSD1 | Milky Way satellites | the host's standing clock | both | cannot hold a clock of their own beyond R_A |
| FCG1 section 3 | 45 SPARC group members | data | none | members follow the law as non-members do (+0.003 +- 0.018 dex); the action-only reading predicts -0.14 / -0.16 |
| MSP1 | the Sun, SEF2's window | another member (lambda_s) | none | not form B |

## 3. What is truly missing

1. **Which speed counts, as a number.** XFI1 shows the wind is not the CMB speed and quotes only the decoupling-era slip
   (0.03 km/s). That is the slip at one point. A galaxy is an extended patch: its mean velocity and the velocity of the
   clock at 1 to 3 turnaround radii differ through tides. No lane computed that difference.
2. **A Milky Way mass at moderate speed, starting from its own halo.** XFI1 started with the wind already blowing through the
   halo, and stalled there. X10 started co-moving, but only at 45 and 75 km/s, graded folds, and not the boost.
3. **Anything at the adopted stiffness, mu_K = 1e9 per Mpc, beyond linear order.** Every nonlinear run above is at mu_K = 0.
   At 1e9 the action's clock is pressureless on all galactic scales, and the static law is itself not a solution
   (JDB1 Case A: the standing state exists only inside 324 AU). Rule 6 supplies the layout. So "does motion spoil the law"
   first needs "does the action hold it at rest", and the record's answer at 1e9 is no.
4. **The history.** No lane follows a clock-borne halo being assembled while its surroundings drift past.

The parallel lane MBF (`closure_2026_12_21/MBF_moving_body_form_b/`) was opened the same evening for a body in a uniform clock
at rest. NWT2 does not read its work; the two overlap in item 2.
