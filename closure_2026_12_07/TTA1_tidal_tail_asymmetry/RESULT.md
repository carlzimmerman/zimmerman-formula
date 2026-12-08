# TTA1 result: in form B's static field the tidal-tail asymmetry does not switch on across L*, and no prediction describes the open-cluster counts

Criteria `FROZEN_CRITERIA.md` + `TTA1_INPUTS.md` (origin c2a0341f16), committed alone before any script or number.
Scripts and departures D1-D13 (after an independent Opus review) committed before the first full run (local 26f0ef0aa6).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. **L* = 25 pc stays ADOPTED.** REST reading only (under CQ2's MOVE
reading form B is Newton, 0 by construction). Adopts nothing. No line here says the data confirm, support or rule out a
theory. Question from the outside model Neon, graded, not assumed.

## Words

**Frozen run: NOT EVALUABLE (stage 1), so stage 2 NOT EVALUABLE; and MUTATE M1 NOT CAUGHT, which by the frozen rule
fails the lane.**
- K3 failed: in a uniform field the law's self-force on the cluster is 8.2 % of the radial-field value, against a 5 %
  line (all four cases). Every other gate passed (K1, K2, K4-K8; 0 unconverged solves).
- M1 did not flip the SIGN word. The mirror itself was exact (Hyades A_U +0.00047 -> -0.00047; K7 1.7e-13). But SIGN is
  read as the sign of A_U - A_N, and Newton's own asymmetry (+0.00078) is larger than the law's, so U - N stays
  negative after the mirror (-0.00025 -> -0.00130). The fault is M1's design (D2's flip condition was not met), not
  the code.
- M2 (the stage-2 grader) CAUGHT, exit 1. Lean `TTA1.lean` exit 0; `TTA1_MUTATE.lean` (one word flipped) exit 1.

**Amendment A1 (POST HOC, written after the numbers were read; `tta1_a1.py` / `.out`).**
- K3 is a radial-resolution artefact: |F_u / F_r| = 0.082 / 0.060 / 0.055 at Nt 16 / 32 / 64, and **0.020 at nper 34
  (PASS)**, at r_t 10 and 100 pc alike.
- Its size on the deciding numbers: A_U - A_N at r_t 100 pc moves from -0.0025 to between -0.0013 and -0.0017. The
  lines below are 0.035, 14-70 times the largest number they grade.
- Under A1 the frozen rules are re-applied to the frozen run's numbers (nothing recomputed):

| | canonical | alt |
|---|---|---|
| open class r_t 7-14 pc: max \|A_U - A_B\| (eps 0.1) | 0.00050 | 0.00064 |
| word (line 0.035) | **NO POWER (STATIC PROXY)** | **NO POWER** |
| halo class r_t 50-100 pc (solar circle): max \|A_U - A_B\| | 0.00287 | 0.00379 |
| word | **NO POWER** | **NO POWER** |
| switch fraction s = (B - N)/(U - N), r_t 5 ... 150 pc | -0.07 ... -0.78 ... +0.26 | -0.05 ... -0.64 ... +0.28 |
| word | **NO SWITCH** (s < 0 from 5 to 100 pc) | **NO SWITCH** |
| SIGN (A_U - A_N at r_t 10 pc) | -0.00025: TRAILING RICHER (relative to Newton) | -0.00035: same |
| stage 2, open clusters: chi2 N / U / B on 4 dof | 65.03 / 65.10 / 65.01 (p 2.5e-13) | 65.03 / 65.14 / 65.02 |
| word | **NOT EVALUABLE (NEITHER DESCRIBES THE DATA)**, not FRAGILE | same |
| stage 2, halo class | **NOT EVALUABLE (NO DATA)** (Pal 5 only) | same |

## What form B's static field does to cluster tails (stage 1)

- **Everything is small at the solar circle.** With the Galaxy's actual field there (x_e = 2.14 / 1.77), Newton's L1/L2
  asymmetry is Delta_N = +1.55e-4 at r_t 10 pc (A_N +0.0008), rising as r_t (+2.3e-3 at 150 pc). This is the Galaxy's
  third-order tidal term (K5: within 10 % of the analytic estimate).
- **The unscreened law is LESS lopsided than Newton, not more.** A_U - A_N = -0.00025 / -0.00035 at r_t 10 pc and
  -0.0038 / -0.0053 at 150 pc. The reason: in a uniform field the law has its own second-order odd term, Delta_U =
  -7.9e-5 at r_t 10 pc (K3's information line), and it opposes the Galactic gradient term. So the static field of the
  record's law (AQUAL, mu = x/(1+x)) gives no leading-tail excess of the kind Kroupa et al. claim.
- **Form B sits slightly on Newton's far side.** B25 - N is +0.00006 at r_t 10 pc and up to +0.0010 at 40-50 pc: form B's
  deeper well with Newton-like odd part. s < 0 from 5 to 100 pc; s reaches +0.26 / +0.28 only at 150 pc. There is no
  switch-on across L* in this mechanism.
- **Neon's split by r_t is not form B's split.** What the screen acts on is the size of the mass distribution, not the
  tidal radius. Halo globulars at their own R_GC (E_mid Galaxy):

| cluster (a = rh_l) | A_N | A_U (the law) | A_B (L* 25 pc) | canonical / alt |
|---|---|---|---|---|
| Pal 5 (a 20.4 pc, saddle 63 pc) | +0.0032 | +0.0002 / -0.0002 | +0.0049 / +0.0050 | |
| NGC 5466 (a 9.6 pc, saddle 102 pc) | +0.0012 | **-0.039 / -0.042** | +0.00004 / +0.0002 | |
| NGC 288 (a 5.8 pc, saddle 100 pc) | +0.0009 | **-0.036 / -0.040** | -0.0006 / -0.0005 | |

  The unscreened law crosses the 0.035 line for NGC 5466 and NGC 288 (the trailing tail richer), but form B is
  Newton-like for both: their mass sits inside L*, so the screen holds even though r_t is about 100 pc. Neon's premise
  "r_t >= L* -> unscreened" fails for form B.
- **The L* sweep (information; L* stays 25 pc).** At r_t 10 pc, B - N stays within -0.0003 ... +0.0002 at every L* from
  0.5 to 50 pc, so tails give no handle on L*. Marks from C6's printed numbers: Cassini passes at every swept L* (Q2 2.1e-29
  at 0.5 pc, extrapolated, against 9.0e-27; Route N bound 0.069 / 0.063 pc). Mars fails below L* = 10 pc (0.996 of its
  bound at 10 pc) and Saturn below 5 pc. The wide-binary prediction stays Newtonian (gamma_v - 1 < 1e-3) for L* >= 5 pc
  and does not at L* <= 2 pc. So the planets, not Cassini, are what bound a smaller L*.
- Gates: K2 reproduces P5T1 (Delta_N +6.4413e-04, dA +0.00145); K4 <= 0.0004; K6 r faces 6.8e-6 x_e, theta 1.6e-3 (the
  grid's truncation); K7 1.7e-13. D5: halving rout at r_t 100 / 150 pc moves the numbers by <= 2e-5.

## The data (stage 2, under A1)

| cluster (P23 Table 1) | n_l / n_t | A_obs | from Newton | C-SEL second catalogue difference |
|---|---|---|---|---|
| Hyades | 351 / 190 | +0.298 +- 0.041 | +7.2 sigma | 0.095 (Thomas et al. 2023) |
| Coma Ber | 348 / 292 | +0.088 +- 0.039 | +2.2 sigma | 0.266 (Fuernkranz 2019 inner tails) |
| Praesepe | 384 / 449 | -0.078 +- 0.035 | -2.3 sigma | 0.344 (Roeser & Schilbach 2019 inner tails: opposite sign) |
| NGC 752 | 163 / 135 | +0.094 +- 0.058 | +1.6 sigma | 0.05 (default) |

- All three predictions are about +0.0005 to +0.0009 for every open cluster. They are indistinguishable from each other
  (power 0.0004 against sigma 0.035) and from zero. The data are not: chi2 65 on 4 dof for all three, so NEITHER.
- Only 1 of 4 clusters has A_obs - A_N with the sign of A_U - A_N.
- The word holds at eps 0.05 and 0.2 and with C-SEL 0.05 (not FRAGILE). With the second-catalogue C-SEL sigma, p is
  0.041-0.043 for all three, just under the 0.05 line. That is printed, not a word change.
- The selection spread is itself large: Praesepe's whole-tail CCP count is trailing-rich, while its inner-tail catalogue
  is leading-rich.
- An encounter or bar origin is not excluded by this lane (C-GMC / BAR). Thomas et al. 2023 find a bar gives q about 1
  for the Hyades. Zhou et al. 2026 find bar plus spirals give some asymmetry, but not the near-loss of one tail.
- **Pal 5 (information).** A_obs = -0.163 +- 0.027 (Ibata 2017, corrected; the trailing tail richer). Predictions: N
  +0.003, U +0.000, B +0.005. None describes it either, as P5T1 forecast ("something form B and Newton would both have to
  explain the same way").
- **U-lit (another team's code, never in a word).** Kroupa et al. 2022's QUMOND N-body gives q_50-200 between 0.6 and
  2.5 with orbital phase, an asymmetry this static proxy does not show for the record's law. Thomas 2018's MOND Pal 5
  gives a leading arm less populated by 0.7-0.82. Whatever produces those is dynamical (escape and orbit history), not
  the static barrier computed here.

## What this means

- In form B's static field the L1/L2 barrier asymmetry is at most a few 1e-4 in A for open clusters and at most about
  0.004 for clusters out to r_t 150 pc at the solar circle. It does not switch on across L*.
- Neon's proposed L* test cannot be run with this mechanism, and its premise (r_t sets the screen) is not form B's.
- The published open-cluster asymmetries (the Hyades at +7 sigma) are described by none of Newton, the law or form B as
  static barriers. Two possibilities stay open: a dynamical, N-body effect, or something else (selection, encounters).
- A form-B N-body of open clusters would be the next step, if anyone wants one. It is not built here.

## What this lane leaves out

Coriolis, the vertical (disc) tide, eccentric orbits, disc shocks, the bar, GMCs and any N-body. MOVE reading. The
escape proxy eps mapping is a forecast device (P5T1), not a tail model.

## Files

- `FROZEN_CRITERIA.md`, `TTA1_INPUTS.md`, `DEPARTURES.md` (D1-D13).
- `tta1_stage1.py`, with `.out` / `.json` (frozen run) and `tta1_stage1_MUTATE.out` (M1).
- `tta1_a1.py` / `.out` (Amendment A1, post hoc).
- `tta1_stage2.py`: `tta1_stage2.out` (frozen: NOT EVALUABLE); `tta1_stage2_A1.out` / `.json` (A1); and
  `tta1_stage2_A1_MUTATE.out` / `.json` (M2, exit 1).
- `make_lean.py`, `TTA1.lean` / `TTA1_lean.out` (exit 0), `TTA1_MUTATE.lean` / `TTA1_MUTATE_lean.out` (exit 1).
