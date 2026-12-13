# QW6_LAW_REGRADE · REPORT — the seventeen-row card under both law closures

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_LAW_REGRADE`, qwen_4_push wave 2026-12-12.
Frozen criteria `FROZEN_CRITERIA.md`, commit `10d271ee79`, committed ALONE before any script,
number or capture existed in this folder. Branch main; pathspec commits only; read-only on every
other lane and record file.

**This lane adopts nothing and changes no gate word.** It re-runs the record's own harnesses
under the second law closure and prints the two tallies side by side. kappa = 1/2, the share
5.41 and L* are FITTED. Footings are never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt
`a0 = 1.1312e-10 m/s^2`, every cell per footing.

## 0 · The verdict, in the words the ledger allows

**CARD LAW-DEPENDENT — one row moves, on one footing.**

G12 (the Gaia DR4 Milky Way curve) reads **PASSES / PASSES** under the canonical closure and
**FAILS (canonical) / PASSES (alt)** under the half-capacity closure. The deciding number is
LFL1's like-for-like vector delta: `chi2_best halo - chi2_formB` = **-0.475** canonical under
CAN and **-9.094** canonical under QUAD; the frozen label boundary is `delta <= -9.00`
("PREDICTED HALO PREFERRED", i.e. the rival is preferred), and G12's own requirement is that
"LFL1 does not prefer the rival". The QUAD curve crosses that line by 0.094. The alt footing
stays LEVEL (`-3.529`). Everything else keeps its frozen word on both footings.

The crossing is marginal and is flagged as such: scaling the QUAD RM-v curve by **+0.5 %**
returns the canonical label to LEVEL (`delta -8.596`); the crossing sits between +0.0 % and
+0.5 % of the curve. It is a real crossing of the record's own scorer on the record's own
data, not a rounding artefact — but a 0.6 % curve change would erase it (DEPARTURES D5).

## 1 · The two closures

| id | rest state | g(gbar) | nu(y), y = gbar/a0 | high-g offset |
|---|---|---|---|---|
| **CAN** | `gbar = g^2/(g+a0)` | `(gbar + sqrt(gbar^2 + 4 a0 gbar))/2` | `1/2 + sqrt(1/4 + 1/y)` | `+a0` |
| **QUAD** | `g^2 - gbar^2 = a0 gbar` | `sqrt(gbar^2 + a0 gbar)` | `sqrt(1 + 1/y)` | `+a0/2` |

AG4_law_from_action (`argon_push/AG4_law_from_action/`, Lean `T2`, `T3`, `T4`, `T7_n2_quadratic`,
`T7_n2_not_canonical`) is the source of both: CAN is the unique static rest state of the frozen
S2 action; QUAD is the n=2 half-capacity rest state, "a DIFFERENT theory". The lane takes that
classification as given and does not re-prove it.

Closure identities (control C4, `law_closures.py`): at `gbar = a0`,
`nu_CAN = 1.618033988749895` and `nu_QUAD = 1.4142135623730951`; at `gbar/a0 = 1e6` the offsets
are `0.9999989999909381 a0` and `0.49999987506601684 a0`; at `gbar/a0 = 1e-10` both roots are
`sqrt(a0 gbar)` to `5e-6` and `5e-11`; `nu_QUAD(y) < nu_CAN(y)` on the frozen grid
`y in {1e-6,...,1e6}` (min difference `5.0e-7`, max `0.499625`); the CAN polynomial evaluated
at the QUAD root is nonzero (`-gb^(3/2) sqrt(a+gb) + gb^2`); both closures use the same `a0`
per footing.

## 2 · The seventeen rows, side by side

Class: **D** = the deciding number reads the closure; **N** = no closure call on the deciding
path. Every N row is listed as UNAFFECTED with the line of its harness that shows the closure
absent (or off the deciding path). Words are the record's; this lane issues none.

| row | cls | CAN number (both footings where they differ) | QUAD number | word CAN → QUAD |
|---|---|---|---|---|
| **G0b** | D | `C_law/M_b = 8.9683 / 9.8998` (the run's own `Claw_k3/M_b`); `A5 = 0.603238 / 0.546476`; shortfall `1.657721x / 1.829906x` | `C_law/M_b = 8.516948 / 9.444233`; `A5 = 0.635204 / 0.572836`; shortfall `1.574297x / 1.745699x` | NO-GO → NO-GO |
| **G1** | D | max `Q2 = 1.8563e-34 / 1.5798e-34 s^-2`; margin to `5.2e-27` = `2.80e7x / 3.29e7x` | max `Q2 = 3.3485e-34 / 2.8571e-34 s^-2`; margin `1.55e7x / 1.82e7x` | PASSES → PASSES |
| **G2** | D | bare-law pooled `S4 = 1.147 / 1.207`; canonical floor `1.1614`, gap `0.0144`; alt in band but bins `chi2 84.5` fails | `S4 < 1.147 / 1.207` by I4 (pointwise `nu_QUAD < nu_CAN`; pooled S4 is a positive-weight mean); gap `> 0.0144` can | FAILS → FAILS |
| **G3** | N | `gamma-1 = 0` at O(GM); Mars `0.173` of bound | same (a0-free) | PASSES → PASSES |
| **G4** | N | `|dv/c| <= 5.1e-32 / 6.2e-32` | same (derivative structure) | PASSES → PASSES |
| **G5** | N | slip `<= 5.9e-15`; `M_lens/M_dyn = 1` to `6.5e-5` | same (a0-only predicted ratio) | PASSES → PASSES |
| **G6** | D | NGC 2419 central cell: AQUAL `5.794 / 5.967`, 24 pc `5.526 / 5.620` km/s (obs `4.771`); floor `21.68 / 22.85` pc; L* = 25 pc | AQUAL `5.270 / 5.396`, 24 pc `5.183 / 5.273` km/s; ratio `0.910 / 0.904`; every sigma falls, the floor cannot rise | PASSES → PASSES |
| **G7** | N | no particle species | same | PASSES → PASSES |
| **G8** | N | G8a/b/c by criterion B; A beside | same (kinetic/health structure) | PASSES → PASSES |
| **G9** | N | `alpha1 = alpha2 = 0`; leaf tilt `1.7e-7` | same (derivative structure) | PASSES → PASSES |
| **G10c** | D | AGC delta `-0.726512 / -0.765158`; HUD median `-0.646572 / -0.686134`, CI `[-0.7355,-0.5703] / [-0.7742,-0.6086]` | AGC delta `-0.702499 / -0.743033`; HUD median `-0.611578 / -0.650660`, CI `[-0.7056,-0.5434] / [-0.7460,-0.5837]`; line `-0.10` | FAILS → FAILS |
| **G11a** | N | `+0.142 / +0.139` dex, `+6.2 / +6.0 sigma` | same (the adopted layout's outer mass is the 5.41 NFW share; `Mph` caps only inside `x_set`) | FAILS → FAILS |
| **G12** | D | LFL1 `chi2_F 7.716 / 7.014`, halo `7.241`, delta `-0.475 / +0.227`, LEVEL / LEVEL | `chi2_F 16.335 / 10.770`, halo `7.241`, delta `-9.094 / -3.529`, **PREDICTED HALO PREFERRED / LEVEL** | **PASSES/PASSES → FAILS (can) / PASSES (alt)** |
| **G13a** | N | ZN4 `+4.408/+4.074` can, `+4.407/+4.070` alt; `|Z| <= 2` | same (BASE Z reads the ZN1 native shape and the 5.41 share, not the law) | FAILS → FAILS |
| **G14** | N | likelihood `3732.7558` vs LCDM `3732.7550`; a fit | same (a fit; no closure call) | PASSES → PASSES |
| **G15** | N | `gamma-hat 1.1375 / 1.1575`; label UNDECIDED | same (measured gamma-hat; data-only label) | NOT DECIDED → NOT DECIDED |
| **G16** | D | RM-v band `45.06-67.37 / 45.97-68.74` Msun/pc^2; exact-field band `70.84-84.92 / 75.00-89.34`; exact-field errors `2.02 / 3.91` | RM-v band `43.26-64.21 / 44.06-65.28`; exact-field band unchanged; exact-field errors unchanged `2.02 / 3.91` | NOT DECIDED → NOT DECIDED |

## 3 · The two tallies, side by side

| closure | footing | PASSES | FAILS | NOT DECIDED | NO-GO | total |
|---|---|---|---|---|---|---|
| **CAN** | canonical | **10** (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14) | **4** (G2, G10c, G11a, G13a) | **2** (G15, G16) | **1** (G0b) | 17 |
| **CAN** | alt | **10** (same rows) | **4** (same rows) | **2** (same rows) | **1** (G0b) | 17 |
| **QUAD** | canonical | **9** (the ten minus G12) | **5** (G2, G10c, G11a, G12, G13a) | **2** (G15, G16) | **1** (G0b) | 17 |
| **QUAD** | alt | **10** (same as CAN) | **4** (same as CAN) | **2** (same as CAN) | **1** (G0b) | 17 |

The canonical-tally control reproduces the record's adopted **10 / 4 / 2 / 1** exactly on each
footing (C2). The literal-frozen reading is **10 / 5 / 2** beside it (G0b and G13a both FAILS),
never pooled with the adopted one. Under QUAD the literal reading on the canonical footing
becomes **9 / 6 / 2**; it is printed beside and is not the adopted tally.

## 4 · The one moved row, in full

**G12 — Gaia DR4 Milky Way curve.** Requirement (QW5_GATE_PATHS Table M1, CLOSURE_SHEET):
"no MWB1 row EXCLUDED and LFL1 does not prefer the rival". The lane rebuilds the sealed CFG553
RM-v curves with KAP1/KDR4's own `vc_rmv` (baryon model, `s` envelope, `Mtab`, `zc`, EFE-free
RM-v) under each `nu`, substitutes them into MWB1's sealed prediction dictionary (the five
`B1_s` variants at the P2 and P5 radii, and the six scalar bands), and re-runs LFL1's own
`score` on MWB1's `frozen/sb1_dr4_mwb1.json` measurement with the same halo model, same
covariance, same `R0` set, same minimisation. The CAN run reproduces the record: `chi2_F
7.716` vs `7.72`, halo `7.241` vs `7.24`, alt `7.014` vs `7.01`, both LEVEL.

The QUAD RM-v curve is **2.7-6.0 % low** (0.940-0.973 of CAN over the P2/P5 grids; at
the P2-grid midpoint `0.9403-0.9407`, at the P5 midpoint `0.9602-0.9650`). After the same
`s`/`R0` marginalisation:

| footing | chi2 form B CAN → QUAD | halo | delta CAN → QUAD | LFL1 label CAN → QUAD |
|---|---|---|---|---|
| canonical | `7.716 → 16.335` | `7.241` | `-0.475 → -9.094` | LEVEL → **PREDICTED HALO PREFERRED** |
| alt | `7.014 → 10.770` | `7.241` | `+0.227 → -3.529` | LEVEL → LEVEL |

MWB1's own vector row stays NOT DIAGNOSTIC in every cell; no MWB1 row is EXCLUDED in either
closure, so the move is carried by LFL1's "does not prefer the rival" clause alone. The
canonical `s` best-fit moves `1.0252 → 1.0661` (the fit absorbs part of the drop) and the
chi2 still doubles.

**Sensitivity (same scorer).** Scaling the QUAD curve: `0.980 → delta -11.259`, `0.990 →
-10.141`, `0.995 → -9.609`, `1.000 → -9.094`, `1.005 → -8.596 (LEVEL)`, `1.010 → -8.115`,
`1.020 → -7.203`. The crossing is between `1.000` and `1.005`: a **+0.5 %** curve change
returns LEVEL. The move is real at the frozen curve and the frozen threshold, and it is
**marginal**; the report carries both facts (DEPARTURES D5).

## 5 · The other changed numbers (words do not move)

- **G0b**: the law's charge capacity falls by 5.0 % / 4.6 % (can / alt); `A5` rises from
  `0.6032` to `0.6352` and from `0.5465` to `0.5728`, still far below 1; the shortfall falls
  from `1.658x` to `1.574x` and from `1.830x` to `1.746x`. NO-GO on both closures.
- **G1**: the n=2 kernel is the canonical Route F kernel with `xe -> 2 xe` (the rest-state
  derivative `1/(1-2u)^2` vs `1/(1-u)^2`); the Cassini quadrupole grows by `1.80x / 1.81x`,
  to `3.35e-34 / 2.86e-34 s^-2`, still `1.55e7x / 1.82e7x` inside `5.2e-27`. PASSES.
- **G10c**: the weaker law moves both offsets toward the line: AGC delta `-0.727 → -0.702`
  (can) and `-0.765 → -0.743` (alt); HUD median `-0.647 → -0.612` and `-0.686 → -0.651`, with
  upper 95 % `-0.543 / -0.584`. Still `0.44-0.48 dex` above the `-0.10` line. FAILS.
- **G16**: the law-free exact-field reading is unchanged (`2.02 / 3.91` errors; bands
  `70.84-84.92 / 75.00-89.34`); the RM-v band moves down by 3-4 %
  (`45.06-67.37 → 43.26-64.21` can; `45.97-68.74 → 44.06-65.28` alt). The word is fixed by
  decision 12-07n and does not move.
- **G6**: the central cell's sigma falls by 6.2 % / 6.0 %; the floor direction is down (a
  weaker law cannot require a longer screen), so L* = 25 pc stays above the floor. The full
  LG-grid floor is OPEN (D10's 989 s production, not rerun).
- **G2**: the pointwise inequality I4 is strict, so the bare-law pooled `S4` falls; the
  canonical gap to `1.1614` widens beyond `0.0144`. The exact QUAD pooled value needs ASG1's
  two-body kernel table rebuilt — OPEN (named).

## 6 · The unaffected rows, with the reason

- **G3** (`V3W w1_ppn.py`): `gamma-1 = 0` at O(GM) is derived from the action's `Psi`
  equation; the Mars `0.173` is a0-free (`|p| = GM/L*^2`). No closure call on the deciding
  path.
- **G4** (`V3W w2_c6_rerun.py`): `c_T = c` is the derivative structure; `W_rem` is
  non-derivative and does not enter the GW speed.
- **G5** (`V3W w3_lensing.py`): `Psi1 = Phi1` at O(GM) is structural; the predicted
  `|M_lens/M_dyn-1| = 2 a0 R (1+|ln|)` is a0-only, not the interpolation.
- **G7** (owner decision 11-09): no particle species; an ontology clause.
- **G8** (`H2N5`/`H2N3`): G8a/b/c are the kinetic/health structure (H1-H3, Pi^6 blend); the
  `u`-dependence of `W_rem` does not enter the tested operator.
- **G9** (`AX1`/`V3S`): `alpha1 = alpha2 = 0` at `beta = 0` is the preferred-frame structure
  of the derivative terms.
- **G11a** (`FBR1`/`RGK1`): the adopted layout's outer mass at 0.5-1.1 Mpc is the 5.41 NFW
  share; `Mph` caps only inside `x_set`, so the deciding outer ESD is law-free. The text
  contains `Mph`; the deciding path does not.
- **G13a** (`QW5_CLUSTER_U_DYN`/OTA1/ZN1): the BASE Z statistic reads the ZN1 native shape
  and the 5.41 share; the U-shape candidate is an ingredient, not the row. No closure call on
  the BASE path.
- **G14** (`CJ1` scorecard): the CMB rows hold for the content with 5.41 fitted; a fit, not a
  law prediction.
- **G15** (`DP3` outcome map): `gamma-hat 1.1375 / 1.1575` is measured; the label is data-only
  (D15).

## 7 · Controls, twins, and what is proved

| item | measured | verdict |
|---|---|---|
| C1 per adapter | G0b exact (`Claw_k3/M_b`); G1 exact `0.0`; G10c `8.4e-7 / 2.2e-16`; G12 `7.716/7.241`; G16 `2.02/3.91`; G2 gap; G6 OPEN | PASS / OPEN(G6) |
| C2 canonical tally | `10 / 4 / 2 / 1` on each footing, total 17 | PASS |
| C3 footing separation | 7 D rows carry both footings as separate keys | PASS |
| C4 identities I1-I6 | six of six | PASS |
| C5 no absolute path | `0` hits in committed md/json/out | PASS |
| C6 law scan | every D row's cited code has a closure call; G7/G14 none | PASS |
| C7 no re-adjudication | every CAN word equals the record's frozen word | PASS |
| twins T1-T8 | 8/8 FAIL on content | 8/8 FAILED AS REQUIRED |
| controls C1-C6 | 6/6 PASS | 6/6 PASS |

**PROVED (scope)** for this lane's statements: the two closures are the stated functions; the
canonical tally is the record's 10/4/2/1; G0b, G1, G10c and G12 are exact recomputations with
the record's own harnesses (CAN reproduces to the printed precision); G16's exact-field numbers
are law-free and its RM-v band is an exact recomputation; G2's word is certified by I4 and the
record's own band; G6's word is certified by the direction of the central-cell change.

**PROVED MODULO named steps**: G2's exact QUAD pooled `S4` (ASG1's kernel); G6's exact D10 LG
floor (the 989 s production); G16's pulsar sigmas (PSR1's 2D field solve).

## 8 · What would change the verdict

- If LFL1's `delta <= -9` boundary were moved (it is frozen at -9), G12 would not move. The
  lane does not move it.
- If the QUAD RM-v curve were 0.5 % higher (e.g. a different baryon-scale convention), G12
  would stay LEVEL. The lane uses the record's own `vc_rmv` and sealed baryon model; the
  +0.5 % sensitivity is printed.
- Any other row's word would need its own frozen line crossed; none is.

## 9 · Open steps, named

1. **G2 exact QUAD pooled S4** — rebuild ASG1's `gamma_avg` two-body kernel table with the n=2
   law. The word is already certified; this is the exact beneath-number.
2. **G6 full D10 LG floor** — rerun the 989 s production with the patched `_pflux`; the central
   cell says the floor cannot rise, but the exact 21.68/22.85 pc shift is not computed.
3. **G16 pulsar sigmas** — rerun PSR1's 2D field solve under QUAD; the exact-field numbers are
   law-free, the RM-v band is done.
4. **G12 fragility** — a 0.5 % curve-convention change returns LEVEL. If the owner wants a
   robust G12 word, the LFL1 boundary or the curve convention is the lever; this lane moves
   neither.
5. **G11a/G13a path proofs** — the class N rests on the adopted layout / ZN1 shape being
   law-free on the deciding path. A future candidate that reads `Mph` at the deciding radius
   would make those rows D.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
