# RPS1 RESULT: form B's relativistic parameter space against data combinations

2026-12-02 (Gaia DR4 release day). Criteria, parameter list, combination map, gate table and engine committed alone first
(local 8e832f3fb8), then `rps1_scan.py` run once on the frozen table (`rps1_scan.out`, `rps1_scan.json`). Footings canonical
/ alt, never pooled. kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Cold dark energy is a gravitating field
component, never a particle. TEST lane, not blind: every gate number was on the record before the criteria. Adopts
nothing. Nothing here says the data favour the framework or LCDM.

## The words (PRIMARY scan, as frozen)

| | canonical | alt |
|---|---|---|
| **space** | **OPEN** | **OPEN** |
| adopted point (kappa 1/2, v3s mu_K < 0.1 per Mpc, k 3, XJ1, L* 25 pc, eta 1, f_hot 5.41) | **killed** by BBN_muK, Forest_muK and QAC1_glide (d 3.91 > z_crit 3.71) | **killed** by BBN_muK and Forest_muK |
| any axis PINNED | none | none |

**Said plainly.** As adopted (rules 5 and 6 are rules), form B is not ruled out as a relativistic family by the
combinations on the record, and no combination pins it: the space is OPEN on both footings. But the adopted point
itself does not survive. The dust stiffness of v3s (mu_K < 0.1 per Mpc) fails BBN (mu_K >= 8.89e6) and the forest
(mu_K >= 17) on both footings. This is carried from KD1 and FLH1; it is not new. Form B survives only with the cold
component in the pure-dust limit (mu_K >= 1e7 per Mpc on the grid), and in that limit what keeps the dust out of galaxies
is rule 6 alone. On canonical the frozen QAC1 glide also excludes kappa = 1/2.

**Take rule 6 away** (ACTION_ONLY: the action's own stiffness must keep the cold part out of galaxies) and the space is
**EMPTY on both footings**. BBN needs mu_K >= 8.89e6 per Mpc and KiDS hosts need mu_K <= 0.063 per Mpc. No grid value
survives. This is the record's "one length" (JCL1 section 5.2) reached again from the data side. **The relativistic
family holds together only through rule 6, which is not derived.**

## Surviving region per footing (PRIMARY; grid edges in brackets)

| axis | canonical | alt | pinned by |
|---|---|---|---|
| kappa | 0.525 - 0.945 [0.20, 1.20]; **1/2 excluded** | 0.435 - 0.785; 1/2 inside | KDR4 (DR4 curve) from above, QAC1 (DR4 glide) from below |
| log10 mu_K [per Mpc] | 7.0 - 9.0 (open above) | 7.0 - 9.0 (open above) | BBN from below; nothing above |
| log10 L* [pc] | 1.35 - 4.0 (open above) | 1.40 - 4.0 (open above) | outer globulars from below; Cassini graded only at 24-90 pc; nothing above 90 pc |
| f_hot | 2.2 - 8.0 (open above) | 2.2 - 8.0 (open above) | X-COP retained fraction (RB1) from below |
| eta (slip) | 0.5 - 1.5, every value | every value | W3 (KiDS) and HL3 (clusters) have no power over this range |
| k | {1, 2, 3} | {2, 3} | forest at flux level kills k = 1 on alt (frozen); k = 1 on canonical is NO VERDICT, not a pass |
| s, X, m_v, junction, n, b | UNTOUCHED | UNTOUCHED | no frozen, evaluated gate depends on them |
| fixed (GW speed, PPN gamma / beta / alpha, growth and CMB lensing) | pass | pass | - |

**The one combination that pins anything from both sides** is kappa: the DR4 self-built curve against the DR4 quasar
glide. These two DR4 Milky Way numbers disagree with each other at 2.7-3.9 sigma for every model (QAC1 red team,
7e57664522, post hoc). The kappa band is therefore the overlap of two measurements that do not agree, not a measurement
of kappa. On canonical it excludes 1/2 only because the glide is high. If the glide's exclusion is set aside as the red
team suggests, kappa = 1/2 survives on both footings (KDR4 alone: z 0.80 / 0.21).

## The other three scans (printed beside it, never the verdict)

| scan | canonical | alt | what changes |
|---|---|---|---|
| ACTION_ONLY (no rule-6 override) | **EMPTY** | **EMPTY** | mu_K: BBN >= 8.89e6 against KiDS hosts <= 0.063 per Mpc, gap +8.15 dex |
| CONDITIONAL_WB (unlabelled DR4 wide binaries prune) | OPEN | OPEN | nothing: form B's row is at z +2.67 / +2.99 against z_crit 3.73 |
| FACE_VALUE (post hoc and owner NO POWER rows prune) | **EMPTY** | **EMPTY** | mu_K as in ACTION_ONLY. Also on alt k x junction is EMPTY (forest at matter level, k = 2 and 3; flux level, k = 1). On canonical only k = 1 survives, and only because the KiDS early-type ratio (+4.92) and the matter-level forest graded k = 3 and k = 2, not k = 1. |

Row 25 (weak-lensing amplitude) has NO POWER in every scan: the CMB-fitted reference itself is 5.41 KiDS widths off
(control rule).

## What pins nothing, and what would

- **Slip eta** is the action's sharpest prediction (eta = 1 to 6.5e-5 at 310 kpc). The data allow every value from 0.5
  to 1.5. A same-object lensing + dynamics measurement or an E_G lane would pin it. **There is no such lane on the
  record.**
- **s (a0 tracking rho_DE)** does nothing while w = -1. No powered a0(z) sample is on disk (AT2: 52 of 52 cells
  BLOCKED; MDZ1, GS4P1, UDS1 NO VERDICT).
- **L* from above.** Cassini is graded only at 24-90 pc. Nothing on the record bounds L* above 90 pc. Below 24 pc, Q2
  is not computed for form B. The DR4 wide binaries would bound L* from above only if L* below the wide-binary scale were
  allowed, and the outer globulars forbid that. **So for form B the wide-binary row is a kill-or-survive test of the
  screening, not a measurement of L*.**
- **f_hot from above, X, m_v, n, b, the junction:** no evaluated combination.
- **The relativistic moving-front solution** is not computed. It is not a parameter and remains open (JCL1 7.3).

## Checks

- **C1** (the engine reproduces each lane at the adopted point): PASS. QAC1 d 3.908 / 3.075 against the printed 3.92 /
  3.08. Wide-binary z 2.67 / 2.994 against +2.67 / +2.99. W3 0.626 / 0.187 against +0.6 / +0.2. KiDS ratio 4.92. BBN
  FAIL. Forest matter-level k 3: PASS canonical, FAIL alt.
- **C2** (`rps1_si_check.py`, separate code, SI): 15 / 15 PASS. The law round-trips the QAC1 band edges. All thresholds
  are the log10 of the record's numbers. KDR4's and the wide binaries' sigma are recomputed. v*(0) is 668.5 / 807.9 km/s
  at H0 67.4.
- **Twin T1** (z_crit doubled, `rps1_scan_MUTATE1.out`): bites. The canonical kappa block goes from 85 to 201 of 201
  survivors.
- **Twin T2** (KDR4 moved by 10 sigma, `rps1_gates_MUTATE2.json`, `rps1_scan_MUTATE2.out`): bites. The canonical kappa
  block goes to 0 of 201, so the space reads EMPTY, and KDR4 joins the gates that kill the adopted point.

## Departures and caveats

- **Sub-lanes were not fetched.** The combinations this scan needs (same-object slip, a powered a0(z) sample, Q2 at
  L* < 24 pc or > 90 pc, DR4 light deflection) are a pipeline, a sample nobody has, a computation, or a product DR4 does
  not publish (DR4LIT1). None is a small public download today, and ESA's anonymous queue is full (QAC1 note). They are
  listed in COMBINATIONS.md as candidates, not frozen.
- **Wider than stated.** HL3's 0.10 dex band and RB1's half-interval are read as one sigma, which is wider than their
  lanes state. This prunes less, not more.
- **One measurement, two gates.** KDR4 and QAC1 share the Milky Way's baryons and are correlated. The kappa block treats
  them as independent.
- **Grid resolution.** The kappa boundaries are good to the 0.005 step. On canonical the lower edge lies between 0.520
  and 0.525.
- **No Lean certificate.** Nothing here is headed to a deposit. Any deposit needs the owner's go and a Lean file first.

Files: PARAMETERS.md, COMBINATIONS.md, FROZEN_CRITERIA.md, rps1_gates.json, rps1_scan.py, rps1_scan.out / .json,
rps1_si_check.py / .out, rps1_scan_MUTATE1.out / .json, rps1_gates_MUTATE2.json, rps1_scan_MUTATE2.out / .json.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
