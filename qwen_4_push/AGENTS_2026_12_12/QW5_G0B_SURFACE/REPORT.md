# QW5_G0B_SURFACE — the derived fold surface exists, is a single oscillating caustic shell, and the delivery at it does not reach the target

**Word: SURFACE DERIVED + D_3 REMEASURED (numbers; FAIL).** The continuation-derived
fold-tracking surface is defined, exists uniquely in every graded cell and is measured at
the frozen device scale; `D_3` at it, per footing, at the direct benchmark
(`log10 M_b = 10.75`, `z = 0.3`) is **0.09353 canonical / 0.00419 alt against 1** — FAIL
by 10.7x / 239x. Against the frozen benchmark `0.08570 / 0.07770` the derived surface
gives **1.091x / 0.054x**: the surface change buys nothing robust. The reason is
measured, not asserted: the derived surface is not a secular moving boundary but a
**single oscillating caustic shell** (the inner material edge of the collapsed core), and
`D` at it swings over **0.00446-1.03431 canonical / 0.00402-0.90857 alt** across the
orbital phase over `z = 0.20-0.55` (median 0.00809 / 0.00789); the frozen benchmark lands
on one phase per footing, and the canonical coincidence with the frozen number is that
phase, not a delivery gain.

Criteria `FROZEN_CRITERIA.md` committed ALONE first at `aa99972ee2`, before any script,
run or number of this lane existed. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (`a0 = 9.3603e-11 m s^-2`)
and alt (`1.1312e-10`) are never pooled. Every number below is produced by
`qw5_surf_engine.py` (14 runs), `qw5_surf_analyze.py`, `qw5_surf_twins.py` or the twin
and control scripts, or read from a committed file named inline; the merged record is
`QW5_G0B_SURFACE_results.json`, the run table `qw5_surf_analyze.out` and
`qw5_surf_runs.out`.

## 1. The question and the surface

QW5_G0B_POST's named open step 1 asked for a surface the continuation defines, not the
record's reflection-based `R_3`, and named the criterion: the fold-tracking zero of
`min_lambda J` along the flow (QW5_FORMATION_CONT section 7, open step 1). This lane
implements it at the 2400-shell S-cos device.

**Definition (frozen, FROZEN_CRITERIA.md section 2).** At each output, with shell
positions `r_i` and the fixed label grid `X_i`, the label-map Jacobian is
`J_i = (r_{i+1}-r_i)/(X_{i+1}-X_i)` (the exact derivative of the piecewise-linear map
`r(lambda)`). A **fold point** is a label `i` with `J_{i-1} J_i < 0`; its radius is
`R_i = r_i`, the turning shell — exact for the piecewise map, no interpolation of `J`.
The **turnaround radius** `R_ta` is FLD1's own column (max radius among shells with
`v <= 0`); the unbound Hubble flow outside it carries hundreds of label-map folds that
are not caustics of the collapsed object. The **surface** is
`R_fold(t) = max{R_i <= R_ta}` — the outermost fold point of the turned-around material.
The **formation zero** is the first downward zero of `min_lambda J`, bracketed between
two integrator steps and located by linear interpolation.

Existence and uniqueness are reported, not asserted. At the IC `min J = +8.182e-02 > 0`
in every graded run (the S-cos map is monotone); a negative `min J` is measured after the
bracket; hence the zero exists by IVT. The bracket is one integrator step wide (the
device's adaptive `dt` grinds to `1e-7` of its time unit at the crossing); the argmin
cell is the innermost cell (`i0 = i1 = 0`) in all six graded runs, so the formation zero
is a single cell's crossing, not a switch. Every output from the first post-formation
output to the benchmark carries exactly one fold point inside `R_ta`
(P2, 6/6 graded cells; multiplicity 1 at the benchmark; up to 13 at early outputs, where
the field is still resolving the collapse — the surface is the outermost and the count is
printed).

## 2. The controls: this is the device and this is the arm

| check | measured | rule | word |
|---|---|---|---|
| P1 null arm vs the six stored CSD1 runs, 72 columns x 667 rows x 6 runs | **0.000e+00**, bit-identical (NaN included) | <= 1e-6 | **PASS** |
| P1b MS arm vs QW5_G0B_POST's committed results | `D_ext(z=0)` 0.005464641 / 0.008326078 canonical and 0.004953954 / 0.007535460 alt, rel **0.00e+00**; steps 468 / 471 and stop `NONFINITE_OR_RMIN` exact at 9.0 | <= 1e-6; exact | **PASS** |
| C4 frozen benchmark reader | 0.08570 / 0.07770, rel 3.53e-05 / 1.60e-05 | <= 1e-4 | **PASS** |
| C2 analytic fold tracker | formation 5/9 to 3.70e-07; trajectory `R_f = lambda_0/(2t)` to 4.44e-13 | <= 1e-6 | **PASS** |
| C3 identity reductions | v=0 9.376e-13; comoving 3.644e-13, drift 8.512e-16 | <= 1e-10 | **PASS** |

The null arm reproduces the frozen device column for column (the lane embeds CSD1's own
72-column accounting block), and the MS arm reproduces QW5_G0B_POST's committed MS
numbers exactly — the surface numbers below are the record's own flow, not a
re-implementation of it.

## 3. The derived surface at the benchmark, and the target

The benchmark is **direct**: the derived surface needs no stored record surface, so the
lane runs `log10 M_b = 10.75` itself (both footings) and reads the output whose `z` is
closest to `0.3`. This supplies the direct-10.75 cell that QW5_G0B_POST had to withdraw
for `R_3` (its D5) — for the derived surface only.

| footing | `t` (Gyr) / `z` | `R_fold` (kpc) | `n_fold` | `Q(R_fold)` (Msun) | `C_law` (Msun) | `D_3` | frozen | target 1 | charitable |
|---|---|---|---|---|---|---|---|---|---|
| canonical | 9.780 / 0.3000 | **3.14** | 1 | 5.5125e8 | 5.8937e9 | **0.09353** | 0.08570 | **FAIL (10.7x short)** | -50.62 (trivial) |
| alt | 9.780 / 0.3001 | **23.43** | 1 | 5.5555e8 | 1.3250e11 | **0.00419** | 0.07770 | **FAIL (239x short)** | -1.296 (trivial) |

- **P4 frozen target: FAIL** on each footing separately (0.09353 < 1, 0.00419 < 1).
- **P5 charitable: PASS in the trivial sense only.** At the fold surface `C_law/M_b` is
  0.1048 canonical / 2.3563 alt, below `X = 5.41`; the charitable required value
  `1 - X/(C_law/M_b)` is **negative** (-50.62 / -1.296). A negative requirement is passed
  by any positive delivery; it is printed as the frozen formula but is not evidence of
  delivery.
- **P6/P9: PASS (accounting only).** `gain = debit = Q` residual 0; `Q_req = C_law - X M_b`
  is negative (-2.9833e11 / -1.7172e11) at the same surfaces; `P_patch = 59.5 M_b =
  3.3459e12`; `Phi_3/c^2 = 3.104e-07 / 3.397e-07` from R6CONV.
- The canonical `D_3` sits 1.091x the frozen benchmark; the alt 0.054x. **The two
  footings land on opposite orbital phases of the same oscillating caustic** (section 4),
  which is why the same derived surface gives a number that happens to match the frozen
  benchmark on one footing and collapses on the other. This is the lane's central
  finding, not a favourable reading: the phase scatter below is larger than either
  number's distance from the frozen value.

## 4. What the surface actually is: a single oscillating caustic shell

The benchmark outputs are not special. Over `z = 0.20-0.55` (152 outputs per footing,
same runs):

| footing | `R_fold` range (kpc, median) | `D` range (median) | `D >= 1` |
|---|---|---|---|
| canonical | 0.88 - 25.76 (14.22) | **0.00446 - 1.03431 (0.00809)** | 1 output, at `z = 0.3916` |
| alt | 0.85 - 256.96 (15.15) | **0.00402 - 0.90857 (0.00789)** | none |

The surface alternates between the core's outer caustic (~15-26 kpc) and the infalling
inner shell near pericentre (~1-9 kpc), with a period of ~0.2 Gyr; `Q(R_fold)` stays
nearly constant (the core is sparse: one shell inside the surface at the benchmark, the
next at 20+ kpc), while `C_law(R_fold)` scales as `R^1.5`, so `D` swings by up to a
factor ~230. The frozen benchmark `z = 0.3` samples one phase per footing. A phase
average is not a frozen statistic and is not substituted; the median and range are
printed so the phase dependence is visible beside the one-phase number.

Two consequences are stated plainly. (i) The derived surface is **not a secular moving
boundary** like `R_3`; it is the inner material edge of the collapsed core, breathing.
(ii) The `D` at it is **resolution-limited**: `Q(R_fold)` is the mass of the one shell at
the caustic (5.5125e8 Msun at `N = 2400`; the continuum enclosed mass inside the inner
edge is zero), so the number scales with the label resolution and is not a converged
delivery. It is reported as the `N = 2400` measured value, with DEPARTURES D5.

## 5. Conservation and the local ledger — exact

Per graded cell, from the first post-formation output to the benchmark (`qw5_surf_analyze.out`):

| cell | segment (Gyr) | `Delta Q` (Msun) | `q_in - q_out` | crossings out / in | residual |
|---|---|---|---|---|---|
| can 10.45 | 0.12 - 9.78 | 2.7302e8 | 2.7302e8 | 747 / 490 | 5.02e-15 |
| can 10.75 | 0.12 - 9.78 | 5.2779e8 | 5.2779e8 | 1327 / 1014 | 8.81e-15 |
| can 11.50 | 0.10 - 9.78 | 3.0998e9 | 3.0998e9 | 3122 / 3122 | 3.69e-15 |
| alt 10.45 | 0.12 - 9.78 | 2.7843e8 | 2.7843e8 | 846 / 846 | 2.14e-15 |
| alt 10.75 | 0.12 - 9.78 | 5.5553e8 | 5.5553e8 | 702 / 702 | 8.15e-15 |
| alt 11.50 | 0.10 - 9.78 | 3.0903e9 | 3.0903e9 | 2804 / 2708 | 1.36e-14 |

**P7 PASS:** label charge `|sum dM - q_total|/q_total = 0.0-1.7e-16`; the exact
count-ledger residual is `2.1e-15..1.4e-14`; `max Q/q_total = 2e-4`. The count ledger is
exact because the surface convention and the side test are the same (`r <= R_fold`), so a
sparse caustic surface closes its book to roundoff even while it jumps between shells.

## 6. The transport identity at the derived surface: it fails, and the failure is the band

**P10: FAIL, own word.** The corrected ratios `I_corr/Delta Q` are **4788.6, -14314.8,
-2659.3, 5775.9, -3511.2, -21768.7**; the slipped ratios mirror them; the wider bands
(w = 0.10, 0.20) give 1921.3 / 818.0, -6850.5 / -3114.6, -1421.9 / -691.5, 2348.4 /
1013.2, -1855.5 / -841.6, -10403.0 / -4805.6. These are not physical ratios; they are the
band estimator failing at a caustic. The frozen `w = 0.05` band around `R_fold` is either
empty or contains passing streams whose velocities do not represent `N(R)` or `v(R)`;
the surface is non-material by construction, and at the benchmark one shell sits on it.
`FROZEN_CRITERIA.md` section 6 froze this outcome in advance: the identity is reported
with its own word, and the exact count ledger (P7) carries conservation. **The exact
discrete content of the identity holds to 1e-14; the smooth-band form is not measurable
here.** QW4's identity at the record's `R_3` remains QW4's and QW5_G0B_POST's
(0.935-1.002 where the arms complete) and is not re-read.

## 7. The derived surface against the record's `R_3` — numbers, and what the change buys

Same run, same formula, two surfaces, at `z = 0.3` (P8):

| cell | `R_fold` / `R_3` (kpc) | ratio | `D(R_fold)` | `D(R_3)` | `D_fold / D(R_3)` | `D_fold / frozen` |
|---|---|---|---|---|---|---|
| can 10.45 | 18.62 / 63.68 | 0.292 | 0.00409 | 0.00752 | **0.544x** | 0.048x |
| can 11.50 | 16.97 / 143.14 | 0.119 | 0.02292 | 0.01149 | **1.995x** | 0.267x |
| alt 10.45 | 18.09 / 63.65 | 0.284 | 0.00379 | 0.00586 | **0.647x** | 0.049x |
| alt 11.50 | 12.84 / 143.01 | 0.090 | 0.03063 | 0.01039 | **2.948x** | 0.394x |

**What the surface change buys: no robust gain.** The derived surface sits 3.4-11x
inside the record's `R_3`; the delivery ratio at it is **0.54-2.95x** the delivery at
`R_3` in the same run, with no consistent direction (below 1 at 10.45, above 1 at 11.5),
and **0.048-1.091x** the frozen benchmark at 10.75. The canonical 1.091x is one phase of
the oscillation (section 4); the phase range of `D` at the derived surface is ~230x, so
the "gain" is smaller than the quantity's own phase scatter. The surface change
therefore buys a *different, phase-scattered, resolution-limited number*, not the target.

## 8. Twins and controls

| | script | result |
|---|---|---|
| T1 | `twins/T1_surface_masquerade.py` | **FAILS AS REQUIRED**: the record-`R_3` masquerade is caught at 4/4 cells (radius rel 0.716-0.910, `D` rel 0.353-1.948) |
| T2 | `twins/T2_phantom_not_once.py` | **FAILS AS REQUIRED**: debit 2Q residual -1.000000000, debit 0 +1.000000000 |
| T3 | `twins/T3_label_force.py` | **FAILS AS REQUIRED**: at a coincident pair the label force differs by 1.089e-04 / 8.998e-05, the rank force by exactly 0 |
| T4 | `twins/T4_fold_sign_flip.py` | **FAILS AS REQUIRED**: the flipped-direction tracker finds no formation (`None`) against the correct 5/9 |
| C1 | `twins/controls/C1_null_reproduction.py` | **PASS**: 0.000e+00 over 72 columns x 6 runs |
| C1b | `twins/controls/C1b_ms_reproduction.py` | **PASS**: exact against QW5_G0B_POST |
| C2 | `twins/controls/C2_analytic_fold.py` | **PASS**: formation 3.70e-07, trajectory 4.44e-13 |
| C3 | `twins/controls/C3_identity_reductions.py` | **PASS**: 9.376e-13, 3.644e-13, drift 8.512e-16 |
| C4 | `twins/controls/C4_benchmark_reader.py` | **PASS**: 0.08570 / 0.07770 |

Twins failing as required 4/4; controls passing 5/5 (`qw5_surf_twins.out`).

## 9. What this establishes, and what it does not

It establishes, with numbers and per footing: the device and the MS arm are reproduced
exactly (bit-identical, 72 columns; exact against QW5_G0B_POST); the fold-tracking surface
is definable from the continuation itself, exists uniquely in every graded cell, and is
computable at the frozen device scale (formation zero bracketed, one fold inside `R_ta`,
multiplicity printed); `D_3` at it is **0.09353 canonical / 0.00419 alt against 1 — FAIL**
(10.7x / 239x short), and against the frozen benchmark 1.091x / 0.054x; the surface is a
single oscillating caustic shell whose delivery is phase-scattered over 0.004-1.03 and
resolution-limited to the one shell on the caustic; conservation is exact (count ledger
1.4e-14); the record comparison is 0.54-2.95x with no consistent direction; the band
transport identity is not measurable at a caustic (reported, own word).

It does not: reach the rule-6 target on any reading; provide a converged delivery at the
caustic (one shell, `N = 2400`); establish a phase-independent surface statistic; reopen
G0b; regrade QW4, QW5 or CSD1; or change any gate word.

## 10. Remaining open steps (named)

1. **A continuum phase-space representation of the multi-stream core** (shell merging or
   phase-space interpolation) that resolves the enclosed mass at the caustic; at
   `N = 2400` the fold surface encloses one shell and the continuum limit of `D` at the
   inner edge is zero. This is the step that would make the derived-surface delivery a
   converged number.
2. **A phase-independent surface statistic**: the frozen `z = 0.3` samples one phase of a
   ~0.2 Gyr oscillation; a phase average or a surface pinned to a fixed orbital phase is
   a re-frozen instrument, not this lane's.
3. **The wall-off regularization of `U(y) -> a0`** (QW5_G0B_POST D7): the core's inner
   shell oscillates through the singular passage; the oscillation is what makes the
   derived surface breathe. A polarization cap, a pressure at the local caustic scale or
   a resolved central core is the missing ingredient.
4. **A pressure arm calibrated to the device's fold spacing** (QW5_G0B_POST open step 3):
   the QW5 critical value is set by a `1e-6 r_M` caustic spacing and leaves the device
   fold intact; a device-calibrated pressure is a different member and needs its own grade.
5. **A caustic-adapted transport identity**: the exact count ledger holds to 1e-14; a
   distributional (shell-sum) form of `dQ/dt = 4 pi R^2 (N Rdot - J) + S` is the right
   replacement for the smooth-band estimator at a fold.
6. **5.41 stays FITTED**; nothing here is evidence about it.

## 11. Hypothesis set attached to every number

The 2400-shell device `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` with
CSD1's insertions at `c7b3195af1`: `A = 11.3`, `z_i = 10`, `N = 2400`, scaled grid
`X in [0.03, 15] XM`, `EPS = 1 kpc`, `FW = 1.2` (inactive in MS), KDK leapfrog with the
device's adaptive `dt`, 0.02 Gyr output cadence. Arm `MS`: S1 exact rank enclosed charge
in the force and wall radius; S2 reflection disabled, `r < 0` mirrored with `v -> -v`;
stop thresholds `r_min < 1e-3` kpc, wall cap 2700 s, step cap 4e6. Footings through KD1's
settings (`kd1.json`, `c4008a456c`); `a0` per footing; no `mu_K` dust (`mu = 0`); no
random draws; no network; no CMB input anywhere in the chain. The accounting: `C_law` =
`mph` (CSD1's own), `Q` includes the shells at `R_fold`, `R_ta` FLD1's own `v <= 0`
column, `Rdot` from the `+-0.25 Gyr` local linear fit, band `w = 0.05` (0.10/0.20 printed).
`D_3` at the output closest to `z = 0.3`; the phase sweep over `z = 0.20-0.55` is a
diagnostic, not a graded statistic.

## 12. Reproduction

```
cd qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE
sh qw5_surf_run.sh                 # 14 runs (6 null control + 8 MS), ~30 min, 3 workers
python3 -B qw5_surf_analyze.py     # P1-P10, benchmark, ledger, comparison -> results JSON
python3 -B qw5_surf_twins.py       # twins 4/4 fail, controls 5/5 pass -> qw5_surf_twins.out
```

Read-only inputs: `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/*.json`
(S-cos `_A11.3`), `deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json`,
`closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json`, `fable52_push/FLD1_fold_reach/
fld1_shells.py`, `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py`,
and QW5_G0B_POST's committed results — pinned in `SOURCES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
