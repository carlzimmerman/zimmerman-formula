# QW5_PACKAGE · REPORT — the framework-completion decision package

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE`, qwen_4_push wave 2026-12-12.
Frozen criteria `FROZEN_CRITERIA.md`, commit `53caa06d45`, committed ALONE before any script,
number, JSON or capture existed in this folder. Branch main; pathspec commits only; read-only on
every other lane and record file. `_scratch/` untracked.

**This lane changes no gate word and adopts nothing.** It produces the decision dossier: the
adoptable item list with exact costs, the seventeen-row tally under every combination of those
items, the maxima, the proved-impossible residual, and the owner-decision list. Every number below
is printed by `package_build.py` into `package_build.out` / `package.json`, or is read from a
committed file named inline with its pin. kappa = 1/2, the share 5.41 and L* are FITTED; rule 6 is
ADOPTED. Footings are never pooled: canonical `a0 = 9.3603e-11`, alt `a0 = 1.1312e-10 m/s^2`, every
cell per footing.

## 0 · The verdict, in the words the ledger allows

**THE MAXIMUM IS 14/17.** No combination of the nine named adoptable items exceeds **14 PASSES**
on the record's seventeen-row tally. The maximum is reached by eight subsets, all of which contain
the same five items: `{I1 TERM, I10 G0B_READ, I2 G11A_READ, I3 D15_RETIRE, I5 CLUSTER_U}`, with
`I7 Q2NEG` and `I8 SYMMETRISER` free (they buy no row and change no cell); four of the eight also
carry `I4 D16_SHAPE`, which swaps G12 for G16 and leaves the pass count at 14. Its price: **3
postulates, 3 owner decisions, 1 data wait, 5 conflicts.**

**THE RESIDUAL IMPOSSIBLE SET IS {G0b, G2, G10c, G11a}.** Under their frozen requirements these
four rows are delivered by no subset:

- **G10c** is unreachable by every one of the 512 subsets — the only row that is. No mechanism
  outside the positive-cusp carrier class exists on record; every candidate is a ruled-out door or
  a proved no-go (section 5).
- **G0b** is unreachable without a requirement change: `D_3 >= 1` needs `8.9683 M_b` inside `R_3`
  against a total per-halo share of `5.41 M_b` — over by **1.6577x / 1.8299x** before any
  mechanism is chosen.
- **G11a** is unreachable under the universal supply reading: `m_min = 0.836789 / 0.787286`
  against the ceiling `0.7800433013` — over by **1.0728x / 1.0093x**.
- **G2** is unreachable as a PASS without an unconstructed G8-healthy shape: its grader is a
  predicted band (no dataset can make it PASS), class C_M is proved impossible on the canonical S4
  leg (bare `1.147` against the floor `1.1614`, gap `0.0144`), and no dynamics witness exists (0/5).
  Its only other route is retirement, which is not a pass.

**The honest sentence, exactly:**
> the maximal framework within the current class is **14/17 with 3 postulates** and the residual
> impossible set **{G0b, G2, G10c, G11a}** under the frozen rules; G10c is unreachable by every
> named item, G0b and G11a are unreachable without a requirement change (the target, the supply
> reading), and G2 is unreachable as a pass without an unconstructed G8-healthy shape (its only
> other route is retirement). At that maximum the tally reads 14 PASSES / 1 FAIL (G10) / 1 NOT
> DECIDED (G16) / 1 RETIRED (G2) / 0 NO-GO. The claimed ceiling is also 14/17: no combination of
> the nine items exceeds it, and every item above the baseline costs at least one postulate, one
> missing datum, or one owner decision.

The second honest sentence, which the record should carry beside the first:
> **the four failing rows are not four independent gaps; they are four decisions.** Three of them
> (G0b's target, G11a's supply object, G2's retirement) the owner can take — each is a re-reading
> the record already contains or registers, and each costs zero postulates. The fourth (G10c) the
> owner cannot take within the current class: it needs a central component the record has closed
> off from every side.

## 1 · The seventeen rows and the baseline

The tally counts the record's seventeen rows, each parent represented by its carried sub-row
(G0 -> G0b, G10 -> G10c, G11 -> G11a, G13 -> G13a). That is the record's own convention: the FRZ1
closure sheet's seventeen rows are G0b, G1-G9, G10c, G11a, G12, G13a, G14, G15, G16, and its tally
is 10 PASSES / 5 FAILS / 2 NOT DECIDED with the five fails G0b, G2, G10c, G11a, G13a
(`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` `e2ea58155d`, section 2). The adopted
tally counts the same seventeen with G0b as a scoped no-go: **10 / 4 / 2 / 1**
(`astra_63_push/README.md` `736004a2ef` line 9; `astra_63_push/WAVE4_CLOSE.md` `a1c1173e52`).

| row | word (can / alt) | class | the requirement it must deliver |
|---|---|---|---|
| G0 (G0b) | **NO-GO (PROVEN)** | framework-movable | rule 6's charge from the action's own clock flow at R3; `D_3 >= 1` and `A5 >= 1` |
| G1 | PASSES | regression | `|Q2| <= 5.2e-27 s^-2` with an independent second calculation |
| G2 | **FAILS** | framework-movable | `gamma_v - 1` in [0.1614, 0.1814] can / [0.1917, 0.2267] alt |
| G3 | PASSES | regression | `gamma - 1 <= 9.8e-14` can / 1.3e-13 alt; Mars within bound |
| G4 | PASSES | regression | `c_T = c` derived |
| G5 | PASSES | regression | slip `<= 5.9e-15`; `M_lens/M_dyn = 1` to 6.5e-5 |
| G6 | PASSES | regression | `L* >= 21.7` pc can / 22.9 pc alt; 25 pc not rejected |
| G7 | PASSES | regression | no particle species |
| G8 | PASSES | regression | G8a/b/c by criterion B, criterion-A failure printed beside |
| G9 | PASSES | regression | `alpha1 = alpha2 = 0` derived |
| G10 (G10c) | **FAILS** | framework-movable | HUD/AGC upper 95% `>= -0.10` dex **and** a central fraction matching 60.5% Chabrier / 31.0% Salpeter |
| G11 (G11a) | **FAILS** | framework-movable | every radius group within 2 sigma and `chi^2 p >= 0.01` at CENTRAL in every R3 variant |
| G12 | PASSES | regression | no MWB1 row EXCLUDED, LFL1 not preferring the rival |
| G13 (G13a) | **FAILS** | framework-movable | `|Z| <= 2` in both h cells (0.672 / 0.686) |
| G14 | PASSES | regression | the CMB rows hold for the content (a fit) |
| G15 | **NOT DECIDED** | data-only | a registered post-DR4 sample separating the readings at 3 sigma_b |
| G16 | **NOT DECIDED** | framework-movable | D16 **plus** an equation-fixed round shape and a blind pass under G16-P |

Baseline, recomputed: **10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO = 17**; the literal-frozen
reading is **10 / 5 / 2** (G0b as a fifth fail). Both are printed and never pooled. The ten passes
are G1, G3, G4, G5, G6, G7, G8, G9, G12, G14; the thirteen regression leaves are those ten plus
G0a, G10a, G11c.

**The aggregation convention, and the record's own tension (D3).** The tally above uses
convention A: a parent's word is its carried sub-row's word. The CLOSURE_SHEET also states the
parent rule "a parent row FAILS if any sub-row FAILS"; read strictly (convention B), G10, G11 and
G13 can never read PASSES while G10b, G10d, G11b and G13b-G13d are NOT DECIDED. Both are computed
for every subset. Under B the ceiling is **12/17 with 4 NOT DECIDED** (`package_build.out` section
5). The two conventions differ on exactly three rows, and the difference is printed rather than
resolved by this lane.

## 2 · The adoptable item list

An item is one named object or one named decision a completion could adopt, with one binary state.
Nine are admitted; a tenth candidate (I9) is **ABSENT** and is not a binary. An item's cost is
counted in four currencies: **postulates** (named free quantities), **owner decisions** (readings
or retirements only the record owner can make), **data** (named datasets not on disk), and
**conflicts** (leaf regressions or key-level tests the item puts at risk).

### 2.1 The nine binaries

| id | item | status | post. | dec. | data | credits | breaks | conflicts |
|---|---|---|---|---|---|---|---|---|
| I1 | **TERM**: `S_Sigma` + `P_EX` + `P_DON` | POSTULATED x2 + a written action term | 2 | 0 | 0 | G0b, only with I10 | none (six exact zeros; `Delta p` bounded on G8) | 0 |
| I2 | **G11A_READ**: read the supply condition on the W1 table (`S`), not the universal set (`F`) | OWNER-DECISION | 0 | 1 | 0 | G11a (post-hoc flag, D2) | none | 0 |
| I3 | **D15_RETIRE**: a registered post-DR4 sample reads LAW_FIRST_EXCLUDED | DATA + OWNER-DECISION | 0 | 1 | 1 | G15; G2 -> RETIRED | none | 1 (inherited G6) |
| I4 | **D16_SHAPE**: an equation fixing the round cold shape + D16 | POSTULATED x1 + DATA | 1 | 0 | 1 | G16 | G12, G10a | 2 |
| I5 | **CLUSTER_U**: the cluster U-profile with a dynamical realization at f = 1 | DERIVED-SLICE + POSTULATED x1 | 1 | 0 | 0 | G13a | none row-level | 4 key |
| I6 | **TWO_LENGTH**: a G8-healthy in-band shape at `r_e` with a long length at the G6 floor | POSTULATED x2 | 2 | 0 | 0 | G2 | G1, G3, G5, G9 (+ G6 dependency) | 5 |
| I7 | **Q2NEG**: a record-supplied central charge profile, `q2 = -0.02` | POSTULATED x1 | 1 | 0 | 0 | none | none | 0 |
| I8 | **SYMMETRISER**: a Kreiss symmetriser making J a theorem | POSTULATED x1 (or a derivation) | 1 | 0 | 0 | none | none | 0 |
| I10 | **G0B_READ**: re-read G0b's target from `D_3 >= 1` to `Q_req = C_law - 5.41 M_b` | OWNER-DECISION | 0 | 1 | 0 | enables I1's G0b | none | 0 |

### 2.2 Each item's exact cost, with the number that decides it

**I1 · TERM (`S_Sigma` + `P_EX` + `P_DON`).** The minimal new term is
`S_Sigma = int dtau int dx 4 pi x^2 J_s d_x theta`, selected by the clock's shift symmetry; the
dipole forces the donor debit, so `P_DON` is a population postulate and `P_EX` the exchange
(`QW5_ACTION_TERM` `a889e7715b` section 6). *Buys:* `G0b`, and only together with `I10` — under
the frozen `D_3 >= 1` the term delivers nothing to the row, because the target needs `8.9683 M_b`
against the `5.41 M_b` share. *Costs:* two postulates; on the seven at-risk passes **six exact
zeros** (G0a static limit, G1 quadrupole `l=2` projection, G3 `Sigma = 0` at 10 AU, G4 no metric
derivative, G5 pure-trace stress, G9 `l=1` projection) and **one bounded number**, `Delta p =
0.039805 / 0.041560` on G8, 25.12x / 24.06x inside `|p| < 1`. *Hidden cost:* the delivered `Q_req`
releases `9.1373e51 / 1.2727e52 J` (`0.3633 / 0.4153 GM^2/R3`) with **no outlet** in the action as
written; a second term or a measured dissipation channel is required. The 3+1 covariant lift is
open. *Falsifier:* a formation run whose charge ledger at the moving surface closes with no
exchange at `Q_req/Delta_tau`; or the released energy not carried away (it would show in the halo's
velocity dispersion). Falsifiability 2 (the frozen target already fires).

**I2 · G11A_READ (the supply-condition reading).** The record's own accounting supports two
different objects: the **universal** recipient set (`F = 0.5617840865190561`, ceiling
`A/F = 0.7800433013263706`) and the **W1 four-bin** table (`S = 0.2483780872238889`, the record's
`Supply.lean` clause `S m <= 1 - F` gives `1.6115852635194199`) (`QW5_DONOR` `3690afacd7` sections
2 and 4). The fixed-shape solution clears the `chi^2_48(0.99) = 73.68263852` line at
`m >= 0.836789 / 0.787286` (`astra_63_push/LENSING.md` `f700a12b4a` section 3); the six W1 CENTRAL
rows read `70.5911 / 68.4094 / 72.3518 / 71.8533 / 72.9159 / 68.4512` at `m = 1.0` (max `|z| 1.88`),
all as CONTROLS because that charge is the record's fitted table (`QW5_G11A_WITNESS` `dcc4d55139`
section 2). *Buys:* `G11a` — the universal ceiling caps `m` at `0.78004` (1.0728x / 1.0093x
over m_min); the table ceiling `1.6115852635` is above it by 1.926x / 2.047x, so the same
construction is fundable. *Costs:* zero postulates, one owner decision, and the measured donor
depletion that does not exist: `d >= 0.5957795496` (low-mass field) or `>= 0.3172873259` (union)
(`QW5_DONOR` section 10). The table is a **post-hoc fit**; under the strict rule the row moves only
if the owner accepts the table as the completion's response (D2). *Falsifier:* a measured donor
below `d_req`; or the universal reading upheld. Falsifiability 2.

**I3 · D15_RETIRE.** A registered post-DR4 sample whose label is `LAW_FIRST_EXCLUDED`
(`anchor - gamma_hat >= 3 sigma_b`) passes G15 and **retires** G2 (`G2-R`, Carl 12-09b item 2;
`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` `c80879dc2c` section 3).
*Buys:* `G15`; G2 leaves the tally as RETIRED, never a pass. *Costs:* zero postulates, one owner
decision, one datum. The registered DR4 label is UNDECIDED at `2.19 / 2.75 sigma` from Newton and
`0.38 / 0.60 sigma` from the anchor; the 3 sigma_b thresholds are `0.1887 / 0.1716` in gamma units, and the
required `sigma_b` (`<= 0.0269 / 0.0320`) sits **below** the canonical systematic floor `0.0412`, so no
sample size alone closes the canonical band
(`QW5_G2_PATH` `617d9d6c70` section 2.3). *Falsifier:* a `SCREENED_EXCLUDED` or `BOTH_EXCLUDED`
label fails G15 and leaves G2 FAILS. Falsifiability 1.

**I4 · D16_SHAPE.** An equation fixing the round cold shape around a disc plus D16
(`QW5_GATE_PATHS` `800891f37d` path P8). *Buys:* `G16`, conditional on a blind pass under G16-P.
The exact-field reading alone FAILS: `2.0` errors from the K_z row canonical, `3.9` alt; pulsars
`1.9-4.8 sigma`. *Costs:* one postulate, one datum, and **two row-level risks**: G12
(`LFL1 chi2 7.72` against the best rival `7.24`) and G10a (`rms 0.0563` against `0.0660`). Net rows
bought: **0** (12/17 with or without it) — the item trades G12 for G16. *Falsifier:* D16 excludes
all three readings at `d >= 3` or `p < 0.0027`. Falsifiability 1.

**I5 · CLUSTER_U.** The A3 U-profile is an exact total (0 relative error over 1318 cluster calls;
Lean `cyl_inside`, `sigma_invisible`); what is missing is a dynamical realization of the inward
transfer at `f = 1` (`QW5_GATE_PATHS` path P7). *Buys:* `G13a` — `ZN4 +4.408 / +4.074` (can) and
`+4.407 / +4.070` (alt) become `+0.551 / +0.328` and `-0.299 / -0.447`, all four cells inside
`|Z| <= 2`; G11a improves to `192.63 / 170.86` but still FAILS (`+5.6 / +6.2 sigma`). *Costs:* one
postulate and **four key-level conflicts** (G-MID-b `+2.64 / +2.72` can, `+2.46 / +2.56` alt;
G-OUT-all `-2.04 / -2.08` can, `-2.31 / -2.34` alt; X-COP mean `+0.192`, rms `0.209` against
`|mean| <= 0.05`, `rms <= 0.10`; G-MID-T1 `-2.22` alt). They are key-level, not row-level: no
17-row pass is violated. *Falsifier:* A5 finds **no** dynamical realization in 144 runs; FDP1
bounds `f <= 1`; the four keys already fire. Falsifiability 2.

**I6 · TWO_LENGTH.** A second length plus a switch width, with the short length at the record's own
EFE radius `r_e = 6.84313 kAU` (canonical `g_ext = 1.9e-10`) and the long length at the G6 floor
(`QW5_TWO_LENGTH` `6fd13ac270`). *Buys:* `G2` if a **G8-healthy** in-band shape exists. *Costs:*
two postulates and **four row-level breaks** — a new long-range term adds a quadrupole at
`1.778e-10` (G1), a fifth force at 10 AU (G3), a slip (G5), a preferred frame (G9) — plus a G6
dependency (the long length is the FITTED 25 pc). No such shape exists: the graded `r_e` shapes read
S4 `1.1969-1.2694` can / `1.2606-1.3362` alt against the tops `1.1814 / 1.2267`, and **all twelve
break G8**; the only in-band shape on record (SFA1's Gaussian at `6.978 kAU`) is unstable (SFR1).
Net rows bought: **-3** (7/17 alone). *Falsifier:* class C_M is proved impossible on the canonical
S4 leg (`[1, 1.147]` against `[1.1614, 1.1814]`, gap `0.0144`); on alt `1.207` is in band but the
bins chi2 `84.5` fails; MUT1 survives only at a fitted `0.05832 pc` length (`0/100` robust);
ASG1's `65,610` two-length steps never pass both; the only common binary length `6.978 kAU` is at
the edge on both footings. Falsifiability 2.

**I7 · Q2NEG.** A record-supplied central charge profile below `0.12 x_ta` with `q2 = -0.02`
(the F2K34 witness, `QW5_Q2NEG` `2b36579c6f`). *Buys:* **no row.** The lens verdict is computed:
`f_DM(<R_E) = 1.32% / 1.39%` Chabrier against the `60.5%` datum — **45.9x / 43.5x** short; Salpeter
`0.74% / 0.78%` against `31.0%` — 42.0x / 39.7x. The lift is real and small: `+0.2218` points
canonical Chabrier (range `+0.0895 .. +0.2757` over six cells), closing **0.373%** of the gap
(`QW5_LENS_Q2` `254b868860` sections 3-4). *Costs:* one postulate. *Falsifier:* the SLACS datum; the
`f = 1` ceiling `41.89%` (1.444x short) and the aperture bound `50.31%`. Falsifiability 2.

**I8 · SYMMETRISER.** A definite boundary form (a Kreiss symmetriser) supplying the multiplier slot
and a uniform lower bound on `|Delta|` (`QW5_J_DERIVE` `07271facb6`). *Buys:* **no row** —
derivation status only: the carrier goes DERIVED-SLICE -> DERIVED and J becomes a theorem.
*Costs:* one postulate (or a derivation). *Falsifier:* `det B = 0` at a physical `(s, eta)`; the
kinetic diagonal `(-1, 0, 0, -1/8)` at `S*` has a 2-D kernel for every state and every `e`; three
admissible families fail J already (F1 rank `2 <= 2 < 4`, F2 rank `4 < 5`, F3 `|Delta| = 0`); the
thinnest certified margin is `2.189e-05`. Falsifiability 1.

**I10 · G0B_READ.** The owner re-reads G0b's target from `D_3 >= 1` to the charitable
`Q_req = C_law - 5.41 M_b` (`QW5_G0B_POST` `457d703426` P5; `QW5_ACTION_TERM` section 1). *Buys:*
enables I1's G0b credit. The frozen requirement is conservation-impossible: `D_3 >= 1` means
`8.9683 M_b` inside `R_3` against a `5.41 M_b` share, `A5 = 0.603236 / 0.546476`, short by
**1.6577x / 1.8299x** (`QW5_FORMATION_NORM` `2bda0187b7` A5). The charitable target
`0.396764 / 0.453524` sits at `65.8% / 83.0%` of the share and is allowed (headroom `1.5204x /
1.2050x`). *Costs:* zero postulates, one owner decision. *Falsifier:* the owner declines; the
frozen `D_3 >= 1` stands. Falsifiability 2.

### 2.3 The absent item: I9 · CENTRAL_OUT

| id | item | status | why it is not a binary |
|---|---|---|---|
| I9 | a G10c central-mass mechanism **outside** the positive-cusp carrier class | **ABSENT** | no such mechanism exists in the record; every candidate is a ruled-out door (second scalar, new W, gated cold component, aether vector, velocity-keyed stiffness, mean-field Door B, the kappa-modulus route, GAS1/ELA1, class F repair) or a particle species (G7) or a proved no-go (R5's slip removes lensing mass; the origin-regular carrier family is empty; `q2 = 1` has no C^2 solution; `0 < q2 < 1` has negative density; `q2 <= 0` is a hole) |

The numbers that close it: the positive-cusp carrier gives `1.10% / 1.14%` (`q2 = 0`) and
`1.32% / 1.39%` (`q2 = -0.02`) against `60.5%` — **55.0x / 53.1x / 45.9x / 43.5x**; the strongest
central redistribution the record allows (`f = 1`, the whole 5.41 share inside `L`) reaches
`41.89% / 42.27%`, still **1.444x / 1.431x** short; the aperture bound caps one shared nonnegative
profile at `81/161 = 50.31%` when Salpeter is at `<= 36%`, **1.203x** short of 60.5%; and the R5
slip's maximum total ratio is `0.1834`, never reaching 1 (`QW5_R5_SLIP` `5ca2c7be3b`;
`QW5_CARRIER_NONHELD` `9db154b619`; `QW5_CARRIER_DYN` `9a2f96ec72`). The row's other clause — the
HUD/AGC offset `-0.422 / -0.459` against `-0.10` dex, `0.322 / 0.359` dex short — is addressed by
**no** item on the roster at all, so even a new central component would leave the row failing.

## 3 · The combination audit

512 subsets enumerated (2^9), none pruned. Every cell sums to 17; the full table is
`package_combinations.csv` and `package.json` `combination_table`, and the checker recomputes every
cell from the item table.

### 3.1 The distinct tally cells

| tally (P / F / ND / NO-GO / RETIRED) | combinations |
|---|---|
| 14 / 1 / 1 / 0 / 1 | 4 |
| 14 / 2 / 0 / 0 / 1 | 4 |
| 13 / 1 / 1 / 1 / 1 | 12 |
| 13 / 2 / 0 / 1 / 1 | 12 |
| 13 / 2 / 1 / 0 / 1 | 8 |
| 13 / 2 / 2 / 0 / 0 | 4 |
| 13 / 3 / 0 / 0 / 1 | 8 |
| 13 / 3 / 1 / 0 / 0 | 4 |
| 12 / 2 / 1 / 1 / 1 | 24 |
| 12 / 2 / 2 / 1 / 0 | 12 |
| 12 / 3 / 0 / 1 / 1 | 24 |
| 12 / 3 / 1 / 1 / 0 | 12 |
| 12 / 3 / 1 / 0 / 1 | 4 |
| 12 / 3 / 2 / 0 / 0 | 8 |
| 12 / 4 / 0 / 0 / 1 | 4 |
| 12 / 4 / 1 / 0 / 0 | 8 |

Beyond these, 26 further cells run from 11/3 to 7/8 (the full list is in `package_build.out`
section 4). The tail is dominated by the pass-breaking items: every subset containing I6 loses
four passes and buys one.

### 3.2 The maxima, five definitions

| definition | passes | subset | postulates | conflicts | decisions | data |
|---|---|---|---|---|---|---|
| **CLAIMED** (max over all 512) | **14/17** | `111010001` = I1, I10, I2, I3, I5 | 3 | 5 | 3 | 1 |
| **ADMISSIBLE** (no violated pass) | **14/17** | same | 3 | 5 | 3 | 1 |
| **WITNESSED** (every credited row constructed on record) | **10/17** | `000000000` = empty | 0 | 0 | 0 | 0 |
| STRICT-I2 (the table counted as a post-hoc fit) | 13/17 | `101010001` = I1, I10, I3, I5 | 2 | 1 | 3 | 1 |
| CONVENTION B (parent passes only if every sub-row passes) | 12/17 | `101000001` = I1, I10, I3 | 2 | 1 | 2 | 1 |

The **claimed** and **admissible** maxima coincide at 14/17 because the two pass-breaking items do
not pay: I4 is net 0 (buys G16, breaks G12) and I6 is net -3 (buys G2, breaks G1, G3, G5, G9).
The **witnessed** maximum is the baseline: no item on the roster moves a row without at least a
postulate, a missing datum, or an owner decision. That is the dossier's sharpest single fact.

The 14/17 maximum is reached by exactly **eight** subsets, in two cells. Four are clean and
admissible at 14/1/1/0/1: `111010001`, `111010011` (+I8), `111010101` (+I7), `111010111` (+both).
Four trade G12 for G16 at 14/2/0/0/1: `111110001` and its I7/I8 variants. All eight contain the
same five items; only the clean four are the admissible maximum.

### 3.3 The packages, ranked lexicographically

Frozen rule: passes descending, postulates ascending, conflicts ascending, decisions ascending, id.

| rank | id | package | tally | post. | conf. | dec. | data | admiss. | rows bought |
|---|---|---|---|---|---|---|---|---|---|
| 1 | PK1 | maximal admissible | **14/17** | 3 | 5 | 3 | 1 | yes | G0, G11, G15, G13 |
| 2 | PK2 | no new action term | 13/17 | 1 | 5 | 2 | 1 | yes | G11, G15, G13 |
| 3 | PK3 | zero postulates | 12/17 | 0 | 1 | 2 | 1 | yes | G11, G15 |
| 4 | PK5 | disc-shape swap | 12/17 | 1 | 3 | 2 | 2 | NO (G12) | G11, G15, G16 |
| 5 | PK4 | G0b only (term + re-read) | 11/17 | 2 | 0 | 1 | 0 | yes | G0 |
| 6 | PK0 | baseline | 10/17 | 0 | 0 | 0 | 0 | yes | - |
| 7 | PK6 | two-length G2 | 7/17 | 2 | 5 | 0 | 0 | NO (G1,G3,G5,G9) | G2 |

The **Pareto frontier** (no other combination has `>=` passes at `<=` postulates and `<=`
conflicts) has six points: 14/17 at 3 postulates/5 conflicts; 13/17 at 1/5; 13/17 at 2/1;
12/17 at 0/1; 12/17 at 2/0; 11/17 at 0/0.

Reading it:

1. **PK1 is the ceiling and it is a postulate package**, not a witnessed one: G0b needs a new
   action term and a target re-read, G11a needs the table reading, G15 needs D15, G13a needs a
   dynamics postulate.
2. **PK2** is the best package that does not change the action: 13/17 for one postulate and five
   conflicts (four of them key-level).
3. **PK3** is the cheapest package above the baseline: **12/17 at zero postulates**, with only the
   inherited G6 conflict. It buys G11a by a reading and G15 by a datum — the two cheapest rows on
   the board.
4. **PK5** shows the G16 trade: it buys G16 and pays G12 (and the G10a leaf), a net-zero move.
5. **PK6** shows the G2 price: the only route to a G2 PASS breaks four regression passes.

## 4 · The owner decision list

Ranked by the package it belongs to (frozen lexicographic rule). "Marginal" is the maximum tally
over all subsets containing the item minus the maximum without it (`package_build.out` section 8).

| # | decision | it buys | it costs | falsifier (the number that fires) | marginal |
|---|---|---|---|---|---|
| D-a | **G0b's target re-read** (I10) + the term S_Sigma (I1) | G0: 14/17 vs 13/17 | 2 postulates, 1 decision; the released energy `9.1373e51 / 1.2727e52 J` has no outlet; the covariant lift is open | a formation run closing without exchange at `Q_req/Delta_tau`; the energy not carried away; the owner declines and `A5 = 0.603236 / 0.546476` stands | +1 |
| D-b | **G11a's supply reading** (I2), table vs universal | G11: 14 vs 13 | 0 postulates, 1 decision; the measured donor depletion `d >= 0.5957795496 / 0.3172873259` is missing | a measured donor below `d_req`; or the universal reading upheld (1.0728x / 1.0093x) | +1 |
| D-c | **D15 retirement** (I3) | G15: +1; and G2 leaves as RETIRED | 0 postulates, 1 decision, 1 datum | a `SCREENED_EXCLUDED` or `BOTH_EXCLUDED` label fails G15 and leaves G2 FAILS; an UNDECIDED label withholds | +1 |
| D-d | **Cluster-U dynamics** (I5) | G13a: +1 | 1 postulate, 4 key conflicts | A5's 144 runs find no realization; X-COP mean `+0.192`, rms `0.209`; G-MID-b `+2.64`; G-OUT-all `-2.04` | +1 |
| D-e | **D16 disc shape** (I4) | G16: +1, G12: -1 | 1 postulate, 1 datum, 2 conflicts | D16 excludes all three readings at `d >= 3` or `p < 0.0027` | 0 |
| D-f | **Two-length r_e shape** (I6) | G2: +1, G1/G3/G5/G9: -4 | 2 postulates, 4 breaks, 1 G6 dependency | class C_M `1.147` vs `1.1614` (gap `0.0144`); 12 FXG2 members break G8; MUT1 at a fitted `0.05832 pc`; ASG1's `65,610` steps | -3 |
| D-g | **q2 < 0 member** (I7) | no row; G10c lifted 1.10% -> 1.32% | 1 postulate | the 60.5% datum; the `f = 1` ceiling `41.89%`; the aperture `50.31%` | 0 |
| D-h | **Kreiss symmetriser** (I8) | no row; derivation status only | 1 postulate (or a derivation) | `det B = 0`; the 2-D kinetic kernel; F1-F3; margin `2.189e-05` | 0 |
| D-i | **G10c central mechanism outside the carrier class** (I9) | would be G10, but only with the LSB clause too | **ABSENT** — a new substance outside every closed door; G7 forbids a particle | the aperture bound `50.31%` (1.203x); the carrier `55.0x`; the LSB `0.322 / 0.359` dex | 0 |

**What the owner is actually choosing between.** Not nine items but four readings and one
substance:

1. **Read G0b's target** as the charitable `Q_req` and pay for the minimal term (2 postulates), or
   keep `D_3 >= 1` and record G0b as conservation-impossible;
2. **Read the supply condition** on the W1 table (0 postulates) or on the universal set (and then
   G11a needs a mechanism, not just a reading);
3. **Retire G2 on D15** (0 postulates) or leave it FAILS/OPEN;
4. **Buy G13a with a dynamics postulate** (1 postulate, 4 key conflicts) or leave it;
5. **Admit or refuse a central component** outside every class on record — the only item that is
   not a reading, and the only one the record has closed from every side.

## 5 · The proved-impossible residual

### 5.1 Strict: unreachable by every one of the 512 subsets

| row | scope | number can | number alt | beside | reachable only by |
|---|---|---|---|---|---|
| **G10c** | the record's reduced static carrier equations and the `q2 <= 0` positive-cusp class; the SLACS point-baryon estimator; one shared nonnegative central profile; every substance class on record | `f_DM(<R_E)` `1.10%` (`q2=0`) / `1.32%` (`q2=-0.02`) vs `60.5%` = **55.0x / 45.9x** | `1.14%` / `1.39%` vs `60.5%` = **53.1x / 43.5x** | `f = 1` ceiling `41.89%` (1.444x); aperture `50.31%` (1.203x); LSB `0.322 dex` / `0.359 dex` | I9, which is ABSENT |

### 5.2 Conditional: unreachable under the frozen reading

| row | scope | number can | number alt | beside | reachable only by |
|---|---|---|---|---|---|
| **G0b** | any charge-conserving transport with the per-halo share `5.41 M_b` and the record's own `C_law(R3)` | `A5 = 0.603236` | `A5 = 0.546476` | short by `1.6577x` / `1.8299x`; the frozen target needs `8.9683 M_b` | I10 (target re-read) + I1 (the term) |
| **G2** | the predicted-band grader; class C_M on canonical S4; one-switch one-variable screens; the record's screen at `L* = 25 pc` | `8.1e-6` vs `0.1614` (19,926x); class C_M `[1, 1.147]` misses by `0.0144` | `8.1e-6` vs `0.1917` (23,667x); alt `1.207` in band but bins `84.5` fails | 0/5 dynamics witnesses; 12/12 r_e shapes out of band and G8-broken | I3 (retirement, never a pass) or I6 (an unconstructed shape) |
| **G11a** | the universal reading of rule 6's supply condition (`F = 0.5617840865`, ceiling `0.7800433013`), fixed shape, `z = 0.3` | `m_min 0.836789` vs `0.78004` = `1.0728x` over | `m_min 0.787286` = `1.0093x` over | and the record's own prediction `+0.142 dex` at `+6.2 sigma` | I2 (table reading; ceiling `1.6115852635`) plus the response shape; the table is a post-hoc fit |

**Why G10c is in a class of its own.** It is the only row where the dossier finds no item at all.
The other three are reachable by a *reading* the record already contains (the charitable clause of
G0b, the W1 table of G11a, the G2-R retirement) — each at zero postulates. G10c's three walls are
independent: the positive-cusp carrier class (55x), the aperture bound for one shared profile
(1.203x), and the LSB offset clause (0.322 dex) that no item touches. A framework that passes the
other sixteen rows still fails G10c unless it admits a central component the record has closed.

## 6 · What would change the verdict, row by row

| row | what would move it | the exact requirement |
|---|---|---|
| G0b | a target re-read + the minimal term | `D_char >= 1` (deliver `Q_req = 3.5583 / 4.4898 M_b` at `R_3`) with a matched donor debit and an energy outlet |
| G2 | a retirement (D15) or a G8-healthy shape | `LAW_FIRST_EXCLUDED` at 3 sigma_b; or `gamma_v - 1` in `[0.1614, 0.1814]` with G8 healthy |
| G10c | a central component outside the carrier class | `f_DM(<R_E) = 60.5%` Chabrier / `31.0%` Salpeter **and** the HUD/AGC offset `>= -0.10` dex |
| G11a | the table reading + the response shape | six CENTRAL rows within 2 sigma and `chi^2 p >= 0.01`, funded at `m >= 0.836789` |
| G13a | a dynamical realization at f = 1 | `|Z| <= 2` in both h cells; the four keys must hold |
| G15 | D15 | a registered post-DR4 sample, label `LAW_FIRST_EXCLUDED` |
| G16 | D16 + a shape equation | a blind pass under G16-P |

## 7 · Controls, twins, and what is proved

| item | measured | verdict |
|---|---|---|
| registry arithmetic | 21 identities asserted (A5, `Q_req`, device fractions, the two ceilings, `m_min` ratios, the SLACS and `q2 < 0` shortfalls, the `f = 1` and aperture bounds, the LSB shortfall) | PASS |
| combination table | 512 subsets, unique ids, every cell equal to the engine recount, every total 17 | PASS |
| ranks | every stored combination and package rank equals the recomputed lexicographic rank | PASS |
| maxima | all five definitions recomputed from the table | PASS |
| twins T1-T10 | 10/10 FAIL on content (word, citation, tally cell, pooled footing, false admissible, rank, max, ruled-out door, absolute path, false honest sentence) | 10/10 FAILED AS REQUIRED |
| controls C1-C6 | 6/6 PASS (identity, reversed key order, extra top-level field, extra item field, extra combination field, sorted re-serialization) | 6/6 PASS |
| checker | `package_check.py` exit 0; `DELIVERABLE PASS / TWINS 10/10 FAILED AS REQUIRED / CONTROLS 6/6 PASS` | PASS |

**PROVED (scope)** for this lane's statements: the enumeration is exhaustive over the nine
binaries; every tally cell is the frozen algebra of the record's own words; and the four
impossible rows are unreachable by every subset under their frozen requirements (checked over all
512). **PROVED MODULO the item table** for the item costs: each cost is the citing lane's number,
copied and asserted, not re-derived here. No theorem and no Lean in this lane.

## 8 · Open steps, named

1. **A central component outside the positive-cusp carrier class** — the only object that would
   move G10c, and the one the record has closed from every side (section 2.3). If the owner admits
   one, it must also clear the aperture bound and the LSB clause.
2. **The G8-healthy shape at `r_e`** — the only object that would move G2 as a pass. Every graded
   shape is out of band and breaks G8; the one in-band shape is unstable.
3. **A dynamical realization of the cluster U-profile at `f = 1`** — none in 144 runs.
4. **D15 and D16** — the two data waits.
5. **The measured donor depletion** `d >= 0.5957795496` (low-field) or `0.3172873259` (union),
   plus the transport flux — the G11a table reading's physical funding.
6. **The energy outlet for `S_Sigma`** and its 3+1 covariant lift.
7. **The record's parent-aggregation convention** (D3): the owner should decide whether the tally
   counts the carried sub-row (10/4/2/1) or every sub-row (which caps G10/G11/G13 at NOT DECIDED).
8. **The two `R_3` radii** (the device's 86.53 kpc and the record's settle radius 76.20 kpc) — which
   one rule 6 means, the owner's decision (`QW5_G11A_WITNESS` open 8).

## 9 · Files and how to rerun

From this folder:

```
python3 -B package_build.py        > package_build.out
python3 -B package_make_twins.py   > twins_make.out
python3 -B package_check.py        > package_check.out     # exit 0
```

- `package_common.py` — the frozen data: the seventeen rows, the nine binaries, the absent item,
  the numeric registry (54 entries, each with its source and footing), and the tally engine.
- `package_build.py` → `package.json` (512 combinations, the maxima, the packages, the impossible
  set, the owner decisions), `package_combinations.csv`, `package_build.out`.
- `package_check.py` → `package_check.out`; exit 0 on `package.json` and the six controls,
  non-zero on every twin.
- `package_make_twins.py` → `twins/T1-T10`, `twins/controls/C1-C6`, `twins/twins.json`,
  `twins_make.out`.
- `DEPARTURES.md` (D1-D10), `SOURCES.md` (every file read, with its pin).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
