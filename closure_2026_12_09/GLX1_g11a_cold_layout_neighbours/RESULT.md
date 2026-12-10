# GLX1 RESULT: G11a with the cold layout the rules force and the lens sample's own neighbour weights (2026-12-09)

**Carl's words (2026-12-09):** "swing it with my value".
Spec: `FROZEN_CRITERIA.md` (committed alone first, local 079a2edf20). Departures D1-D5 in `DEPARTURES.md`.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Cold dark energy is a
gravitating field component. Footings never pooled. No network.

## 1. Verdict: MOVES / MOVES (canonical / alt)

**No layout the rules force passes G11a, and no chosen one does either (0 of 12 on each footing). The forced amount of
the region's own baryons moves G11a by about 23 % in chi2, but it still fails.**

- **Where the record's 199 comes from: the counted-once fix, not the law, the share or rule 6's shape.** The fix puts
  neighbours inside the lens's turnaround radius r_ta in as bare baryons. Give them back their own layout and the same
  rule-6 lens scores **118.0 / 119.3**, not 199.1 / 195.8.
  - The fix costs +81 / +77 chi2: G1M goes +0.085 -> +0.185 and G3M +0.110 -> +0.273.
  - The law's own lens with the cap at the share costs +3.7 canonical (113.7 -> 117.4). On alt it gains (126.8 -> 112.1).
  - Rule 6's shape beyond the cap costs +0.6 / +7.2.
  - So the gap sits in how neighbours inside r_ta are counted. The law and the layout are not where it comes from.
- **The forced layout.** The Lagrangian sphere that holds X = 59.5 M_b of dust also holds 59.5 / 5.41 = 11.0 M_b of
  baryons, of which the galaxy is 1. So C5 adds the region's other 10.0 M_b between R_set and r_ta.
  - The amount is forced by rules 2 and 5. The shape is not, so three shapes were tried.
  - Best is C5r (reference shape): chi2 **151.8 / 152.1** (N-QNL). G1M +0.122 / +0.119 and G3M +0.211 / +0.210, both
    still 5 sigma low.
  - C5u scores 176.4 / 173.5 and C5s 190.1 / 187.1.
- **Neighbour treatment barely matters.** Pair-weighted bin averages move each group by 0.012 dex or less (chi2 by
  about 1). WEB1's nonlinear shifts are 0.003 dex or less. The record's linear sum is not the problem on B21's data.
- **The two-halo completion (C4, chosen) makes it worse.** a2 lifts the model at G3M (-0.10 dex) but drops the isolation
  selection that a1 measures. Every C4 layout reads 157-220 against C5r's 152.
- **Card unchanged: 10 / 5 / 2 on both footings** (G11a FAILS, so G11 FAILS). G13a, G14 and G10a are carried
  unchanged (section 5).

## 2. Step 1: the record's 199.1 / 195.8 decomposed (CENTRAL, N-LIN; logA = log data / model)

| rung | G100 | G200 | G300 | G1M | G3M | chi2 (canonical) | chi2 (alt) |
|---|---|---|---|---|---|---|---|
| D0 baryons only | +0.841 | +1.135 | +1.383 | +1.672 | +1.858 | 1445.9 | 1445.9 |
| D1 bare law, no neighbours | +0.035 | +0.087 | +0.101 | +0.147 | +0.010 | 132.1 | 100.8 |
| D2 bare law + linear neighbours (EGA1's BLAWPT) | +0.018 | +0.060 | +0.044 | +0.035 | -0.136 | **113.7** | **126.8** |
| D3 law capped at the share X | +0.019 | +0.054 | +0.039 | +0.032 | +0.097 | 117.4 | 112.1 |
| D4 rule-6 layout, no neighbours | +0.038 | +0.030 | +0.056 | +0.186 | +0.285 | 197.3 | 193.6 |
| D5 rule-6 layout, neighbours at full layout everywhere | +0.022 | +0.000 | +0.003 | +0.085 | +0.110 | **118.0** | **119.3** |
| D6 the record (neighbours inside r_ta as baryons) | +0.036 | +0.028 | +0.053 | +0.185 | +0.273 | **199.1** | **195.8** |

The group values in the table are canonical. Alt rows are in `glx1_core.json` (`ladder`). Block chi2 per group
(canonical; not additive):

| rung | G100 | G200 | G300 | G1M | G3M |
|---|---|---|---|---|---|
| D2 | 9.8 | 19.0 | 18.5 | 11.3 | 54.8 |
| D3 | 9.8 | 18.7 | 16.8 | 34.8 | 41.1 |
| D5 | 9.0 | 13.1 | 15.0 | 44.2 | 41.8 |
| D6 | 9.9 | 14.5 | 20.9 | 87.1 | 78.3 |

What each piece costs (canonical / alt chi2):

| piece | rungs | cost | what moves |
|---|---|---|---|
| law | D0 -> D2 | -1332 / -1319 | everything |
| cap at the share | D2 -> D3 | +3.7 / -14.7 | G3M -0.136 -> +0.097: the over-prediction becomes an under-prediction |
| rule-6 shape | D3 -> D5 | +0.6 / +7.2 | G200 / G300 improve, G1M worsens by 0.05 |
| neighbour term (a1, under the fix) | D4 -> D6 | -1.8 / +2.2 | G3M only, by -0.012 |
| **counted-once fix** | D5 -> D6 | **+81.1 / +76.5** | G1M +0.10, G3M +0.16 |

Per mass bin and per radius, data / model ratios are in `glx1_core.json` (`block_CENTRAL.ratio`).

## 3. Step 2: the layouts (CENTRAL chi2; N-QNL = pair-weighted + WEB1 shifts, N-LIN beside)

| layout | status | canonical QNL (LIN) | alt QNL (LIN) | G1M / G3M (canonical QNL) |
|---|---|---|---|---|
| C0 record | forced | 197.0 (199.1) | 194.1 (195.8) | +0.183 / +0.276 |
| C3 branch by v* | = C0 | no node above v*(0.3): largest v_ta 518 km/s vs 570 / 689 | same | - |
| **C5r** region baryons, reference shape | amount forced, shape chosen of 3 | **151.8** (153.6) | **152.1** (153.4) | +0.122 / +0.211 |
| C5u uniform | same | 176.4 (178.2) | 173.5 (175.0) | +0.177 / +0.218 |
| C5s shell at r_ta | same | 190.1 (191.9) | 187.1 (188.6) | +0.187 / +0.239 |
| C4a a2 replaces a1 | chosen | 220.3 (232.6) | 216.9 (228.8) | +0.195 / +0.166 |
| C4b a1 + a2 | chosen | 206.9 (218.1) | 203.8 (214.7) | +0.195 / +0.237 |
| C4a + C5r / u / s | chosen | 170.9 / 198.7 / 216.0 | 170.6 / 195.2 / 212.5 | best +0.133 / +0.129 |
| C4b + C5r / u / s | chosen | 157.0 / 184.8 / 202.4 | 157.1 / 181.7 / 199.3 | - |
| C1 smooth beyond R_set | bracket, not allowed | (827.8) | (794.9) | - |
| C2 reference everywhere | bracket, not allowed | (232.7) | (232.6) | G100 -0.115 |

- Every layout's CENTRAL and FAVOURABLE fail, so the record's word for each is FAILS.
- Look-elsewhere: the best layout of all 12 (C5r) reads 156.8 / 157.1 with 2 ln 12 added (p 2e-13).
- The word on all three estimators is MOVES on both footings: chi2 drop 23.7 % / 22.3 %, G1M and G3M each 0.062 dex
  toward the data (`glx1_card.out`).

**Post hoc C6 (D2; information only, never in the word).** C6 puts the charge the inside-r_ta neighbours brought
(f_in = -0.05, +0.39, +0.57, +0.58 of the lens per bin) into the lens's own layout.
- It closes G1M (-0.008 / -0.011) and nearly closes G3M (+0.086).
- But scaling the whole lens layout, the law's halo inside R_set included, over-predicts 0.08-0.45 Mpc by
  0.13-0.17 dex. chi2 is 264 / 321.
- On C5u it gives G1M -0.013 and G3M +0.026 (inside 1 sigma), with the same inner over-prediction.
- So the outer groups want the neighbours' charge. Where it sits inside r_ta decides whether the inner groups survive.
  Placing it only outside R_set was not tried; that would be a new lane.

## 4. Controls

| control | result |
|---|---|
| K0 record R6cX CENTRAL chi2 | 199.1117588282 / 195.8266541520 = ISO1 (rel 0); FAVOURABLE rel 0: PASS |
| K0 EGA1 BLAWPT | 113.7364312784 / 126.7925732869 = EGA1 (rel 0) after D1: PASS |
| K1a Astra midpoint, K1000 + LEGACY, D7 + D8, both footings | 8 / 8 exact (max dlogA 2e-16): PASS |
| K1b Astra pair-weighted | 8 / 8 within 0.003 dex, chi2 within 0.9: PASS |
| K2 (i) self-plant, LIN and PAIR | logA 0, chi2 0: PASS |
| K2 (ii) point + SIS bin average vs closed form | 4.4e-16; harness deep-law ESD vs SIS 7.4e-4: PASS |
| K2 (iii) planted G1M gap x 10^0.1 | recovered +0.1000, group fails: PASS |
| MUTATE (i) C5 amount 0 vs C0 | 0.0: PASS |
| MUTATE (ii) share x 0.5 (D3) | G1M +0.185 -> +0.472: BITES |
| MUTATE (iii) pair weight R^0 vs R^2 | 0.0117 dex: BITES |
| Lean | `GLX1.lean` exit 0; `GLX1_MUTATE.lean` (C0 flipped to passing) exit 1 |

**Astra's regrade reproduced (K1), and C5 beside it on the raw stack (information, `glx1_k1.out`).**
- On RAW11's DR4.1 stack, C5r with pair weights reads G1M +0.082 / +0.099 against Astra's +0.108 / +0.127. That still
  fails at about 2 sigma, chi2 53.1 / 55.5 on 44.
- On Legacy, C5r passes (chi2 65.2 / 65.8) and so does C5u canonical. Those are information rows on another data
  vector, not the gate.

## 5. The other rows

| row | word | why |
|---|---|---|
| G11a | FAILS / FAILS (record grader, every layout) | section 3 |
| G11b | NOT DECIDED (carried) | Carl's NO POWER on rows 12, 13 |
| G11c | PASSES | C5r rescales V3W's A to 1.019 / 0.936 (model x 1.11 at 0.08-0.31 Mpc); C5u / C5s change it by 0.001 |
| G11 | FAILS | G11a |
| G13a | FAILS (carried, +4.41 / +4.07) | clusters are hot-branch and count all baryons; C5 does not touch them; cluster r_ta >= 5.8 Mpc (12 Mpc at M_b 1e14), beyond G13a's window, so C4 does not reach it either |
| G14 | PASSES (carried) | every layout keeps the share's total and its w = 0 linear behaviour; C5 is the region's own baryons, which the cosmology already holds. Row 25 is not regraded; C5 moves 10.0 M_b per galaxy into 47 kpc-1.4 Mpc |
| G10a | PASSES (carried, 0.0563 / 0.0558) | nothing is added inside R_set (smallest 46.7 kpc) |

**Card for the best forced layout (C5r), both footings: 10 / 5 / 2 / 0 / 0, the same as form B's record.**

## 6. By-hand guess against the outcome

- **Right:**
  - K0 / K1 reproduce.
  - C5 moves G1M by about 0.06 and fails (guessed +0.12, got +0.122).
  - Pair weights and nonlinearity are small.
  - C4 does not rescue G1M.
  - Words MOVES / MOVES; card unchanged.
- **Wrong:**
  - The decomposition. I guessed the cap at the share was the big cost. It is the counted-once fix (+81 / +77). The cap
    costs +3.7 canonical and gains 14.7 on alt.
  - C4a makes chi2 worse, not better: it fixes G3M only partly and costs the isolation term.

## 7. Files

- Frozen spec and departures: `FROZEN_CRITERIA.md`, `DEPARTURES.md`.
- Core run: `glx1_core.py` -> `glx1_core.json` / `.out`, log `run_core.txt`.
- K1 on the raw stack: `glx1_k1.py` -> `glx1_k1.json` / `.out`, log `run_k1.txt`. It ran on the core's prefix before
  the print fix of the second start, so the layout code is the same.
- Words and card: `glx1_card.py` -> `glx1_card.json` / `.out`.
- Lean: `GLX1.lean`, `GLX1_MUTATE.lean` and their `_lean.out`.
- Disk watchdog: `watchdog.sh` and its log `watchdog.log`; it never paused.
- First-run logs: `first_run_k0_constant/` (D1).
- No raw data.
