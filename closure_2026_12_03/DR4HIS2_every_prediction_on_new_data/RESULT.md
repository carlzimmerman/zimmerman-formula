# DR4HIS2 result: every wide-binary prediction of the record, on every DR4 measurement now available

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1's registered word stay UNDECIDED
on both footings. A row's word on M2, M3 or M4 is information, never a registered word. Nothing here says data confirm,
support, rule out or close anything. Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays
ADOPTED. Criteria `FROZEN_CRITERIA.md` (c4590fcebe, committed alone first); code and outputs bf7d312a00 (`his2_score.py`,
`his2_score.out`, `his2_results.json`). No departures. Every measurement was seen before the criteria were written.

The four measurements (gamma, or gamma-equivalent 1 + Delta over a conditioned Newton reference; canonical / alt):

| | measurement | canonical | alt |
|---|---|---|---|
| M1 | registered 250 pc gamma-hat (registered total error) | 1.1375 +- 0.063 | 1.1575 +- 0.057 |
| M2 | DR4CS1 shell, over its own Newton reference 0.9793 / 0.9788 (registered sigma_tot) | 1.0732 +- 0.036 | 1.0662 +- 0.041 |
| M3 | DR4UG1 combined, all 20,527 pairs (empirical error) | 1.1087 +- 0.047 | 1.1022 +- 0.037 |
| M4 | DR4BF1 brightest thirds of both samples | 1.0334 +- 0.040 | 1.0489 +- 0.043 |

## Ranking tables

d = (measurement - prediction) / measurement error; a band reads 0 inside it, else the distance to its nearer edge.
Ordered by |d| from M3. Words are each row's own rule (DR4HIS1's functions, unchanged); on M1 they are DR4HIS1's
committed words; on M2-M4 they are **POST HOC information**. M2's word is from the shell over its own Newton reference for
the Newton-referenced rows (P0, P5, P8) and from the raw shell gamma-hat otherwise. Codes: notF not falsified, FALS
falsified (Arm A's rule, no stability gate), KILL / notK Arm B killed / not, CONS consistent, NAK between 2 and 3 sigma (not a
kill), SYSL systematic-limited (no verdict), STNE stability requirements not evaluable (no verdict), C / N / D consistent /
neither / disfavored (section 1.5), EXCL / TENS / C FN6's own words, "-" the row has no rule that applies to a pooled number.

### Canonical footing (a0 9.36e-11)

| row | prediction | status | d M1 | d M2 | d M3 | d M4 | own-rule word M1 / M2 / M3 / M4 |
|---|---|---|---|---|---|---|---|
| S7-brkt (G018 reading at 20 kAU) | 1.0950-1.1110 | IN FORCE (information row) | +0.42 | -0.60 | +0.00 | -1.55 | - |
| S8-plat (falsifier row 1 level) | 1.0470-1.1100 | IN FORCE (information row) | +0.44 | +0.00 | +0.00 | -0.34 | - |
| P0-MI | 1.0900 | SUPERSEDED (targets) | +0.76 | -0.46 | +0.40 | -1.43 | SYSL / SYSL / STNE / STNE |
| P0-MG | 1.1370 | SUPERSEDED (targets) | +0.01 | -1.75 | -0.61 | -2.61 | SYSL / SYSL / STNE / N |
| P6 chain (slight boost) | 1.0000-1.0725 | IN FORCE (row/info, no verdict weight) | +1.03 | +0.02 | +0.77 | +0.00 | NAK / CONS / NAK / CONS |
| S4-PQ (CW1 bare law) | 1.1490 | IN FORCE (information) | -0.18 | -2.08 | -0.86 | -2.92 | - |
| P2-RA | 1.1582 | SUPERSEDED | -0.33 | -2.33 | -1.06 | -3.15 | - |
| P3 Arm A | 1.1614-1.1814 | IN FORCE (row/info, no verdict weight) | -0.38 | -2.42 | -1.13 | -3.23 | notF / FALS (raw; notF over its Newton ref) / notF / notF |
| S2 law-first anchor | 1.1614 | IN FORCE (headline; read only) | -0.38 | -2.42 | -1.13 | -3.23 | UNDECIDED (chain) / - / - / - |
| S10-E6 | 1.0470 | NOT A REGISTRATION (info sentence) | +1.44 | +0.72 | +1.32 | -0.34 | - |
| S5 FN6 (0.4, 1.5) | 1.0350 | IN FORCE (description, not adopted) | +1.63 | +1.05 | +1.58 | -0.04 | EXCL / C / TENS / C |
| P2-a2 | 1.0310 | SUPERSEDED | +1.69 | +1.16 | +1.66 | +0.06 | - |
| W4-BL (bare law branch) | 1.1875-1.1950 | IN FORCE (branch never a verdict) | -0.79 | -3.13 | -1.69 | -3.89 | branch BM / - / - / - |
| S5 FN6 (0.3, 1.5) | 1.0044 | IN FORCE (description, not adopted) | +2.12 | +1.88 | +2.23 | +0.73 | EXCL / C / EXCL / C |
| P2-MG1 | 1.2139 | SUPERSEDED | -1.21 | -3.85 | -2.25 | -4.55 | - |
| S4-E55 | 1.2140 | IN FORCE (information) | -1.22 | -3.86 | -2.25 | -4.56 | - |
| P4 Arm B | 0.9975-1.0025 | IN FORCE (row/info, no verdict weight) | +2.15 | +1.94 | +2.27 | +0.78 | KILL / notK / KILL / notK |
| S4-N | 1.0020 | IN FORCE (information) | +2.15 | +1.95 | +2.28 | +0.79 | - |
| S5 FN6 (0.35, 1.5) | 1.0019 | IN FORCE (description, not adopted) | +2.16 | +1.95 | +2.28 | +0.79 | EXCL / C / EXCL / C |
| S6 CFG740 envelope | 1.0000-1.0009 | IN FORCE (scored only through R) | +2.17 | +1.98 | +2.30 | +0.82 | - |
| P1 gated | 1.0004-1.0006 | WITHDRAWN | +2.18 | +1.99 | +2.31 | +0.83 | - |
| P0-N | 1.0000 | SUPERSEDED (targets) | +2.19 | +2.01 | +2.32 | +0.84 | N / N / N / C |
| P5 Arm C | 1.0000 | IN FORCE as information (v1.1: retired) | +2.19 | +2.01 | +2.32 | +0.84 | NAK / NAK / NAK / CONS |
| P8 settling | 1.0000 | IN FORCE as information | +2.19 | +2.01 | +2.32 | +0.84 | NAK / NAK / NAK / CONS |
| S1 v3s screened | 1.0000 | IN FORCE (headline; read only) | +2.19 | +2.01 | +2.32 | +0.84 | UNDECIDED (chain) / - / - / - |
| S4-HALF | 1.2190 | IN FORCE (information) | -1.30 | -3.99 | -2.36 | -4.68 | - |
| S4-LOC1 | 0.9890 | IN FORCE (information) | +2.36 | +2.31 | +2.56 | +1.12 | - |
| S4-LOC3 | 0.9860 | IN FORCE (information) | +2.41 | +2.39 | +2.62 | +1.20 | - |
| P2-MG2 | 1.2592 | SUPERSEDED | -1.93 | -5.10 | -3.22 | -5.70 | - |
| P0-MOND | 1.3300 | SUPERSEDED (targets) | -3.06 | -7.04 | -4.73 | -7.48 | D / D / D / D |
| S12 gemini38 | listed only | NOT A REGISTRATION (owner quarantine) | not scored | | | | |

### Alt footing (a0 1.13e-10)

| row | prediction | status | d M1 | d M2 | d M3 | d M4 | own-rule word M1 / M2 / M3 / M4 |
|---|---|---|---|---|---|---|---|
| S7-brkt | 1.0950-1.1110 | IN FORCE (information row) | +0.81 | -0.71 | +0.00 | -1.08 | - |
| S8-plat | 1.0470-1.1100 | IN FORCE (information row) | +0.83 | +0.00 | +0.00 | +0.00 | - |
| P0-MI | 1.0900 | SUPERSEDED (targets) | +1.18 | -0.59 | +0.33 | -0.96 | SYSL / SYSL / STNE / STNE |
| P6 chain | 1.0000-1.0900 | IN FORCE (row/info, no verdict weight) | +1.18 | +0.00 | +0.33 | +0.00 | NAK / CONS / NAK / CONS |
| S5 FN6 (0.45, 3.0) | 1.1262 | IN FORCE (description, not adopted) | +0.55 | -1.48 | -0.64 | -1.80 | C / TENS / C / TENS |
| P0-MG | 1.1370 | SUPERSEDED (targets) | +0.36 | -1.75 | -0.93 | -2.05 | SYSL / N / STNE / STNE |
| S10-E6 | 1.0470 | NOT A REGISTRATION (info sentence) | +1.93 | +0.47 | +1.48 | +0.04 | - |
| P2-RA | 1.1582 | SUPERSEDED | -0.01 | -2.27 | -1.50 | -2.55 | - |
| S5 FN6 (0.4, 1.5) | 1.0400 | IN FORCE (description, not adopted) | +2.05 | +0.65 | +1.67 | +0.21 | EXCL / C / C / C |
| S5 FN6 (0.4, 2.0) | 1.0350 | IN FORCE (description, not adopted) | +2.14 | +0.77 | +1.81 | +0.32 | EXCL / C / TENS / C |
| P2-a2 | 1.0310 | SUPERSEDED | +2.21 | +0.87 | +1.91 | +0.42 | - |
| S5 FN6 (0.4, 3.0) | 1.0187 | IN FORCE (description, not adopted) | +2.43 | +1.17 | +2.24 | +0.70 | EXCL / C / TENS / C |
| P3 Arm A | 1.1917-1.2267 | IN FORCE (row/info, no verdict weight) | -0.60 | -3.10 | -2.40 | -3.33 | notF / FALS / notF / FALS |
| S2 law-first anchor | 1.1917 | IN FORCE (headline; read only) | -0.60 | -3.10 | -2.40 | -3.33 | UNDECIDED (chain) / - / - / - |
| S5 FN6 (0.35, 1.5) | 1.0106 | IN FORCE (description, not adopted) | +2.57 | +1.37 | +2.46 | +0.89 | EXCL / C / EXCL / C |
| S4-N | 1.0100 | IN FORCE (information) | +2.58 | +1.39 | +2.48 | +0.91 | - |
| S5 FN6 (0.3, 1.5) | 1.0081 | IN FORCE (description, not adopted) | +2.61 | +1.43 | +2.53 | +0.95 | EXCL / C / EXCL / C |
| S5 FN6 (0.35, 2.0) | 1.0062 | IN FORCE (description, not adopted) | +2.65 | +1.48 | +2.58 | +0.99 | EXCL / C / EXCL / C |
| S5 FN6 (0.3, 2.0) | 1.0044 | IN FORCE (description, not adopted) | +2.68 | +1.53 | +2.63 | +1.04 | EXCL / C / EXCL / C |
| P4 Arm B | 0.9975-1.0025 | IN FORCE (row/info, no verdict weight) | +2.71 | +1.57 | +2.68 | +1.08 | KILL / notK / KILL / notK |
| S6 CFG740 envelope | 1.0000-1.0009 | IN FORCE (scored only through R) | +2.74 | +1.61 | +2.72 | +1.12 | - |
| P1 gated | 1.0004-1.0006 | WITHDRAWN | +2.74 | +1.62 | +2.73 | +1.12 | - |
| P0-N | 1.0000 | SUPERSEDED (targets) | +2.75 | +1.63 | +2.75 | +1.14 | N / C / N / C |
| P5 Arm C | 1.0000 | IN FORCE as information (v1.1: retired) | +2.75 | +1.63 | +2.75 | +1.14 | NAK / CONS / NAK / CONS |
| P8 settling | 1.0000 | IN FORCE as information | +2.75 | +1.63 | +2.75 | +1.14 | NAK / CONS / NAK / CONS |
| S1 v3s screened | 1.0000 | IN FORCE (headline; read only) | +2.75 | +1.63 | +2.75 | +1.14 | UNDECIDED (chain) / - / - / - |
| S4-PQ | 1.2080 | IN FORCE (information) | -0.88 | -3.50 | -2.84 | -3.71 | - |
| S5 FN6 (0.45, 2.0) | 1.2125 | IN FORCE (description, not adopted) | -0.96 | -3.61 | -2.96 | -3.81 | C / EXCL / EXCL / EXCL |
| P2-MG1 | 1.2139 | SUPERSEDED | -0.99 | -3.65 | -3.00 | -3.85 | - |
| S4-LOC3 | 0.9810 | IN FORCE (information) | +3.09 | +2.10 | +3.26 | +1.58 | - |
| S4-LOC1 | 0.9790 | IN FORCE (information) | +3.12 | +2.15 | +3.31 | +1.63 | - |
| W4-BL | 1.2375-1.2425 | IN FORCE (branch never a verdict) | -1.40 | -4.23 | -3.63 | -4.40 | branch BM / - / - / - |
| P2-MG2 | 1.2592 | SUPERSEDED | -1.78 | -4.77 | -4.22 | -4.90 | - |
| S4-HALF | 1.2660 | IN FORCE (information) | -1.90 | -4.93 | -4.40 | -5.06 | - |
| S4-E55 | 1.2760 | IN FORCE (information) | -2.07 | -5.18 | -4.67 | -5.29 | - |
| P0-MOND | 1.3300 | SUPERSEDED (targets) | -3.02 | -6.51 | -6.12 | -6.55 | D / D / D / D |
| S12 gemini38 | listed only | NOT A REGISTRATION (owner quarantine) | not scored | | | | |

## In plain language

**The four measurements do not sit at one value.** The 250 pc sample reads highest (1.14 / 1.16), the combined value
1.11 / 1.10, the shell over its own Newton reference 1.07, the brightest pairs 1.03 / 1.05. They share pairs (M3 holds M1
and M2; M4 is a subset of both), so they are not four independent tests.

**Within 1 sigma of all four, on both footings: one row, S8's level band 1.047-1.11 (an information row of the falsifier
matrix).** It is a wide band, and a band reads zero anywhere inside it, so wide bands do well here by construction. Just
outside the 1-sigma line on one measurement each: the derivation-chain ceiling P6 (1.000-1.0725 / 1.09; 1.03 / 1.18 sigma
from the 250 pc value), the superseded 07-16 target 1.09 (P0-MI; 1.43 sigma from the brightest third canonical, 1.18 from
250 pc alt), and G018's 20 kAU bracket 1.095-1.111 (S7; 1.55 / 1.08 sigma from the brightest third). These are the
"slight boost" rows: about 5-10 % above Newton.

**3 sigma or more from at least two measurements.** Canonical: the bare-law branch W4-BL, CW1's E55 and HALF forms, the
superseded MG targets 1.2139 and 1.2592, and the MOND benchmark 1.33. Alt, the same plus Arm A (P3) and the law-first
anchor it shares with S2, CW1's PQ form, the FN6 point (0.45, 2.0), and CW1's two LOC forms (below Newton). The shell, the
brightest pairs and (alt) the combined value lie 3-5 sigma below the bare-law family's numbers; only the 250 pc value lies
within about 2 sigma of them.

**Newton and every Newton-equal row** (P0-N, Arm B, Arm C, settling, v3s screened, the CFG740 envelope, the withdrawn gated
branch, CW1's N, the low FN6 points): the measurements lie above them by 2.0-2.3 sigma (canonical: 250 pc, shell, combined)
or 2.7-2.8 sigma (alt: 250 pc, combined; the shell 1.6), and by 0.8-1.1 sigma for the brightest pairs. Under their own rules they read "between 2 and 3 sigma, not a kill" or "consistent"; Arm B's
kill line 1.084 is crossed by the 250 pc and combined values and not by the shell or the brightest pairs (POST HOC
information). These mocks hold no companions, and earlier lanes tie the excess level to RUWE and motion change, so a
reading above companion-free Newton is not by itself a gravity measurement.

**Cannot be told apart by these data** (distances within 1 sigma of each other on every measurement; full lists in
`his2_score.out`): (i) all Newton-equal rows with each other and with the low FN6 points; (ii) the slight-boost rows P6, S8,
P0-MI and S7 with each other (S10's 1.047 joins P6 canonical); (iii) on the canonical footing, the 1.14-1.16 rows P0-MG,
CW1 PQ, P2-RA, Arm A and the S2 anchor with each other; (iv) the bare-law family W4-BL, MG1, E55, HALF with each other.
On the alt footing the groups shift slightly (Arm A and the S2 anchor join CW1 PQ and MG1; FN6 (0.45, 3.0) joins the
slight-boost and 1.137 rows).

**Which theory is close?** On these four numbers the record's slight-boost rows (the derivation-chain ceiling, the 07-16 1.09
target, G018's numbers, the falsifier-matrix level) sit nearest overall; the bare law and MOND sit farthest; Newton-equal
rows sit about 2-2.8 sigma below three of the four measurements. That is a distance ranking, not a verdict: no registered
word changes and the excess may be companions.

## Binned profiles against the measured r_b by bin (information, no words)

Twelve bins 0.3-30 kAU; one free flat offset per sample (DR4SR1 form (i)); U = 250 pc (DR4SR1), V = shell (DR4UX1), joint = one
shared amplitude A, separate offsets. Templates r_b ~ gamma - 1 averaged over each bin (analytic; within 0.002 of the
mock-forward templates, 0.008 for S8hi). chi2 of N (no rise) is 13.1 (U, 11 dof), 32.9 (V, 11 dof), 46.1 (joint, 22 dof).

| profile | status | U: chi2 A=1, A | V: chi2 A=1, A | joint: chi2 A=1, A |
|---|---|---|---|---|
| G018t (G018 table) | S7, in force (information) | 7.3, 1.16 +- 0.48 | 17.1, 1.72 +- 0.39 | 24.3, 1.49 +- 0.30 |
| G018r (G018 reading paragraph) | S7, in force (information) | 33.3, 0.27 +- 0.15 | 33.0, 0.50 +- 0.18 | 66.3, 0.37 +- 0.12 |
| S8lo (plateau 1.047 beyond 7.4 kAU) | S8, in force (information) | 10.9, 0.68 +- 0.41 | 18.8, 1.26 +- 0.33 | 29.7, 1.03 +- 0.26 |
| S8hi (plateau 1.11 beyond 7.4 kAU) | S8, in force (information) | 26.9, 0.29 +- 0.17 | 29.1, 0.54 +- 0.14 | 56.0, 0.44 +- 0.11 |
| E6E7 (deepseek; this lane's reading) | S10, NOT A REGISTRATION | 6.7, 0.94 +- 0.37 | 13.7, 1.70 +- 0.35 | 20.4, 1.34 +- 0.26 |

At their printed size (A = 1) the low profiles (G018 table, the E6/E7 reading, the 1.047 plateau) lower chi2 below no rise in
every sample; the G018 reading paragraph and the 1.11 plateau raise it above no rise in U and in the joint fit (their rise
is too large there), and in V they sit level with no rise (33.0 and 29.1 against 32.9). The shell
asks for more rise than the 250 pc sample (A 1.3-1.7 against 0.7-1.2). DR4SR1 and DR4UX1 found that a hidden-companion
population gives the same rise (correlation -0.97 with the slight-boost amplitude; companion mock shells read RISE PRESENT
in 15 of 20), so these amplitudes do not separate gravity from companions. `deepseek_push/dr4_scorer.py` stays **not run**:
its input is per-pair rows (P_yr, s_kAU, gamma_v), and no DR4 catalogue of the record has per-pair orbital periods, which
the P-s ridge and E7's break in the period-separation diagram need.

## The rules on each input (detail in `his2_score.out`)

- M1 reproduces DR4HIS1's committed codes exactly.
- Arm A (P3), POST HOC: not falsified on M1 and M3 both footings; falsified on the shell's raw gamma-hat (both footings), on
  the shell over its Newton reference (alt only; canonical 2.45 sigma below the floor) and on the brightest third (alt only).
- Arm B (P4): killed from above on M1 and M3, not on M2 or M4.
- Arm C / settling (P5, P8): "not a kill" (2-3 sigma) on M1, M3 and the shell canonical; consistent on the shell alt and M4.
- Chain (P6): above the ceiling, not a kill, on M1 and M3; consistent on M2 and M4.
- P0 (07-16 rule): every non-Newtonian word is systematic-limited (M1, M2: the shell's kappa 1.067 / 1.069 is outside
  [0.95, 1.05]) or stability-not-evaluable (M3, M4); 1.33 disfavored everywhere.
- FN6 window (S5): EXCLUDED as a window only on M1 canonical; not excluded elsewhere.
- NOT EVALUABLE on M2-M4: P7 (direction split), W4 (O15 label, DR4BR1 bins, NSS-off rung), P9 / S6 R part, S4's Q part; chain
  rows S2, S3, W1, W2, W8 are read only on M1. S12 is not scored.

## Twins and checks

- **T1 PASS**: DR4HIS1's `main` re-run on its original inputs (output redirected to session scratch) reproduces
  `wb_rows_dr4.json` block for block, and its `.out` text byte for byte.
- **T2 PASS**: planted inputs (1.25 +- 0.03 and 0.90 +- 0.02) give every code fixed in the criteria (guard zone everywhere;
  Arm A falsified, Arm C disfavored sub-Newton, chain consistent).
- **T3 PASS**: Arm B's inequality reversed in memory; H2 (wb_h2.py) flags P4 on both footings.
- **H2 PASS** on M1, M2 raw, M2 over its reference, M3, M4, both footings.
- K2: this lane's fitter with DR4SR1's own mock templates reproduces its U amplitudes to 0.01; K3: the joint G018t fit with
  DR4UX1's mock shapes gives A 1.532 +- 0.307 against DR4UX1's 1.533 +- 0.307.

## Caveats

- POST HOC on results already seen; every choice of input number, reference and error was made knowing them.
- The four measurements overlap in pairs; "within 1 sigma of all four" is not four independent agreements.
- Conventions differ: M1 is the raw registered gamma-hat; M2-M4 are gamma-equivalents over conditioned, companion-free Newton
  mocks; S4 and S5 targets are through-the-pipeline numbers (their Newton 1.002 / 1.010, 0.9919 / 0.9794). Offsets up to
  about 0.02 follow.
- Bands read zero inside, which favours wide bands (S8, S7, P6).
- The shell's raw and Newton-referenced readings give different Arm A words on the canonical footing; both are printed.
- On M3 the rules add their frozen 0.02 to an empirical error that already holds sub-sample scatter (double counting,
  conservative). Stability requirements are not evaluable on M3 and M4; on M2 they fail on kappa alone.
- P2's MG targets are compared on both footings, as DR4HIS1 does.
- The E6/E7 profile is this lane's reading of an unregistered prediction; V's covariance carries the Newton-mock term on the
  diagonal only (K3 shows no visible effect).
- Statistical errors only in the profile fits; no calibrated p, so no profile words.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
