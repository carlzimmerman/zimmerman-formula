# JGS1 RESULT: one joint grader, one sweep. NO MEMBER PASSES, on both footings and both wide-binary readings

**Words:**
- **NO MEMBER PASSES** on canonical and alt, under the registered G2 reading (R) and under the Newton reading (N).
- **Best tally, each footing:** 10 PASSES / 5 FAILS / 2 NOT DECIDED on R, and 11 / 4 / 2 on N. Both are reached
  only by form B itself (the 25 pc single length with rule 6; 10 members, one per g_*).
- **No template beats form B.**
  - Best template count over the seven movable static rows (G1, G2, G3, G6, G10, G11, G13): 3 on R (G1, G3, G6) and 4
    on N (adding G2).
  - The relativistic rows read NOT GRADED for every member except form B, because no action stands behind a template.
  - So the best non-form-B tally is 6 / 5 / 2 / 4 on R and 7 / 4 / 2 / 4 on N.
- **Rows that pass for no member, either footing:**
  - always: G0 (G0b, a derivation gate, reported as it stands), G10 (G10c), G11 (G11a), G13 (G13a), G15 (data label)
    and G16 (Carl's decision);
  - on R only: **G2 as well**.

Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No fetch.
Criteria: `JGS1_CRITERIA.md`, committed alone first (local 8dd6abcf2c, origin 1afd2d2664), not blind.

## What the sweep was

- **1,509,789 members per footing:**
  - 65,610 two-length step screens (L_hi where the external field is at least g_*, L_lo below it; 81 lengths from 0
    and 1 kAU to 272.6 pc; 10 values of g_*);
  - 33 tidal steps (TWR1's family (i));
  - each crossed with 23 halo edges (rule 6, plus EHS1's f 0.15-1.5, variants N and D);
  - cold share 5.41.
- Single length (form B's 25 pc among them) and the tidal step are subfamilies.
- Every screen and edge row is the record's own grader, exec'd from pinned source or read from its committed output
  at the exact member:
  - G1 and G3: TWR1's CW1 solver;
  - G2: TSS1's ARA6 bins harness and TWR1's frozen DR4 pipeline;
  - G6: D10's L*_95 lines;
  - G10a: SGS1's PD1 P2 grader;
  - G11a: EHS1's B21 rows.
- The one surrogate is G13a for edge members. It is a bound taken from the edge's DeltaSigma ratio on EHS1 stage 2's
  M3 cluster, read on the side favourable to passing.

## Controls (all pass)

| control | result |
|---|---|
| K0 form B | the joint grader returns FRZ1's seventeen words on both footings (10 / 5 / 2; G10a PASSES) |
| K0 form B-G | RGT2's committed numbers through the joint grader's lines return RGT2's seventeen (6 / 5 / 2 / 4) on both footings |
| K0 physics, bins | bare law 48.831 / 84.536 (line 48.83 / 84.54 +- 0.01); all screened 27.672; tidal step at TWS1's T* equals TWS1 (0.0) |
| K0 physics, pooled | bare 1.146875 / 1.206875, all screened 0.9925 / 1.013125, tidal 1.17875 / 1.22625: all to 0.0 (line 1e-4); TWR1's own KP, K0b, K2 replays pass |
| K0 physics, Cassini | r_s,min(Park) 5,833.7 / 6,092.8 AU reproduces cq1.json's x_s,min exactly |
| K0 physics, SPARC | L = 0 rms 0.05627 / 0.05583 equals SGS1 K0 (0.0) |
| K0 physics, G13a | Z at R = 1 equals ZN4's +4.408 / +4.407 (0.0) |
| K0 physics, G11a | rule-6 row equals EHS1 K0r6 (0.0) |
| K0 physics, G13a route | dsig_law reproduces EHS1 stage 2 (0.0) |
| MUTATE | extra field zeroed OUTSIDE L, at form B's 25 pc: K0 form B reads 8 / 7 / 2 (G1, G3 and G10a flip to FAILS), so K0 fails as required: **BITES** |
| Lean | `JGS1.lean` exit 0 (34 theorems: both K0 lists, form B's tally, and per footing and reading: no member passes, the never-passing rows, best-tally sums); `JGS1_MUTATE.lean` (G11 planted as passing for some member) exit 1 |
| KR | one thread, nice 15, peak RSS 2.96 GB (bins), below 3.5 |

## Why each failing row fails for every member

**G2, registered reading: the seven DR4 bins.**
- No sharp step fits the bins. The lowest chi2 over all 114 graded lengths and T* is:
  - canonical: 20.50 (step, L 11.5 kAU) and 19.85 (tidal, T* 7.5e-26);
  - alt: 23.42 (step, 17.8 kAU) and 23.03 (tidal);
  - line: 14.07.
- The pooled estimator does land in Arm A's band in places:
  - canonical: S4 1.1756, EXT 1.1780 at 3.2 kAU, where the bins chi2 is 46.5;
  - alt: S4 1.2225, EXT 1.1994 at 15.4 kAU, where the bins chi2 is 24.4.
- Wherever the pooled gamma lands in the band, the bins miss. TWS1 found this for the tidal step alone; it holds for
  every length here.
- So, against the by-hand guess, the two-length screen does not open G2 together with G6. It frees G6 from G2, but G2
  has nothing to give: **no step screen in this family passes G2's letter.** The binaries' 2-30 kAU profile asks for
  a smooth turn-on, not a step.
- Smooth templates already on record (TSS1 n 0.7; RGT2's Gaussian filter) meet the bins, but are not in this family.
  RGT2's filter does it AT THE EDGE and fails G6.

**G2, Newton reading** (|S4 - Newton| <= 0.03, the stated line). It passes whenever every binary is screened:
- canonical from L 31.6 kAU (S4 1.0212);
- alt from a slightly longer L;
- form B included.

So under N, form B gains G2 (11 / 4 / 2). The two-length subfamily also reaches G2 and G6 together, but with no action
behind it (7 / 4 / 2 / 4).

**G11a** (EHS1's B21 rows, all five groups inside 2 sigma and p >= 0.01):
- No edge passes on either footing. The best chi2 is 427.8 at f 0.3 (canonical) and 424.3 (alt).
- The host-free HF230 rows, beside: none passes either. alt N at f 0.4-0.6 has all five groups inside but p 0.003-0.005
  (KRR1's p >= 0.01 line).

**G13a** (bound):
- The largest outer-band ratio any edge gives is 1.18 (f 0.3). That moves Z from +4.41 to +2.81 / +2.79 at the
  primary cell.
- It passes in no h cell pair at either f*. Since the bound is read on the passing side, G13a FAILS for every edge.

**G10 (G10c), G15, G16, G0 (G0b):** independent of every knob here (HUD radii >> 272.6 pc; data label; decision;
derivation), as frozen.

## Per-row reach in the family (canonical / alt)

- **G1:** passes for L_Sun >= 5,834 / 6,093 AU (Park); Hees beside, at 5,260 / 5,493 AU.
- **G3:** passes for every L on the grid from 1 kAU (no enclosed phantom at the planets). It fails without a screen (worst planet 6.7e4 / 8.1e4 of
  its line).
- **G6:** passes for L_Pal4 >= 21.68 / 22.85 pc. Tidal members never pass (Pal 4's tide is below every T* graded).
- **G10a:** holds at every length and T* (worst rms 0.05645 / 0.05607 at 272.6 pc; line 0.0660). SPARC does not bind
  on this grid.
- **G11a, G13a:** fail at every edge, as above.

**Pairs never passing together** (among rows that each pass for some member): none on either reading. On R, G2 itself
never passes, so G2 against G6 is no longer a pair conflict but a single-row wall.

**Subfamilies:**

| subfamily | best (P, F), R | best (P, F), N | G2 and G6 together |
|---|---|---|---|
| single length | (10, 5) | (11, 4) | R never; N yes |
| two-length | (6, 5) | (7, 4) | R never; N yes |
| tidal | (5, 6) | (6, 5) | never |

## Limits

- A member that passes rows is a template: no action is behind any screen here except form B's own. That is why
  G4, G5, G8, G9 and G0a read NOT GRADED for every other member.
- The grids are finite: lengths step by 15 %, g_* takes 10 values, edges 23. The bins wall holds across the whole
  grid with a margin of at least 6 in chi2 (D3).
- Wide binaries are read both ways. R is the gate's letter. N's 0.03 line is a stated choice: the sigma of the
  independent statistic EBM1 quotes, not a gate line.
- Pal 4's external-field bracket is taken from ALT1's band extremes, and is wider than D10's x_e bracket. SPARC's is
  [0, 0.014 a0], because no per-galaxy field is on record. Rows carried at L <= 272.6 pc (G10b-d, G11b-c, G12,
  G13b-d, G14, G16) rest on the size bound, not on a rerun.
- G13a for edge members is a bound, not a grade.
- Cold share is one point (5.41). No other cold share has a graded G14.

## What was not computed

- Smooth screens: TSS1's n family, or a smooth two-variable screen. A smooth two-variable screen (size AND external
  field, soft turn-on) is the one door this lane leaves open: it could meet the bins at the binaries and still screen
  Pal 4. It was not graded, and it would still be a template.
- Non-local screen variables.
- Carriers or actions for any template.
- A full G13a grader with an edge.
- Edges off EHS1's grid.
- Any rerun of the carried rows.

## Files

- `jgs1.py`: modes local, bins, g2, sparc, edge, grade, with `--mutate`.
- Outputs: `jgs1_{local,bins,g2,sparc,edge,grade}[_MUTATE].{json,out}`.
- Tables: `jgs1_length_classes.csv`, `jgs1_screen_groups.csv`, `jgs1_edge_members.csv`.
- Lean: `JGS1.lean`, `JGS1_MUTATE.lean` and their `_lean.out`.
- `DEPARTURES.md` (D1-D3).
- Run logs and the full member file are git-ignored.

kappa = 1/2 and 5.41 FITTED. Cold dark energy, never a particle. Information for Carl's decision only. Adopts nothing;
changes no gate word.
