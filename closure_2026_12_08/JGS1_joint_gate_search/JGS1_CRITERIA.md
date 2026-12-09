# JGS1 frozen criteria: one joint grader for all seventeen rows, and one sweep over a stated family of completions

2026-12-08. Committed alone, before any JGS1 script or number. Opened on the coordinating session's task, which relays
Carl's request for one final computation not done anywhere in the record. Information for Carl's decision only:
adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Canonical (a0 9.3603e-11) and alt (1.1312e-10 m
s^-2) footings are never pooled. No fetch, no download.

**Not blind.** Read before writing: `FRZ1_record_freeze/CLOSURE_SHEET.md`; RGT1 and RGT2 (+ A1) RESULT files and their
graders; ALT1 RESULT; LFX1 RESULT and `lfx1_g13a.out`; EHS1 RESULT and the key layout of `ehs1.json` /
`ehs1_hf230.json`; TWR1 RESULT and `twr1.py`; TSS1 `tss1.py` (bins and g2 modes); SGS1 `sgs1.py` hooks; CQ1's
`cq1.json` (G1_G2, G3, G6, windows); D10's `d10_native_lstar.out` (L*_95 lines); ALT1's `alt1.json` bands. So the
following are known before the run: no EHS1 edge row on the B21 stack puts all five G11a groups inside on either
footing; form B reads G2 FAILS and G6 PASSES; form B-G the reverse; TWR1's tidal step reaches Arm A's band in a narrow
slice; G13a's form B Z is +4.41 / +4.41 at the graded cell. Nothing in the joint sweep itself has been computed.

## 1. Question

With the core fixed (the law nu = 1/2 + sqrt(1/4 + 1/y), a0 from dark energy, kappa = 1/2), does ANY completion in the
family of section 2 pass all seventeen rows? If not, what is the best tally per footing, and which rows never pass
together?

## 2. The family (a completion = screen x halo edge x cold share)

### 2a. Screen: a step in system size whose length depends on the external field (two local variables)

Inside a sphere of radius L around a body's centre, the law's extra field is zeroed (CQ1's one-line screen, as used by
TWR1 / TSS1 at n = infinity); outside, the law is unscreened. The length depends on the external field g_e at the
system:

    L(g_e) = L_hi  if g_e >= g_*,      L(g_e) = L_lo  if g_e < g_*.

Grid (both footings, same grid):
- **lengths** (L_hi and L_lo each): 0 (no screen) and 10^(k/16) kAU for k = 0, 1, ..., 76 (1 kAU to 272.6 pc), plus the
  exact points 25 pc (form B), 21.68 pc and 22.85 pc (D10's L*_95 lines). 81 values.
- **g_*** (m s^-2): 1e-12, 3e-12, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1.5e-10, 1e-9. At 1e-9 every class
  below takes L_lo.
- **special cases inside the grid:** single length (L_hi = L_lo, or g_* = 1e-9); form B's screen is the single length
  25 pc.
- **tidal special case** (TWR1 family (i), step at n = infinity): around each body r_s = (2GM / (T* - T_host))^(1/3),
  T* on TSS1's grid 10^(k/8), k = -216 ... -184. Graded by the same rows (section 3) with each class's r_s from its
  own mass, as TWR1 / TSS1 / CQ1 do.

Classes and the external field each sees (actual-field convention, Carl 11-12):
- **Sun (G1, G3):** g_e = 2.32e-10 (GCAS, TWR1).
- **Local wide binaries (G2):** g_e = 1.9e-10 (GPRI, TWR1).
- **Pal 4 (G6):** g_e bracket = ALT1's `alt1.json` P4 g_int / g_ratio extremes, per footing (computed by the script
  and printed). If the bracket straddles g_*, Pal 4 is graded at both lengths and G6 PASSES only if both pass.
- **SPARC galaxies (G10a):** no per-galaxy field on record. Bracket [0, 0.014 a0] of the footing (the record's field
  rows, EHS1 / SWE1). Straddling as Pal 4.
- Rows whose systems are kpc or larger (G10b-d, G11, G12, G13, G14, G16): unchanged by any L <= 272.6 pc in the
  grid (stated bound, section 6), carried at form B's words except where section 3 says otherwise.

### 2b. Halo edge (rule 6 and EHS1's one-edge family)

Edge r_e = phi x R_fold, R_fold = 0.49 r_ta (XJ1 / EHS1 A2). Grid: rule 6 as adopted (form B), and EHS1's
f = r_e / r_ta in {0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 0.9, 1.1, 1.3, 1.5} (phi = f / 0.49), variants N and D, at
g_ext 0 (EHS1's primary). XJ1's forest mark per f is printed beside each edge member (not a gate).

### 2c. Cold share

Fixed at 5.41. G14 is graded PASSES at the fitted 5.41 only, and the forest bounds any other cold amount (PA21: <= ~1 %
of a mixed component); no other cold share has a graded G14 on record. One grid point, stated as a limit.

A member = (screen, edge, cold share). Screen members: 81 x 81 x 10 step members plus 33 tidal members; edge members:
1 + 11 x 2 = 23.

## 3. The joint grader: seventeen words per member per footing

Rows G0-G16 as the closure sheet (parents: G0 via G0a/G0b, G10 via a-d, G11 via a-c, G13 via a-d; a parent FAILS if
any sub-row FAILS). Word scale as the sheet, plus NOT GRADED FOR THIS COMPLETION and NOT EVALUABLE.

| row | depends on | grader in this lane | line |
|---|---|---|---|
| G0 | nothing here | G0b FAILS for every member (derivation gate, never searched away); G0a as the relativistic rows | - |
| G1 | L at the Sun | TWR1's exec'd CW1 / CQ1 solver: the sphere screen passes Park iff L_Sun >= r_s,min(Park) (CQ1's x_s,min rule, recomputed here) | Park 5.2e-27 s^-2; Hees beside |
| G2 | L at the binaries | (a) DR4's seven bins: ARA6's harness as TSS1 bins mode, per pair gamma = 1 inside L (r3d < L), else gamma_PQ; (b) pooled estimator on TWR1's 4 populations (S4) and 16 (EXT), TWR1's pipeline block as TSS1 g2 mode | registered reading R (graded): chi2 <= 14.067 AND S4 mean in Arm A's band AND EXT mean in band (RGT2's rule). Newton reading N (beside, both reported): \|S4 - S4(all screened)\| <= 0.03 |
| G3 | L at the Sun | TWR1's g3row with r_s = L: Earth, Mars, Saturn anomalies <= lines; Newtonian-limit extra field <= 2.3e-5 of g_N | as RGT2 |
| G4, G5, G8, G9, G0a | the action | form B's committed words at form B's member only; every other member NOT GRADED FOR THIS COMPLETION (no action behind a template); form B-G as RGT2 | - |
| G6 | L at Pal 4 | D10's L*_95 at P1 E_mid (21.68 / 22.85 pc): PASSES iff L_Pal4 >= that line, else FAILS (P4R1's corner FRAGILE beside). Tidal members: Pal 4 screened iff T* <= CQ1's Pal 4 T_a (1.17e-29) | D10 |
| G7 | nothing here | PASSES (no particle in the family) | - |
| G10 | G10a: L at SPARC | SGS1's exec'd PD1 P2 grader, T_A, Upsilon held (fixk from the unscreened run), extra field zeroed at points with R < L (tidal members: S = 0 where T_A > T*); G10b, G10d, G10c carried (form B words; L <= 272.6 pc is below the HUD radii graded) | rms <= 0.0660 |
| G11 | edge | G11a: EHS1's committed B21 rows (EFG1 / KRR1 harness, CENTRAL, g_ext 0), rule 6 = its K0r6 row: PASSES iff all five groups inside 2 sigma AND chi2 p >= 0.01; HF230 rows beside (information). G11b, G11c carried | KRR1 |
| G12 | nothing at L <= 272.6 pc | PASSES carried | - |
| G13 | edge | G13a surrogate: Z(f) = (A - pred_B x R(f)) / s, A, s and pred_B = A - Z_B s from ZN4's committed G-OUT-M3 (LFX1 `lfx1_g13a.out`, form B rows), R(f) = the largest DeltaSigma ratio cut / uncut over G-OUT bins (RC >= 1.42 Mpc) on EHS1 stage 2's M3 median cluster (`dsig_law`, variant N; N bounds D from the passing side); PASSES iff \|Z\| <= 2 in both h cells at either f*. rule 6: R = 1. G13b-d carried | ZN4 |
| G14 | cold share | PASSES at 5.41 | - |
| G15 | data only | CANNOT BE DECIDED WITH DATA IN HAND for every member | - |
| G16 | nothing at L <= 272.6 pc | NOT DECIDED (by Carl's decision 12-07n), exact-field FAILS beside | - |

Surrogates (fast, used only where stated): G13a's R(f) bound (checked against its full grader at R = 1, which must give
ZN4's Z exactly; no full grader exists for an edge member, stated as a limit, and a G13a word from it is labelled
BOUND). Every other screen and edge row above is the committed grader itself (exec'd from pinned source) or its
committed output at the exact member.

Rows separate: screen rows depend on (L_Sun, L_binaries, L_Pal4, L_SPARC) only, edge rows on the edge only. Every
member's seventeen words are the product of the screen table and the edge table; both tables are written in full.

## 4. Controls (run before the sweep; any failure makes the dependent rows NOT EVALUABLE)

- **K0 (form B):** the joint grader at (single length 25 pc, rule 6, 5.41) returns FRZ1.lean's seventeen words on both
  footings (G0 F, G1 P, G2 F, G3 P, G4 P, G5 P, G6 P, G7 P, G8 P, G9 P, G10 F, G11 F, G12 P, G13 F, G14 P, G15 ND,
  G16 ND; 10 / 5 / 2).
- **K0 (form B-G):** the joint grader's lines applied to RGT2's committed per-row numbers (`rgt2_sfa1.json`, its full
  graders' output) return RGT2's committed seventeen (6 P / 5 F / 2 ND / 4 NOT GRADED) on both footings.
- **K0 physics:** L = 0 reproduces the bare law (bins 48.83 / 84.54 to 0.01; S4 1.146875 / 1.206875 to 1e-4); every
  binary screened reproduces Newton (bins 27.67 to 0.01; S4 0.9925 / 1.013125 to 1e-4); the tidal step at TWS1's T*
  reproduces S4 1.17875 / 1.22625 (1e-4) and TWS1's chi2 (1e-3); r_s,min(Park) reproduces cq1.json's x_s,min 0.732825 /
  0.841395 (1e-9 rel); SPARC at L = 0 reproduces PD1's rms (1e-4) as SGS1's K0; G13a at R = 1 reproduces ZN4's Z (1e-9);
  G11a rule-6 row equals EHS1's K0r6 (0.0).
- **MUTATE (planted error):** the step inequality reversed in every screen hook (extra field zeroed OUTSIDE L), run once
  at form B's member, separate outputs: K0 (form B) must FAIL on it.
- **Lean:** `JGS1.lean` certifies by `decide` the K0 word lists, the best tally per footing and reading, the per-row
  "passes for some member" flags and the lane word; `JGS1_MUTATE.lean` plants one flag (G11 passes for some member) and
  must fail (exit 1). Lean checks bookkeeping, not physics.
- **KR:** one thread, nice 15, peak RSS < 3.5 GB.

## 5. Words (frozen)

Per footing, on the graded G2 reading R:
- **A MEMBER PASSES EVERY GATE BUT G0b:** some member reads PASSES on every row except G0, with G0a PASSES.
- **NO MEMBER PASSES:** no such member.
- **NOT EVALUABLE:** K0 (either completion) or K0 physics fails.

Stated before the run: G15 (a data label) and G16 (Carl's decision 12-07n) read PASSES for no member, and the
relativistic rows read NOT GRADED for every member but form B. So the frozen word cannot be A MEMBER PASSES on this
family; the informative outputs are those below, reported per footing and on both G2 readings (R and N):
- the best tally (most PASSES; ties broken by fewest FAILS) and the members that reach it (parameter ranges);
- the **template tally**: the same count over rows G1, G2, G3, G6, G10, G11, G13 (the rows a static template moves);
  word beside: A TEMPLATE MEETS EVERY MOVABLE STATIC ROW / NONE DOES;
- the rows that pass for no member; and every pair of rows that each pass for some member but never together;
- the single-length and tidal subfamilies separately (does G2 meet G6 there?).

By-hand guess, written before the run: NO MEMBER PASSES on both footings. G10 (G10c), G11 (G11a) and G13 (G13a) pass
for no member. In the two-length family, G2 and G6 pass together for some members (L_hi near 10-20 kAU, L_lo >= 22.85
pc, g_* between Pal 4's field and 1.9e-10), on canonical at least; in the single-length and tidal subfamilies they
never do. Best template count 4 of 7 (G1, G2, G3, G6 with G10a holding; G10, G11, G13 FAIL).

## 6. Limits stated now

- A member that passes rows is a template: no action is behind any screen here other than form B's own.
- Grids are finite; the length grid step is 10^(1/16) (15 %); the G2 slice may be narrower.
- Wide-binary data are read both ways (R and N) and both are printed; N's line (0.03, the independent-statistic
  sigma EBM1 quotes) is a stated choice, not a gate line.
- SPARC's and Pal 4's external fields are brackets; rows carried at L <= 272.6 pc rest on the size bound
  (systems >= kpc), not a rerun.
- G13a for edge members is a bound (surrogate), not a grade.
- Other completions on record (form B-T's carrier, C5, HSK1's key, SFA1's filter beyond RGT2's point) are not in the
  family; form B-T's committed tally is printed beside for comparison only.

Files to be written: `jgs1.py` (modes `local`, `bins`, `g2`, `sparc`, `edge`, `grade`; `--mutate`), outputs
`jgs1_<mode>[_MUTATE].{json,out}`, the screen and edge tables (CSV), `JGS1.lean`, `JGS1_MUTATE.lean` and their
`_lean.out`, `RESULT.md`, `DEPARTURES.md` if any.
