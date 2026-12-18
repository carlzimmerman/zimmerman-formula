# CL4 review note (2026-12-18)

Independent check of `CL4_clock_derivation_swing.md` before commit. Information only; adopts nothing;
no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled. CL4 itself is not edited.

## Reproduced

- `cl4_ground.py`, `cl4_moments.py`, `cl4_swing.py` re-run: outputs identical to the committed `.out` files.
- Window edges by hand: upper +0.0625 dex = log10 sqrt(4/3) (d = 1 half-normal vs d = 3), lower
  -0.0356 dex = -(1/2) log10(3 pi/8) (the Cauchy-Schwarz bound m2 >= m1).
- `cl4_ground.py` had an absolute home path for the repository root; it now finds the root with
  `git rev-parse --show-toplevel`. Output unchanged.

## Correction: the two-sidedness argument holds on the canonical footing only

CL4 section 0 argues that the observed shift is two-sided (below a0 in the faintest SBeff quartile,
above it in the brightest), so no single state variable could produce it. The quartile values it
uses (`cl4_swing.py`, hard-coded 0.644 / 1.030 / 1.061 / 1.203) are the **canonical** footing's
geometric means over equal-count rank quartiles (SB4 addendum). On the **alt** footing the same
quartiles are 0.533 / 0.852 / 0.878 / 0.996 (SB4 addendum, alt row):

| footing | log10 quartiles (dex) | span | needed below a0 | vs room 0.0356 |
|---|---|---|---|---|
| canonical | -0.191 / +0.013 / +0.026 / +0.080 | 0.271 | 0.191 | 5.4x |
| alt | -0.273 / -0.070 / -0.057 / -0.002 | 0.272 | 0.273 | 7.7x |

On alt every quartile is at or below a0, so the shift is **one-sided (down)** and the
"two knobs" argument does not apply there. The conclusion survives on both footings, for the
magnitude reason: the Gibbs state has 0.0356 dex of room below a0 and the data need 0.19 (canonical)
or 0.27 (alt). Read CL4's two-sidedness statement as canonical-only.

## Minor

`cl4_ground.out` prints "Q1: mean ... dex" as log10 of the arithmetic mean (canonical -0.058, alt
-0.140); the headline numbers in CL4 are geometric means (canonical -0.191). The distribution is
skewed (`AUDIT_clock_chapter.md` check 2), so the two differ; the CL4 text uses the geometric one.

## Not reviewed here

`AUDIT_clock_chapter.md`, `CLOSING_AUDIT_6rows.md`, `DATA_WAIT_SWEEP_2026_12_18.md` and
`audit_scripts/` in this folder are left uncommitted.
