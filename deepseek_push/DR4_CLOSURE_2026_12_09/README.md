# DR4_CLOSURE_2026_12_09 — what this folder is

The review of the Gaia DR4 window (2026-12-02 → 2026-12-09), the closure route, and the Lean
certificate of the closure state. Prepared on 2026-12-09 in `deepseek_push/` on Carl's words:

> "do a review of what we have tried since the gaia dr4 data release and find me a way to get
> to closure on my theory with a completion in lean that passes all gates"
> "also please do this in a deepseek_push folder and commit larger chunks of research at a time
> when they land"

Everything here is information. It adopts nothing, changes no gate word, and does not pool the
footings. kappa = 1/2 and 5.41 are FITTED. Cold dark energy is the record's gravitating field
component, never a particle.

## Files

| file | what it is |
|---|---|
| `REVIEW_SINCE_DR4.md` | the window's lanes, words, and what they settled |
| `CLOSURE_ROUTE.md` | what closure can mean, the table that is closed today, the two theory rows and the data rows, and the honest ceiling |
| `lean/CLOSURE2026.lean` | the certificate: tallies, closure predicate, no-all-pass theorem, like-for-like fragility, S' arithmetic, G2/G6 squeeze, core algebra |
| `lean/CLOSURE2026_MUTATE.lean` | the false twin; must exit 1 |
| `lean/CLOSURE2026_lean.out` | clean compile log (exit 0) with `#print axioms` |
| `lean/CLOSURE2026_MUTATE_lean.out` | mutant log (exit 1, the false claims are the only errors) |
| `tools/dr4_window_inventory.py` | computes the window counts and the RESULT-file inventory from committed history |
| `NEXT_TVS1_CRITERIA.md` | pre-registration for the one ungraded door: the smooth two-variable screen (committed alone, no number) |
| `TVS1_RESULT.md` | Stage A of that door: **NO SMOOTH TWO-VARIABLE SCREEN IN THIS BASIS** (degree 1-6 in (log size, log T); 1-D size to 9; 1-D T to 12) |
| `tools/closure2026_lane.py` | the PASS/FAIL lane: recomputes the tallies from `FRZ1.lean`, parses `RGT1`/`RGT2`/`LFX1`, checks the arithmetic and the Lean log |
| `tools/probe_twovar_screen.py` / `.out` | the band-level rectangle probe of TVS1 (NOT a grade): infeasible at total degree ≤6 and 1-D size ≤9 |
| `tools/closure2026.out` / `.json` | clean lane run: **17/17 PASS** |
| `tools/closure2026_MUTATE.out` / `.json` | mutant lane run: 14/16 PASS, exit 1 |
| `tools/dr4_window_inventory.json` / `.md` | computed inventory: 1,862 commits, 347 RESULT files |

## Commands and results (run 2026-12-09)

```sh
# window inventory
python3 deepseek_push/DR4_CLOSURE_2026_12_09/tools/dr4_window_inventory.py
# 1862 commits, 347 RESULT files, 567 lane ids

# the lane
python3 deepseek_push/DR4_CLOSURE_2026_12_09/tools/closure2026_lane.py
# CLOSURE2026 COMPLETE: 17/17 checks PASS.   exit 0
python3 deepseek_push/DR4_CLOSURE_2026_12_09/tools/closure2026_lane.py --mutate
# CLOSURE2026 COMPLETE: 14/16 checks PASS.   exit 1

# the certificate (from the repo's Lake project with cached Mathlib)
cd fable_independent_2026/lean_2026
lake env lean ../../deepseek_push/DR4_CLOSURE_2026_12_09/lean/CLOSURE2026.lean
# exit 0; no `sorry`; axioms ⊆ {propext, Classical.choice, Quot.sound}
lake env lean ../../deepseek_push/DR4_CLOSURE_2026_12_09/lean/CLOSURE2026_MUTATE.lean
# exit 1 (the flipped claims are the only errors)
```

## The certificate's scope

The Lean file certifies the bookkeeping and the algebra, not the physics or the data. It checks:

- the five tallies: form B **10/5/2**, form B-T **4/7/2/4**, form B-G **6/5/2/4**, form B-G+SFR1
  **9/5/2/1**;
- closure: form B is closed and finally closed; form B-T and form B-G are not; form B-G+SFR1 is
  closed but not finally closed (G8 NOT EVALUABLE);
- **no recorded completion passes all seventeen** (`allPass = false` on all four tables);
- the like-for-like ledger: FORM B ONLY 3 canonical / 2 alt / 1 by decision; SHARED FAIL 3;
  LCDM ONLY 0; every FORM B ONLY row has a failing LCDM variant (`fragile`);
- the tidal carrier's S' arithmetic: template under Park (0.657 / 0.745), template + S' over Park
  (1.428 / 1.602), cold-cancel targets 0.343 / 0.255, outward pushes −0.02 to −9.5 g_N;
- the G2/G6 squeeze: no single length L with L < 20 kAU and L > 4,744 kAU, and the stronger
  monotone-tide form (a nonincreasing screen that leaves the binary boosted leaves Pal 4 at
  least as unscreened, so it cannot read Pal 4 Newtonian);
- the core algebra: the law's quadratic and nu forms, a0 = cH/Z squared, the BTFR zero point,
  and the settled-halo ESD squared.

It does **not** certify that any row's data grade is right, that the completion is a law of
nature, or that a 17/0/0 completion exists. On the record it does not.
