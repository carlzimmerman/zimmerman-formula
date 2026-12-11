# BHS1 addendum A9 — S18's chart through the horizon: RESULT

Criteria: `FROZEN_CRITERIA_A9.md` (committed alone, 563c67ca05). Carl's decision (2026-12-11). Information only:
adopts nothing, changes no gate word, edits no DRV1 file (patch: `BHS1_A9_S18_PATCH.md`, not applied), does not touch
the published BHN1 kit. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Word: **S18 EXTENDED THROUGH THE HORIZON (modulo Carroll 4.66)**

A5-A8's whole chain holds on D(UH), UH = {r | 0 < r, f < 1}, off the axis. UH contains the black-hole horizon
f = 0 and the interior f < 0 down to r -> 0 (r = 0 itself excluded). The single cited premise is unchanged in
content: `HilbertIntegrated`, Carroll gr-qc/9712019v1 (4.66), now stated on the wider chart domain. Q = 1, and the
clock's unit normal is timelike (n.n = -1) at every chart point.

## 1. Where 0 < f entered (task 1)

Only in the definition of the domain:
`BHS1/Covariant.lean:295-296`, `def US (M Lam) := {r | 0 < r ∧ 0 < fS M Lam r ∧ fS M Lam r < 1}`.

No proof reads the conjunct 0 < f. The clock is never normalised by sqrt(f) or 1/f. The PG clock has g^TT = -1
identically, so Q = 1 for any shift v (`Q_one`, no hypothesis). The shift v = s sqrt(w), w = 2M/r + Lam r^2/3 = 1 - f,
needs only w > 0, i.e. f < 1 (`US_w`, `wS_pos`); the openness proof used the interval (0, 1).
`bhs1_a9_diff.py` scans A5-A7 for every mention of 0 < f: only those two lines.

## 2. Re-proof (task 2)

- **Files.** `BHS1/H/Covariant.lean`, `BHS1/H/Variations.lean`, `BHS1/H/Stationary.lean` are copies of A5, A6, A7
  (namespaces `BHS1H.A5/A6/A7`).
- **Changes.** Exactly these, and nothing else (`bhs1_a9_diff.out`, 0 UNEXPECTED; Variations 0 lines changed):
  - US loses the conjunct 0 < f;
  - the openness proof changes `Ioo 0 1` to `Iio 1`;
  - `hr.2.2` becomes `hr.2` in `US_w` and `wS_pos`.
- **Theorems re-proved on the wide domain.** Lean re-checks every proof in the three files on UH:
  - A5: `sds_einstein`, `stealth_covariant`, `sds_free_fall`, `stealth_solves_A_covariant`;
  - A6: `Sg_line`, `W_abs`, `ELg_value`, `ELT_zero`, `ELP_zero`, `ELlam_zero`, `stealth_solves_A_hilbert`;
  - A7/A8: `stealth_action_stationary`, under the same `hsym` and `HilbertIntegrated`.
- **A5-A8 files.** Untouched.
- **Build.** No lakefile edit was needed: the modules sit under the existing `BHS1` library root (`BHS1.H.*`), so
  `lake build BHS1.H.Interior` builds them. This departs from criteria §2: no `[[lean_lib]]` block was added.
  The copies are not imported by `BHS1.lean`, so `lake build BHS1` is unchanged.

## 3. A step that needs f > 0? (task 3)

None. The genuine restrictions are:
- r > 0;
- f < 1, i.e. w > 0, which makes sqrt(w) differentiable and keeps the denominator 2 sqrt(w) of v' nonzero;
- off the axis (sin theta ≠ 0 in A5, sin theta > 0 in A6/A7, as before).

The point f = 1 (w = 0) is where the PG shift vanishes and sqrt is not differentiable. That is the only excluded level.

## 4. The clock inside (task 5) — `BHS1/H/Interior.lean`

| statement | Lean | hypothesis |
|---|---|---|
| Q = 1 | `Q_one` | none (any v) |
| n^a = (1, -v, 0, 0) | `nup0`-`nup3` | none |
| g_ab n^a n^b = -1 (timelike unit normal) | `normal_unit` | none (any v, any f) |
| g_TT = -f | `gTT_eq` | s^2 = 1, r in UH |
| d/dT spacelike where f < 0 | `dT_spacelike_inside` | f < 0 |
| s = +1: n^r = -sqrt(1-f) < -1 inside | `infall_inside` | f < 0 |
| s = -1: n^r = +sqrt(1-f) > 1 inside | `outgoing_inside` | f < 0 |
| free fall A = 0 | `sds_free_fall` (copy) | r in UH |

**Sign.**
- The clock stays timelike everywhere: n.n = -1, with n^T = +1.
- Inside the horizon only the Killing direction d/dT turns spacelike (g_TT = -f > 0).
- For s = +1 the free-fall clock moves inward with |n^r| > 1 and reaches r -> 0. This is the black-hole branch.
- For s = -1, the time reverse, it moves outward. This is the white-hole branch.

## 5. Domain map (task 6)

| statement | Lean |
|---|---|
| US (A5-A8) ⊆ UH | `old_sub_new` |
| every r > 0 with f <= 0 lies in UH | `nonpos_in` |
| witnesses: f(M=1, Lam=0, r=2) = 0 and f(1, 0, 1) = -1, both in UH | `horizon_witness`, `interior_witness` |
| f = 1 exactly where 2M/r + Lam r^2/3 = 0 | `f_eq_one_iff` |
| for M > 0 and Lam >= 0, every r > 0 is in UH | `all_radii` |

**Correction to the brief.** For M > 0 and Lam > 0 the cosmological horizon has f = 0, not f = 1. It is inside UH,
and so is the region beyond it (f < 0). f = 1 occurs only where 2M/r + Lam r^2/3 = 0:
- for Lam < 0, at r^3 = 6M/|Lam|;
- for M = 0, Lam = 0, everywhere (Minkowski, v = 0).

So for de Sitter-type Lam the chart has no excluded level at all.

## 6. What one chart covers (task 7; words, not Lean)

Lean proves the field equations at every point of the coordinate domain. The causal labels below are standard GR
and are not proved here:
- With s = +1, the clock falls inward. The chart crosses the black hole's future horizon, and it crosses the
  cosmological horizon inward, which is the past cosmological horizon.
- With s = -1, the time reverse holds: the white hole's past horizon and the future cosmological horizon.
- One PG chart with fixed s covers one branch of each horizon, as in GR.
- "Interior" means 0 < r < r_b on the s = +1 chart.

## 7. Controls

- **K0 (sympy, independent of the Lean tables)** — `bhs1_a9_k0.py` → `bhs1_a9_k0.out`, `.json`: ALL OK, exit 0.
  - Points: 8 exact rational points, each for s = +1 and s = -1, so 16 rows:
    - Schwarzschild r = 2 (f = 0), 1 (f = -1) and 1/10 (f = -19);
    - SdS with M = 15/14, Lam = 12/175 (horizons at r = 5/2 and 5): both horizons, the interior r = 1
      (f = -204/175), beyond the cosmological horizon r = 10 (f = -3/2), and the static control r = 7/2.
  - Each row: all 16 components of G + Lam g are 0, Q = 1, n.n = -1, A = 0, g_TT = -f and n^r = -v.
  - Mutations: the wrong-f mutation (3 Lam/2 in v) is nonzero at every Lam ≠ 0 point (0.05-3.4). An added r/10
    in v^2 is nonzero at every point.
  - Script fix: a first draft's second mutation (3M/r) is SdS with mass 3M/2, which is a solution. It was replaced
    before the recorded run.
- **K0 MUTATE** — `bhs1_a9_k0_MUTATE.out`: expects g_TT < 0 at f < 0. It fails exactly the 8 f < 0 rows, exit 1,
  and writes its own JSON.
- **Lean MUTATE twin** — `BHS1_A9_MUTATE.lean` → `bhs1_a9_mutate_lean.out`: 2 planted false blocks (g_TT < 0 inside,
  null normal). 2 errors (linarith failed; unsolved goals), exit 1.
- **Axioms** — `BHS1_A9_Axioms.lean` → `bhs1_a9_axioms.out`: 32/32 main theorems (14 re-proved copies plus 18
  new) on [propext, Classical.choice, Quot.sound]. 0 sorryAx, and no sorry, axiom or native_decide in the new
  files.
- **Build** — `bhs1_a9_build.out`: from scratch (BHS1.H oleans deleted), `lake build BHS1.H.Interior` exit 0,
  65.4 s, peak RSS 0.34 GB.
- **Copy audit** — `bhs1_a9_diff.out`: 13 changed lines in total, all expected.

## 8. Limits (unchanged from BHN1 except the domain)

- Stealth: the metric is GR's SdS, so there is no new observable.
- P = 0 background only.
- One chart, one branch per horizon. r = 0 is excluded. The bifurcation sphere and the other branches are not
  covered.
- S18 stays modulo Carroll (4.66).
- The spine counts and the four failing gates are untouched.
