# GDK1 — result: graviton decay / vacuum Cherenkov for the superluminal modes of SPC1's branch

**WORD: NOT EVALUABLE (G3 FAIL).** Routes U and C disagree by more than a factor 3 at one of the six graded
candidate points. G1, G2 and G4 pass.

Every graded rate is Planck-suppressed. The largest Γ/ω on 30 588 graded cells is 3.5e-17, against a threshold
of 1e-3, so the graviton-emission channels do not close the branch. The word is not BENIGN only because the
charter required the two routes to agree within a factor 3, and at kL★ = 1e3 they agree only to 3.58.

Information only. Frozen v3s κ = 1/2 is FITTED. Footings are never pooled.

## Record

- Charter: `FROZEN_CRITERIA.md` (45726d0e27).
- Addenda, each committed alone before the numbers it governs:
  - A1 (ce6724f551): literature, dispersions, route U, grids;
  - A2 (7b459f5bf7): route C uses C5's covariant action;
  - A3 (05f0cd24c6): DPS 60 → 130.
- Scripts: `gdk1_cubic.py`, `gdk1_decay.py`.
- Lean: `GravitonDecay.lean`.
- Graded outputs:
  - normal run: `gdk1_decay.out`, `gdk1_results.json`;
  - mutations: `gdk1_decay_MUTATE_M{1,2,3}.out`, `gdk1_results_MUTATE_M{1,2,3}.json`.
- Runtime: normal 8269 s; M1 63 s, M2 1356 s, M3 242 s.

## Controls

| id | value | pass |
|---|---|---|
| C_D | det(Mloc flat) / expected = β k⁸/512, ω-free | yes |
| C_D3 | z = 3 factors (T, V, quadratic S/H; Λ → ∞ limits equal EFT) | yes |
| C_U | Moore–Nelson eq. (6): 0.99840 at n−1 = 1e-3 (0.99984 at 1e-4) | yes |
| C0 | order-2 part of the cubic expansion equals C5 Mloc, all 100 entries | yes |
| route C polarization check | Krein norm e†(∂M/∂ω)e − 2ω = 0 for S, Vx, Tp at every η | yes |

## Checks

**G1 PASS.** Kinematic tables were computed on:
- EFT y = 0, all 5 η;
- the linear front-speed surrogate, 2 footings × y ∈ {1, 999, 1e8};
- z = 3 at all 3 Λ.

Open channels at the candidate (η = 0.99 γ_L, EFT y = 0, kL★ ranges):

| channel | open for kL★ in |
|---|---|
| S → S+S | 2.4e-9 – 3.75e44 |
| S → S+T, S → S+V | 75.9 – 3.75e44 |
| S → T+T, S → V+T | 759 – 3.75e44 |
| T → S+S | 1.35e-5 – 2.4e3 |
| T → S+T | 2.4e-9 – 3.75e44 |
| T → S+V | 2.4 – 2.4e3 |
| V → S+S, V → S+T | 0.0427 – 3.75e44 |
| V → S+V | 2.4e-9 – 3.75e44 |
| V → T+T | 1.35e-3 – 3.75e44 |
| V → V+T | 24 – 3.75e44 |
| T → T+T, T → V+T, T → V+V, V → V+V, S → V+V | closed |

**G2 PASS.**
- 30 588 graded cells, none with Γ/ω ≥ 1e-3.
- Worst cell: Γ/ω = 3.54e-17, for S → S+T and V → V+T at η = 0.1 γ_L and kL★ = k_L(1e20 eV) = 3.75e44. It takes the
  same value on every footing and every y. This is the soft-emission law Γ/ω ≈ G k² δ²/3.
- Largest per family:

| family | largest Γ/ω |
|---|---|
| EFT route C, S → S+S and V → S+V | 2.5e-54 |
| EFT T → S+S (graviton decays into two slow scalars, low k) | 5e-104 |
| z = 3, V → V+T | 1.2e-27 (Λ = 2.6 eV, k = M_pl) |
| z = 3, S → S+T | ≤ 1e-56 |
| z = 3, T → V+V | ≤ 2e-57 |
| z = 3 information row T → T+T (not graded) | 1.2e-27 |

- Lifetimes at the candidate: closed at kL★ = 1; 4.9e93 yr at kL★ = 1e6; 4.9e51 yr at kL★ = 1e20.
- 11 998 cells are NOT EVALUABLE, of two kinds:
  1. **Two graviton legs** (S → T+T, V → T+T, T → S+T). Route U has no vertex for them, and C5's field basis holds
     the TT modes only along z.
  2. **Non-unique final momentum** in z = 3 (S → S+T, H → H+T, T → S+S, T → H+H). The S and H branches are
     non-monotone in every Λ and every η, and A1 makes such cells NOT EVALUABLE.
- 180 cells are open but return a zero rate (EFT T → S+S at kL★ ≲ 1e-3: the phase space is too thin for the scan).
- 2 337 cells are trans-Planckian (z = 3, k > Λ-scale). They are reported, not excluded.

**G3 FAIL.** Γ_C/Γ_U at the candidate:

| channel | kL★ = 1e3 | kL★ = 1e4 | kL★ = 1e5 |
|---|---|---|---|
| S → S+T | **3.58** | 2.09 | 2.04 |
| V → V+T | 1.80 | 1.81 | 1.81 |

- At η = 0.5 (information only) the ratios are 1.36–1.37 and 2.21–2.23.
- In route C, channels (c) S → V+T and V → S+T have nonzero rates (up to 8e-94 at kL★ = 1e5). Route U, a single-mode
  emitter, cannot produce them.
- The disagreement is a stable O(2) factor, not noise: the dps 100 amplitude repeat changed the rates
  by 1e-50 (relative). Route U's vertex V = ½[F′(k²) + F′(k′²)] is Moore–Nelson's scalar vertex carried over. Route C's vertex
  comes from the khronon + P action and has extra lapse and shift terms. A factor of order 2 between them is expected.
  The factor 3 band was set before seeing either.

**G4 PASS.**
- (i) Not every EFT y = 0 T → two-new-mode channel is closed: T → S+S is open at low k, rated ≤ 5e-104, which is
  reported and is not a fail by the charter.
- (ii) SPC1 S3 passes.
- (iii) 0 of 115 flat C5 modes are bad, and SPC1 S1 reports 0 unhealthy points.
- (iv) Mloc depends only on the khronon-frame background.

**G5 (report).**
- PFT1 O4: the largest ratio of non-tensor to tensor power is 7.5e-14.
- The absolute quadrupole power is NOT EVALUABLE (not in PFT1's json).
- At the pulsar scale, kL★ = 3.5e6, Γ t_H = 1.2e-82 for both S and V.
- The stochastic-background sensitivity was not read.

## Mutations

| id | change | registered bite | outcome |
|---|---|---|---|
| M1 | η = 1.25 γ_L (subluminal modes) | channels (a)–(c) closed everywhere | **did not bite as registered**: V → S+T stays open at EFT y = 0 for kL★ ∈ [0.0135, 427] |
| M2 | M_pl → 1 TeV | G2 FAIL | **bit**: 354 of 4 280 cells ≥ 1e-3, worst 5.3e15; exit 1 |
| M3 | Krein sign of the vector flipped | G4 FAIL | **bit**: 96 of 115 modes bad; exit 1 |

M1 is not a coding fault. At y = 0 the vector has a mass (η ω² = 1 + γ_F k²), and near rest it can decay into a
slow scalar plus a graviton with every speed below c. The charter's premise did not take that mass into account. The
bite was not redefined.

## Lean

`GravitonDecay.lean`, namespace GDK1, builds with exit 0 and uses only the standard axioms. It proves five theorems:
- no_graviton_decay
- no_graviton_decay_strict
- open_channel
- subluminal_no_emission
- rate_bound

The false twin `GravitonDecay_MUTATE.lean` fails with exactly 3 errors and exit 1.

## Disclosures

1. **A2.** C5's `build_local()` transcribes only the quadratic order: no 1/N, partial ∂N, δ contractions, no
   measure. Route C therefore expands the covariant docstring action. This was found and frozen before any number.
2. **Cubic re-run.** `gdk1_cubic.py` was re-run to keep τ² terms (two tensor fields), so that the two-graviton
   channels could be represented. They still are not, because C5's basis has T only along z, so they are reported
   NOT EVALUABLE.
3. **Scratch smoke tests** on thin grids (not graded) found eight problems, all fixed before the graded runs:
   - mismatched channel labels;
   - lambdify inside a hot loop;
   - collinear boundaries counted as open;
   - a scan floor that missed soft emission;
   - slow non-monotone inverses;
   - unrepresentable two-graviton channels;
   - a word rule that ignored G3;
   - grading of the z = 3 T → T+T row.

   The smoke tests had already shown the G3 S → S+T ratio of 3.58 at kL★ = 1e3 before the graded runs.
4. **A3.** The first graded M1 run at dps 60 showed a labelling bug and isolated rounding-induced open cells at
   kL★ ≳ 1e31. All runs were repeated whole at dps 130. The dps 60 outputs are kept with a `_dps60` suffix; the
   normal run was stopped before any rate.
5. **Surrogate.** Off y = 0, the dispersions are a linear front-speed surrogate, not solved dispersions. The worst
   G2 cell takes the same value on every footing and every y, because it sits at y-independent high-k asymptotics.

## Reading

- Emission of gravitons by the superluminal modes is no threat to the branch. Γ/ω is at most 3.5e-17 up to
  1e20 eV, and at most 1.2e-27 in z = 3 up to M_pl. At the PeV–EeV scales that matter, a mode would have to travel
  much farther than the size of the observable universe before decaying.
- The lane cannot say BENIGN under its own rules, for two reasons:
  - The two routes agree on the size of the rates only to factors of 1.8–3.6, and the charter required a factor 3.
  - The channels in which a superluminal mode decays into two gravitons, and the graviton's own decay into T → S+T,
    are open but NOT EVALUABLE in this field basis.
- Closing the first needs a route U vertex derived from the khronon + P action. Closing the second needs a basis
  with off-axis TT modes. Neither is attempted here.
- Nothing here touches the subluminal CONE1 window or the Cherenkov closure of SPC1.
