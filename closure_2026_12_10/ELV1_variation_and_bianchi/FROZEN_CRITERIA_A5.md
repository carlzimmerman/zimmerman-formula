# ELV1 addendum A5 — FROZEN CRITERIA: Morawetz integration on a class with content

Carl's decision (2026-12-11): push the spine to a finish; Lean certifies. Information only: this adopts nothing and
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Committed alone, before any A5 Lean, script or build.

## Why

NVA1 (origin ec31830188, `NVA1.C.degenerate_MorawetzIntegration_class`) proved in Lean that the solution class of
A3's Prop `MorawetzIntegration` holds only psi = 0 for A, B > 0. The Prop asks for one compact Ks that holds the
support for all t in R. A finite-energy wave in R^3 cannot stay in one bounded set for all time. The lead compiled
NVA1's file against this lane's oleans before writing these criteria: it builds, on [propext, Classical.choice,
Quot.sound]. So A4's `morawetzIntegration_proved` is a valid proof about the zero wave only.

**Record correction, fixed now, whatever A5 finds:** A4's item-1 word MORAWETZ PROVED (Minkowski) is WITHDRAWN. It
is replaced by PROVED ON A DEGENERATE CLASS (NVA1). The A4 Hardy results, the R^3 NO-GO and M1G are untouched. Their
classes are witnessed or no-go by design (NVA1). A4's DRV1 patch 5 integrated-decay line is superseded by patch 6.

## Item W: the restated Prop

`MorawetzIntegrationW A B R`: there is C such that for every psi : R^4 -> R and T >= 0 with:
- psi C^2 on R^4;
- A psi_tt = B Laplacian psi at every point with t in the open window (-1, T+1);
- a compact Ks with psi(t, y) = 0 for t in (-1, T+1) and y not in Ks;

int_0^T int bulk(aN, bN) <= C E(0).

The window is open around [0, T] so that the slice calculus has room at the end points. The compact set depends on
T, which is what finite propagation speed supplies. The wave equation is asked only in the window.

| id | statement |
|---|---|
| W-a | Window slice calculus: `Slice5`'s lemmas with support and the equation asked only for t in an open set I (derivative of the slice integral, the spatial divergence integrates to 0, continuity on I) |
| W-b | Energy conservation on the window: E(t) = E(s) for t, s in (-1, T+1), from A3's pointwise energy identity and W-a |
| W-c | `morawetzIntegrationW_proved`: for A, B, R > 0, `MorawetzIntegrationW A B R` holds with C = 2 max(2, 5A/B) (A4's `bulkE_nonneg`, `mden_bound` and `hardy_eps` reused; FTC and Fatou on the window) |
| W-d | Corollary for A3's locally uniform class (the energy class of `km1_energy_conserved`: for each t0 one compact on the ball of radius 1 around t0): the same bound. The class is reached by a finite cover of [-1/2, T+1/2] |

## Item V: non-vacuity (what NVA1 asked for)

| id | statement |
|---|---|
| V-a | Witness: for every A, B > 0 an explicit psi in the class at T = 0 that is not 0. The candidate is the incoming spherical wave psi = chi(t) G(c t + r)/r, with c = sqrt(B/A), G a smooth bump supported in [3c, 3c+1] and chi(t) = 1 for t <= 1, 0 for t >= 2. psi vanishes for r < c, so it is C^2 on R^4. It solves the equation for t < 1, and its support for t in (-1, 1) lies in r <= 4c + 1 |
| V-b | The bound is not trivial: for that witness E(0) > 0, so `MorawetzIntegrationW`'s inequality fails at C = -1 (statement: there is no proof of the bound with every constant). Lean: not (forall psi T in the class, LHS <= -1 * E(0)) |

## Words

- **MORAWETZ PROVED (Minkowski, window class, WITNESSED)**: W-a to W-d and V-a, V-b compile.
- **MORAWETZ PROVED (Minkowski, window class; witness OPEN at step)**: W compiles, V does not. The step is named.
- **OPEN (step)**: W-c does not compile. The first W step that fails is named.

## Checks

- Standard axioms only and zero sorry in every A5 module (`elv1_a5_axioms.lean/.out`).
- `lake build ELV1` exit 0, peak RSS at most 6 GB (`elv1_a5_build.out`). Re-read `lakefile.toml` before any edit
  (none expected).
- Twins, case-distinct file names:

  | tag | files | mutation |
  |---|---|---|
  | M-W1 | `elv1_mw1_*` | `morawetzIntegrationW_proved`'s window shrunk to [0, T] closed (I = Icc 0 T) in the support hypothesis while the proof is kept |
  | M-W2 | `elv1_mw2_*` | V-a's witness with chi removed (psi = G(c t + r)/r): the C^2 claim must fail |

- NVA1's degeneracy lemma must NOT carry over: the lead checks by hand that NVA1's argument needs T unbounded with a
  fixed Ks. This is a remark, not a Lean statement.

## Deliverables

`RESULT_A5.md`; a correction block at the top of `RESULT_A4.md` (verdict line changed, history kept);
`ELV1_SPINE_PATCH_6.md` (superseding patch 5's integrated-decay line, not applied); DEPARTURES D29+.

## Limits

The window class is local in time, and the bound is for the Minkowski operator with Neon's multiplier. Finite
propagation speed for general data is not proved; the class is what it would supply. The uniform host and the galaxy
stay as in A4. A proof in Lean is not evidence about nature.
