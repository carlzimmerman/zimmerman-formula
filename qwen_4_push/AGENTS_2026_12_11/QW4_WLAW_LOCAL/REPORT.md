# QW4_WLAW_LOCAL — REPORT: local stationarity at the law's own potential (Claude B4)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Word

**PROVED (scope): the four record stationarity theorems hold with `Continuous W` replaced by continuity of `W` on
`Set.Icc (-r) r`, and at `W = SRA1.Wlaw a0 K` (the law's own potential) at the witness radius `r = a0/2 < a0`.**

Scope, in one line: chart-local, `P = 0` sector, action differences, germ at `eps = 0`, `W` continuous on
`Set.Icc (-r) r` with `r < a0`; `F` continuity stays global (not localized); the four original record statements
stand unchanged.

No theorem of the four is left GLOBAL-ONLY for `W`. The residuals that remain are scope limits, named in section 6.

## 1. The frozen question and the published gap

`qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` (pin 2e87fa3096), section B4: `FEQ1.frw_field_equations`,
`HIL1.total_action_stationary`, `FEQ1.hole_total_stationary` and `BHW1.wide_total_stationary` all assume
`Continuous W` on the whole real line, while the law's own `SRA1.Wlaw` (kink at `p = 0`, boundary at `|p| = a0`) is not
continuous there. The published v2 notes state the gap themselves:

* `FCN2_full_chain_note_2026.tex` (pin c1e2bfdaee), lines 186-188: "it grows without bound as its argument approaches
  a_0, so it is not continuous on the whole line, and no Lean statement applies these theorems to it";
* `BHN2_black_hole_note_2026.tex` (pin 38f15362c1), lines 31, 63, 81, 156-157: "Not covered: the law's own potential
  W (not continuous on the whole line)".

## 2. What was proved

Hypothesis replacement, identical in all four local theorems (frozen in `FROZEN_CRITERIA.md` section 2): the single
hypothesis `(hWc : Continuous W)` becomes

    (r : ℝ) (hr : 0 < r) (hWcLoc : ContinuousOn W (Set.Icc (-r) r))

Every other hypothesis is unchanged and every conclusion is the record conclusion verbatim. `qw4wlaw_statements.out`
prints the record and lane declarations side by side as the kernel sees them; the only difference in the type is the
W-bundle.

| # | record theorem (file:line, pin) | local theorem (module) | word |
|---|---|---|---|
| R1 | `FEQ1.frw_field_equations` (`FEQ1_FRW.lean:181`, 5d9e2a370b) | L1 `QW4W.frw_field_equations_local` (`QW4W_Local`) | PROVED (scope) |
| R2 | `HIL1.total_action_stationary` (`HIL1_SdS.lean:173`, ca4a122ffc) | L2 `QW4W.total_action_stationary_local` | PROVED (scope) |
| R3 | `FEQ1.hole_total_stationary` (`FEQ1_Hole.lean:134`, 5d9e2a370b) | L2 + alias `QW4W.hole_total_stationary_local` (statements identical) | PROVED (scope) |
| R4 | `BHW1.wide_total_stationary` (`BHW1.lean:217`, 3b94fa967d) | L3 `QW4W.wide_total_stationary_local` | PROVED (scope) |

Instantiations at the law's potential, at `r = a0/2` (so `r < a0`: the boundary `s = a0` is never reached):

| # | instantiation | word |
|---|---|---|
| I1 | `QW4W.wlaw_frw_field_equations` (R1 at `W = Wlaw`) | PROVED (scope) |
| I2 | `QW4W.wlaw_total_action_stationary` (R2 at `Wlaw`) | PROVED (scope) |
| I3 | `QW4W.wlaw_hole_total_stationary` (R3 at `Wlaw`) | PROVED (scope) |
| I4 | `QW4W.wlaw_wide_total_stationary` (R4 at `Wlaw`) | PROVED (scope) |

Coverage rule of the criteria: a record theorem is COVERED iff the lane holds a Lean theorem with the record's
conclusion and the frozen hypothesis replacement, standard axioms, zero `sorry`, and an instantiation at `Wlaw`.
R1, R2, R3 and R4 all meet it. **Nothing of the four stays GLOBAL-ONLY.**

`Wlaw` meets the localized bundle: `SRA1.Wlaw_zero` (`W(0) = 0`), `SRA1.lg_W0` (`W'(0) = 0`, needs `0 < a0`, `0 < K`),
and the lane's `QW4W.wlaw_continuousOn` (`ContinuousOn (Wlaw a0 K) (Set.Icc (-r) r)` for `0 < r <= a0/2`; the log's
argument `1 - s/a0` stays in `[1/2, 3/2]` on that interval). `QW4W.wlaw_meets_bundle` packages the three.

## 3. The mechanism, in the four steps it was frozen to have

1. **Clamp.** `QW4W.clamp r s = min (max s (-r)) r`; `QW4W.Wbar W r = fun s => W (clamp r s)`. On `Set.Icc (-r) r`
   the clamp is the identity (`clamp_eq_self`), so `Wbar` agrees with `W` exactly where the configuration lives
   (`Wbar_eq_of_mem`). `Wbar` is globally continuous if `W` is continuous on that interval (`Wbar_continuous`), takes
   the same value at `0` (`Wbar_zero_of`), and has derivative `0` at `0` when `W` does (`Wbar_hasDerivAt`; it is `W`
   on a neighbourhood of `0`).
2. **The record theorem at the truncation.** Each of the four record theorems is applied with `W := Wbar W r`; its
   `Continuous W` hypothesis is met by `Wbar_continuous`, and its point conditions by `Wbar_zero_of`,
   `Wbar_hasDerivAt`. This is the only place the record's proof text is used, and it is used as a black box.
3. **Confinement (the new analysis).** Along a variation supported in a compact `Kc`, the P-norm is `O(|eps|)`:
   `(jline j k eps).Pn = sqrt (eps^2 * cL)` (`Pn_jline_eq`, A6's own identity, re-proved here), `cL` is continuous on
   the compact slab `Set.Icc (-e) e × Kc` (`cL_cont_Jq`, `cL_cont_Jp`: a finite sum of products of metric and
   variation entries — no continuity of `W` enters), so it is bounded there, and
   `|K * Pn| <= |K| |eps| sqrt B < r` on a window. `confine_Jq` and `confine_Jp` state the window
   `∃ e > 0, ∀ |eps| < e, ∀ x, |K * Pn| <= r`, uniformly over the whole space: off the support the variation's `P`
   vanishes, so `Pn = 0`.
4. **Germ transfer.** `Ldens_Wbar` (`|K * Pn| <= r` implies the density is the same with `W` and with `Wbar W r`)
   gives pointwise equality of the integrands on the window, hence equality of the action-difference functionals as
   germs at `eps = 0` (`dSm_eventuallyEq`, `dStot_eventuallyEq`, `Phi_eventuallyEq`, `dS_Phi_eventuallyEq`).
   `HasDerivAt` is a germ property, so stationarity transfers back to `W` (`Filter.EventuallyEq.hasDerivAt_iff`).

## 4. The kink at `p = 0`, and the boundary `|p| < a0`

**Kink.** Not avoided, not re-graded — absorbed, exactly as the record does it. All four configurations sit at `P = 0`
on the background, so every variation line passes through the kink at `eps = 0`; the standing hypothesis
`HasDerivAt W 0 0` makes the composed corner differentiable there with derivative `0` (record mechanism
`BHS1.A6.W_abs`, lane SRA1's `lg_W0`). The lane exhibits it: `QW4W.wlaw_kink_absorbed : HasDerivAt (fun eps => Wlaw
a0 K (kk * |eps|)) 0 0`. **No subdifferential formulation is needed; the stationarity statements keep their ordinary
`HasDerivAt` grade.**

**Boundary.** Respected by construction: the truncation radius obeys `r < a0` at every instantiation (`r = a0/2`,
`wlaw_boundary_respected : a0/2 < a0`), and the confinement lemma gives `|K * Pn| <= r < a0` for every `x` and every
`eps` in the window. `W` is never evaluated at or beyond `s = a0` inside any computation of this lane; the junk
behaviour of `Real.log` past the boundary is irrelevant to every statement proved here.

## 5. Run of record

`build_qw4_wlaw_local.py` into an empty folder outside the repository
(`.hermes/cache/scratch/qw4wlaw_record`), with the record's own lake build folder taken off the search path: only
Mathlib and its dependencies are pre-compiled. One Lean process at a time, `LEAN_NUM_THREADS=2`, `nice -n 10`.

* Toolchain: Lean 4.34.0-rc2 (commit 6a10ac8c22be); Mathlib `85e3a25e006c35636f0e53b0e9296caca2685bc0`.
* Import closure: **68 record modules + 3 lane modules, every one exit 0 from source** (`qw4wlaw_build.out`), sum of
  per-module wall times 499 s, wall time of the run 582.1 s. Lane Lean: 574 lines (`QW4W_Trunc` 128,
  `QW4W_Confine` 258, `QW4W_Local` 188), the two termination-line comment lines included.
* Axioms: **39 theorems under the namespace `QW4W`, 39 on `[propext, Classical.choice, Quot.sound]` or fewer,
  0 non-standard, no `sorryAx`** (`qw4wlaw_axioms.out`; the audit is a Lean command that walks the environment).
* Lane source scan: **0** code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
* Twins: **3/3 fail as required**, each with a type mismatch inside the twin file; controls: **3/3 compile**
  (`qw4wlaw_twins.out`).
* Anchors: **68 record sources, SHA-256 unchanged before and after** (`qw4wlaw_anchors.out`).
* Peak resident memory of one Lean process: **6,544,375,808 bytes (6.54 GB)** (macOS
  `getrusage(RUSAGE_CHILDREN).ru_maxrss`; see DEPARTURES D10 for what that measures).
* Run line: `QW4_WLAW_LOCAL BUILD OK`.

## 6. What this covers, what it does not, and the open steps

Covered: R1, R2, R3, R4 — each has a local version with the record's conclusion under the frozen hypothesis
replacement, and an instantiation at `W = SRA1.Wlaw a0 K`. The published gap ("no Lean statement applies these
theorems to it") is closed for these four statements on the `P = 0` sector.

Not covered, and why (scope limits, not failures):

* **`F`'s continuity stays global** in every local version. B4 names `W` only; `F` is the slip/stiffness potential
  (TPS1 territory). The same clamp trick would localize it too — not attempted (`OPEN (step)`).
* **The `P != 0` static sector is out of scope.** Lane SRA1 already uses `Wlaw` inside its domain there; this lane
  cites that, does not re-prove it.
* **No claim about action-difference VALUES at finite `eps`.** The statements are germ statements at `eps = 0`,
  exactly as the record's are.
* **The four original record statements stand unchanged.** This lane adds theorems; it edits no record file
  (anchors unchanged) and changes no gate word.
* **Chart-local, action differences only** — no atlas, no boundary term, dimension 4.

Remaining open steps, named:

1. Rerun the record's `matter_variation_aux` with `ContinuousOn` in place of `Continuous` (`OPEN (step)`; see
   DEPARTURES D5: in `lip_bound` the global hypothesis feeds only an unused conjunct, but `matter_variation_aux` does
   use it, so the truncation route was kept).
2. Localize `F`'s continuity with the same clamp (not attempted).
3. Whether the published Zenodo v2 notes should be revised to record the four local theorems — Carl's call; the notes
   are not edited here.

## 7. Twins and controls (the frozen failure rule)

| pair | twin asserts | fails with | control |
|---|---|---|---|
| T1 | `Continuous (SRA1.Wlaw 1 1)` (the record's global hypothesis at the law's potential) | type mismatch: `ContinuousOn (Wlaw 1 1) (Icc (-(1/2)) (1/2))` vs `Continuous (Wlaw 1 1)` | `ContinuousOn` on `Icc (-(1/2)) (1/2)` — compiles |
| T2 | a NON-ZERO member of the analytic class `BHS1.A7.VarOK`, from `HIL1.varOK_trivial` | type mismatch: `δ.G 0 0 x = 0` vs `δ.G 0 0 x ≠ 0` | smooth-class non-vacuity (`QW4W.witness_varOKs`) — compiles |
| T3 | `DifferentiableAt ℝ (Wlaw 1 1) 1` (the boundary point), from the derivative at the kink | type mismatch: `DifferentiableAt` at `0` vs at `1` | `QW4W.wlaw_kink_absorbed` — compiles |

No twin compiled, so the criteria were not wrong on that count; the failure rule did not fire.

## 8. Witnesses (every hypothesis set is inhabited)

* `QW4W.witness_varOKs`: a symmetric `VarOKs` variation of the hole chart, non-zero in `δ.G 0 0` (from
  `HIL1.varOKs_nontrivial` at the chart point `M = 1`, `Lam = 0`, `r = 3`, `theta = pi/2`; `sds_pt_mem`).
* `QW4W.witness_mvar_frw`: for every `FRWData` and every `t ∈ I`, an `MVar (frwU I)` variation non-zero in `δ.G 0 0`
  at the slab point (from `FEQ1.mvar_nontrivial`, `FEQ1.isOpen_frwU`, `FEQ1.slab_pt`).
* `QW4W.witness_mvar_wide`: an `MVar (D6 (UW 1 0))` variation non-zero at the horizon point (cited record witness
  `BHW1.horizon_variation`).
* `QW4W.wlaw_meets_bundle`, `QW4W.wlaw_kink_absorbed`, `QW4W.wlaw_boundary_respected`: the law's potential meets the
  localized bundle, with the kink absorbed and the boundary respected.

## 9. Probe (not record numbers)

`qw4wlaw_probe.py` computes live from the record's own `Wlaw` formula (read out of `SRA1_Defs.lean:78` at run time) at
`a0 = K = 1` in dimensionless units; every printed number carries its source file and hypothesis set and is labelled
"probe — not a record number". **14 checks, 14 PASS, 0 FAIL** (`qw4wlaw_probe.out`), exit 0:

* `Wlaw 0 = 0.0` exactly; central differences at `0` are `O(h^2)` (`3.33e-5`, `3.33e-9`, `-2.64e-11`, `-5.26e-10` for
  `h = 1e-2, 1e-4, 1e-6, 1e-8`) — `W'(0) = 0`;
* `Wlaw` at `s = a0 (1 - delta)`: `3.615170e+00`, `8.210440e+00`, `1.742068e+01`, `2.663104e+01` for
  `delta = 1e-2, 1e-4, 1e-8, 1e-12` — no global continuity hypothesis can hold;
* `max |Wbar(s) - W(s)|` on `Icc (-a0/2, a0/2)` over 2001 grid points: exactly `0`;
* confinement: window `e = r/(|K| sqrt(Bc) + 1) = 0.366025` for `Bc = 3`, `r = 1`; `max |K sqrt(eps^2 cL)| = 0.633975
  < 1`;
* kink absorption: quotients `1.461588e-02`, `1.446640e-03`, `1.445164e-04`, `1.444995e-06` for
  `eps = 1e-2, 1e-3, 1e-4, 1e-6`, all `<= kk^2 |eps|`;
* `sup |W(s)/s| = 5.033585e-03` on `0 < |s| <= 1e-2` (the record's `small_W` window).

## 10. Departures and sources

Deviations and limits: `DEPARTURES.md` (D1..D11). Every record file read, with commit pin: `SOURCES.md`. Machine
readings: `QW4_WLAW_LOCAL_results.json` (assembled by `qw4wlaw_results.py` from the captured outputs, nothing typed in).

## 11. Trusted base

Lean 4.34.0-rc2 kernel, Mathlib `85e3a25e006c`, the three standard axioms. Beyond that, the reader must accept the
record's proofs of the four theorems (this lane applies them, it does not re-prove them), and read
`QW4W_Trunc.lean` (the clamp), `QW4W_Confine.lean` (confinement and germ transfer) and the statements in
`qw4wlaw_statements.out`. A proof in Lean is not evidence about nature.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
