# QW4_WLAW_LOCAL — DEPARTURES (D1..Dn)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Each entry is a deviation from, or a limit of, the frozen criteria as written, recorded here rather than silently
absorbed. Nothing in this file changes a frozen statement, a threshold or a word.

**D1. Module layout and helper lemmas.** The three frozen modules (`QW4W_Trunc.lean`, `QW4W_Confine.lean`,
`QW4W_Local.lean`) are as `FROZEN_CRITERIA.md` section 3 requires. Inside them the lane adds lemmas the criteria did
not name: `clamp_continuous`, `clamp_mem`, `clamp_eq_self`, `Wbar_continuous`, `Wbar_zero`, `Wbar_zero_of`,
`Wbar_hasDerivAt`, `Wbar_eq_of_mem` (truncation); `Pn_jline_eq`, `bj_Pn`, `Ldens_Wbar`, `cL_cont_Jq`, `cL_cont_Jp`,
`sqrt_sq_mul_le` (confinement); `sds_pt_mem` (a point of the hole chart). All are lemmas; no frozen statement changed.

**D2. `QW4W_Local` imports `HIL1_Vacuity`.** The twin T2 must cite `HIL1.varOK_trivial` and must fail on CONTENT. If
`HIL1_Vacuity` were outside the lane's compiled import closure, the twin would fail with "unknown module prefix",
which the frozen failure rule rejects as a content failure. Carrying the import in a lane module keeps the record
module compiled into the closure. No theorem of the lane depends on `HIL1.varOK_trivial`; the import is there for the
twin's citation and for the report's contrast between the analytic class (zero variation) and the smooth class.

**D3. `wlaw_continuousOn` does not use its `0 < r` hypothesis.** `ContinuousOn` on an empty interval is trivial, so the
proof needs only `r <= a0/2` (and `0 < a0`). The hypothesis is retained because the frozen localized bundle carries it
and every instantiation uses it; the compiler reports an unused-variable warning for it. No `sorry`, no change of
statement.

**D4. `dS_Phi_eventuallyEq` carries an unused `hs : s ^ 2 = 1`.** Kept for shape symmetry with the record theorem
family (the Hilbert part is the same term on both sides, so `hs` plays no role). Warning only.

**D5. Observation about the record, not acted on (OPEN (step)).** In the record's `FEQ1_MainAux.lip_bound` the global
`Continuous W` hypothesis enters only through the sixth conjunct of `carriers_cont`
(`ContinuousAt (fun q => Ldens ... )`), which `lip_bound` itself never uses; the W estimate there comes from the
record's own `BHS1.A7.small_W` (`|W s| <= |s|` near `0`), which needs only `W'(0) = 0`, `W(0) = 0`. `Continuous W`
IS used in `matter_variation_aux` (`carriers_cont`'s sixth conjunct gives the pointwise continuity of the density for
the differentiation under the integral). So the global hypothesis is not literally removable from the record's proof
text without reworking that step; this lane did not attempt that (`OPEN (step)`: rerun `matter_variation_aux` with
`ContinuousOn` only). The lane's route is the frozen truncation, which does not touch the record's proof text.

**D6. The lane does not re-derive the record's analysis.** Each local theorem is derived FROM its record theorem
(applied to `Wbar W r`) plus the germ transfer. So the lane's trusted base includes the record's proofs of the four
theorems; what the lane adds is the confinement lemma and the truncation. This is a scope statement, not a defect: it
is what makes the upgrade cheap and auditable.

**D7. First T2 twin attempt failed on a missing import, not on content.** It was replaced (import `HIL1_Vacuity`) so
that the twin fails with a type mismatch `δ.G 0 0 x = 0` vs `δ.G 0 0 x ≠ 0`. Recorded because the frozen failure rule
requires each twin's failure to be due to its mutation.

**D8. Development iterations are not deliverables.** Iterating used `_scratch/dev.py` and `_scratch/devout` (never
committed). The run of record is `build_qw4_wlaw_local.py` into an empty folder outside the repository, with the
record's own `.lake/build` taken off the search path. Only Mathlib and its dependencies are pre-compiled.

**D9. No footing number enters anything.** `a0` appears in the statements only as the SYMBOL `SRA1` uses; the probe
runs at `a0 = K = 1` in dimensionless units and labels every value "probe — not a record number". Canonical
`a0 = 9.3603e-11 m/s^2` and alt `a0 = 1.1312e-10 m/s^2` are not used, so the footings are not pooled or mixed.

**D10. Peak memory measurement.** `resource.getrusage(RUSAGE_CHILDREN).ru_maxrss` on macOS (bytes): the maximum RSS
of any terminated child Lean process over the run. It is a per-process peak, not a per-module breakdown; the build log
records wall seconds per module, so the peak can be attributed to the module with the largest time only approximately.
The number is printed in `qw4wlaw_build.out` and in REPORT.md.

**D11. The published v2 notes are not edited.** This lane upgrades the record by adding Lean theorems; the Zenodo
notes (FCN2/BHN2 v2, 2026-12-11) still say the law's own potential is "not covered". Whether to issue a new version is
Carl's call (the brief reserves it). No gate word is written here.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
