# QW8_BAND_KAQUAL — REPORT

Lane `QW8_BAND_KAQUAL`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed **alone** as
`073eaa0bfd` before this folder held any script, number, `.out` or results JSON. Run:
`python3 qw8bk_band.py derive --kernel=kaqual --battery` → `qw8bk.out` + `QW8_BAND_KAQUAL_results.json`
(exit 1: one control fails and the failure **is** the finding, §4); twins `python3 qw8bk_band.py twin
T1..T5`, each exit 1. **Information only: adopts nothing; changes no gate word.** `kappa = 1/2`, the share
`5.41` and `L*` are **FITTED**. Footings never pooled; every number below is per footing.

---

## 1 · The word

**WORD: OPEN.**

Reason, in one sentence: **the K-AQUAL band has a computable FLOOR and no TOP.** The band's upper endpoint
is Amendment-10's *benchmark-corrected* composition grade, which rests on the record's PART C2 QUMOND
two-body benchmark; that benchmark **does not converge in K-AQUAL** (§4), so the record's two-endpoint band
cannot be formed in the record's own kernel. What the lane establishes, with numbers:

| | canonical | alt |
|---|---|---|
| **K-AQUAL FLOOR** (total-mass composition, base seed `4242`/`4243`) | **`1.161400` ± `0.016250`** | **`1.189200` ± `0.016250`** |
| K-AQUAL FLOOR, 6-seed centre ± rms (beside, not the endpoint) | `1.162233` ± `0.011475` | `1.195450` ± `0.009585` |
| K-AQUAL TOP (benchmark-corrected) | **NOT EVALUABLE** | **NOT EVALUABLE** |
| registered K-ROUTEA band | `[1.1614, 1.1814]` | `[1.1917, 1.2267]` |
| floor shift, K-AQUAL − K-ROUTEA | **`+0.000000`** | **`−0.002500`** |
| frozen asymptote `gamma_v` (`QW8_EFE_ASYMPTOTE`) | `1.177377080` | `1.212800198` |
| asymptote above the K-AQUAL floor | **`+0.015977`** (`0.98` σ_floor) | **`+0.023600`** (`1.45` σ_floor) |
| asymptote recomputed at the pipeline's banked `a0` | `1.177377082` | `1.212591132` |

So the grade that **can** be read is one-sided: on **both** footings the K-AQUAL asymptote lies **above**
the K-AQUAL floor. It cannot be inside any interval whose top is at or below the floor; whether it is
inside a band whose top is above it is exactly what the missing top would decide.

Two things this word does **not** say: that the asymptote is out of band, and that it is in band. A
declared post-hoc sensitivity (§7) shows the second is possible and the first is not established — which is
precisely why the missing endpoint, not the floor, decides the word.

---

## 2 · What was rebuilt, and what was held fixed

The object rebuilt is the Amendment-10 band (`aqual_efe_full_solve_2026.py`, PART D/E): the pipeline-grade
full nonlinear AQUAL-EFE solve injected into the pipeline's own population Monte Carlo at the frozen
`N = 30,000`, fitted with the pipeline's own isotropic estimator, with the two composition grades
`totalmass` (= registered FLOOR) and `corrected` (= registered TOP). **Held fixed, byte-for-byte where the
code allows:** the population/selection/error model (`make_population_oriented`, `2 < s < 30 kAU`,
`d < 250 pc`, `max(G) < 17`, `M_obs > 0.2`, DR4 error scaling 0.372/0.718), `N_PRE = 140000`,
`N_KEEP = 30000`, master `400000`, the seeds (`4242` canonical, `4243` alt; battery `4242/1111/2222/3333/5555/7777`),
`EDGES`, `VTCAP = 6.0`, `MINBIN = 80`, the anchored-kappa `fit_gamma`, `GRID = 0.90…1.50` step `0.0025`, the
debiasing control, and the EFE-shape scale `yE` of the estimator (the pipeline's own `y_extN`, which is the
**a0-line** inversion `1.464688` canonical / `1.151322` alt — the record's third kernel, `QW8_KERNEL_ATTR`
D4). **Replaced, and nothing else:** `nu`, `dnu/dy`, the closure inversion `y_of_x`, `mu_of_x`, and hence the
PDE's external field.

| quantity | K-ROUTEA (control) | K-AQUAL (this lane) |
|---|---|---|
| closure inversion of `x_e = 1.9` | `y_e = 1.289692543` | `y_e = 1.244827569` |
| closure inversion, alt (`x_e = 1.573805`) | `0.992719326` | `0.962335068` |
| tensor `nu_e` / `L0` canonical | `1.473219340` / `0.367437028` | `1.526315795` / `0.344827589` |
| tensor `B_par` / `B_perp` canonical | `1.473219340` / `1.259835215` | `1.526315795` / `1.316167291` |
| derived asymptote `sqrt((B_par+2B_perp)/3)` | `1.153673809` | `1.177377082` |

The K-AQUAL tensor entries are the record's own: `B_par = nu_e = 1.526315795` and
`B_perp = nu_e/sqrt(1+L0) = 1.316167291` canonical (`1.635402618 / 1.387864571` alt) equal
`QW7D_EFE_BINARY`'s committed `b_par_pred` / `b_perp_pred` to `2.2e-16` (`QW8_KERNEL_ATTR` K5), i.e. the
entries the record's V3 tensor validates are K-AQUAL entries.

**Harness fidelity (the first kill, C5) passes exactly.** The *same* script with `--kernel=routea` at the
Amendment-10 base seeds reproduces the four registered anchors: floor `1.161400` / `1.181400` and
`1.191700` / `1.226700`, largest |d| `1.6e-15` — against the frozen `1e-4` bar. The harness is therefore a
faithful reproduction of Amendment 10, and every K-AQUAL number below is produced by that harness with one
ingredient changed.

---

## 3 · The floor, both footings, all six seeds

`gamma_hat` per seed, debiased by the Amendment-10 procedure (`bias` = the C1 isotropic-control fit minus its
injected target: `−0.006400` canonical, `+0.035800` alt — the record's own biases, see DEPARTURES D2).

| footing | composition | 4242 | 1111 | 2222 | 3333 | 5555 | 7777 | centre | rms |
|---|---|---|---|---|---|---|---|---|---|
| canonical | total-mass (**FLOOR**) | **1.161400** | 1.171400 | 1.156400 | 1.163900 | 1.143900 | 1.176400 | 1.162233 | 0.011475 |
| canonical | per-star (diagnostic only) | 1.113900 | 1.111400 | 1.098900 | 1.111400 | 1.098900 | 1.116400 | 1.108483 | 0.007651 |
| alt | total-mass (**FLOOR**) | **1.189200** | 1.181700 | 1.206700 | 1.204200 | 1.191700 | 1.199200 | 1.195450 | 0.009585 |
| alt | per-star (diagnostic only) | 1.121700 | 1.114200 | 1.136700 | 1.144200 | 1.119200 | 1.121700 | 1.126283 | 0.011556 |

Beside the floor: canonical `iso-shape = 1.161400`, QUMOND fork `1.113900`, kappa `1.0479`; alt
`iso-shape = 1.189200`, QUMOND fork `1.121700`, kappa `1.0309`. The per-star grade is **not** a band
endpoint (Amendment 10 marks it DIAGNOSTIC; it is the kappa-trip mock), and it sits `0.0475` / `0.0675`
below the floor — twin T3 tests exactly that and bites.

**The floor barely moves between kernels** (`+0.000000` canonical, `−0.002500` alt), while the deep
asymptote moves `+0.023703` / `+0.021782`. The band is therefore **not** a kernel-shifted copy of the
asymptote: at the frozen `N` the fit is dominated by the estimator's own EFE shape (`yE = 1.464688`, the
a0-line value, held fixed), and the PDE kernel enters only through the injected boost (median per-system
boost `1.101202` Route A vs `1.124219` K-AQUAL) and the 3.5 % shift of the external field. That is the
quantitative reason a like-for-like grade cannot be inferred from the cross-kernel one.

---

## 4 · Why there is no TOP: the record's own benchmark does not converge in K-AQUAL (the finding)

The band's top is the *benchmark-corrected* composition: the anchor excess is divided by the computed factor
`f_tm(y) = eps_totmass/eps_exact` from Amendment-10 PART C2, where `eps_exact` comes from a QUMOND two-body
quadrature (cylindrical grid, `480 × 960`, box `3e3 r0`, inner cut `1e-3 r0`).

**(a) The quadrature fails its own validation in K-AQUAL.** Amendment-10's `q -> 0` control must return the
exact single-mass result `nu(y) − 1` to 1 % at `y = 1` and 5 % at `y = 10`. In K-AQUAL it returns errors of
**`0.2908`** and **`0.1057`** — 29 % and 10 % — while the same code in Route A returns `0.0022` and `0.0014`.

**(b) It does not converge.** The `f_tm` rows at two resolutions (no clipping applied, so a sign change is
visible rather than absorbed):

| `y_tot` | 3.162 | 5.62 | 10.0 | 17.8 | 31.6 |
|---|---|---|---|---|---|
| K-AQUAL `480×960` | `+0.161` | `−0.693` | `+0.316` | `+0.138` | `−0.162` |
| K-AQUAL `240×480` | `−0.107` | `+0.125` | `+0.837` | `−0.223` | `+0.267` |
| K-ROUTEA `480×960` | `1.595` | `1.679` | `1.739` | `1.694` | `1.409` |

Max relative change K-AQUAL `2.643`, **sign flips at every row**; K-ROUTEA is stable and lands inside
Amendment-10's own printed range ("the computed `f_tm(y) ~ 1.4-1.7`"; docstring of
`aqual_efe_full_solve_2026.py`). A further convergence sweep (box `10²…10⁴ r0` × inner cut `10⁻²…10⁻⁴ r0`,
scratch, not committed) leaves K-AQUAL sign-unstable and worsens as the inner cut shrinks, while Route A is
stable to five digits (`0.12846` at `y = 3.162` across every cell).

**(c) Therefore the record's top has no K-AQUAL value.** With `f_tm` undefined, the corrected composition
is not computable; the frozen §6 rule then makes the band NOT FORMED and the word OPEN.

**Why the kernel does this — the mechanism, stated so it can be checked.** Route A's kernel has
`nu − 1 = 1/(e^{sqrt y} − 1) → e^{−sqrt y}`, an exponentially *compact* phantom source. K-AQUAL's has
`nu − 1 ≈ 1/sqrt(y)` at small `y`, so `(nu−1) g_N ≈ sqrt(a0 g_N) ∝ 1/r`: the QUMOND phantom density
`rho_ph = div[(nu−1) g_N]/4 pi G ∝ 1/r²` **extends to the box edge and its total phantom mass grows
logarithmically**. The force on either star is then a *difference of two log-divergent self-integrals*
(the self-term is zero analytically by spherical symmetry only in the continuum, and the cylindrical
quadrature breaks that symmetry at the source). That is why the failure is in the near/far-field
cancellation, not in the grid: no resolution makes the record's C2 procedure return a value for this
kernel. The QUMOND formulation used by Amendment-10's benchmark is, in this precise sense, a
Route-A-grade instrument.

**What this means for the record.** Arm A's band is not a kernel-independent object that can be re-expressed
in any kernel: its **floor** is essentially kernel-independent at the frozen `N` (`+0.0000` / `−0.0025`), and
its **top** has no K-AQUAL analogue at all. PRX1 §3 calls the band "the law's own forecast"; in the law's own
kernel the forecast exists only as a lower endpoint.

---

## 5 · Controls — 9 passed, 2 voided, 1 failed (the finding)

| id | control | number | verdict |
|---|---|---|---|
| C1 | `x = y nu_L(y) ⇒ mu = x/(1+x)`; inversion round-trip; `dnu/dy` vs finite difference | sympy residuals `0` / `0`; round-trip `2.3e-15`; FD `1.6e-09` | **PASS** |
| C2 | isolated-MOND limit of the K-AQUAL solver | QUMOND `1.09e-03`, AQUAL `4.94e-03` (bar `5e-3`) | **PASS** |
| C3 | saturation vs the analytic tensor, both footings (Amendment-10 V3 as written: analytic axes `1e-3/1e-2`, solver max angular error `<= 0.02`) | canonical `0.39 %`, alt `0.47 %` max angular; solver-vs-axis par `3.9e-3` / `4.7e-3` | **PASS** |
| C4 | half-resolution re-solve | moves `0.16 %` (bar `0.5 %`) | **PASS** |
| C5 | **harness fidelity** (first kill): Route-A run reproduces the four registered anchors | max \|d\| `1.6e-15` (bar `1e-4`) | **PASS** |
| C6 | estimator null: C1 control returns its injected target | canonical `−0.006400`, alt `+0.035800` (bar `0.02` = `1.79` σ_fit) | **FAIL-literal → VOID** (D2) |
| C7 | pair-sample identity: same seed, population arrays bit-equal | `12` arrays, `66,969` pairs | **PASS** |
| C8a | deep-MOND isolated factors (kernel-independent) | per-star `1.685-1.811`, total-mass `1.241-1.280` | **PASS** |
| C8b | **benchmark convergence** — the record's C2 quadrature is convergent so the TOP exists | `q→0` `0.2908/0.1057` (bars `0.01/0.05`); `f_tm` rel change `2.643`, sign flips | **FAIL** — this is §4, the finding |
| C9 | interior-argmin guard | all fits in `[1.0989, 1.2067]` | **PASS** |
| C10 | measured 7,416-pair DR4 catalogue through the frozen estimator reproduces the record | canonical `1.1400` vs `1.1375` (`+0.0025`), alt `1.1450` vs `1.1575` (`−0.0125`); bin counts `6 / 7` match | **FAIL-literal → VOID** (D3) |
| C12 | the **same** quadrature on the record's own kernel reproduces Amendment-10's printed `f_tm` | `1.595, 1.679, 1.739, 1.694, 1.409` (record: `~1.4-1.7`) | **PASS** |

`C8b` is not a defect of the lane's harness: `C12` runs the identical code on Route A and recovers the
record's own printed factors, and `C5` reproduces the record's own four anchors exactly. The failure is a
property of the **kernel**, and it is the reason the word is OPEN.

`C6` and `C10` are printed as literal failures and **voided**, not silently re-barred: both bars were written
by this lane before the record's own numbers were in hand, and both are contradicted by the record's own
accepted construction (D2, D3). No number in §1-§3 depends on either — the gating control for the debiasing
is C5, and the band does not consume the measured pairs.

---

## 6 · Twins — 5 of 5 bite on content (each exit 1)

| twin | assertion (deliberately false) | what the run prints | verdict |
|---|---|---|---|
| T1 | "the K-AQUAL band and the K-ROUTEA band are the same object" | floor `1.161400` = `1.161400` canonical but alt `1.189200` vs `1.191700`; **the K-AQUAL top does not exist** | **BITES** |
| T2 | "the K-AQUAL and K-ROUTEA closure inversions coincide" | `1.244827569` vs `1.289692543` (`|d| 0.044865`); alt `0.962335068` vs `0.992719326` (`0.030384`) | **BITES** |
| T3 | "the per-star composition is a registered band endpoint" | per-star `1.113900` vs floor `1.161400` (`0.047500`); alt `1.121700` vs `1.189200` (`0.067500`) | **BITES** |
| T4 | "the K-AQUAL band has a TOP — the C2 benchmark converges for the simple kernel" | `q→0` `0.2908`; `f_tm` rel change `2.643`, sign flips | **BITES** |
| T5 | "the C2 `f_tm` agrees between kernels (to 10 %)" | K-ROUTEA `1.595…1.409` vs K-AQUAL `0.161…−0.162`, max disagreement `1.413` | **BITES** |

No twin passed, so the criteria are not wrong on that test; the two deviations of the twin list from the
frozen text are recorded in DEPARTURES D5 (both frozen twins required a K-AQUAL top to perturb, and none
exists).

---

## 7 · The one-sided grade, and a declared post-hoc sensitivity

**Established (two-sided independent):** on **both** footings the K-AQUAL asymptote lies **above** the
K-AQUAL floor — canonical `1.177377080 − 1.161400 = +0.015977` (`0.98` σ_floor); alt
`1.212800198 − 1.189200 = +0.023600` (`1.45` σ_floor). Nothing in the lane can place it below the floor.

**Not established:** its position relative to the top.

**Declared post-hoc sensitivity (not frozen, information only, not a band, carries no word):** if the
K-AQUAL top were the K-ROUTEA *width* above the K-AQUAL floor — `[1.161400, 1.181400]` canonical,
`[1.189200, 1.224200]` alt — the asymptote would be **INSIDE on both** (margins `+0.015977 / −0.004023` and
`+0.023600 / −0.011400`). So the "hybrid" reading gives BAND-IN while the floor alone cannot. This is
printed to size the open question, not to answer it: the hybrid borrows the width from the other kernel and
is exactly the object the record does not possess.

---

## 8 · What the word does and does not say

**Does say.** Arm A's band can be re-derived in K-AQUAL only down to a **floor**; that floor is
`1.161400` canonical / `1.189200` alt at the Amendment-10 seeds (6-seed centres `1.162233` / `1.195450`),
essentially the K-ROUTEA floor (shift `+0.000000` / `−0.002500`), **not** a kernel-shifted copy of the
`+0.0237` asymptote shift. The K-AQUAL asymptote `1.177377 / 1.212800` sits **above** that floor on both
footings. The band's **top** — the benchmark-corrected endpoint — has **no K-AQUAL value**, because the
record's own PART C2 QUMOND benchmark fails its own `q→0` control and does not converge for a kernel whose
phantom source is long-range; the same code reproduces the record's printed `f_tm = 1.4-1.7` in Route A.
So no like-for-like K-AQUAL grade exists at the record's own construction grade, and the cross-kernel
"IN BAND" reading of `QW8_KERNEL_ATTR` cannot be upgraded to one.

**Does not say** that the asymptote is out of band. The floor comparison alone cannot exclude it, and the
hybrid sensitivity shows membership is possible.

**Does not say** that Amendment-10's band is wrong in its own kernel: it is reproduced here to `1e-15`.

**Does not say** that `1.177377 / 1.212800` is a G2 measurement; it is a deep-separation analytic composite,
as `QW8_EFE_ASYMPTOTE` §5 already scoped.

**Does not adjudicate** the kernel question (`QW8_KERNEL_ATTR`) or any gate word. G2's line remains PRX1
§3's, unchanged.

---

## 9 · Remaining open steps, named

1. **A K-AQUAL benchmark that exists.** The record needs a two-body composition benchmark whose phantom
   source is treated correctly for a long-range kernel — either (a) an EFE-present exact two-body solve in
   AQUAL (the primary formulation, where no phantom source appears), or (b) a QUMOND solve with the
   monopole self-term subtracted analytically at each star, validated against Route A's `1.4-1.7` rows.
   Until one exists, the K-AQUAL band's TOP is undefined and G2's band has no like-for-like K-AQUAL grade.
2. **The EFE-shape scale `yE`.** The estimator's shape uses the pipeline's a0-line inversion (`1.464688`),
   not the kernel's own (`1.244828` K-AQUAL). Held fixed here by design (it is the record's third kernel,
   `QW8_KERNEL_ATTR` D4); its effect on the floor is unmeasured in this run because the corrected grade it
   would shift does not exist. A kernel-consistent `yE` changes every band endpoint, in either kernel.
3. **The part-sample statistics control at full RNG fidelity.** `C10` reproduces the record's bin counts
   exactly and its `gamma_hat` to `0.0025` / `0.0125`; an exact reproduction needs the pipeline's own
   shared RNG stream (seed `20261216` across all preceding stages), i.e. a full `wide_binary_pipeline.py`
   run on `pairs_dr4.csv`.
4. **The grid quantisation of the estimator.** `fit_gamma` returns grid points (`0.0025`), so two different
   kernels' injections can land on the same `gamma_hat` (as the canonical floor does: `1.1550` raw in both).
   The band's endpoints carry that quantisation; a finer grid would sharpen the floor comparison but not
   create the missing top.
5. **G2 itself.** PRX1 §3's line is still "Arm A's band"; this lane supplies neither a new band nor a new
   word for the row. The owner decision named in `QW8_KERNEL_ATTR` §8 step 2 stands.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
