# QW5 J FORM — the definite boundary form, and the collapse of |Delta| on the record's own four-row class

Criteria `FROZEN_CRITERIA.md` in this folder, committed ALONE first (origin `d0e578f40d`), before any script, Lean file
or number. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L*
FITTED; footings never pooled. **No footing enters any number below**: every number is a dimensionless
linear-analysis number of the record's frozen-coefficient interface model (`closure_2026_12_10/HCK1_held_clock_p18/
hck1_a5.py`, result `3c9a137423`), re-instantiated in `qw5jf_pencil.py` and validated against QW4's certified ratios
(control M6) before use.

## Verdict

| Item | Word | Where |
|---|---|---|
| **Q1 S1** the kinetic symbol at general parameters | **EXACT**: `G = diag(-(2a + e eta^2/(H_l Q0^2)), 0, 0, -sigma_E/(8K))` — off-diagonal entries identically zero, two zero slots exactly `u_x, u_y`, both nonzero entries strictly negative. `rank G = 2`, `ker G = span(e_ux, e_uy)`, signature `(2 neg, 2 zero)`, at EVERY state and EVERY `e` | §2 |
| **Q1 S2** the requested symmetrizer of the kinetic symbol | **SYMMETRIZER IMPOSSIBLE (exact)** — for EVERY symmetric `H` and every 3-dimensional `E`, `dim (E ∩ ker G) >= 3 + 2 - 4 = 1`, so some nonzero kernel vector of `G` lies in `E` and `v^T H G v = 0` there. No `H` — positive definite or not — makes `H G` definite on the decaying subspace. Lean L2, 16 theorems, standard axioms | §2 |
| **Q1 S3** the definite boundary form that DOES exist | **SYMMETRIZER CONSTRUCTED (scope: constraint-reduced symbol; constant 1)** — on `C^4/ker G` the symbol is `G_red = diag(-(2a + e eta^2/(H_l Q0^2)), -sigma_E/(8K))`; the explicit `H_red = diag(1/(2a + e eta^2/(H_l Q0^2)), 8K/sigma_E)` is symmetric positive definite and `H_red G_red = -I_2` exactly, so `b(v) = v^T H_red G_red v = -|v|^2` | §2 |
| **Q2** the uniform lower bound on `abs(Delta)` over the record's four-row class | **NO-GO (collapse on a named family)** — the interface determinant has a **certified exact zero** at a point of the record's own four-row class: state `(a, H_l, H_t, gamma, P0, A0, Q0, m_L, theta) = (2, 1/2, 1, 1/2, 7/10, 3/10, 5/4, 0, 1)`, `e = 0`, `eta = 10`, `s-hat* = 0.0599932056644499...`; `abs(Delta) = 0.5287 x abs(s-hat - s-hat*)` over four decades, `abs(Delta)/median = 1.61e-16` (the record's own zero rule fires). No `delta > 0` has `abs(Delta) >= delta` on the class | §3, §4 |
| **Beside** the class screen at the record's own resolution | the record's rule finds **0 zeros in 256 cells** (64 corners x 4 eta rungs x the frozen 8x13 scan + the confined minimiser), thinnest ratio `7.60e-05` at `eta = 10` — the screen's silence is a RESOLUTION artefact, not evidence against the zero (§4) | §4 |
| **Beside** the eta ladder | no collapse in `eta`: at three fixed `s-hat` the determinant converges (like `1/eta`) to a positive limit at every rung `10 .. 10^5` | §5 |
| **Beside** the reading of A4's `eta = 10` zeros | **A4's zeros are REAL.** This lane certifies one of them exactly. QW5_J_DERIVE's D2 reading ("the float-QZ artefact class") is not supported at the resolution the zero needs | §6 |
| **A5's word** | **unchanged**: `REPAIR TERM FOUND (new assumption; rows graded)`. Class J remains a NEW ASSUMPTION. This lane produces the ingredient the derivation named; the owner decides whether the word changes. Nothing here adopts anything or changes a gate word | §7 |

## 1. The question, and what the record left open

QW5_J_DERIVE (`47ce91afc4`) issued **NO-GO (scoped)** for the derivation of class J and named one missing ingredient
(§3 and §8 item 1, verbatim): "A definite boundary form for (A)'s degenerate symbol at the healthy-sector boundary —
equivalently a **uniform positive lower bound on `abs(Delta)` over the frozen window** ... or a constraint-preservation
theorem for the two constraint slots." Its Q0 had established that the junction content is exactly `det B != 0` on the
interface matrix `B = [R_ext Z_s | c_int]`, with `nb = nd + ni`, and that the kinetic matrix is degenerate.

This lane took that as its whole task: **construct the symmetrizer; prove the uniform bound; or prove the collapse.**

## 2. Q1 — the symmetrizer: impossible on the kinetic slot, constructed on the reduced symbol

**S1 (exact, general parameters).** Eliminating the record's `L2` symbolically (`qw5jf_form.py`, `qw5jf_pencil.py`) the
`s^2` coefficient matrix is *exactly*

```
G = diag( -(2a + e eta^2/(H_l Q0^2)), 0, 0, -sigma_E/(8K) )
```

with **every off-diagonal entry identically zero** and the two zero slots exactly the `u_x` and `u_y` constraint slots;
`-(2a + e eta^2/(H_l Q0^2)) < 0` and `-sigma_E/(8K) < 0` for `a, H_l, Q0, K, sigma_E > 0`, `e >= 0`. So `rank G = 2`,
`ker G = span(e_ux, e_uy)`, signature `(2 negative, 2 zero)` — at every state and every repair strength. (This
sharpens QW5_J_DERIVE's S4, which stated the frozen numbers `(-1, 0, 0, -1/8)` at S*; here it is exact at general
parameters and the sign structure is stated.) At S* the numbers are `diag(-1,0,0,-1/8)`; at the A4 corner they are
`diag(-4,0,0,-1/8)`.

**S2 (the impossibility — a theorem, not a remark).** Let `E` be the decaying subspace, `dim E = nd = 3`. Since
`dim E + dim ker G = 5 > 4`, `dim (E ∩ ker G) >= 1`: there is `0 != v in E` with `G v = 0`, and therefore
`v^T H G v = 0` for **every** symmetric `H`. The quadratic form is not merely indefinite on `E` — it *vanishes* on a
line, for every `H`. This is the sharp form of the statement that a classical Kreiss symmetrizer is unavailable: the
obstruction is not that no good `H` has been found, it is that none exists. Lean `QW5JF.no_definite_symmetriser_functional`
(every hyperplane, i.e. every 3-dimensional `E`), on exactly `[propext, Classical.choice, Quot.sound]`.

**S3 (what does exist — the definite boundary form, explicitly).** On the quotient `C^4 / ker G` (the two propagating
slots) the kinetic form is `G_red = diag(-(2a + e eta^2/(H_l Q0^2)), -sigma_E/(8K))`, and

```
H_red = diag( 1/(2a + e eta^2/(H_l Q0^2)),  8K/sigma_E )   is symmetric positive definite and  H_red G_red = -I_2,
```

so the boundary form is `b(v) = v^T H_red G_red v = -|v|^2` — definiteness with the **exact constant 1**, for every
state with `a, K, sigma_E > 0`, `e >= 0`. At S* `H_red = diag(1, 8)`; at the A4 corner `H_red = diag(1/4, 8)`.

**The consequence, and the reason this does not settle J.** The missing ingredient *is* available — on the reduced
symbol, with the constant printed. But it cannot produce a lower bound on `abs(Delta)`, because `abs(Delta)` genuinely
vanishes (§3). The obstruction is a real interface mode, not a missing functional.

## 3. Q2 — the collapse on a named family

**The reduction (exact, general parameters).** The interior column is exactly `(-1, -sigma_E lam_i/(8K), 0, 0)` — the
interior mode carries zero `phi`-momentum and zero `u_x`-momentum, at every state. Laplace expansion along it gives
`det B = d0 - (sigma_E/(8K)) lam_i d1` with `d0`, `d1` the two 3 x 3 momentum minors; verified on the record's own
normalised rows at 60 digits (`qw5jf_checks.py` check 4, relative `1.3e-81` and `0.0e+00`).

**The certified zero (z1)-(z7), all seven with their numbers.** At the state
`(a, H_l, H_t, gamma, P0, A0, Q0, m_L, theta) = (2, 1/2, 1, 1/2, 7/10, 3/10, 5/4, 0, 1)` — all six state parameters are
corners of the record's own A4/A5 grid — with `e = 0` (the un-repaired four-row span), `eta = 10` (the ladder's first
rung) and `s-hat = s-hat*`:

| criterion | line | measured |
|---|---|---|
| (z1) root count and no axis root | `nstable = nd = 3`, `abs(Re lam)/abs(lam) >= 1e-3` | `nstable = 3`; `1.000` (all three roots real: `-7.030164579, -9.709376847, -9.862489087`) |
| (z2) no coalescence | `min_{i<j} abs(lam_i - lam_j)/abs(lam_i) >= 1e-2` | `1.552e-02` |
| (z3) root residual | `<= 1e-40` | `1.1e-79` |
| (z4) `abs(Delta)` at the rational point, 60 vs 100 digits | `<= 1e-12`, `abs(D60/D100 - 1) <= 1e-20` | `2.635e-17`, `1.2e-63` |
| (z5) second independent algorithm | see D1 | LAPACK path `1.82e-15`; both `<= 1e-12`; at four NON-ZERO points the two paths agree to `5.1e-13 .. 5.8e-08` (double precision) |
| (z6) linear collapse, four decades | `abs(Delta)/abs(s-hat - s-hat*) in [0.2, 2.0]` | `0.526211, 0.528632, 0.528655, 0.528656, 0.528656` (decades `1e-2 .. 1e-6`) |
| (z7) the record's own zero rule | `abs(Delta) < 1e-6 x median` | `abs(Delta)/median = 1.61e-16` (median `1.6368e-01` over the frozen 8x13 scan) |

`s-hat* = 29996602832224953/500000000000000000 = 0.059993205664449906...`; `sigma_min(B) = 1.11e-17` (M8, line
`<= 1e-12`). The kernel vector of the normalised interface matrix at the zero is
`(-0.3548171062, -0.8019104807, -0.4790970352, +0.03886428954)` with `abs(B c) = 1.69e-17` and singular values
`(1.4069744, 1.3041133, 0.56543034, 2.54e-17)` — a genuine four-term dependence, all three exterior modes and the
interior mode participating.

**The physical reading.** `s` is real and positive (`s = 10 x 0.0599932 = 0.59993`), and all four decay rates are real
(`-7.030, -9.709, -9.862` exterior; `lam_i = -10.01798` interior, distinct from all three). So this is a genuine
interface mode: a nontrivial solution of the exterior problem decaying into `x < 0`, matched to a decaying interior
mode, satisfying all four of the record's variational junction rows, growing in time like `exp(0.59993 t)`. The
interface is linearly unstable at that point of the record's own class.

**The two sequences (the "named family").**
1. At fixed state and `eta = 10`, `s-hat -> s-hat*`: `abs(Delta) = 0.5287 x abs(s-hat - s-hat*)` over four decades,
   down to `2.6e-17` at the 17-digit rational approximation of `s-hat*`.
2. At fixed `s-hat = s-hat*` and `eta = 10`, `Q0 -> 5/4`: `abs(Delta) = 0.0744 x abs(Q0 - 5/4)` over four decades
   (`1.16e-02, 2.50e-03, 7.71e-04, 2.25e-04, 7.46e-05, 2.23e-05, 7.44e-06` at `dQ0 = 1e-1 .. 1e-4`).

Both are sequences inside the record's own class (its grid, its window, its ladder), with `abs(Delta) -> 0`.

## 4. The class screen at the record's own resolution — and why it is silent

The lane re-ran the record's own screen: 64 corners x 4 eta rungs x the frozen 8x13 scan plus the confined minimiser
(256 cells, `qw5jf_form.out`).

- cells with the record's zero rule firing: **0 of 256**;
- thinnest ratio by rung: `7.60e-05` (eta 10, corner `(2, 1/2, 1/2, 7/10, 0, 5/4)`, argmin `29/480`), `9.61e-05`
  (eta 100), `2.61e-04` (eta 1000), `2.62e-04` (eta 10000); cells below `1e-4`: 2, 1, 0, 0 of 64;
- the collapse corner's own cell at `eta = 10`: scan minimum `5.316e-03` at `(1/20, 0)`, refined minimum `2.238e-04`
  at `(29/480, 0)`, ratio `1.37e-03` — **no zero**, because the minimiser lands at `29/480 = 0.06042` while the zero
  sits at `0.0599932`.

**The screen's silence is a resolution artefact.** The zero is a single point of a 2-D continuum and it is sharp: the
grid step of the record's confined minimiser (`~4e-4` in `Re s-hat` at its finest level, and `~7e-6` from the nearest
sampled point at its best) cannot resolve a feature that is `~1e-5` wide in `s-hat`. The lane's M8 (a bisection on
`sigma_min`, which is the gauge-free diagnostic) does resolve it, and reaches `sigma_min = 1.11e-17`. This is the same
reason A4's `eta = 10` zeros were read as artefacts by QW5_J_DERIVE: the record's minimiser is grid-fragile (M7's
departure D2 records that this lane's own copy of it lands at `29/480` with `2.24e-04` instead of at `3/50` with
`3.59e-06`).

## 5. The eta ladder is not a collapse

At three fixed `s-hat` (A4 corner and S*), `abs(Delta)` is measured at `eta = 10 .. 10^5`: it decreases and converges to
a positive limit (`2.7746e-02`, `5.3890e-02`, `9.9718e-02` at the A4 corner; `1.8047e-02`, `5.0524e-02`, `1.3194e-01` at
S*) with ratio-to-previous `0.988 .. 1.000` above `eta = 300`. So the collapse is NOT an `eta -> infinity` effect: it is
a zero at finite `eta`, at one point of the window.

## 6. Controls, precision, instruments

- **M6 (PASS).** The re-instantiated model reproduces QW4's certified ratios: `0.998184534` at `eta = 100` (expected
  `0.9982`, relative `1.55e-05`, line `1e-3`) and `0.999981640` at `eta = 1000` (expected `0.999982`, relative
  `3.60e-07`, line `1e-6`).
- **M7 (PASS).** At the record's own reported point `(3/50, 0)`, `eta = 10`, `e = 0`, the record's numbers are
  reproduced: `abs(Delta) = 3.5918361039e-06` against the record's `3.591836e-06` (relative `2.89e-08`) and
  `abs(Delta)/median = 2.19440e-05` against `2.189e-05` (relative `2.47e-03`, line `1e-2`). The lane's own minimiser,
  run from the same scan minimum, lands elsewhere (`29/480`, `2.24e-04`): recorded in DEPARTURES D2.
- **M8 (PASS).** The bisection on `sigma_min` from the M7 point reaches `sigma_min = 1.11e-17 <= 1e-12` with
  `nstable = nd = 3` and root residual `1.1e-79`.
- **Precision (every graded determinant).** 60 and 100 decimal digits; the deciding cell's `abs(D60/D100 - 1)` is
  `1.2e-63` (line `1e-20`); root residuals `2e-78 .. 1.1e-77` (line `1e-40`); no ambiguous root (`amb = 1.000`, i.e. the
  stable roots are real).
- **Instrument checks (`qw5jf_checks.py`).** the determinant engine against an independent LU evaluation: worst
  `1.3e-13` (line `1e-12`); the two-path agreement at non-zero points `5.1e-13 .. 5.8e-08` (double precision, see D1);
  the Laplace reduction `1.3e-81 / 0.0` (line `1e-20`); the 60/100-digit agreement `2e-77 .. 6e-75`.
- **Peak resident memory:** Lean largest process `QW5JF_AxAll` 3.07 GiB (3296051200 bytes), every Lean process
  `2.72 .. 3.07 GiB` (`qw5jf_build.out`); run wall time `qw5jf_form.py` 858.3 s, `qw5jf_checks.py` 1.0 s. The Python
  processes' peak RSS was **not instrumented** in this lane — stated plainly rather than estimated.

## 7. Lean, twins, controls, build

- `scripts/QW5_J_Form.lean`, namespace `QW5JF`, **16 theorems**, every axiom set exactly
  `[propext, Classical.choice, Quot.sound]` (`qw5jf_axioms.out`: `AUDIT QW5JF: theorems 16, non-standard 0`), 0
  `sorry`/`admit`/`axiom`/`native_decide`/`unsafe` code lines (`qw5jf_build.out`).
- The Lean core: L1 (`kinG` diagonal at the frozen numbers, singular, the two kernel vectors, their independence);
  L2 (`no_definite_symmetriser_functional` — the impossibility, for every `H` and every hyperplane); L3
  (`Hred_mul_Gred`, `Hred_mul_Gred_A4corner`, `Hred_posDef` — the construction with the constant 1); L4
  (`collapse_condition_sample` — `k d1 = d0` at the record's numbers); L5 (`det_sample_bound` — the reduced
  determinants `2` and `1/2`, both positive); L6 (`collapse_witness_sample` — an exact rational 4 x 4 matrix carrying
  the record's interior column `(-1, -5/4, 0, 0)` with `det = 0` and the exhibited kernel vector `(1,1,0,0)`); plus
  two witnesses. **L4's abstract 4 x 4 Laplace identity is not in Lean** — DEPARTURES D3 states exactly what is and is
  not there.
- **Build** from source into an empty folder outside the repository, the record's lake build folder OFF `LEAN_PATH`
  (0 entries), one Lean process at a time: `QW5JF BUILD OK`. Twins **4/4 fail on content**
  (`T1_kinetic_invertible`, `T2_symmetriser_definite`, `T3_symmetriser_sign`, `T4_one_term_reduction`), controls
  **4/4 compile** (`C1_kinetic_singular`, `C2_kernel_in_hyperplane`, `C3_symmetriser_minus_one`, `C4_two_term`).
  Toolchain Lean 4.34.0-rc2, Mathlib `85e3a25e006c`.

## 8. What is NOT claimed, and what this changes in the reading of the record

- **A5's word is unchanged.** `REPAIR TERM FOUND (new assumption; rows graded)` stands; class J remains a NEW
  ASSUMPTION. Nothing here adopts it, adopts anything else, or changes a gate word. The owner decides whether the
  word changes.
- **No claim that the record's junction grade was miscalculated.** A5's Row R-S3 was graded at `eta in {100, 1000}`,
  where this lane's screen finds no zero (thinnest ratios `9.61e-05` and `2.61e-04` at the screened resolution). The
  collapse is at `eta = 10`.
- **A4's `eta = 10` zeros are REAL.** A4 reported zeros at `eta = 10` on 48 of 192 states with real `s = 0.53-0.70`
  and "KL HOLDS with a shift s0 of about 0.7". This lane certifies one such zero exactly, at `s = 0.599932`, i.e.
  inside A4's own reported range. QW5_J_DERIVE's D2 read them as the float-QZ artefact class because its certified
  minimiser did not resolve them; that reading is not supported. **This does not change A4's word** (its word allowed
  the shift `s0`), and it does not change A5's.
- **What is not claimed about the J question's scope.** The NO-GO is scoped: it says that no uniform lower bound
  exists on the record's four-row class `C4` as defined in the criteria (§1) — the record's own grid, its window, its
  ladder — because the class contains an exact zero. It does not say that J fails everywhere: at `eta >= 100` the
  screened margins are `>= 9.6e-05`, and at `eta = 20 .. 100` no zero is found.
- **No claim about nature, and no footing.** Linear, frozen coefficients, dimensionless; no data; neither footing is
  used or pooled.

## 9. Remaining open steps (named, for the next wave)

1. **The zero's locus in `(s-hat, eta, state)`**: the certified zero is at one corner and one rung. Whether the zero
   locus is a single point, a curve, or a surface in the class is OPEN; the screen (at its resolution) sees nothing at
   `eta >= 100`, so the locus either closes or leaves the window.
2. **A rigorous global lower bound on the rest of the class**: with one zero, the interesting question is no longer
   "is there a uniform bound" (there is not) but "what is the infimum over the sub-class excluding a neighbourhood of
   the zero, and is it attained at the window's edge".
3. **The exact rational model instance**: the Lean collapse witness is a sample carrying the record's pattern, not a
   model point — the model's roots are irrational at every point of the class, so no exact rational model instance
   exists. Whether a rational-parameter model point with an exact zero can be constructed by tuning two more
   parameters is OPEN.
4. **A4's 48 zeros**: one is certified here; the other 47 are not re-measured. A certified 192-state rerun beside the
   float QZ path (QW5_J_DERIVE's open item 2) is still not done.
5. **The `theta = 0` three-row ladder** stays OPEN (as QW5_J_DERIVE left it; not screened here, DEPARTURES D6).
6. **The `e` dependence of the zero**: the certified zero is at `e = 0`. Whether the repair at A5's Row-S strength
   (`e = 1.962e-8`) moves the zero, closes it, or leaves it, is not measured here — the repair enters `G` only through
   `e eta^2/(H_l Q0^2) = 9.8e-07` at `eta = 10`, which is far too small to move a root of the exterior pencil.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
