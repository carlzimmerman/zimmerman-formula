# FROZEN_CRITERIA — QW8_KERNEL_ATTR

Lane `QW8_KERNEL_ATTR`, qwen_4_push wave 2026-12-12. Frozen **before** any script, number, `.out` or results
JSON exists in this folder. Committed **alone**. Nothing here is revised after a number is seen; a revision
would be a new dated file. **Adopts nothing; changes no gate word.**

## 1 · The frozen question

`QW8_EFE_ASYMPTOTE` printed the derived-weight deep wide-binary asymptote, `w = <cos^2 psi> = 1/3`, in two
kernels and left the attribution open (its §6 step 1):

- **K-AQUAL** — the record's exact static field, `mu(x) = x/(1+x)`: `gamma_v = 1.177377` canonical /
  `1.212800` alt, **inside** Arm A's band on both footings;
- **K-ROUTEA** — the DR4 pipeline kernel, `nu(y) = 1/(1 - e^{-sqrt(y)})`: `1.153674` / `1.191018`,
  **below both floors** by `0.007726` / `0.000682`.

The kernel spread (`0.023703` canonical) exceeds the canonical band width (`0.0200`), so the band's
membership **flips on the attribution**. This lane settles the attribution from the record's own source,
not from preference:

> **(Q1)** Which interpolation kernel do **the record's own field equations** produce? Derive it from the
> record's stated law, its stated action and its closed-form kernel derivation; do not assume it.
> **(Q2)** Which kernel does **the record's DR4 analysis** actually use (the in-force pipeline and the filed
> full nonlinear solve, whose band PRX1's G2 row carries)? Read it from the record's own functions.
> **(Q3)** Decide, by the rule in §5, whether the record owns one kernel or two, and grade the derived-weight
> deep asymptote in the attributed kernel(s) against Arm A's band, per footing, never pooled.

## 2 · Frozen inputs (read-only; every one with its file and commit pin)

| input | canonical | alt | source |
|---|---|---|---|
| `a0` [m s^-2] | `9.360324825027975e-11` | `1.1312035414413022e-10` | wave footings, as used by `QW8_EFE_ASYMPTOTE` (`FROZEN_CRITERIA.md` §2); the pipeline's banked rounded constants are `9.36e-11` / `1.13e-10` (`wide_binary_pipeline.py` L90-91) |
| `g_ext` [m s^-2] | `1.7784617168e-10` | same | `GEXT_PHYS = 1.9*A0_CAN` (`wide_binary_pipeline.py` L92), the record's banked solar-neighbourhood field |
| `x_e = g_ext/a0` | `1.900000000` | `1.572185421634484` | division, this lane |
| Arm A band | `[1.1614, 1.1814]` | `[1.1917, 1.2267]` | `wide_binary_pipeline.py` `GAMMA_TARGET` / `_TOP` / `_ALT` / `_ALT_TOP`; Amendment 10 (`PREREGISTRATION_DR4.md`); PRX1 `PREREG_OPEN_ROWS.md` §3 |
| angular weight | `w = <cos^2 psi> = 1/3` | same | `QW8_EFE_ASYMPTOTE` (derived: isotropic pair axes against a fixed field direction; exact) |

The two entries of the record's EFE tensor are `B_par = nu_e` and `B_perp = nu_e/sqrt(1+L0)` with
`L0 = dln(mu)/dln(x)` (`aqual_efe_full_solve_2026.py` PART A; `QW7D_EFE_BINARY` V3 validates them at
`0.62/0.46 %` canonical and `0.80/0.49 %` alt). The composite is `gamma_v = sqrt((B_par + 2 B_perp)/3)`.

## 3 · The two candidate kernels, and the rejected third

- **K-AQUAL (the Langmuir / law-S kernel)**: `mu(x) = x/(1+x)`, hence `nu(y) = (1 + sqrt(1 + 4/y))/2` and
  `L0 = 1/(1+x)` exactly. This is the kernel of the law `g^2 = g_N (g + a0)`.
- **K-ROUTEA (the exponential / RAR kernel)**: `nu(y) = 1/(1 - e^{-sqrt(y)})`, equivalently the parametric
  pair `mu(u) = 1 - e^{-u}`, `x(u) = u^2/mu(u)`, `u = sqrt(y)`; `L0 = nu/(dx/dy) - 1` with
  `dx/dy = d(y nu)/dy`.
- **K-Q (the a0-line / squared-excess kernel; printed only, never a word candidate)**: `nu(y) = sqrt(1+1/y)`,
  the kernel of `g_obs^2 - g_bar^2 = a0 g_bar`. The record itself excludes it at the knee: SPARC
  `Delta chi^2 = 158.0` canonical / `75.3` alt against K-AQUAL (`README.md` §1, "the data choose the
  Langmuir one"). It is computed here as a third reading so that no reader has to guess whether the
  answer is a kernel the record has already rejected.

**No pooling.** The three kernels are never averaged, interpolated or mixed; each number is printed under
its own kernel and its own footing.

## 4 · The two derivations (frozen procedure)

**(A) FIELD-EQUATION DERIVATION.** Start from the record's own statements of its law, its action and its
kernel derivation, and eliminate to a single `nu(y)`:

1. the law the record closes on (form B, rule 4): `g^2/(a0 + g) = g_Newton`
   (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`);
2. the action that carries that law (v3s): `J(Y) = Lambda - 2 a_geo^2 [u - ln(1+u)]`, `u = sqrt(Y)/a_geo`,
   `a_geo = a0/c^2` (`closure_2026_11_07/FINAL_THEORY_2026_11_07.md` §1);
3. the two-state lattice free energy `K W_full(u) = a0^2[-theta - ln(1-theta)]`,
   `K W_full'(u) = a0 theta/(1-theta) = g` (`deepseek_push/DS_FINAL_2026_10_21/A2_medium/report.md`),
   and its action cross-check `K W_full' = a0 u/(a0-u)`, `g_N = g - u = u^2/(a0-u)` ⇒ `g^2 = g_N(g+a0)`
   (`.../A12_slip_theorem/report.md` K10, residual 0);
4. the certified static chain: `1 + J_Y = mu(u) = u/(1+u)`, `div[mu(grad psi/a0) grad psi] = 4 pi G rho_b`,
   `mu(g/a0) g = g_N <=> g^2 = g_N(g+a0)` (`closure_2026_11_06/EQUATIONS_IN_ORDER.md` steps 2.3, 2.5,
   4.1 — Lean `QX1.one_add_JY_is_mu`, `QX1.balance_iff_lawS`);
5. the exact-field solver the record grades on: `mu_fn(x) = x/(1+x)`
   (`closure_2026_11_06/QX4_udg/aqual.py` L53-54), "the action's exact static field, AQUAL with
   `mu = x/(1+x)`" (`QX8_sparc_exact_field/README.md`);
6. the record's own kernel-determination lane: `A25_kernel_conflict` (14/14, exit 0): "the framework's
   kernel is the Langmuir/simple `nu_L(y) = (1+sqrt(1+4/y))/2`, because it is the only one of the four in
   play that ... is derived ... and is not disfavoured by SPARC".

Derive `nu(y)` from (1)-(2)-(3) symbolically. **(A) yields K-AQUAL** iff the derived function equals
`(1+sqrt(1+4/y))/2` identically; **(A) yields K-ROUTEA** iff it equals `1/(1-e^{-sqrt(y)})` identically.
The identity bar is a sympy residual of `0` and a numeric max over `y in [1e-6, 1e6]` of `<= 1e-12`.

**(B) DR4 DERIVATION.** Read the kernel out of the record's in-force DR4 analysis:

1. `wide_binary_pipeline.py` — the in-force kernel comment (Amendment 8) and the closure inversion
   `y_newt_from_obs` (L186-191), and `gamma_of_y` (L193-195);
2. `aqual_efe_full_solve_2026.py` — PART A `def nu` / `def dnu_dy` / `y_of_x` / `mu_of_x` (L138-164): the
   one-field AQUAL PDE of PART B is `div[mu_RAR(x) grad phi]`, which is Route A in AQUAL form;
3. `PREREGISTRATION_DR4.md` Amendment 8(a) ("the framework has changed its kernel ... `nu(y)=1/(1-e^{-sqrt y})`"),
   Amendment 9(b) and Amendment 10(a) (`B_par = nu(y_extN) = 1.4732`, `B_perp = nu/sqrt(1+L0) = 1.2598`,
   `L0 = 0.3674`), all of which are Route A numbers;
4. PRX1 `PREREG_OPEN_ROWS.md` §3: "G2's line is Arm A's band, the law's own forecast (anchor 1.1614 /
   1.1917)"; CQ2 (`SEALED_PREDICTION.md`) as the adopted theory's reading.

**(B) yields K-ROUTEA** iff the pipeline's boost kernel is `1/(1-e^{-sqrt(y)})` and the full solve's
`mu` solves `1 - mu = exp(-sqrt(x mu))`. **(B) yields K-AQUAL** iff both are `x/(1+x)`. Anything else —
including a *mixture inside the DR4 machinery* — is recorded and printed; the mixture is reported, never
silently resolved in favour of one reading.

## 5 · The attribution rule and the words

| condition | word |
|---|---|
| (A) = K-AQUAL **and** (B) = K-AQUAL | **K-AQUAL-CONFIRMED** |
| (A) = K-ROUTEA **and** (B) = K-ROUTEA | **K-ROUTEA-CONFIRMED** |
| (A) != (B) | **MIXED**, with both numbers and the exact split named |

Under **MIXED** the asymptote is graded **primary in (A)** — the kernel the record's own field equations
produce, because the asymptote is a field-theory object built from the record's exact-field tensor — and
**beside it in (B)**, the kernel the band itself was computed in. Under MIXED no single "the" number is
quoted: the word carries the pair. The like-for-like comparison (same kernel on both sides) is the one
inside (B), and is stated separately from the cross-kernel one inside (A).

## 6 · Grading rule

- `gamma_v` computed in double precision, printed to `1e-6`; membership decided on the printed number.
- **IN BAND** iff `lo <= gamma_v <= hi` on that footing; the signed distance to each edge is printed.
- Both footings printed separately; never pooled, never averaged; no "mean over footings".
- A number is reportable only if every control in §7 passes and no twin in §8 passes.

## 7 · Controls (each must pass; a failed control voids the number it guards)

| id | control | bar |
|---|---|---|
| K1 | symbolic: form-B law `g^2 = g_N(g+a0)` ⇒ `mu = x/(1+x)` ⇒ `nu = (1+sqrt(1+4/y))/2`; v3s `J(Y)` ⇒ `1+J_Y = u/(1+u)`; A2/A12 `W_full'` ⇒ `mu = theta = x/(1+x)` | sympy residual `0` each |
| K2 | symbolic: Route A pair `mu = 1-e^{-u}`, `x = u^2/mu`, `u = sqrt(y)` ⇒ `nu = 1/(1-e^{-sqrt y})`; **and** the record's printed equivalence `g_obs^2-g_bar^2 = a0 g_bar <=> nu = 1/(1-e^{-sqrt y})` (`README.md`) is **FALSE** — the a0-line gives `nu = sqrt(1+1/y)` | residuals `0` and `> 0.1` at `y = 1` |
| K3 | tensor: the Green's function of the record's linearized operator `mu0[nabla^2 + L0 (e.grad)^2]` gives `B_par = nu`, `B_perp = nu/sqrt(1+L0)` (k-space scaling identity plus a numeric finite-difference gradient on the closed form) | relative `<= 1e-6` both entries |
| K4 | the record's own code, executed read-only: QX4 `mu_fn(1.9)` equals `x/(1+x)`; the pipeline's `y_extN` equals its own `y_newt_from_obs` (the a0-line inversion) and is **not** the Route A inversion | exact / printed |
| K5 | the record's printed numbers reproduced from this lane's kernels: `QW7D_EFE_BINARY_results.json` `b_par_pred` / `b_perp_pred` (`1e-12`); Amendment 10 `nu = 1.4732`, `L0 = 0.3674` (`1e-4`); A3 superseded MI `sqrt[(dx/dy+2nu)/3] = 1.1582` (`1e-4`); A4 `sqrt[(par+2perp)/3] = 1.153674` (`1e-6`) | as stated |
| K6 | Monte Carlo over `2e6` isotropically drawn pair axes (seed 20261213): `<cos^2 psi> = 1/3` and the composite agree with the closed form in **both** kernels | `<= 3 SE` |

## 8 · Twins (each must FAIL on content; the run exits 1 for that twin)

| id | twin assertion | why it must fail |
|---|---|---|
| T1 | "the record's own law `g^2/(a0+g) = g_N` yields the Route A kernel `1/(1-e^{-sqrt y})`" | the law yields the Langmuir kernel; the functions differ by up to `~0.5` |
| T2 | "the DR4 pipeline's `y_extN` is the form-B law's inversion" | the pipeline computes the a0-line inversion (`1.464688`), not law S's (`1.244828`) |
| T3 | "the record owns one kernel: its field equations and its DR4 analysis agree" | they do not; the word is MIXED |
| T4 | "the asymptote in the DR4 kernel is inside both band floors" | `1.153674 < 1.1614` and `1.191018 < 1.1917` |
| T5 | "the derived-weight asymptote is kernel-independent" | the kernels differ by `0.023703` canonical, more than the `0.0200` band width |

## 9 · Failure rules

1. No fabricated number. A missing number is written MISSING with the reason.
2. Every printed number carries its source file and the hypothesis set it depends on.
3. A twin that passes means the criteria were wrong: say so in `DEPARTURES.md` and do not use the word.
4. No absolute repo path in any committed output.
5. Nothing outside this folder is written. Record files and sibling lanes are read-only.
6. `_scratch/` stays untracked and is not committed.
7. **Disclosure, not blindness:** exploratory arithmetic was done in a scratch directory outside the lane
   before this file was frozen (the three kernels' entries and composites at `x_e = 1.9`), and
   `QW8_EFE_ASYMPTOTE` had already printed the two candidate numbers. No claim of blindness is made; the
   attribution rule of §5 and the derivation procedures of §4 are what fix the answer.
8. A live `index.lock` is never deleted; commits use a private `GIT_INDEX_FILE` with
   `write-tree`/`commit-tree`/`update-ref` and pathspec adds only.

## 10 · Words

Lane word: **K-AQUAL-CONFIRMED** / **K-ROUTEA-CONFIRMED** / **MIXED**, with the numbers per §5-§6.
Supporting words exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
NOT EVALUATED / STATEMENT FALSE.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
