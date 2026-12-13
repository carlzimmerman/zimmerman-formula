# FROZEN_CRITERIA — QW8_EFE_ASYMPTOTE

Lane `QW8_EFE_ASYMPTOTE`, qwen_4_push wave 2026-12-12. Frozen **before** any script, number,
`.out` or results JSON exists in this folder. Committed **alone**. Nothing here is revised after a
number is seen; a revision would be a new dated file. **Adopts nothing; changes no gate word.**

## 1 · The frozen question

`QW7D_EFE_BINARY`'s summary carried the deep wide-binary asymptote
`gamma_v = 1.174696` (canonical) / `1.209105` (alt). `QW8_SYNTHESIS` check **S13c** showed that this
number is **not** produced by the record's own tensor: none of six compositions of the record's
eigenvalues reproduces it (closest `2.7e-3` / `3.7e-3`), and the pair is consistent only with a
single angular weight `w ~ 0.535-0.546` that is neither `cos^2(39.23 deg) = 0.600` nor
`sin^2 = 0.400`. The lane's committed script prints `gamma_v_inf = 0.00000` and word `MIXED`.

The question this lane settles, with one number and one word per footing:

> **Derive the deep-separation composite `gamma_v` from the record's own tensor with an angular
> weight taken from the record's own geometry — the pair axis against the field direction, no free
> parameter, nothing fitted to the band — and decide whether it lands in Arm A's band
> `[1.1614, 1.1814]` (canonical) / `[1.1917, 1.2267]` (alt).**

## 2 · Inputs (read-only; every one with its source)

| input | canonical | alt | source |
|---|---|---|---|
| `B_par = nu_e` | `1.526315789` | `1.636057291` | record tensor, `nu_e = 1/mu(x_e)` |
| `B_perp = nu_e/sqrt(1+L0)` | `1.316167287` | `1.388297837` | record tensor |
| `L0 = 1/(1+x_e)` | `0.344827586` | `0.388774461` | exact `dln(mu)/dln(x)` identity (S13a) |
| `x_e = g_ext/a0` | `1.900000000` | `1.572185422` | `g_ext = 1.9 a0_can = 1.7784617e-10 m/s^2` over the footing `a0` (`wide_binary_pipeline.py` `GEXT_PHYS`; the two footings `9.360324825027975e-11` / `1.1312035414413022e-10`) |
| Arm A band | `[1.1614, 1.1814]` | `[1.1917, 1.2267]` | `wide_binary_pipeline.py` `GAMMA_TARGET` / `GAMMA_TARGET_TOP` / `GAMMA_TARGET_ALT` / `GAMMA_TARGET_ALT_TOP`, Amendment 10 (floor = full-solve **total-mass grade** `+-0.0175`; top = **benchmark-corrected grade** `+-0.0150`) |

The entries are **not fitted**: `QW7D_EFE_BINARY` V3 measures them from the full nonlinear AQUAL PDE at
`0.62 % / 0.46 %` (canonical) and `0.80 % / 0.49 %` (alt) against the 2 % / 3 % bars, and S13b
reproduces the printed values to `1e-5`.

**The two kernels, declared up front (no pooling, no averaging).** The entries are formula-level and
exist in both of the record's kernels:

- **K-AQUAL** — the record's exact static field `mu = x/(1+x)` (QX4/QX8 convention, the "full field" of
  QW7D); `nu_e = 0.5 + sqrt(0.25 + 1/y)`;
- **K-ROUTEA** — the DR4 pipeline's in-force kernel `nu = 1/(1 - exp(-sqrt(y)))` (Amendment 8;
  `wide_binary_pipeline.py`), which is the kernel the band itself was computed in
  (`aqual_efe_full_solve_2026.py` PART D/E). Its entries at the same physical external field are
  computed from the record's own closure inversion `y_extN = 1.289693` (canonical) / `0.992719` (alt)
  and printed as a required **second number**.

**The word is defined on K-AQUAL**, because K-AQUAL is the kernel of the entries V3 validates and of
every number in S13b/S13c. The K-ROUTEA fork is a **required printed number, never a second word**,
and the two kernels are never pooled.

## 3 · The derived weight — frozen definition

The record's tensor is axisymmetric about the external field direction `e`:
`A_ij = mu_e (delta_ij + L0 e_i e_j)` (S13a, exact matrix identity). For a pair whose separation makes
angle `psi` with `e`, the two given entries are the values at `psi = 0` and `psi = 90 deg`, and the
**only** axisymmetric symmetric-tensor interpolation through them is the quadratic form

    B(psi) = B_perp + (B_par - B_perp) cos^2 psi ,        gamma_v(psi) = sqrt(B(psi)) .

The weight is the mean of `cos^2 psi` over pair orientations. For an isotropic 3-D population of pair
axes (the record's own declared treatment: "shat uniform on the sphere => cos theta uniform in
[0,1]", `amendment2_derived_efe.py` S2; "isotropic per system", `aqual_efe_full_solve_2026.py`
conventions), and for a headless axis `psi in [0, pi/2]`,

    w = <cos^2 psi> = INT_0^1 mu^2 dmu = 1/3        (exact, no free parameter) ,

so the composite is

    W1 (PRIMARY):   gamma_v = sqrt( (B_par + 2 B_perp) / 3 ) = sqrt(1 + R_avg),
                    R_avg = (1/3) R_par + (2/3) R_perp,  R = B - 1 .

W1 is exactly the record's own in-force orientation average `sqrt[(par + 2 perp)/3]`
(`aqual_efe_full_solve_2026.py` lines 49-50 and 195-206, check A3: it reproduces the record's
superseded MI value `1.1582`), and exactly the record's own 3-point Gauss-Legendre rule in `cos psi`
(nodes `psi = 39.23 deg` and `90 deg`, weights `5/9` and `4/9`) applied to a quadratic, since
`(5/9) cos^2(39.2315 deg) + (4/9) * 0 = (5/9)(3/5) = 1/3`.

**Two pre-registered companion readings** (both derived, neither fitted; printed with the word, never
allowed to change it):

- **W2** — average `gamma_v` rather than `gamma_v^2` first: `gamma_v = <sqrt(B(psi))>` over
  `mu = cos psi` uniform on `[0,1]` (the record's own `amendment2_derived_efe.py` S2 convention).
- **W3** — the **stretched-dielectric shape**: the exact longitudinal response of the record's own
  linearized operator `mu_e [nabla^2 + L0 (e.grad)^2] phi = 4 pi G rho` is
  `nu_e / sqrt(sin^2 psi + cos^2 psi/(1+L0))`, which is the same function as
  `B(psi) = nu_e / sqrt(1 + L0 sin^2 psi)` — it passes through **both** of the record's entries
  exactly (at `psi = 0`: `nu_e`; at `psi = 90 deg`: `nu_e/sqrt(1+L0)`). Its isotropic average is
  `(nu_e/sqrt(1+L0)) (1/sqrt(k)) asin(sqrt(k))`, `k = L0/(1+L0)`, and is reported as the shape
  sensitivity.

**Rejected readings** (printed with their numbers, never used for the word): `w = 1/2` (a 2-D
in-plane average — not the isotropic 3-D geometry of a pair axis against a fixed 3-D field
direction); `w = cos^2(39.23 deg) = 0.600` (a quadrature **node value**, not a weight — using it as a
weight is the S13c category error); and any `w` fitted to the band or to the printed number.

## 4 · The band rule and the numbers

- `gamma_v` is computed in double precision and printed to `1e-6`; band membership is decided on the
  printed number; the distance to each band edge is printed as a fraction of the band width.
- **BAND-CONFIRMED** iff, on **both** footings, the W1 composite lies inside that footing's band.
- **BAND-DEAD** iff, on **both** footings, the W1 composite lies outside on the same side (both above
  the top, or both below the floor).
- **OPEN** otherwise, with the footing, the reading and the number named.
- One word, both footings printed, never pooled; the K-ROUTEA fork printed beside the word.

## 5 · What the word does and does not mean (scope)

The band is a **pipeline-grade** object (Amendment 10: floor = full-solve total-mass grade, top =
benchmark-corrected grade, each with its own `0.015-0.0185` seed rms); the composite is the **analytic
saturated tensor** evaluated at `x_e`. Band membership is therefore a scope-limited statement about
the **deep-separation asymptote**, not a gate word: G2 is graded by the pipeline's bins `chi^2` and
pooled `S4/EXT`, and no gate word changes here. `kappa = 1/2`, the share `5.41` and `L*` remain
FITTED; the footings remain unpooled.

## 6 · Controls (each must pass; a failed control voids the number it guards)

| id | control | bar |
|---|---|---|
| K1 | symbolic: for axisymmetric `T = c I + d ee`, `e_psi^T T e_psi = c + d cos^2 psi` (so the interpolation is quadratic, not assumed) | literal zero |
| K2 | isotropic weight: `INT_{-1}^{1} mu^2 dmu / 2 = 1/3`; and the record's GL-3 rule with the exact node `cos^2 = 3/5` gives `1/3` | exact rational zero residual |
| K3 | both shapes (W1's quadratic and W3's dielectric) pass through both of the record's entries | `<= 1e-15` |
| K4 | implementation check on the record's own numbers (K-ROUTEA kernel): `sqrt(nu(y_extN))` = `1.2139 / 1.2592` (Amdt 9) and `sqrt[(dx/dy + 2 nu)/3]` = `1.1582` (superseded MI, check A3) | `<= 1e-3` |
| K5 | the V3 anchor, read from `QW7D_EFE_BINARY_results.json`: my entries equal the committed `b_par_pred`/`b_perp_pred` (`1e-12`) and the committed solver errors are `0.62/0.46 %` and `0.80/0.49 %`; plus the arithmetic that **excludes** the two "exact" endpoint readings V3 would otherwise allow (`nu_e/(1+L0)` and `nu_e sqrt(1+L0)` at `psi = 0`) against the committed `b_par` | reproductions `<= 1e-12`; exclusions `>= 2 %` and `>= 3 %` |
| K6 | Monte-Carlo orientation average over `N = 2e6` isotropically drawn pair axes (seed printed): `<cos^2 psi>` and the W1 composite agree with the closed form within 3 standard errors | `<= 3 SE` |

## 7 · Twins (each must FAIL on content; the run exits 1 for that twin)

| id | twin assertion | why it must fail |
|---|---|---|
| T1 | "the composite is the printed `1.174696 / 1.209105`" | the derived weight gives `1.177377 / 1.212800`; the printed number needs `w ~ 0.54` |
| T2 | "the angular weight is `cos^2(39.23 deg) = 0.600`" | `0.600` is the quadrature node value; the weight is `1/3` |
| T3 | "BAND-DEAD: the composite is outside the band on both footings" | W1 lands inside on both |
| T4 | "the composite is kernel-independent: K-ROUTEA and K-AQUAL give the same `gamma_v`" | they differ by `~0.024` canonical, more than the band width |

## 8 · Failure rules

1. No fabricated number. A missing number is written MISSING with the reason.
2. Every printed number carries its source file and the hypothesis set it depends on.
3. A twin that passes means the criteria were wrong: say so in `DEPARTURES.md` and do not use the word.
4. No absolute repo path in any committed output.
5. Nothing outside this folder is written. Record files are read-only.
6. `_scratch/` stays untracked and is not committed.
7. **Disclosure, not blindness:** the record's own `aqual_efe_full_solve_2026.py` already prints an
   orientation-average line (A4) and the band, and exploratory arithmetic was done in a scratch
   directory outside the lane before this file was frozen. No claim of blindness is made; the word
   rule above is what fixes the answer.

## 9 · Words

Lane word: **BAND-CONFIRMED** / **BAND-DEAD** / **OPEN**, with the number and the weight, per §4,
both footings printed and never pooled. Supporting words exactly: PROVED (scope) / PROVED MODULO
<named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
