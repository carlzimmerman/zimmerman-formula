# QW8_EFE_ASYMPTOTE — REPORT

Lane `QW8_EFE_ASYMPTOTE`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed
**alone** as `5795c597c0` before this folder held any script, number, `.out` or results JSON. Run:
`python3 qw8_asym_derive.py derive` → `qw8_asym.out` + `QW8_EFE_ASYMPTOTE_results.json` (exit 0,
wall 1.1 s, one process); twins `python3 qw8_asym_derive.py twin T1|T2|T3|T4`.
**Information only: adopts nothing; changes no gate word.** `kappa = 1/2`, the share `5.41` and `L*`
are **FITTED**. Footings never pooled; every number below is per footing.

---

## 1 · The word

**WORD: BAND-CONFIRMED** — with the angular weight **derived** from the record's own geometry,
`w = <cos^2 psi> = 1/3` (the pair axis against the field direction, no free parameter, nothing fitted
to the band), the deep-separation composite is

| | `gamma_v` | Arm A band | position | margins |
|---|---|---|---|---|
| **canonical** | **1.177377** | `[1.1614, 1.1814]` | **INSIDE** | `+0.015977` above the floor, `-0.004023` below the top = 80 % / 20 % of the 0.0200 width |
| **alt** | **1.212800** | `[1.1917, 1.2267]` | **INSIDE** | `+0.021100` above the floor, `-0.013900` below the top = 60 % / 40 % of the 0.0350 width |

**The weight, named:** `w = <cos^2 psi> = 1/3`, where `psi` is the angle between the pair axis and
the external field direction and the average is over isotropically oriented pair axes (exact:
`(1/2) INT_{-1}^{1} mu^2 dmu = 1/3`; and the record's own 3-point Gauss-Legendre rule with the exact
node `cos^2 = 3/5` gives `(5/9)(3/5) = 1/3`). It is the record's **own in-force** orientation
average, `sqrt[(B_par + 2 B_perp)/3]` (`aqual_efe_full_solve_2026.py` lines 49-50 and 195-206).

**Printed beside it, never pooled into it:** the same formula and the same weight evaluated with the
kernel the band itself was built in (K-ROUTEA, `nu = 1/(1-e^-sqrt(y))`) gives
**1.153674 canonical / 1.191018 alt** — **below both floors** by `0.007726` / `0.000682`
(0.39 / 0.02 of the respective band width). Everything this implies for the scope of the word is in
§5 and `DEPARTURES D2`; the word above is the K-AQUAL word the criteria froze.

---

## 2 · The weight derived — and why S13c's 0.535-0.546 was a parametrization artifact

The record's tensor is axisymmetric about the external field: `A_ij = mu_e (delta_ij + L0 e_i e_j)`
(S13a, exact matrix identity, re-checked symbolically here as **K1**). For a symmetric axisymmetric
2-tensor the value along an arbitrary direction `e_psi` is **quadratic in `cos psi`** — that is a
derived identity, not a modelling choice: `e_psi^T (c I + d ee) e_psi = c + d cos^2 psi`. With the
given endpoints `psi = 0 -> B_par`, `psi = 90 deg -> B_perp`, the interpolation is therefore
`B(psi) = B_perp + (B_par - B_perp) cos^2 psi`, and the composite is

    W1:  gamma_v = sqrt( (B_par + 2 B_perp)/3 ) = sqrt(1 + R_avg),   R_avg = (1/3) R_par + (2/3) R_perp.

The pre-registered companion readings, all derived, all printed (`FROZEN_CRITERIA.md` §3):

| reading | canonical | alt | in band? |
|---|---|---|---|
| **W1** quadratic tensor form, `w = 1/3` (**primary**) | **1.177377** | **1.212800** | **yes / yes** |
| **W2** the record's S2 convention, `<sqrt(B(psi))>` | 1.177080 | 1.212423 | yes / yes |
| **W3** entry-normalized stretched-dielectric shape `nu_e/sqrt(1+L0 sin^2 psi)`, `sqrt(<B>)` | 1.174780 | 1.209512 | yes / yes |
| **W3b** the same dielectric shape, `<sqrt(B)>` | 1.174502 | 1.209161 | yes / yes |

W3's shape is the exact Green's-function shape of the record's own linearized operator
`mu_e[nabla^2 + L0 (e.grad)^2]` rescaled so that it passes through **both** of the record's entries
(K3, three literal zeros); its effective `B_par` weight is `w_eff = 0.304264 / 0.301181`. W1 and W3
are the only two shapes consistent with the two entries that this lane can derive; they differ by
`2.6e-3 / 3.3e-3` in `gamma_v` and **agree on the verdict**.

**The S13c defect, localized.** `QW7D_EFE_BINARY`'s printed `gamma_v = 1.174696 / 1.209105` is

- `2.682e-3 / 3.697e-3` from the output of its **own stated recipe**
  (`(5/9) R(39.23 deg) + (4/9) R(90 deg)`, which is exactly W1 and gives `1.177378 / 1.212802`),
- `2.681e-3 / 3.695e-3` from W1,
- `8.4e-5 / 4.1e-4` from W3 (the dielectric reading).

`QW8_SYNTHESIS` S13c found that the printed pair is consistent only with "a single angular weight
`w ~ 0.535-0.546`". That number is an artifact of S13c's own parametrization: in the printed
recipe's `(5/9)`-parametrization the printed number needs `w = 0.545986 / 0.534981`, but in the
**tensor's** parametrization (a weight on `B_par`) it needs only `w = 0.303326 / 0.297212` — which is
the **derived** dielectric reading's effective weight `0.304264 / 0.301181` to
`0.000939 / 0.003969`. So the printed number was, to `8.4e-5 / 4.1e-4` in `gamma_v`, the dielectric
average; **no underived weight is needed for the band claim**, and the one genuinely unreproducible
object is the printed number itself, which is not the output of its own recipe.

Also recomputed: of S13c's six compositions, the **closest (f5) is exactly W1** (`|d| = 1.3e-6`,
the record's rounded node `cos^2(39.23 deg) = 0.600026`); the residual `2.682e-3 / 3.697e-3` is the
printed number's defect, not a missing composition.

---

## 3 · Every reading, both footings, both kernels

Full captures `qw8_asym.out` §D, `QW8_EFE_ASYMPTOTE_results.json`. Rejected readings are printed so
that no reader has to guess which were tried.

**K-AQUAL** (`mu = x/(1+x)`, `nu = 0.5+sqrt(0.25+1/y)`; the kernel of the entries V3 validates):

| reading | canonical | alt |
|---|---|---|
| `x_e = g_ext/a0`, `g_ext = 1.9 a0_can = 1.7784617168e-10` | 1.900000 | 1.572185 |
| `nu_e` / `L0` | 1.526315789 / 0.344827586 | 1.636057291 / 0.388774461 |
| `B_par` / `B_perp` | 1.526315789 / 1.316167287 | 1.636057291 / 1.388297837 |
| **W1** | **1.177377080** | **1.212800198** |
| W2 | 1.177080372 | 1.212423372 |
| W3 | 1.174779952 | 1.209511542 |
| `w_eff` of W3 | 0.304264 | 0.301181 |
| the record's recipe `GL-3 as printed` | 1.177378369 | 1.212801674 |
| *rejected:* `w = 1/2` | 1.192158 | 1.229706 (**outside** both) |
| *rejected:* node value `cos^2 39.23 = 0.600` used as a weight | 1.200940 | 1.239739 (**outside** both) |
| *rejected:* exact `A^{-1}` eigenvalues + quadratic form | 1.181466 (**6.6e-5 above the top**) | 1.217945 |
| *excluded:* exact dielectric shape, unscaled | 1.265095 | 1.313010 |
| *excluded endpoints:* `A^{-1}`-parallel / dielectric-parallel | 1.134953 / 1.770018 | 1.178058 / 1.928033 |

**K-ROUTEA** (`nu = 1/(1-e^-sqrt(y))`; the DR4 pipeline's in-force kernel, the one the Amendment-10
band was computed in; `y_extN` from the record's own closure inversion):

| reading | canonical | alt |
|---|---|---|
| `y_extN` / `nu_e` / `L0` | 1.289693 / 1.473219339 / 0.367437028 | 0.991277 / 1.586020079 / 0.411889540 |
| `B_par` / `B_perp` | 1.473219 / 1.259835 | 1.586020 / 1.334776 |
| **W1** | **1.153674** | **1.191018** |
| W2 / W3 | 1.153349 / 1.150834 | 1.190609 / 1.187455 |
| against its band | below the floor by `0.007726` | below the floor by `0.000682` |

The K-ROUTEA canonical W1 equals the record's own line A4 (`sqrt[(par+2perp)/3]`, an `[info]` line,
not a check) recomputed: **1.153674**. The alt value here (1.191018) differs from the record's own
`1.13e-10`-rounded evaluation (1.190798) by `2.2e-4` because this lane uses the wave footings
(`DEPARTURES D4`).

---

## 4 · Controls — 6 of 6 pass; twins — 4 of 4 bite

(`grep "\[ok\]" qw8_asym.out` returns 8 lines: the six ids of `FROZEN_CRITERIA.md` §6, with K2 and
K3 each split into two sub-checks — the GL-3 rule and the dielectric closed form.)

| id | control | number | verdict |
|---|---|---|---|
| K1 | symbolic: `e_psi^T (c I + d ee) e_psi = c + d cos^2 psi` (so the interpolation is quadratic, not assumed) | residual `0` | **PASS** |
| K2 | `(1/2) INT_{-1}^{1} mu^2 dmu = 1/3`; and the record's GL-3 rule with the exact node `cos^2 = 3/5` = `1/3` | residual `0` / `0` | **PASS** |
| K3 | both shapes (W1 quadratic, W3 dielectric) pass through both entries | 4 literal zeros | **PASS** |
| K4 | implementation check on the record's own numbers (K-ROUTEA): `sqrt(nu(y_extN))` = `1.2139` / `1.2592` (Amdt 9) and `sqrt[(dx/dy+2 nu)/3]` = `1.1582` (superseded MI, its check A3) | `1.213762` / `1.259373`; `1.158130`; max `|d| 1.7e-4` | **PASS** |
| K5 | the V3 anchor from `QW7D_EFE_BINARY_results.json` (read-only): my entries equal the committed `b_par_pred`/`b_perp_pred`; the committed solver errors are the printed `0.62/0.46 %` and `0.80/0.49 %`; and the two "exact" endpoint readings are excluded against the same solver | `|d| = 0`; exclusions `35.3 % / 13.2 %` (canonical), `40.0 % / 14.5 %` (alt) vs a 2 % bar | **PASS** |
| K6 | Monte Carlo over `2e6` isotropically drawn pair axes (seed 20261212): `<cos^2 psi>`, `<B>`, `<gamma>` vs the closed forms | `<cos^2> = 0.333116 +- 2.11e-4` (z `-1.03`); `<B>` and `<gamma>` z `-1.03` both footings | **PASS** |

| twin | assertion | what the run prints | verdict |
|---|---|---|---|
| T1 | the composite **is** the printed `1.174696 / 1.209105` (`|d| <= 1e-6`) | `|d| = 2.681e-3 / 3.695e-3` | **BITES** (exit 1) |
| T2 | the weight **is** `cos^2(39.23 deg) = 0.600` | `0.600026` is a node value; the weight is `1/3`, and as a weight it would give `1.200940` (out of band) | **BITES** (exit 1) |
| T3 | **BAND-DEAD** — the composite is outside the band on both footings | W1 is inside on both | **BITES** (exit 1) |
| T4 | the composite is **kernel-independent** | the kernels differ by `+0.023703` canonical (band width `0.0200`) and `+0.021782` alt | **BITES** (exit 1) |

---

## 5 · What the word does and does not say

**Does say.** With an angular weight taken from the record's own geometry — the pair axis against the
field direction, `w = <cos^2 psi> = 1/3`, the record's own in-force orientation average — the
deep-separation composite from the record's own tensor entries `(B_par, B_perp) = (nu_e,
nu_e/sqrt(1+L0))` is `gamma_v = 1.177377` canonical and `1.212800` alt: **inside Arm A's band on
both footings**, and this is stable across the two derived shapes and the two averaging orders
(`1.1745-1.1774` canonical, `1.2092-1.2128` alt, all four readings inside). **No free parameter is
used and nothing is fitted to the band**; the fitted weight that S13c inferred (`0.535-0.546`) is not
needed and is not geometric.

**Does not say** that the band claim is kernel-independent. The band is an Amendment-10
**pipeline-grade** object computed in **K-ROUTEA**; the entries the word uses live in **K-AQUAL**.
The same formula and the same derived weight in K-ROUTEA gives `1.153674 / 1.191018`, i.e.
`0.007726` below the canonical floor and `0.000682` below the alt floor — and the kernel spread
(`0.023703` canonical) is **larger than the canonical band width** (`0.0200`). So: *the band claim is
confirmed at the tensor the record's V3 validates and is **not** confirmed at the kernel the band was
built in.* A decision that rests on the band must carry this fork; `DEPARTURES D2` states it with
the numbers.

**Does not change any gate word.** G2 is graded by the pipeline's bins `chi^2` and pooled `S4/EXT`,
neither of which this lane touches. The band here is Arm A's `gamma_v` interval, read as the
record's own QW7D §5 and S13b/S13c read it.

**Does not say** the `QW7D` printed `1.174696 / 1.209105` is right: it is `2.7e-3 / 3.7e-3` from its
own stated recipe and from W1, and `8.4e-5 / 4.1e-4` from W3. **S13c's FAIL stands against the
printed number**; this lane's contribution to S13c is that the *tensor composition* is not the
defect — the printed arithmetic is — and that the derived weight places the composite in band.

**Scope of the numbers themselves.** `B_par`, `B_perp` are the EFE-saturated linear-response entries,
V3-validated at `0.46-0.80 %`; the composite inherits that and the exactness of `L0 = 1/(1+x_e)`
(K5; `L0` recomputed numerically as `dln(mu)/dln(x)` agrees to `1e-9`). The band edges carry their own
grade rms (`+-0.0175` floor, `+-0.0150` top), so the canonical membership (margin `0.0040` to the
top) is a statement about the **frozen interval**, not a sharp measurement.

---

## 6 · Remaining open steps, named

1. **Kernel attribution** — which kernel owns the wide-binary deep asymptote (K-AQUAL, the record's
   exact static field, or K-ROUTEA, the DR4 pipeline's in-force fitting function). The band's
   membership flips on it (`0.0237` canonical vs a `0.0200` band width). Named step: a
   pipeline-grade full solve (PART D/E grade) in **K-AQUAL**, so that the analytic composite and the
   band are the same object; `aqual_efe_full_solve_2026.py` PART D/E exists only for K-ROUTEA.
2. **The printed-number erratum** — the record should stop quoting `1.174696 / 1.209105` (not the
   output of its own recipe); the reproducible numbers are `1.177377 / 1.212800` (W1, `w = 1/3`) or
   `1.174780 / 1.209512` (W3, dielectric). Note only; the record is read-only here.
3. **The finite-separation curve** — unchanged by this lane: `QW7D`'s V4 still fails at 17 % and the
   1-30 kAU `R(s)` carries an unquantified error; only the deep asymptote is settled here.
4. **Mass ratio / `q = 0.5`** — not computed. The entries are mass-independent at saturation by
   construction, but the band's own pipeline carries mass draws; a `q = 0.5` line would test that.
5. **The `w = 1/2` and node-value readings** are rejected on principle (a 2-D in-plane average and a
   quadrature node are not the isotropic 3-D geometry), not by a data comparison; they are printed
   with their numbers (`1.192158 / 1.229706` and `1.200940 / 1.239739`, both outside).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
