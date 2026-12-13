# QW4_LENSING_HALF — REPORT

Lane: `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/`. Criteria: `FROZEN_CRITERIA.md`, commit
`ffa1ba7e3b`, committed alone before any script, number or `.out` existed. Run of record:
`qw4_lensing_sym.py` → `qw4_lensing_sym.out`; `qw4_lensing_num.py` → `qw4_lensing_num.out`;
`qw4_lensing_MUTATE.py` → `qw4_lensing_MUTATE.out`; `qw4_lensing_merge.py` →
`QW4_LENSING_HALF_results.json`. Record inputs pinned in `SOURCES.md`; departures in `DEPARTURES.md`. Reconciliation: the 16 result
files landed inside a sibling's commit `b81e486ac3` (content verified identical to the worktree; see D11);
the criteria landed alone in `ffa1ba7e3b`.
Information only: this lane adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED;
footings never pooled; no network; every number below is printed by the committed scripts.

## Words

- **DERIVED (scope)** — the ray equation, the lensing potential, the `Phi' + Lambda r/4` identification,
  the convergence `kappa` and the excess surface density `DeltaSigma`, on H1–H8, first order in `eps`,
  thin lens, straight rays, spherical, `c = 0` (SLP1's first-order scope cited, not re-proved).
- **CANCELLATION PROVED** — in the contrast lens minus same-`Lambda` background, the `Lambda` piece of
  `psi'`, of `psi`, of `kappa` and of `Sigma` cancels identically; the contrast reduces to the standard
  ESD of the excess. Exact symbolic zeros (K1a, C_psi_exc, C_kappa_exc); the `kappa` control at 1.4e-17
  and 6.9e-18 against a threshold of 2.3e-14 and 3.4e-14; the ESD contrast at 1.5e-14 and 1.5e-14
  against 1e-12; the record's `Lambda -> 0` limit recovered (K4). **Scope of this word, stated against
  itself:** one frozen K4 sub-check — the *literal raw* KA2 form — FAILS at 2.142897e-02 (u = 30); the
  record's own `as_frozen_pass` for that same form is False and its own pass condition is the
  after-next-term form, which PASSES at 2.083153e-04. If the parent reads the frozen K4 literally as
  the raw form, this word downgrades to **DERIVED (scope)** with K4 partially failing. Nothing about the
  cancellation itself depends on that sub-check.
- **STATEMENT FALSE** — (i) "the `Phi' + Lambda r/4` term alone is lens mass"; (ii) "`Phi'` alone, with
  the slip constant `c` unfitted, determines the lensing mass". Both are planted misreadings and both
  are caught on content (M3a, M3b, M3c, M4).
- **OPEN (step)** — the common weak ordering and the law's `O(eps^2)` term (K9 prints the size of what
  does not cancel); non-spherical lenses; the finite-aperture areal-radius conversion at `O(eps)`; the
  exact static `Lambda` background beyond first order; the phantom at first order (the record's weak
  order puts the law's term at `O(eps^2)`, so the first-order contrast is baryon-only).
- **NOT EVALUATED** — anything S12d asks beyond the static spherical, first-order, thin-lens sector.

## 1. The frozen question and the one-line answer

`RADIAL.md` §5 asks: the derivative of the half-sum is `Phi' + Lambda r/4` at this order; derive the
background subtraction and ray geometry *with the same Lambda* before assessing the excess surface
density; a shared `Lambda` background can cancel in a contrast; never interpret the term alone as lens
mass. `SLP1`'s VERDICT names this exact check as not done.

Answer: on the SRA1/TPS1 chart the half-sum `psi = (Phi+Psi)/2` *is* the lensing potential, and its
radial derivative is `Phi' + Lambda r/4` (H3 with `c = 0`). In the contrast lens minus a background at
the **same** `Lambda`, the whole slip `Psi - Phi = Lambda r^2/4` is common and cancels; the contrast
derivative is `delta Phi'` alone, the contrast convergence is `4 pi G D_eff Sigma_exc / c^2`, and the
contrast ESD is the ordinary `Sigma_bar - Sigma` of the excess. The `Lambda r/4` term is not lens mass:
it is the background's, it produces a uniform `Sigma` (hence exactly zero ESD/shear), and its absolute
`kappa` is not even well defined (it scales with the line-of-sight length and is chart/extrapolation
dependent, while the exact de Sitter background has zero Ricci focusing).

## 2. Setting and the ray geometry (DERIVED, scope)

Hypotheses H1–H9 as frozen (`FROZEN_CRITERIA.md` §2). H1: `ds^2 = -N^2 dt^2 + B^2 (dr^2 + r^2 dOmega^2)`,
areal radius `rB`; H2: `N = 1 + eps Phi`, `B = 1 - eps Psi`, `Lambda -> eps Lambda`, first order only;
H3: `Psi' - Phi' = Lambda r/2 + c/r^2` (TPS1 `slip_value`), `c = 0` on both sides (SLP1
`radial_fixes_c`, first order, its four open steps cited); H4: the same-`Lambda` background is the
record's own `Phi_bg = -Lambda r^2/6`, `Psi_bg = +Lambda r^2/12`.

**Slip and half-sum.** With `Psi = Phi + sigma Lambda r^2 - c/r` (so `sigma = 1/4` is H3),

    psi = (Phi+Psi)/2 = Phi + sigma Lambda r^2/2 - c/(2r),
    psi' = Phi' + sigma Lambda r + c/(2r^2) = Phi' + Lambda r/4   at sigma = 1/4, c = 0.

K1a proves this with `sigma` and `c` symbolic (residual exactly 0), so the identification does not
depend on the value of the slip coefficient: `psi'` always carries `sigma Lambda r`, and the contrast
result below holds for every `sigma`.

**Null condition and deflection.** In H1's chart the spatial metric is a single conformal factor,
`g_ij = B^2 delta_ij`. A null curve has `dt = (B/N)|dx|`, so the effective refractive index is
`n = B/N = 1 - (Phi+Psi) = 1 - 2 psi` at first order. Fermat gives the physical deflection

    alpha_hat = Int grad_perp (n - 1) dl = -2 Int grad_perp psi dl                  (1)

and the point-mass check fixes the sign and the coefficient: `psi = -GM/r` gives
`Int grad_perp psi dz = 2GM/R` (verified symbolically), hence `alpha_hat = -4GM/R` toward the mass, in
agreement with the standard `4GM/(c^2 R)` once the SI potential is restored. The reduced deflection of
the lens equation `beta = theta - alpha` is `alpha = (2 D_eff/c^2) Int grad_perp psi dl`.

**Convergence.** With `psi_lens = (2 D_eff/c^2) Int psi dl` and `kappa = (1/2) lap_theta psi_lens`,

    kappa(R) = (D_eff/c^2) Int lap_perp psi dz,      lap_perp = lap - d^2/dz^2.               (2)

For a **localized** potential the `d^2/dz^2` piece integrates to the boundary value `[d psi/dz]`, which
vanishes, and with `lap psi = 4 pi G rho / c^2` (the record's `K = 4 pi G`), (2) becomes

    kappa = 4 pi G D_eff Sigma / c^2 = Sigma / Sigma_crit,    Sigma_crit = c^2/(4 pi G D_eff).  (3)

Equations (1)–(3) are the whole ray geometry. They were checked against three known answers before any
`Lambda` was inserted (H5–H7, numeric, thresholds from the freeze):

| check | known answer | measured (worst) | threshold | verdict |
|---|---|---|---|---|
| K2a point-mass reduced deflection | `alpha_red = 4 G M (D_ls/D_s)/(c^2 R)`, record geometry, `D_ls/D_s = 0.636634` | 1.04e-13 | <= 1e-10 | PASS |
| K2b Plummer `kappa` from `lap_perp psi` | `4 pi G D Sigma/c^2` at `R/s = 0.5,1,2,5` | 3.38e-10 | <= 1e-9 | PASS |
| K2c Plummer ESD | `M R^2/(pi (R^2+s^2)^2)` | 1.16e-13 | <= 1e-10 | PASS |
| K2d shear identity | `gamma_t = DeltaSigma/Sigma_crit = Sigma_bar/Sigma_crit - kappa` | 3.14e-12 | <= 1e-10 | PASS |

**Excess surface density (H7).** `Sigma(R) = Int (rho_lens - rho_bg) dl`,
`Sigma_bar(<R) = M_2D(<R)/(pi R^2)`, `DeltaSigma = Sigma_bar - Sigma`; `4 G DeltaSigma` is the record's
lensing acceleration (SRH1R's `DCONV`). The observable is `DeltaSigma` (the shear); `kappa` is the
auxiliary. A uniform `Sigma` gives `Sigma_bar = Sigma` and therefore `DeltaSigma = 0` **identically**
(S_uniform_ESD_zero, symbolic exact) — this is the fact that protects the ESD from the `Lambda` column.

## 3. The `Phi' + Lambda r/4` combination and the two `Lambda` constants

`psi' = Phi' + Lambda r/4` is (K1a) exact. Two different `Lambda` constants appear and must not be
interchanged (K1d, exact): the 3-D Laplacian of the slip piece is `lap(Lambda r^2/8) = 3 Lambda/4`,
but the 2-D one that the convergence uses is `lap_perp(Lambda r^2/8) = Lambda/2`. The `kappa` route uses
the second. `Lambda_nd r^2` itself is `O(eps)` in the record's counting: at `r_M(1e11)`,
`Lambda_nd r_M^2 = 7.732e-12` (canonical) and `9.344e-12` (alt); at 100 kpc `5.19e-10` and `7.58e-10`
(`Lambda_nd = Lambda_t/c^2`, printed per footing in `qw4_lensing_num.out`).

## 4. The same-`Lambda` background subtraction (CANCELLATION PROVED)

**The background is a solution, not an ansatz.** `Phi_bg = -Lambda r^2/6`, `Psi_bg = +Lambda r^2/12`
satisfy both record first-order equations exactly (K1b: `E1 = 2r(Psi'-Phi') - Lambda r^2 = 0` and the
`N`-equation residual `0`, symbolic). More than that (K1c): the **exact** isotropic de Sitter solution of
H1's chart, `N = (1 - Lambda r^2/12)/(1 + Lambda r^2/12)`, `B = 1/(1 + Lambda r^2/12)`, solves the
record's exact `Lambda`-only Euler–Lagrange equations — `|EB|, |EN|` at most 1.80e-16 relative to
`r^2 Lambda/K` at `r/Lambda^{-1/2} in {0.3, 1, 2, 5}` (threshold 1e-12) — and its `eps`-expansion is
exactly the pair above. Its Ricci tensor is `R_mu_nu = (R/4) g_mu_nu` with `R = 4 Lambda` (C_dS, exact),
so for a null `k`, `R_mu_nu k^mu k^nu = 0`: the exact background has **zero Ricci focusing**.

**The subtraction.** For any lens solution with the same `Lambda`, the same `c = 0`, the same chart and
the same distances, define `f_exc = f_lens - f_bg`. Then, exactly:

    psi_exc = psi_lens - psi_bg = (Phi_l - Phi_bg) + sigma Lambda r^2/2 - sigma Lambda r^2/2 = delta Phi,   (4)
    psi_exc' = delta Phi',                                                                                    (5)
    kappa_exc = (D_eff/c^2) Int lap_perp delta Phi dz = 4 pi G D_eff Sigma_exc/c^2,                          (6)
    DeltaSigma_exc = Sigma_bar,exc - Sigma_exc,      and the Lambda column gives zero.                        (7)

(4) and (5) are exact symbolic zeros for general `sigma` and `c` (C_psi_exc, C_kappa_exc). (6) uses the
fact that `delta Phi` is localized, so the boundary term vanishes; the identity was also checked
numerically with independent closures for the combined and the split background (K3).

**The size of what is being subtracted** (canonical footing, H8/H9, `z_l = 0.3`, `z_s = 1.0`,
`D_l = 1.2375`, `D_s = 3.4057`, `D_ls = 2.1682`, `D_eff = 0.7878`, `L = chi(z_s) = 3.4057 Gpc`):

- `kappa_bg = -D_eff Lambda_nd L/6 = -2.3215000734e-02` (analytic) vs `-2.3215000734e-02`
  (quadrature, rel. 2.2e-14); alt footing `-3.3905328634e-02`.
- the split: `Phi_bg` alone gives `-4.6430e-02`, the slip piece `Lambda r^2/8` gives `+6.9645e-02`,
  sum `-2.3215e-02`;
- `kappa_bg` at `2L` is exactly `2.0000000000` times its value at `L`: the absolute `Lambda`-only
  convergence is **line-of-sight-length dependent**, hence not a lens;
- the `Lambda` column is **not small**: `Sigma_uniform = rho_Lambda L = 0.6140056 kg/m^2`
  (`2.94e8 Msun/kpc^2`), against the lens's own `Sigma(100 kpc) = 0.0428 kg/m^2` (`2.05e7 Msun/kpc^2`),
  a factor ~14. It is removed *only* because it is identically the same on both sides — the same-`Lambda`
  requirement is therefore substantive, not cosmetic;
- and yet `DeltaSigma` of that column is exactly `0`, so the ESD route is protected even if the
  subtraction is forgotten (K3_ESD_uniform: measured 0 against 4.28e-14).

**What cancels, and what does not** (the frozen list, printed by `qw4_lensing_sym.py`):

| cancels identically in the contrast | why |
|---|---|
| the slip `Psi - Phi = Lambda r^2/4` | same `Lambda`, same `c` on both sides: `delta(Psi-Phi) = 0` |
| `psi`'s `Lambda r^2/8` and `psi'`'s `Lambda r/4` | (4), (5): the contrast derivative is `delta Phi'` |
| the `kappa` offset `-Lambda L/6` | cancels against its own background value; the exact de Sitter has 0 Ricci focusing |
| the uniform `Sigma = rho_Lambda L` | `DeltaSigma = 0` for any `R`-independent `Sigma` (exact) |
| the `c/r^2` slip piece | provided the **same** `c` is used on both sides (M4 control) |

| does not cancel | measured size |
|---|---|
| `c/r^2` with `c` unfitted or mismatched | a point lensing mass `(c_l - c_b)/(2G)`; 1 m gives 7.49e9 kg (M4) |
| the `O(eps^2)` backreaction of `Lambda` on the lens's own phantom | truncates it at `r_Lambda = (3GM/Lambda_t)^(1/3) = 0.652 Mpc` (canonical); `4G DeltaSigma` reduced by 0.0049% at 30 kpc, 0.181% at 100 kpc, 5.01% at 300 kpc (K9) |
| a mismatched `Lambda` (one side only) | `kappa_exc = -Lambda_nd D_eff L/3 = -4.643e-02` (canonical), caught (M1b) |
| the areal-radius conversion `R_areal = rB` at finite aperture | `O(eps)`, common-mode; must be applied identically (OPEN, not computed) |

## 5. The three planted controls, with measured values and thresholds stated separately

**Control (1), a `Lambda`-only universe must give zero contrast lensing (K3).** Both footings.

| quantity (H1–H8, same `Lambda` both sides) | measured | threshold | verdict |
|---|---|---|---|
| `kappa_exc` = `kappa(lens, M_b=0)` − `kappa(bg)`, canonical | 1.387779e-17 | <= 2.321500e-14 | PASS |
| `kappa_exc`, alt | 6.938894e-18 | <= 3.390533e-14 | PASS |
| `DeltaSigma` of the uniform column, canonical | 0.0 | <= 4.28e-14 | PASS |
| `DeltaSigma` of the uniform column, alt | 0.0 | <= 4.28e-14 | PASS |
| `DeltaSigma` contrast `(Lambda + Plummer) − (Lambda)` vs `(Plummer, Lambda=0)`, canonical | 1.465494e-14 | <= 1e-12 | PASS |
| the same, alt | 1.465494e-14 | <= 1e-12 | PASS |
| `kappa_bg` ratio at `2L` vs `L` | 2.0000000000 | `|ratio-2|` <= 1e-12 | PASS |

The `kappa` control is run with *independent* closures (the combined `-Lambda r^2/24` against the two
pieces `-Lambda r^2/6` and `+Lambda r^2/8`), so a nonzero residual would have been an implementation
error; it is 1.4e-17, i.e. the algebraic identity `-1/6 + 1/8 = -1/24` through two quadratures.

**Control (2), the term alone must not be interpretable as lens mass (K7/M3).** The ice is thin in
numbers and thick in structure:

| planted reading | measured | criterion | verdict |
|---|---|---|---|
| "`Lambda r/4` is a lens acceleration": `M_spur = Lambda_t R^3/(4G)` | 2.7114e+08 Msun at 100 kpc; **2.7114e+11 Msun at 1 Mpc**, with no lens | `M_spur(M_b=0) = 0` and `dM/dM_b != 0`: measured 5.39e38 kg and 0 | STATEMENT FALSE (M3a) |
| "the `kappa_Lambda` offset is a lens surface density": `Sigma_spur = -Lambda_nd L/(24 pi G)` | -1.1386e-18 kg/m^2, uniform; its `DeltaSigma = 0` | a lens mass must produce nonzero shear: `|DeltaSigma/Sigma| > 1e-12`: measured 0 | STATEMENT FALSE (M3b) |
| "`Phi'` alone (slip dropped) is the lensing gradient": `kappa` shift | -6.9645e-02 canonical, -1.0172e-01 alt (predicted `-Lambda_nd D_eff L/2`, ratio 1.000000000000) | `|shift|` <= 1e-12 `|kappa_bg|`: 2.3e-14 | STATEMENT FALSE (M3c) |
| unfitted `c`: `c_lens - c_bg = 1 m` | a lensing mass 7.4918e+09 kg appears (predicted `(c_l-c_b)/2G`, ratio 1.000000000000) | lensing mass independent of `c`: threshold 0 | STATEMENT FALSE (M4) |

The last line is worth stating against interest: the `c` mass is `3.77e-32` of a `1e11 Msun` lens, so it
is not a practical bias for the record's numbers; what fails is *determinacy*, not size, and SLP1's
`c = 0` (first order, scoped) is what restores it. Likewise `M_spur` is only 2.7e8 Msun at 100 kpc, but
it is independent of the lens and grows as `R^3`, reaching `2.7e11 Msun` at 1 Mpc with no lens present —
at which point it exceeds the lens's own mass. And the unsubtracted `kappa_bg` is 2.39 (canonical) to
3.18 (alt) times the lens's own `kappa(100 kpc)`: anyone reading `Phi' + Lambda r/4` as the lens's
lensing gradient would over-produce the lens by those factors.

**Control (3), the record's weak-lensing limit at `Lambda -> 0` (K4).** Both footings.

| check | measured | threshold | verdict |
|---|---|---|---|
| `Lambda = 0` => `psi = Phi` (slip 0, `c = 0`) | exact | exactly 0 | PASS (K1a at `Lambda = 0`) |
| SRH1R KA1, point mass `DeltaSigma = M/(pi R^2)` at 30/100/300 kpc | 0.0 | <= 1e-6 | PASS |
| SRH1R KA2, **raw** `4G DeltaSigma R/sqrt(GM_b a0) - 1`, `u in {30,100,300,1000}` | 2.142897e-02 | <= 1e-3 | **FAIL** |
| SRH1R KA2, its own `rec()` form `- 1 - (2/pi)/u`, same `u` | 2.083153e-04 | <= 1e-3 | PASS |
| SRH1R KA3, far field `DeltaSigma pi R^2/M_tot` beyond the edge | 0.0 (canonical), 1.11e-16 (alt) | <= 1e-6 | PASS |

The raw KA2 FAIL is the honest one and it is the record's own: SRH1R's code prints
`as_frozen_pass=bool(max(...) < 1e-3)` beside the after-next-term condition, and its own amendment A1
records `1 + (2/pi)/u`. My numbers reproduce that amendment to `O(u^-2)` (the residual falls
2.08e-4 → 1.87e-5 → 2.08e-6 → 1.87e-7 as `u` runs 30 → 1000), so the FAIL is a documentation/tolerance
artifact of the frozen form, not a physics failure of the `Lambda -> 0` limit.

The record's `Lambda = 0` numbers themselves (law halo `M(<r) = M_b (sqrt(1/4+(r/r_M)^2) - 1/2)` plus
the central point baryon; `4 G DeltaSigma` in m/s^2, `DeltaSigma` in Msun/kpc^2), footings separate:

| footing | 30 kpc | 100 kpc | 300 kpc |
|---|---|---|---|
| canonical | 4GDeltaSigma = 8.680050e-11 ; DeltaSigma = 1.55649834e+08 | 1.234298e-11 ; 2.21333194e+07 | 3.907653e-12 ; 7.00716698e+06 |
| alt | 5.278582e-11 ; 9.46550252e+07 | 1.347472e-11 ; 2.41627361e+07 | 4.285750e-12 ; 7.68516524e+06 |

These are the record's `Lambda -> 0` weak-lensing values for this halo; the `Lambda` piece adds nothing
to them (it is removed in `DeltaSigma` identically and in `kappa` by the same-`Lambda` subtraction).
The record's ESD consumers sit on this same machinery: SRH1R's `DeltaSigma = mean Sigma inside R minus
Sigma at R` (its frozen KA1/KA2/KA3, reproduced above) and SLX1's projected `f_DM` numbers (25.2% /
28.0% Chabrier, 17.7% / 20.0% Salpeter) are ESD-based and therefore `Lambda`-insensitive at the order of
this lane; this lane adds no correction to them.

## 6. MUTATE: 12 twins, all caught; 4 controls, all pass

Gated totals over the whole run: **29 checks, 27 PASS, 2 FAIL** (the two literal-raw KA2 forms, D1);
**12/12 twins caught**; **4/4 controls pass**.

| twin | mutation | predicted | measured | criterion that fails |
|---|---|---|---|---|
| M1b (canonical / alt) | lens `+Lambda`, background `-Lambda` | `-Lambda_nd D_eff L/3` = -4.643001e-02 / -6.781066e-02 | -4.643001e-02 / -6.781066e-02 (ratio 1.000000000000) | `|kappa_exc| <= 1e-12|kappa_bg|` (2.3e-14 / 3.4e-14) |
| M2 (both) | background term dropped | `kappa_exc = kappa_bg` | -2.321500e-02 / -3.390533e-02 (measured/threshold 1.0e12) | the `Lambda`-only control |
| M3a (both) | `Lambda r/4` as acceleration | — | 5.39e38 / 7.88e38 kg at 100 kpc, slope `dM/dM_b = 0` | `M(M_b=0)=0`, `M ∝ M_b` |
| M3b (both) | `kappa_Lambda` as surface density | uniform `Sigma` | `DeltaSigma = 0`, ratio 0 | a lens must shear |
| M3c (both) | `psi = Phi`, slip dropped | `-Lambda_nd D_eff L/2` | -6.9645e-02 / -1.0172e-01 (ratio 1.000000000000) | `kappa` map independent of `sigma` |
| M4 (both) | `c_l != c_b` by 1 m | `(c_l-c_b)/(2G)` = 7.4918e+09 kg | 7.4918e+09 kg (ratio 1.000000000000) | lensing mass independent of `c` |

Controls that pass: **M1a** global `Lambda -> -Lambda` on both sides — `kappa_exc` changes by
1.2e-15 / 4.1e-16 of `|kappa_bg|`, the ESD contrast is invariant to 0.0e+00, and the `Lambda`-odd slope
`d psi'/d Lambda` flips from `+0.250000 r` to `-0.250000 r` exactly (the frozen "stated way": every
`Lambda`-odd piece flips, the contrast does not); **M4 matched** `c_l = c_b = 1 m` — shift 0.0.
`M2` is also a finding, not only a twin: the ESD route is **blind** to a uniform term (it stays 0), so
the background subtraction is *required* for `kappa` and *automatic* for the ESD.

## 7. The two faces of the same statement

- **`kappa` route** (needs the subtraction): the `Lambda`-only convergence is
  `-Lambda_nd D_eff L/6` = -2.3e-2 (canonical) / -3.4e-2 (alt), it scales with `L`, and it is 2.4–3.2
  times the lens's own `kappa(100 kpc)`; only the same-`Lambda` contrast is a lensing quantity.
- **ESD/shear route** (the observable): any `R`-independent `Sigma` contributes exactly zero to
  `DeltaSigma`; the `Lambda` column (0.614 kg/m^2, ~14 times the lens's column) drops out identically,
  with or without an explicit subtraction. The record's ESD numbers are therefore safe; a `kappa`-based
  reading of `Phi' + Lambda r/4` is not.

## 8. Remaining open steps (named for the next wave)

1. **Common weak ordering.** The law's flux is `O(eps^2)` in RADIAL.md's counting (a0 fixed) but `O(eps)`
   in TPS1's `a0 -> eps a` lead scaling; the `Lambda`-only background solves the first-order `N`
   equation in the first scheme (K1b) and fails it by `4 Lambda_nd r/(9 a0_nd)` in the second — 7.179e-05
   at 100 kpc, 7.179e-04 at 1 Mpc (canonical; alt 8.676e-05, 8.676e-04). The slip equation is identical
   in both, so the cancellation is unaffected; a consistent common ordering is not established here.
2. **The phantom at first order.** At the record's first order the contrast is baryon-only; the law's
   `O(eps^2)` term is where the phantom and K9's `Lambda` truncation live. Connecting the first-order
   lensing map to the full non-linear ESD consumers is cited, not derived.
3. **Non-spherical lenses, finite apertures, areal-radius conversion.** `R_areal = rB` differs from `r`
   at `O(eps)`; the `Lambda` part is common-mode and cancels, but the conversion must be applied
   identically and is not computed here.
4. **The exact static `Lambda` background beyond first order**, and its relation to the cosmological
   background the record actually uses (H4 is the first-order de Sitter patch of this chart).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
