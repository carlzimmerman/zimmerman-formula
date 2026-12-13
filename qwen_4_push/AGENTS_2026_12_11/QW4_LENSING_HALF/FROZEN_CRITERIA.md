# QW4_LENSING_HALF — FROZEN CRITERIA

Lane folder: `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/` (the only place this lane writes).
Shared brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`. Record inputs pinned in `SOURCES.md`.
Information only: this lane adopts nothing, changes no gate word, edits no record file.
kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled.

Committed ALONE, before any script, number, `.out`, results file or `MUTATE` record exists in the lane folder.

## 1. The frozen question

`astra_63_push/RADIAL.md` §5 (commit `24b957ae51`): *"The derivative of the half-sum is Phi' + Lambda r/4 at
this order. Derive the background subtraction and ray geometry with the same Lambda before assessing the
excess surface density. A shared Lambda background can cancel in a contrast. Never interpret this term alone as
lens mass."* `astra_63_push/CLOSURE.md` §3 (S12d, commit `6d19b7f2a9`) lists the same item. `SLP1`'s VERDICT
(`5e1eaeef71`) states the gap explicitly: *"The lensing check (half-sum derivative Phi' + Lam r/4, background
subtraction) is not done."*

Frozen: for the record's static spherical configuration (the SRA1/TPS1 chart, weak order
`N = 1 + Phi`, `B = 1 - Psi`, areal radius `R = r B`), derive

1. the ray equation and the deflection of a source–background pair;
2. the lensing potential and the convergence, in terms of the half-sum `(Phi+Psi)/2`;
3. the `Phi' + Lambda r/4` combination, and the exact sense in which it is the half-sum's derivative;
4. the `Lambda` background subtraction at the SAME `Lambda`, with the background named as a solution of the
   same first-order equations (not an ansatz, not a different `Lambda`, not zero `Lambda`);
5. the excess surface density `DeltaSigma` of the contrast, with the same-`Lambda` subtraction applied on both
   sides, and the convergence of the contrast;
6. an explicit, itemised statement of what cancels and what does not.

Then run the three planted controls (K3, K4, K7) and the four MUTATE twins (K5, K6, K7, K8).

## 2. Hypotheses (printed with every number; nothing enters the record without a rerunnable script)

- **H1 chart.** `ds^2 = -N^2 dt^2 + B^2 (dr^2 + r^2 dOmega^2)`, `r > 0` off the axis, `N, B` smooth and
  positive: SRA1/TPS1's isotropic static chart (`SRA1_Defs.lean` lines 40–91). Areal radius `R_areal = r B`.
  The chart has a single spatial conformal factor, so `g_ij = B^2 delta_ij` and the ray geometry is the
  conformal-Newtonian one with the pair `(Phi, Psi)`.
- **H2 weak order.** `N = 1 + eps Phi`, `B = 1 - eps Psi`, `Lambda -> eps Lambda`; `Phi, Psi, r Phi', r Psi'`
  and `Lambda r^2` are `O(eps)`; first order in `eps` only (SLP1's `weak` class, `5e1eaeef71`). `a0` and `mu`
  are NOT scaled; the law's non-linear term is `O(eps^2)` in the density and does not enter the first-order
  contrast (K9 states the consequence, and the non-cancelling correction it leaves).
- **H3 slip.** `Psi' - Phi' = Lambda r/2 + c/r^2` (TPS1 `slip_value`, commit `1165c5e576`, a Lean theorem on
  the record's leading density). `c = 0` on both lens and background: SLP1's radial equation
  (`radial_fixes_c`, first order, scope; its four named open steps are cited, not claimed). Integration gives
  `Psi = Phi + Lambda r^2 / 4` (an additive constant in `Psi - Phi` is a constant in `Phi`, i.e. a clock
  rescaling, and enters no derivative). The `c`-free family is carried in K8 as the *unfitted* case.
- **H4 the same-`Lambda` background.** The record's own first-order `Lambda`-only solution
  `Phi_bg = -Lambda r^2 / 6`, `Psi_bg = +Lambda r^2 / 12` — the `eps`-expansion of the exact isotropic
  de Sitter solution of H1's chart, `N = (1 - Lambda r^2/12)/(1 + Lambda r^2/12)`,
  `B = 1/(1 + Lambda r^2/12)`, which is verified in K1c to solve the record's exact `Lambda`-only
  Euler–Lagrange equations. Same `Lambda`, same `c = 0`, same chart, same distances, same `D_eff`.
  This is the ONLY admitted background.
- **H5 lensing regime.** Thin lens, small angles, straight unperturbed rays, flat sky; the lens's excess total
  density is localized (compact support, or decaying faster than `1/r^2` at large `r`) so that the
  line-of-sight integral of the *difference* converges. `D_l, D_s, D_ls` are the standard angular-diameter
  distances, identical for lens and background (same cosmology), `D_eff = D_l D_ls / D_s`.
- **H6 convergence.** `psi_lens(theta) = 2 D_eff ∫ psi dl` with `psi = (Phi+Psi)/2`;
  `alpha = grad_theta psi_lens` (the reduced deflection of the lens equation `beta = theta - alpha`);
  `kappa = (1/2) lap_theta psi_lens = D_eff ∫ lap_perp psi dl`. For a *localized* source,
  `kappa = 4 pi G D_eff Sigma = Sigma / Sigma_crit`, `Sigma_crit = c^2/(4 pi G D_eff)`.
- **H7 excess surface density.** `Sigma(R) = ∫ (rho_tot,lens - rho_tot,bg) dl`;
  `Sigma_bar(<R) = M_2D(<R)/(pi R^2) = (2/R^2) ∫_0^R R' Sigma(R') dR'`; `DeltaSigma = Sigma_bar - Sigma`;
  `gamma_t = DeltaSigma / Sigma_crit = Sigma_bar/Sigma_crit - kappa` (the shear is the observable, `kappa` the
  auxiliary). `4 G DeltaSigma` in m/s^2 is the record's lensing acceleration (SRH1R's `DCONV`, `d74922437a`).
- **H8 the record's `Lambda` and constants.** `rho_Lambda = Lambda/K` with `K = 4 pi G`, and
  `a0 = kappa c sqrt(G rho_Lambda)` with `kappa = 1/2` (standing law), hence `Lambda = 16 pi a0^2 / c^2`.
  Constants from the record: `G = 6.674e-11`, `c = 299792458`, `MSUN = 1.989e30`, `KPC = 3.0857e19`,
  `MPC = 3.0857e22` (SRH1R). **Both footings are computed and printed separately and never combined**:
  canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`. Since `Lambda ∝ a0^2`, every dimensionless
  ratio printed for the two footings is identical by construction; that equality is reported as such, not as a
  pooled number.
- **H9 hygiene.** No network. Record files read-only. No absolute repo path in any committed output. No
  fabricated number: every printed number comes from the committed script that is run for the `.out`.

## 3. Definitions frozen (reused by every check; none redefined later)

| symbol | definition |
|---|---|
| `psi` | `(Phi + Psi)/2` — the half-sum |
| `psi_deriv` | `Phi' + Lambda r/4` on H3 with `c = 0` (K1a proves it equals `psi'`) |
| `psi_lens`, `alpha`, `kappa` | H6 |
| `Sigma, Sigma_bar, DeltaSigma` | H7 |
| `f_exc` | `f_lens - f_bg` for `f` in `{Phi, Psi, psi, Sigma, kappa, DeltaSigma}`, background H4, same `Lambda`, same `c`, same chart |
| `L` | the declared line-of-sight length used in the `Lambda` diagnostics: `L = chi(z_s)` of H4's flat background with the record's `h = 0.6736`, `Omega_b h^2 = 0.02237`, `Omega_c h^2 = 0.1200` (SRH1R) at `z_l = 0.3`, `z_s = 1.0`; its absolute value is a *diagnostic convention*, not a physical lens mass (K3 states this) |
| `sigma` | the slip coefficient, `Psi - Phi = sigma Lambda r^2`; `sigma = 1/4` is H3/the record (K7c varies it symbolically) |

## 4. Checks — thresholds (this section) and measured values (REPORT.md) are stated separately

**K1 — symbolic identities (exact).** Threshold: `sympy.simplify(residual) == 0` for each; if a residual
cannot be reduced, it must be a polynomial-remainder norm `<= 1e-30`.
- K1a `psi' - (Phi' + Lambda r/4) = 0` on H3 with `c = 0`, for general `sigma` as well (so K7c is covered).
- K1b the H4 background pair satisfies both record first-order equations: `E1 = 2r(Psi'-Phi') - Lambda r^2 = 0`
  and the record's first-order N-equation residual `= 0`.
- K1c the exact isotropic de Sitter of H4 solves the record's exact `Lambda`-only Euler–Lagrange equations:
  `|EB|, |EN| <= 1e-12 * (r^2 Lambda / K)` at `r/Lambda^{-1/2} in {0.3, 1, 2, 5}` (numeric, declared `Lambda = 1/10`).
- K1d the two `Lambda` constants are distinct and must not be interchanged: 3-D `lap(Lambda r^2/8) = 3 Lambda/4`,
  2-D `lap_perp(Lambda r^2/8) = Lambda/2`. The `kappa` route uses the 2-D one. PASS iff both coefficients are
  exactly `3/4` and `1/2` symbolically.

**K2 — ray geometry against known answers (numeric).** Thresholds:
- K2a point mass, `alpha(R) = 4 G M D_eff / R`: relative error `<= 1e-10` at `R/r_M in {10, 30, 100}`,
  `D_eff = 3 Gpc` fixed for this check; and the sign is the standard one (image outside the source).
- K2b Plummer sphere `(M, s)`: `kappa` from `D_eff ∫ lap_perp(-G M/sqrt(r^2+s^2)) dl` vs
  `4 pi G D_eff Sigma_Plummer(R)`: relative error `<= 1e-9` at `R/s in {0.5, 1, 2, 5}`.
- K2c `DeltaSigma = Sigma_bar - Sigma` vs the closed-form Plummer `DeltaSigma = M R^2/(pi (R^2+s^2)^2)`:
  relative error `<= 1e-10`.
- K2d `gamma_t = DeltaSigma/Sigma_crit = Sigma_bar/Sigma_crit - kappa`: `<= 1e-10` relative.

**K3 — control C1, planted `Lambda`-only universe (must PASS; this is the task's control (1)).**
Thresholds: `|kappa_exc| <= 1e-12 * |kappa_bg|` where `kappa_bg = -Lambda L/6 != 0` (H4, printed);
`|DeltaSigma_exc| <= 1e-12 * |DeltaSigma_lens(100 kpc)|`; `gamma_t,bg = 0` exactly.
Diagnostics printed but not gated: `kappa_bg` at `L` and at `2L` (ratio `2` to `1e-12`: the absolute value is
`L`-dependent and therefore not a lens); the split `Phi_bg -> -2 Lambda L/3` plus slip `-> +Lambda L/2`
`= -Lambda L/6`; and the exact-de Sitter statement `R_mu_nu k^mu k^nu = 0` (no Ricci focusing in the exact
background), so the absolute `Lambda`-only convergence is convention-dependent while its shear is zero.
The control is implemented with *independent* code paths (lens side by quadrature, background side
analytically), so a nonzero residual would be an implementation error.

**K4 — control C2, the record's weak-lensing limit at `Lambda -> 0` (must PASS; task control (3)).**
Thresholds: (i) `psi = Phi` identically at `Lambda = 0` (symbolic exact); (ii) SRH1R KA1 point mass
`DeltaSigma = M/(pi R^2)` relative error `<= 1e-6`; (iii) SRH1R KA2 leading form, i.e. the record's own law halo
`M(<r) = M_b (sqrt(1/4 + (r/r_M)^2) - 1/2)` (untruncated) with
`4 G DeltaSigma R / sqrt(G M_b a0) - 1` `<= 1e-3` at `u = R/r_M in {30, 100, 300, 1000}` (SRH1R's frozen
tolerance); (iv) SRH1R KA3 far field `DeltaSigma pi R^2 / M_tot = 1` beyond the halo edge `<= 1e-6`;
(v) the record's numbers `4 G DeltaSigma` at 30, 100, 300 kpc for both footings are printed (no threshold;
these are the record's `Lambda -> 0` weak-lensing values).

**K5 — MUTATE M1, `Lambda` sign flip.**
- K5a *global* flip `Lambda -> -Lambda` on both sides (control, must PASS): `kappa_exc` and `DeltaSigma_exc`
  invariant `<= 1e-12` relative, AND the `Lambda`-odd diagnostic (`d psi'/d Lambda = sigma r`, i.e. `+1/4`
  vs `-1/4` for `sigma = 1/4`) flips sign exactly. This is the frozen "stated way": every `Lambda`-odd piece
  flips; the contrast does not.
- K5b *mismatched* flip (lens at `+Lambda`, background at `-Lambda`; twin, must FAIL and be CAUGHT):
  predicted `kappa_exc = -Lambda L/3`; the K3 threshold must FAIL, and the measured value must equal the
  prediction to `<= 1e-9` relative.

**K6 — MUTATE M2, drop the background term (twin, must FAIL and be CAUGHT).** With `psi_exc = psi_lens - 0`,
the measured `kappa_exc = -Lambda L/6`; K3's `kappa` threshold must FAIL with `measured/threshold >= 1e12`.
K3's `DeltaSigma` sub-check still passes (the uniform term gives `DeltaSigma = 0`): this is reported as a
*finding* (the ESD route is blind to a uniform term), not hidden as a twin success.

**K7 — MUTATE M3, the planted misreadings of "`Phi' + Lambda r/4` alone" (each must FAIL and be CAUGHT;
this is the task's control (2)).**
- K7a reading "`Lambda r/4` is a lens acceleration": `M_spur(R) = Lambda R^3/(4G)`. Criteria (i)
  `M_spur(M_b = 0) = 0` and (ii) `M ∝ M_b` (`dM/dM_b != 0`): both must hold for a lens mass; both FAIL
  (measured `Lambda R^3/(4G) != 0`; measured slope `0`).
- K7b reading "the `kappa_Lambda` offset is lens surface density": `Sigma_spur = -Lambda L/(24 pi G)`,
  uniform. Criterion: a lens must produce nonzero shear; `gamma_t(Sigma_spur) = DeltaSigma/Sigma_crit = 0`.
  FAIL.
- K7c reading "`Phi'` alone is the lensing gradient" (slip dropped, `psi = Phi`): the `kappa` shift is
  exactly `+Lambda L/2` (measured vs prediction `<= 1e-12`), while `DeltaSigma` is unchanged. Criterion:
  "the `kappa` map must be independent of `sigma`" FAILS. (Diagnostic: the ESD route is again blind; the
  `kappa` route is not. Both are printed.)

**K8 — MUTATE M4, unfitted `c` (twin, must FAIL; control case must PASS).** With `c_l != c_b`, `kappa_exc`
gains `2 pi (c_l - c_b) D_eff delta^2`, i.e. a lensing-mass shift `(c_l - c_b)/(2G)`. Criterion:
"`kappa_exc` independent of `c_l` at fixed `c_b`" must hold; FAIL when `c_l != c_b`. Control
`c_l = c_b = 1 m`: invariant `<= 1e-12` (PASS). `c = 0` is SLP1's scoped fixing; K8 exists to show what the
lensing map does without it.

**K9 — reported diagnostic, no pass/fail (the non-cancelling `Lambda` at second order).** Beyond first order
the record's law equation reads `(r^2 g^2/(a0+g))' = r^2 (K rho_b - Lambda - mu^2 Phi)` (TPS1's leading
N-equation). For a point baryon mass this truncates the lens's own phantom at
`r_Lambda = (3 G M/Lambda)^(1/3)` and reduces `4 G DeltaSigma` at 100 kpc by a stated fraction. Printed for
both footings, labelled `O(eps^2)`, and named as an `OPEN (step)`: whether a same-`Lambda` background removes
part of it is not decided at the order where the background exists.

## 5. Words this lane will use (and only these)

- **DERIVED (scope)** — for the ray equation, lensing potential, `Phi' + Lambda r/4` identification, `kappa`,
  and `DeltaSigma` map, on H1–H8, at first order in `eps`, thin lens, straight rays, spherical, `c = 0`
  (SLP1 scope cited).
- **CANCELLATION PROVED** — iff K1, K2, K3 and K4 all PASS: the `Lambda` piece of `psi'` and of `kappa`
  cancels identically in the same-`Lambda` contrast, and the contrast reduces to the standard ESD of the
  excess. (Symbolic identities are exact; the numerics are the declared tolerances above.)
- **STATEMENT FALSE** — for "the `Phi' + Lambda r/4` term alone is lens mass" (K7a, K7b) and for
  "`Phi'` alone, with `c` unfitted, determines the lensing mass" (K7c, K8).
- **OPEN (step)** — named per item in REPORT.md (common weak ordering / the law's `O(eps^2)` term and K9;
  non-spherical lenses; the areal-radius and finite-aperture conversion at `O(eps)`; the exact static
  `Lambda` background beyond first order).
- **NOT EVALUATED** — for anything the record asks that these checks do not reach.

## 6. Failure rules

1. Any check below its threshold is reported **FAIL** with the measured value and the threshold, separately.
   No threshold is moved after the freeze; no rerun-to-pass; a FAIL is a deliverable.
2. A twin (K5b, K6, K7a/b/c, K8-unfitted) that *passes* means these criteria were wrong: it is recorded in
   `DEPARTURES.md` and the word for the affected item becomes NOT EVALUATED, never silently kept.
3. A control (K5a, K8-matched) that fails means an implementation error, not a physics result: the lane stops,
   the fault is fixed, and the fix is reported in `DEPARTURES.md` with the number changed.
4. Nothing enters `REPORT.md` that is not in `QW4_LENSING_HALF_results.json` and reproducible from the
   committed scripts.
5. If a sibling lane's edit appears in a read-only record path mid-run: stop, reconcile, report; never
   overwrite.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
