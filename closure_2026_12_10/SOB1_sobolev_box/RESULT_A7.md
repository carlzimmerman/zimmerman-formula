# SOB1 addendum A7 result: existence for S2b on R^3, the renormalised route

Carl's decision (2026-12-11). Criteria `FROZEN_CRITERIA_A7.md` were committed alone, before any A7 Lean, as
871b9313dd.
- Information only: this adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file.
- kappa = 1/2, X = 5.41 and L* stay FITTED.
- Inputs (Neon's proposal; DeepSeek SPINE3 0a081dc8fc) were read as data. Every statement here is proved
  independently.

## Verdict

| question | word |
|---|---|
| **S2b existence on R^3** | **OPEN (function-space step)** |
| N1: Neon's (\|a+b\|(a+b) - \|a\|a).b >= (1/10)(\|a\|+\|b\|)\|b\|^2 | **CONFIRMED**, with 1/4 (`neon_ineq`, `neon_tenth`) |
| N2: Neon's space W (with int \|grad u\|^3 < inf) as form B's space | **REFUTED** for form B: at high gradient the modulus is quadratic, not cubic (`formB_quadratic`, `formB_no_cubic`) |
| N3: the pointwise weight 1/<r> supplied by Phi_0 | **REFUTED** near the origin: \|grad Phi_0\| = k r/(R0^2 + r^2), which is 0 at r = 0 (`monopole_grad`, `monopole_grad_origin`) |
| S1: SPINE3 `strong_monotone`, 2(2 - sqrt2) Phi3(\|q\|) for 2\|p\|p | **CONFIRMED** (true), but not sharp for monotonicity: the sharp modulus is \|q\|^3, attained (`deepMOND_strong`, `deepMOND_sharp`) |

The OPEN step is the function-space step. It needs:
- form B's Orlicz-Sobolev space W on R^3 modulo constants, gauged by the spherical mean, built as a reflexive Banach
  space;
- form B's renormalised operator defined and hemicontinuous on W;
- the source functional bounded on W, which needs the spherical-harmonic expansion on S^2 and the radial reduction.

None of these exist in Mathlib. With them, the named theorem would be Browder-Minty, stated as the Prop
`BrowderMinty` with intended locator Zeidler, Nonlinear Functional Analysis and its Applications II/B (1990),
Theorem 26.A. **UNREAD: no copy was read** (no network in this lane). The lead should fetch it if the word is to
use it.

Even after existence, two steps lead back to A6's uniqueness. Browder-Minty would give a W-weak solution, and A6
needs both of these, neither proved here:
- C^1 regularity, which is local and holds modulo Lieberman (A3), but is not proved on R^3;
- membership in `InClass`, the deep-MOND decay.

## What is proved

The exact identity behind all three inputs (`radial_identity`): for any radial flux A(p) = h(|p|) p, with x = |a|
and y = |a+b|,

    <A(a+b) - A(a), b> = (h x + h y) |b|^2/2 + (h y - h x)(y^2 - x^2)/2.

No integral in t is needed. With h >= 0 nondecreasing, the second term is >= 0 (`radial_lower`). Consequences:
- **Deep MOND, h = id (Neon).** The left side is >= (x + y)|b|^2/2 >= (|a| + |b|)|b|^2/4, since x + y >= max(x, |b|).
  - Neon's 1/10 holds.
  - The intermediate claim int_0^1 |a + t b| dt >= (|a| + |b|)/10 is also true numerically: the minimum ratio is
    0.1623 over 1e5 random draws plus a collinear scan. It is not formalised and not needed.
- **Deep MOND, h = 2 id (SPINE3's flux).** The modulus is |b|^3, with equality at a = -b/2.
- **Form B, h(s) = s/(a0 + s).** The modulus is (1/2) min((|a| + |b|)/(8 a0), 1/2) |b|^2 (`formB_lower`):
  - cubic, (|a| + |b|)|b|^2/(16 a0), at small gradient;
  - quadratic, |b|^2/4, at large gradient.
  So with the monopole a = grad Phi_0, the weight is min(k r/(8 a0 <r>^2), 1/2), and the |grad v| part supplies
  the cubic/quadratic Orlicz term. Integrated in `coercive_integral`.
- **The l = 0 mode (`hardy_1d`).** For v(0) = 0, int_0^T v^2/(1+t)^2 <= 4 int_0^T v'^2. The proof uses the
  fundamental theorem of calculus on v^2/(1+t) and 2xy <= x^2/2 + 2y^2. No Cauchy-Schwarz needed.
- **The l >= 1 modes (`sphere_gap`).** The S^2 eigenvalue step l(l+1) >= 2.

Hygiene:
- Lean: zero sorry; 14/14 targets use only the standard axioms (`sob1_a7_axioms.out`).
- `lake build SOB1` exits 0, peak RSS 3.15 GB (`sob1_a7_build.out`).
- MUTATE: M-neon, M-formB, M-hardy and M-mono all AS PREDICTED (`sob1_a7_mutate.out`).

## Where the record stands on S2b (R^3)

- A5: the variational route is NO-GO.
- A6: uniqueness is PROVED in the C^1 deep-MOND class.
- A7: the coercivity and the 1-D / spherical inequalities are PROVED for form B's actual flux. Neon's space and
  weight are corrected. Existence is OPEN at the function-space step, and Browder-Minty is named but unread.
