# QW8_KERNEL_ATTR — REPORT

Lane `QW8_KERNEL_ATTR`, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed **alone** as
`9f02e293a2` before this folder held any script, number, `.out` or results JSON. Run:
`python3 qw8ka_derive.py derive` → `qw8ka.out` + `QW8_KERNEL_ATTR_results.json` (exit 0, wall 1.9 s, one
process, `/usr/bin/python3` 3.13.9, numpy 1.26.4, sympy 1.13.1); twins `python3 qw8ka_derive.py twin
T1|T2|T3|T4|T5`, each exit 1. **Information only: adopts nothing; changes no gate word.** `kappa = 1/2`,
the share `5.41` and `L*` are **FITTED**. Footings never pooled; every number below is per footing.

---

## 1 · The word

**WORD: MIXED.**

The premise of the question — that one kernel is used by both the record's field equations and its DR4
analysis — is **false for this record**. Derived from the record's own source, not assumed:

| the record's … | kernel it produces | how it is derived | the asymptote there |
|---|---|---|---|
| **field equations** (the law it closes on, its action, its closed-form kernel) | **K-AQUAL** `mu = x/(1+x)`, `nu = (1+sqrt(1+4/y))/2` | form B rule 4 `g^2/(a0+g)=g_N`; v3s `J(Y)`; A2/A12 two-state lattice; QX1 Lean 2.3/2.5/4.1; QX4/QX8 exact field; A25 CLOSED-DERIVED | **1.177377 canonical / 1.212800 alt** — **IN BAND** on both footings |
| **DR4 analysis** (the in-force pipeline and the filed full nonlinear solve) | **K-ROUTEA** `nu = 1/(1-e^{-sqrt y})` | `wide_binary_pipeline.py` Amendment-8 comment; `aqual_efe_full_solve_2026.py` PART A `def nu`; Amendments 8(a)/9(b)/10(a); PRX1 §3 G2 anchor | **1.153674 canonical / 1.191018 alt** — **BELOW both floors** by `0.007726 / 0.000682` |

The band is a **K-ROUTEA object** (Amendment 10's full nonlinear solve). So:

- **Like-for-like** (same kernel on both sides, K-ROUTEA): the derived-weight asymptote **misses both
  floors**, by `0.007726` canonical and `0.000682` alt.
- **Cross-kernel** (the record's own law's kernel K-AQUAL against the K-ROUTEA band): the asymptote is
  **inside** on both footings, margins `+0.015977/-0.004023` (80/20 % of the 0.0200 width) and
  `+0.021100/-0.013900` (60/40 % of the 0.0350 width). This comparison has no like-for-like standing: the
  record has never computed a K-AQUAL band.

Both numbers are printed; neither is called "the" answer; they are never pooled. The full record is
`qw8ka.out` §"THE NUMBERS" and `QW8_KERNEL_ATTR_results.json` `kernels`.

**Solver-grade companion (K5c).** The record's **own nonlinear PDE solver** — `QW7D_EFE_BINARY` V3's
committed `b_par` / `b_perp` — gives the same composite in K-AQUAL without any analytic tensor:
`sqrt((1.535834 + 2*1.310174)/3) = 1.177028` canonical and `sqrt((1.649118 + 2*1.381464)/3) = 1.212717`
alt, **inside both bands** (`+0.015628 / +0.004372` and `+0.021017 / +0.013983`); the analytic values differ
by `2.97e-4` and `6.88e-5`, well inside V3's stated `0.62/0.46 %` and `0.80/0.49 %` solver errors. On the
DR4 side, Amendment 10's printed PDE response (`B_par = 1.4732`, `B_perp = 1.2598`) gives
`1.153661`, matching the analytic `1.153674` to `1.12e-5`. The membership is therefore not an artifact of
the analytic tensor: at solver grade the record's own field sits in band and the DR4 kernel's sits below the
floor.

---

## 2 · The record's own field equations produce K-AQUAL — derived from five record statements

**(i) The law the record closes on.** Revision 13 (`STANDING.md`, `146b8ca2b9`, item 1, "newer than
everything below it") states the form the record closes on is form B, "the law `g^2/(a0+g) = g_Newton`".
Rule 4 of the six rules (`FORM_B_SIX_RULES.md`, `61b5a0982e`) repeats it verbatim. Substitute `g = a0 x`,
`g_N = a0 y`: the law is `x^2 = y(x+1)`, so `y = x^2/(1+x)`, so `mu = g_N/g = y/x = x/(1+x)`. K1a verifies
`mu = x/(1+x)` and `nu = (1+sqrt(1+4/y))/2` symbolically, residuals **0**.

**(ii) The law's action, v3s.** `FINAL_THEORY_2026_11_07.md` (`2283e4ea1e`) writes
`J(Y) = Lambda - 2 a_geo^2 [u - ln(1+u)]`, `u = sqrt(Y)/a_geo`, `a_geo = a0/c^2`. K1b derives
`1 + J_Y = u/(1+u)` symbolically, residual **0**; in the static weak field `u = g/a0 = x`, so
`mu = x/(1+x)` — the same kernel from the action.

**(iii) The two-state lattice.** `A2_medium/report.md` (`f775a7e6c5`) eq. (8): `K W_full = a0^2[-theta -
ln(1-theta)]`, `K W_full'(u) = a0 theta/(1-theta) = g`, with `theta = g/(g+a0)` (its eq. 6). K1c derives
`K W_full' - a0 theta/(1-theta) = 0`, `g_N = g - u = a0 theta^2/(1-theta)`, `g^2 = g_N(g+a0)`, and
`theta = x/(1+x)` — all residuals **0**. `A12_slip_theorem/report.md` (`899674d26`) K10 states the same
result ("`K W_full' = a0 u/(a0-u)`, `g_N = g-u = u^2/(a0-u)`, so `g^2 = g_N(g+a0)` — the canonical law")
with residual **0**.

**(iv) The certified static chain.** `closure_2026_11_06/EQUATIONS_IN_ORDER.md` (`d71ed082de`) step 2.3
(`1 + J_Y = mu(u) = u/(1+u)`, Lean `QX1.one_add_JY_is_mu`), 2.5 (static limit
`div[mu(grad psi/a0) grad psi] = 4 pi G rho_b`), 4.1 (`mu(g/a0) g = g_N <=> g^2 = g_N(g+a0)`, Lean
`QX1.balance_iff_lawS`). Step 4.7 states that law S is **not** the squared-excess law B.

**(v) The solver the record grades on, and the record's own determination.** `QX4_udg/aqual.py`
(`beabff85b5`) defines `mu_fn(x) = x/(1+x)`; executed read-only, `mu_fn(1.9) = 0.655172413793`, exactly
`1.9/2.9` (K4). `QX8_sparc_exact_field/README.md` (`3ba7c78ce6`) calls it "the action's exact static field,
AQUAL with `mu = x/(1+x)`". And `A25_kernel_conflict/report.md` (`38f3f83b77`, 14/14, exit 0,
**CLOSED-DERIVED**) states: "the framework's kernel is the **Langmuir/simple** `nu_L(y) = (1+sqrt(1+4/y))/2`,
because it is the only one of the four in play that (i) is derived ... and (iii) is not disfavoured by
SPARC"; it calls the RAR kernel "the one kernel the theory does not use". `README.md` §1 (`140c1d9a92`)
repeats the verdict: the a0-line's Q kernel is excluded at `Delta chi^2 = 158.0 / 75.3`, the action's
Langmuir kernel is "tied with the empirical RAR kernel to 0.010 dex" — "and the data choose the Langmuir
one".

Five record statements, one kernel: **K-AQUAL**. Its tensor entries at the physical external field are
`B_par = nu_e = 1.526315789` and `B_perp = nu_e/sqrt(1+L0) = 1.316167287` canonical
(`1.636057291 / 1.388297837` alt), equal to `QW7D_EFE_BINARY`'s committed `b_par_pred` / `b_perp_pred` to
`2.22e-16` (K5) — i.e. the entries the V3 tensor validates are **K-AQUAL** entries.

---

## 3 · The record's DR4 analysis uses K-ROUTEA — read from its own code

**(i) The in-force pipeline.** `wide_binary_pipeline.py` (`2a18b570e8`, sha256 `7c884e0e...07c9`, the same
frozen hash CQ2 records) carries the Amendment-8 comment: "Amendment 8 adopted the **EXPONENTIAL** kernel
`nu = 1/(1 - e^-sqrt(y))`". Its target constants are the Amendment-10 band `1.1614 / 1.1814 / 1.1917 /
1.2267`, read live (K4).

**(ii) The filed full nonlinear solve.** `aqual_efe_full_solve_2026.py` (`cfadb658c0`) PART A defines
`nu(y) = 1/(1-e^{-sqrt y})` (AST-extracted and executed **without importing** the file; max difference
from the closed form `0.000e+00`, K4) and `mu_of_x(x) = y_of_x(x)/x`, i.e. the PDE of PART B is
`div[mu_RAR(x) grad phi] = 4 pi G rho` with `1 - mu = e^{-sqrt(x mu)}` — Route A in AQUAL form.

**(iii) The filings.** Amendment 8(a) (`PREREGISTRATION_DR4.md`, `a553a4a663`) opens "THE FRAMEWORK HAS
CHANGED ITS KERNEL ... `nu(y)=1/(1-e^{-sqrt y})`"; Amendment 10(a) gives `B_par = nu(y_extN) = 1.4732`,
`B_perp = 1.2598`, `L0 = 0.3674` — reproduced here as `1.473219 / 1.259835 / 0.367437` (K5, max `|d| =
3.70e-5`). PRX1 (`PREREG_OPEN_ROWS.md`, `c80879dc2c`) §3: "G2's line is **Arm A's band, the law's own
forecast** (anchor 1.1614 / 1.1917)"; the DR4 addendum of 2026-11-15 keeps that band as the "law-first
anchor" while the adopted theory (form B) predicts Newtonian via CQ2.

Every route lands on Route A. **K-ROUTEA.**

### The record contains an open kernel conflict, and it is why the word is MIXED

Two dated record statements claim the framework's kernel, and they disagree:

| date / file | statement | kernel |
|---|---|---|
| 2026-08-02/03, `STANDING.md` §0 (`146b8ca2b9`) and Amendment 8 (`a553a4a663`) | "THE KERNEL CHANGED AGAIN ... ROUTE A ... `nu(y)=1/(1-e^{-sqrt y})`"; "THE FRAMEWORK HAS CHANGED ITS KERNEL" | K-ROUTEA |
| 2026-10-21, `A25_kernel_conflict` (`38f3f83b77`, 14/14) | "the framework's kernel is the Langmuir/simple ... derived"; R is "the one kernel the theory does not use" | K-AQUAL |
| 2026-11-09 / 11-29, form B (`61b5a0982e`, Revision 13 item 1) | "the form the record closes on is form B ... the law `g^2/(a0+g) = g_Newton`" | K-AQUAL |
| 2026-11-15 DR4 addendum, PRX1 (`c80879dc2c`) | Arm A's band is the "law-first anchor" / "the law's own forecast" — but the band was computed in Route A | K-ROUTEA band for a K-AQUAL law |

The lane does not adjudicate this by preference: the frozen rule (§5 of the criteria) asks which kernel
the **field equations** produce and which the **DR4 analysis** uses. They differ. Hence MIXED, with the
conflict named rather than smoothed. The revision-13 block says it is newer than everything below it —
including §0 — so the record's closing law is K-AQUAL, while its DR4 scoring pipeline (filed August, still
in force) is K-ROUTEA.

### A third kernel in the same DR4 machinery (printed, not used)

`wide_binary_pipeline.py`'s own closure inversion is `y_newt_from_obs(y_obs) = (-1 + sqrt(1+4 y_obs^2))/2`,
which is the **a0-line's** `x^2 = y^2 + y` (Amendment 8(c)'s α = 1). Executed read-only it returns
`y_extN = 1.464688270` canonical / `1.151321638` alt. That is neither law S's inversion
`y = x^2/(1+x) = 1.244827586` (`|d| = 0.219861`) nor Route A's `y = 1.289692546` (`|d| = 0.175035`). The
filed full solve's PART A uses the Route A inversion (1.289693), while the pipeline's printed `y_extN` and
its EFE shape `y_E/(y_E+y)` use the a0-line's (1.464688). **The DR4 machinery therefore mixes three
kernels** — a0-line for the closure inversion, Route A for the boost, and none of them for the band's
"law". This is a provenance defect of the DR4 analysis, reported here (`DEPARTURES D4`); it does not
change the band's committed constants and is not used to recompute any band number.

---

## 4 · Every reading, both footings, every kernel

Full capture `qw8ka.out`; machine-readable `QW8_KERNEL_ATTR_results.json`. `w = <cos^2 psi> = 1/3`,
`x_e = 1.900000` canonical / `1.572185422` alt (wave footings, `g_ext = 1.9 a0_can`).

**K-AQUAL** (the record's own field equations; the kernel of the V3 tensor):

| | canonical | alt |
|---|---|---|
| `y_e` / `nu_e` / `L0` | `1.244827586` / `1.526315789` / `0.344827586` | `0.960959882` / `1.636057291` / `0.388774461` |
| `B_par` / `B_perp` | `1.526315789` / `1.316167287` | `1.636057291` / `1.388297837` |
| **`gamma_v`** | **`1.177377080`** | **`1.212800198`** |
| band | `[1.1614, 1.1814]` **IN** | `[1.1917, 1.2267]` **IN** |
| margins | `+0.015977` / `-0.004023` (80/20 %) | `+0.021100` / `-0.013900` (60/40 %) |

**K-ROUTEA** (the DR4 pipeline kernel; the kernel the band was built in):

| | canonical | alt |
|---|---|---|
| `y_e` / `nu_e` / `L0` | `1.289692546` / `1.473219339` / `0.367437028` | `0.991277124` / `1.586020079` / `0.411889540` |
| `B_par` / `B_perp` | `1.473219339` / `1.259835214` | `1.586020079` / `1.334775789` |
| **`gamma_v`** | **`1.153673808`** | **`1.191018004`** |
| band | `[1.1614, 1.1814]` **OUT** | `[1.1917, 1.2267]` **OUT** |
| margins | `-0.007726` below the floor / `-0.027726` below the top | `-0.000682` below the floor / `-0.035682` below the top |

**K-Q** (the a0-line / squared-excess kernel; printed only, never a word candidate — the record excludes it
at `Delta chi^2 = 158.0 / 75.3`, `README.md` §1): `1.097505438` canonical / `1.119985154` alt, outside
both bands by 2.0-4.2 band widths.

**Kernel spread (same formula, same derived weight):** `+0.0237032715` canonical — **larger than the
canonical band width `0.0200`** — and `+0.0217821945` alt (band width 0.0350). This is the number that
makes the attribution load-bearing.

**Monte Carlo** (K6, `N = 2e6`, seed 20261213, isotropic axes): `<cos^2 psi> = 0.333521 +- 2.11e-4`
(z `+0.89`); `<B>` agrees with the closed form in all four kernel-footing cells (|z| <= 3); the W2 companion
`<sqrt(B)>` reproduces QW8_EFE_ASYMPTOTE's W2 column (`1.177097 / 1.212443` and `1.153367 / 1.190629`).

---

## 5 · Controls — 14 of 14 pass

| id | control | number | verdict |
|---|---|---|---|
| K1a | form-B law ⇒ `mu = x/(1+x)` ⇒ `nu = (1+sqrt(1+4/y))/2` | symbolic residuals `0` / `0` / `0` | **PASS** |
| K1b | v3s `J(Y) = Lambda - 2a^2[u-ln(1+u)]` ⇒ `1+J_Y = u/(1+u)` | residual `0` | **PASS** |
| K1c | A2/A12 `W_full` ⇒ `K W_full' = g` ⇒ `g_N = g-u` ⇒ `g^2 = g_N(g+a0)` ⇒ `mu = x/(1+x)` | residuals `0 / 0 / 0` | **PASS** |
| K2a | Route A pair `mu=1-e^{-u}`, `x=u^2/mu`, `u=sqrt(y)` ⇒ `nu = 1/(1-e^{-sqrt y})` | residual `0` | **PASS** |
| K2b | the a0-line gives `nu = sqrt(1+1/y)`, **not** the Route A function | gap at `y=1`: `-0.167763`; max `|nu_Q-nu_R| = 0.499583` | **PASS** |
| L0 | `L0 = dln(mu)/dln(x) = nu/(dx/dy)-1` for both kernels | residuals `0` / `0` | **PASS** |
| K3 | Green's function of `mu0[nabla^2+L0(e.grad)^2]` gives `B(0)=nu`, `B(90)=nu/sqrt(1+L0)` | k-space scaling identity residual `0`; finite-difference endpoints rel `<= 3.3e-11` (both kernels) | **PASS** |
| K4a | QX4 `mu_fn(1.9)` executed | `0.655172413793` = `1.9/2.9`, `|d| = 0` | **PASS** |
| K4b | pipeline `y_extN` executed = its own `y_newt_from_obs`, the a0-line inversion | `1.464688270` exact | **PASS** |
| K4c | full-solve `def nu` AST-extracted | max diff from Route A `0.000e+00` | **PASS** |
| K5 | record numbers reproduced: QW7D `b_par_pred`/`b_perp_pred`; Amendment 10 `nu/B_perp/L0` | max `|d| = 2.22e-16`; `3.70e-5` | **PASS** |
| K5b | Amendment 8(c) four-kernel table (`Route A 1.47342`, `alpha=1 1.29733`, `alpha=2 1.13014`, `Milgrom simple 1.52651`) | max `|d| = 2.54e-6` | **PASS** |
| K5c | solver-grade composite from the record's own PDE values: `QW7D` V3 `b_par`/`b_perp` and Amendment 10's response | max rel `2.97e-4` (bar 1e-2); both in band | **PASS** |
| K6 | Monte Carlo orientation average in both kernels | max `|z| = 0.92` (bar 3) | **PASS** |

`qw8ka.out` prints 14 control PASS lines plus the summary `Control summary: ALL PASS`. The record's
superseded MI average `sqrt[(dx/dy+2nu)/3] = 1.158130` (record `1.1582`) and its A4 AQUAL average `1.153674`
are also reproduced inside K5.

---

## 6 · Twins — 5 of 5 bite on content (each exit 1)

| twin | assertion | what the run prints | verdict |
|---|---|---|---|
| T1 | "the record's law `g^2/(a0+g)=g_N` yields `nu = 1/(1-e^{-sqrt y})`" | max `|nu_L-nu_R| = 0.051169` over `y in [1e-6,1e6]` | **BITES** (exit 1) |
| T2 | "the DR4 pipeline's `y_extN` is the form-B law's inversion" | pipeline `1.464688270` vs law S `1.244827586`, `|d| = 0.219861` | **BITES** (exit 1) |
| T3 | "the record owns one kernel: its field equations and its DR4 analysis agree" | `1.177377` vs `1.153674`, `|d| = 0.023703` | **BITES** (exit 1) |
| T4 | "the asymptote in the DR4 kernel is inside both band floors" | `1.153674 < 1.1614`; `1.191018 < 1.1917` | **BITES** (exit 1) |
| T5 | "the derived-weight asymptote is kernel-independent" | `|d| = 0.023703` against a `0.0200` band width | **BITES** (exit 1) |

`twins/twin_T1.out` … `twin_T5.out` each end `exit=1`. No twin passed, so the criteria are not wrong on
that test (`DEPARTURES D1` records one parenthetical in the criteria text that was numerically wrong —
`~0.5` for `max|nu_L-nu_R|`, whose true value is `0.0512` — with the bar and the twin unaffected).

---

## 7 · What the word does and does not say

**Does say.** The record's field-equation chain — the closing law of 2026-11-09/29, the v3s action, the
two-state lattice, the certified static chain, the exact-field solver, and A25's own CLOSED-DERIVED
determination — produces **one** kernel, K-AQUAL, symbolically, with residual 0 at every step, and its
committed tensor entries are exactly the ones `QW7D_EFE_BINARY` V3 validates. In that kernel the
derived-weight deep asymptote is `1.177377 / 1.212800`, **inside Arm A's band on both footings**. The
record's DR4 analysis — the pipeline, the full nonlinear solve and the filed amendments whose band PRX1's
G2 row carries — uses **another** kernel, K-ROUTEA, and in that kernel the same formula and the same
derived weight give `1.153674 / 1.191018`, **below both floors**. The kernel spread (`0.0237` canonical)
exceeds the canonical band width (`0.0200`), so the band's membership is not kernel-independent and cannot
be settled by quotation.

**Does not say** that K-ROUTEA is wrong physics. It is the kernel the record's solar-system exemption was
bought with (Amendment 8), it has a healthy BM field theory (`mi_route_a_field_theory_2026.py`,
11/11, convex/elliptic/ghost-free/subluminal), and it is the record's *empirical* fit. What this lane
establishes is narrower and purely textual-derivational: it is **not** the kernel the record's own field
equations produce, and the record's own A25 says so.

**Does not say** which kernel G2 should be graded in. G2's line is an owner decision; this lane supplies
the attribution and both numbers. It changes no gate word.

**Does not say** the Amendment-10 band is wrong: it is reproduced (not recomputed) here, in its own kernel.
What is missing is named in §8.

**Does not say** the asymptote is a G2 measurement: it is a deep-separation analytic composite against a
pipeline-grade interval, as QW8_EFE_ASYMPTOTE §5 already scoped.

---

## 8 · Remaining open steps, named

1. **A K-AQUAL band** — the pipeline-grade full nonlinear solve (Amendment-10 PART D/E grade) rerun with
   `mu = x/(1+x)`, so that the record's own law's asymptote and its band are the same object. Until it
   exists, the K-AQUAL asymptote (`1.177377 / 1.212800`) has **no like-for-like band**; this is the exact
   missing provenance, and it is QW8_EFE_ASYMPTOTE §6 step 1.
2. **The DR4 kernel decision** — Amendment 8's Route A and A25/form B's Langmuir kernel cannot both be "the
   framework's". The record must either (a) re-file the DR4 kernel to K-AQUAL (and recompute the band), or
   (b) state that the DR4 band is deliberately an empirical-kernel object and stop calling it "the law's
   own forecast" (PRX1 §3). This is an owner decision, not a lane one.
3. **The closure-inversion defect** — `y_newt_from_obs` in the in-force pipeline is the a0-line's
   `x^2 = y^2+y`, while the full solve's PART A uses Route A's inversion (`1.464688` vs `1.289693` at
   `x_e = 1.9`). The band's EFE shape inherits the first and its simulation the second; a like-for-like
   band should carry one. Quantifying the effect on the band's centre is a pipeline rerun.
4. **`q = 0.5` and the finite-separation curve** — untouched here; QW7D's V4 still fails at 17 % and only
   the deep asymptote is settled.
5. **The record's kernel text** — README's key-equations block prints the a0-line immediately beside
   `nu = 1/(1-e^{-sqrt y})` with no operator; they are different functions (K2b, gap `-0.167763` at
   `y = 1`). A one-line erratum would stop readers taking the adjacency for an identity.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
