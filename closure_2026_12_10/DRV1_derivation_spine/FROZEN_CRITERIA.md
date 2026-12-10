# DRV1 — one machine-checked derivation spine for form B (frozen criteria, 2026-12-10)

Committed ALONE, before any DRV1 Lean module, script or number. Later changes go in `DEPARTURES.md`, each saying what
had been built or seen when it was made.

Opened on Carl's decision (2026-12-10): build first-principles derivations of the framework, certified in Lean.

**Information only. Adopts nothing; changes no gate word.** kappa = 1/2 and the share X = 5.41 are FITTED unless DRV1
derives one of them AND the derivation passes a look-elsewhere null (as HFX1 ran one). Footings (canonical, rho_DE:
a0 = 9.3603e-11 m s^-2; alt, rho_crit: 1.1312e-10 m s^-2) are separate theorems, never pooled. Cold dark energy is a
gravitating field component, not a particle.

## 0. What Lean can and cannot do here

Lean checks that conclusions follow from stated premises. It cannot make a physical premise true, and it cannot supply
a derivation that does not exist. So every premise the chain uses is NAMED: either as a field of one postulate
structure (or an explicit hypothesis of the theorem that uses it) or as a Lean `axiom` with a physics name. Lean's own
axioms (`propext`, `Classical.choice`, `Quot.sound`) are the only others allowed. No `sorry`. No `native_decide` and no
float `#eval` / `decide` as a proof of a physics step; numeric bounds on pi and square roots are proved by real
analysis (Mathlib's pi bounds, `Real.sqrt` lemmas).

## 1. Scope

- Lean modules in `fable_independent_2026/lean_2026/DRV1/`, root module `DRV1.lean`, built as a new
  `[[lean_lib]] name = "DRV1"`. Only that block is added to `lakefile.toml`; no other line, no `defaultTargets` change.
- Existing certified libraries may be imported (`ChainCert`, `A83`) when they already prove a step. Root-level
  per-lane `.lean` files that are not in any library are re-proved inside the `DRV1` namespace, each re-proof naming
  its source file.
- Lane folder `closure_2026_12_10/DRV1_derivation_spine/`: `SPINE.md`, `POSTULATES.md`, `RESULT.md`,
  `DEPARTURES.md`, the axiom audit output, the MUTATE twin and its output, a classifier of the existing Lean
  certificates (real proof vs numeric spot check), and the Python regression tests.

## 2. The postulates to be stated (then minimised)

Each in plain words in `POSTULATES.md` and in Lean. A postulate that follows from others is proved and dropped.

- **P-metric / matter coupling.** Matter couples to the metric only; the Newtonian field of the baryons obeys Gauss
  (g_N = G M(<r) / r^2, M' = 4 pi r^2 rho).
- **P-action (static sector).** The scalar Lagrangian of the static law, written in AQUAL form through its F (or the
  record's equivalent Legendre form, QX17B's W). Its Euler-Lagrange equation in divergence form is a premise unless
  DRV1 formalises the variation.
- **P-regularity** at the centre.
- **P-tie.** a0 = kappa c sqrt(G rho) (rule 4), with the monomial form tested against the dimensional-uniqueness
  theorem; the footing's rho (rho_DE or rho_crit) is a separate premise per footing.
- **P-Lambda.** rho_Lambda constant (AZT1's Bianchi step), if the tensor step is not formalised.
- **P-charge (rules 2, 3).** One conserved current; the falling clock's charge as cold dust.
- **P-Friedmann.** The background obeys Friedmann's equation with the clock sector's stress zero on FRW.
- **P-lensing.** The traceless equation Phi = Psi (no slip) and minimal coupling of light.
- **P-aether.** The Foster-Jacobson preferred-frame formulas (literature results, not re-derived).
- **Rules 5 and 6.** Counted once / hot branch; the joint at R_3 with v*(z). Rules, not solutions.
- **Constants:** kappa = 1/2, X = 5.41, L* (25 pc for G6 / the tidal screen; 0.06 pc for MUT1's body-keyed member).
  Each POSTULATE-FITTED unless DERIVED under a null.

## 3. The step list (each PROVED, POSTULATE, POSTULATE-FITTED or NOT FORMALIZED (why))

- S1 the postulate structure is consistent (a witness instance exists).
- S2 the field equation: radial Lagrangian -> flux mu(g/a0) g / (4 pi G); spherical Gauss step mu(g/a0) g = g_N.
- S3 form B's F gives mu(x) = x / (1 + x).
- S4 inversion: mu(g/a0) g = g_N iff g = nu(g_N/a0) g_N with nu(y) = 1/2 + sqrt(1/4 + 1/y), iff g^2 / (a0 + g) = g_N.
  Say whether nu is derived from the action or postulated.
- S5 Newtonian limit nu -> 1 (with an explicit bound).
- S6 deep limit g -> sqrt(g_N a0).
- S7 BTFR v^4 -> G M a0.
- S8 a0 = kappa c sqrt(G rho); alt footing cH0 / (2 sqrt(8 pi / 3)) = cH0 / 5.789 (bounds proved); canonical the same
  times sqrt(Omega_Lambda); the Lambda form c^2 sqrt(Lambda / 32 pi).
- S9 a0 constant in z in the adopted action (AZT1).
- S10 phantom density: phantom mass (nu - 1) M >= 0; spherical phantom density and its positivity.
- S11 lensing from phi + psi; the conformal cancellation lemma (MUT2 erratum E1).
- S12 PPN / Solar System: the law's deviation from Newton bounded by a0 / g_N; exact Newton inside the screen; the
  aether's alpha1, alpha2 (L280).
- S13 cosmological background with the share: conserved charge -> a^-3; Omega_m = (1 + X) Omega_b; E(z)^2.
- S14 health conditions (the law's ellipticity / no-ghost conditions; NOGO2's ghost symbol where it applies).
- S15 counted once (rule 5) arithmetic.
- S16 rule 6, R_3 and v*(z).
- S17 the screen length L*.

## 4. Scorecard link

For each of the 17 gates G0-G16, `SPINE.md` names the theorem(s) its prediction rests on and the step that is NOT Lean
(numerical solver, data, grader). Lean certifies the formula chain; the grade comes from numerics and data. Where a
record grader implements a Lean-proved formula, a Python regression test checks the code's function against the
theorem's closed form on a grid, relative tolerance 1e-12. Targets named now: `qx8.nu` (QX8), `pd1.glaw` and
`pd1.Mph` (PD1), `law2_core.nu_B` (LAW2), `asg1.nu_law` (ASG1), the law in `lcu1.py` (LCU1), `rtg10_g10c.py`'s inline
law (RTG10), and `a0kit.a0_from_hubble` / `a0_from_lambda` (footings). Functions are extracted by parsing the source;
no grader's main code is run.

## 5. Hygiene (each must hold, or the word says so)

- `lake build DRV1` passes, built with `-j 2`, peak RSS under 6 GB.
- `#print axioms` for every top theorem shows only `propext`, `Classical.choice`, `Quot.sound` and named physics
  postulates.
- MUTATE twin: one postulate changed (kappa = 1/3). It must fail exactly the theorems that use kappa's value, and every
  kappa-free theorem must still check. A checker compares the twin's error set with the predicted set.

## 6. Words

Spine:
- **SPINE COMPLETE**: every scorecard formula in section 3 is PROVED from the postulates, or is itself a named
  postulate.
- **SPINE PARTIAL**: otherwise, with every gap listed (a step marked NOT FORMALIZED is a gap).

Per constant (kappa, X, L*): **DERIVED** (only with a derivation that passes a look-elsewhere null) or
**POSTULATE-FITTED**.

`RESULT.md` leads with the verdict in plain words: how many claims are proved, how many rest on which postulates, and
the irreducible postulate list.
