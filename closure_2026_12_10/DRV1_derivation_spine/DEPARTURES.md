# DRV1 departures from FROZEN_CRITERIA.md (criteria origin ad4a23c102)

Each entry says what had been built or seen when it was made.

- **D1. Build parallelism.**
  - The criteria say "built with `-j 2`". This `lake` (Lean v4.34.0-rc2) has no `-j` option ("unknown short
    option").
  - Instead, the build used `LEAN_NUM_THREADS=2`, and the DRV1 modules form a linear import chain (Law -> Field ->
    Scale -> Phantom -> Lensing -> Solar -> Cosmo -> Spine), so lake compiles them one at a time.
  - Measured on a clean rebuild of the DRV1 modules: peak RSS 2.50 GB, 37.6 s (`drv1_build.out`). The cap is 6 GB.
  - Made before any DRV1 module existed.
- **D2. ChainCert re-proved, not imported.**
  - The criteria allow importing `ChainCert`. ChainCert imports all of Mathlib.
  - The first compile of `DRV1/Law.lean` with `import ChainCert.Action` peaked at 5.85 GB RSS. A test file with
    targeted Mathlib imports peaked at 0.70 GB.
  - So DRV1 re-proves the ChainCert steps it needs in the DRV1 namespace: `aqual_momentum`, `gauss_flux_deriv`,
    `gauss_form`, `spherical_kernel`, `C2_deep_mond_flat_speed`, `C1_a0_form_iff`, `footing_Z_factor` and `a0_flat`.
  - Each re-proof names its source file. This option is the criteria's own ("re-proved inside the DRV1 namespace").
  - The deep limit is proved directly for form B's nu (nu sqrt y = sqrt y/2 + sqrt(y/4 + 1)), not through ChainCert's
    general `AqualMu.nu_deep`.
  - Made after that one compile. No DRV1 result existed then.
- **D3. Grid for PD1's `Mph`.**
  - The 1e-12 test of `pd1.py:Mph` against the theorem's closed form uses y in [1e-8, 1e3] (max rel err 6.1e-14).
  - For y in [1e3, 1e8], the code's `sqrt(0.25 + 1/y) - 0.5` loses digits to float cancellation: max rel err 4.8e-9.
    This is printed as information in `drv1_regress.out`.
  - The formula is the theorem's; the precision loss is the code's. At y > 1e3 the phantom is below 1e-3 of the
    baryons, so PD1's rows are not affected at any level it reports.
  - Made after the first full run of `drv1_regress.py`. That run stopped at T4 on a missing module constant (`G`,
    supplied from pd1.py line 24), so no T4 number had been seen.
- **D4. A second MUTATE twin.**
  - The criteria ask for one twin (kappa = 1/3). DRV1 also runs X = 541/100 -> 6, and a K0 control (namespace
    renamed, nothing changed).
  - The predicted failure sets were written in `drv1_mutate.py` before its first run.
- **D5. `footing_ratio` generalised before the MUTATE run.**
  - The first version proved canonical/alt = sqrt(Omega_L) through the kappa = 1/2 lemmas. The ratio needs only
    kappa > 0.
  - It was re-proved for any kappa > 0 (`Scale.a0_canonical_general`), so the twin measures the true dependence.
  - Made before the first MUTATE run.
- **D6. `Solar.cT_clock` added for G4** after the gate table was drafted and after the first MUTATE run. All
  hygiene checks were re-run after it: build, axiom audit, MUTATE (still MATCH on all three twins).
- **D7. Consistency witnesses use placeholder numbers.** `FormB.consistent` sets G = c = H0 = 1 and Omega_L = 0.7;
  these are not data. The de Sitter background witness has no matter (n = 0). A matter-filled FRW solution on all of
  the real line does not exist: a -> 0 at the big bang.
- **D8. What the axiom audit counts.** It prints one line per Lean theorem constant in the library: 127 lines.
  - 91 are written theorems.
  - 34 are the Prop-valued fields of `FormB`, `StaticSphere` and `Background` (the postulates themselves).
  - 2 are auto-generated `sizeOf_spec` lemmas, which use no axioms.
