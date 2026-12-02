# ARA1 — RESULT

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** Nothing here scores any theory
> against it. kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; adopts nothing.

**A relativistic completion consistent with Arm A's kernel exists in neither the record nor the literature.**

- **The record.** It holds one relativistic completion whose wide-binary limit is Arm A's kernel: THE COMPLETION v9, an
  AeST embedding (table A, row A6). It fails the Solar-System external-field quadrupole (6.2x / 6.8x the Park 2026
  ceiling, QUMOND) and the preferred-frame bound. Its dark sector fails the CMB-era rows, and its own version 10 calls
  it no longer a viable field theory. The kernel itself (row A1) fails the same quadrupole, at 7.70x / 8.83x in exact
  AQUAL. Every other action in the record either screens the kernel away at wide-binary separations (v3s / form B,
  Arm B, York screens, sharp kernels: all predict gamma_v of 1.00-1.07) or does not reach it.
- **The literature.** Five completions reach the kernel only by choosing a free function: AQUAL / RAQUAL, BIMOND, AeST,
  Horava-MOND and generalised Einstein-aether.
  - RAQUAL fails lensing and clusters, and generalised Einstein-aether fails
    as a dark-matter substitute in cosmology. TeVeS, which does not reduce to a one-field kernel, fails the gravitational-wave speed.
  - BIMOND, AeST and Horava-MOND are not shown inconsistent as published, because no paper computes their Solar-System
    quadrupole. Given Arm A's nu, their quasi-static limit is AQUAL or QUMOND with that nu. That kernel fails the
    Cassini quadrupole in print: Hees et al. 2016; Desmond, Hees & Famaey 2024 at 8.7 sigma; Park et al. 2026 at 15.0
    sigma fiducial.
  - The one limit not computed anywhere is AeST's two-field limit. The record's own analysis of the AeST vector sector
    finds the Solar-System quadrupole and the wide-binary boost locked together.
  - No published relativistic theory has a wide-binary prediction of its own, and none derives a0 from the critical
    or dark-energy density.

By the frozen definition (WB reduces, and no FAILS in SS, LG, GW, CL, CM or HL), no row qualifies.

## Where each piece is

- `INVENTORY.md`: tables A (21 rows from the record) and B (10 rows from the literature), 341 sourced cells.
  `ara1_check.py` passes on all of them (`twins/clean.out`).
- `MISSING.md`: the requirement no row meets together with the kernel. It sets out the Solar-System quadrupole, the
  record's Cassini-wide-binary lock, and what form B's screen and Arm B's length were introduced to satisfy, quoted.
  The screen was introduced for Cassini and the planets, and its floor was set by outer globular clusters; Newtonian
  wide binaries are its consequence.
- `twins/twins_summary.out`: the clean run passes and all six planted errors are caught, three per table.
- `lookups/`: the three literature look-up records. All are PROVISIONAL: they were read through a fetch tool, not in
  full by a person, and their texts may paraphrase the sources.

## Found in passing

Amendment 11(c)'s "fails Cassini by 4–5×" for Arm A comes from gate G01, which used the exact exponential
mu = 1 - exp(-x), not Arm A's nu. The record's figure for Arm A's nu is larger (f24: 7.70x / 8.83x). Details are in
`MISSING.md` section 5. Nothing was edited.

## What this lane did not do

- It built no action and ran no new physics.
- It did not score the DR4 wide-binary fit, which has no registered label.
- It did not read any literature source in full; every literature cell is provisional.
- The record sweep covered the families in `FROZEN_CRITERIA.md` section 5 plus those the sweeps found. Some sub-lanes
  of `qwen_claude_field_theory/closure_2026/` were not swept cell by cell; they are listed at the end of `INVENTORY.md`
  where named.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
